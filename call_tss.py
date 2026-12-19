#!/usr/bin/env python3
"""
ONT cappable-seq: TSS calling (stage 3 of 4) -- standalone, flag-driven.

Single-pass TSS annotation -- semantics-preserving rewrite of the upstream
annotateTSS.smk rules (getPeaks -> splitOverlappingPeaks ->
getOverlappingPeaksWithError -> getAllOverlappingPeaks ->
getInformationFromOverlappingPeaks -> *PeaksToBedFile ->
combinePosAndNegBedFiles -> extractSequencesTSS).

Consumes the clustered 5' end peak CSVs produced by peaks.py and writes
enrichment ratios, per-condition BED files and extracted sequences under
results/transcript_boundaries/TSS_<sample>/TSS_<sample>_<id>/.

All tunables are CLI flags (no config file), so TSS calling can be
iterated as often as wanted without re-processing anything upstream:

  python call_tss.py --sample R7A --id R7A
  python call_tss.py --sample R7A --threshold 2 --error 3 --upstream 40
  python call_tss.py --sample R7A --outdir /tmp/tss_test --threshold 1.5

Defaults match config.yaml (threshold 1, error margin 2, extraction
40 bp upstream / 0 bp downstream); --fasta auto-discovers
input/genome_data/<sample>.fasta, every path has an override flag.

Why the rewrite: the upstream rules re-scan both clustered-peak CSVs with a
full `awk` pass *per overlapping peak* (bash while-loop). At bacterial
sequencing depth (thousands of peaks) that takes days; this version does the
same computation in linear time with hash lookups.

Upstream column conventions (clustered CSV produced by scripts/cluster_peaks.py):
  write.csv may prepend an unnamed row-name column; both layouts are handled.
  Named columns (in order, after the optional row-name column):
    chr, start_peak, end_peak, qvalue, prominence, strand_peak, width,
    start_cov, end_cov, cov, width_cov, mapped_reads, full_cov_peak,
    decision_v, index, index1, full_cov_clust, RPM
  Peak identity for enriched/control overlap matching is (chr, decision_v)
  -- upstream matches awk fields $2 and $15 (with row-name column), which
  are exactly chr and decision_v.

Enrichment-ratio CSV (15 comma-separated fields, no header):
    chr_e, start_peak_e, end_peak_e, pos_e, prominence_e, full_cov_clust_e,
    rpm_e, chr_c, start_peak_c, end_peak_c, pos_c, prominence_c,
    full_cov_clust_c, rpm_c, ratio
  where ratio = rpm_e / rpm_c and rows are sorted by (chr, start_peak) and
  filtered to ratio > TSS Threshold.

Deliberate deviation from upstream (documented in README.md):
  * Upstream runs the error-margin search twice per strand (symb=higher and
    symb=lower), so BOTH dv+error and dv-error are checked against the
    enriched peaks, independently of strand; this script mirrors that.
  * Upstream's `grep -Fxv -f overlapping_peaks.csv controlPeaks.csv` can
    never remove anything (patterns have 4 fields, control lines have 2),
    so *all* control peaks -- including exactly-matching ones -- also go
    through the error-margin search. That is a bug: the rule's stated intent
    is "peaks that do NOT exactly align". This script implements the intent
    (exactly-matching control peaks are excluded from the error-margin
    search). `--legacy-overlap` restores the upstream behavior bit-for-bit
    (used by tests/test_equivalence.py against the original bash logic).
  * Upstream pairs enriched/control rows with `paste` line-by-line; if one
    side yields multiple rows (duplicate decision_v ties) the streams
    misalign and produce garbage rows. Here, pairs with an incomplete row on
    either side are skipped with a warning.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "scripts"))
from paths import (clustered_csv as _clustered_csv,  # noqa: E402
                   fai_for, tss_dir as _tss_dir)

CLUSTERED_COLS = [
    "chr", "start_peak", "end_peak", "qvalue", "prominence", "strand_peak",
    "width", "start_cov", "end_cov", "cov", "width_cov", "mapped_reads",
    "full_cov_peak", "decision_v", "index", "index1", "full_cov_clust", "RPM",
]


def read_clustered(path: Path) -> list[dict]:
    """Read a scripts/cluster_peaks.py output CSV; values kept as raw strings."""
    with open(path, newline="") as fh:
        header = next(csv.reader(fh))
        rows = [r for r in csv.reader(fh) if r]
    if len(header) == len(CLUSTERED_COLS) + 1:
        # unnamed row-name column prepended by write.csv
        rows = [r[1:] for r in rows]
        header = header[1:]
    if len(header) != len(CLUSTERED_COLS):
        sys.exit(f"{path}: unexpected clustered-CSV layout "
                 f"({len(header)} columns; expected "
                 f"{len(CLUSTERED_COLS)} or {len(CLUSTERED_COLS)+1})")
    out = []
    for r in rows:
        rec = dict(zip(CLUSTERED_COLS, r))
        out.append(rec)
    return out


def dv_key(rec: dict):
    """Numeric decision_v used as the match key (chr, decision_v)."""
    return rec["chr"], float(rec["decision_v"])


def build_overlap_pairs(enr: list[dict], ctl: list[dict], max_error: int,
                        legacy: bool) -> list[tuple]:
    """(chr_e, dv_e, chr_c, dv_c) pairs: exact matches + error-margin matches.

    Mirrors splitOverlappingPeaks + getOverlappingPeaksWithError +
    getAllOverlappingPeaks.

    Note: upstream runs the error-margin rule twice per strand (symb =
    "higher" and "lower"), i.e. BOTH dv+error and dv-error are checked
    against the enriched peak set, independently of strand. Pair order
    mirrors upstream's file concatenation: exact matches first, then the
    "higher" files (error 1..N), then the "lower" files (error 1..N).
    """
    enr_keys = {dv_key(rec) for rec in enr}

    exact: list[tuple] = []
    remaining: list[dict] = []
    for rec in ctl:
        key = dv_key(rec)
        is_exact = key in enr_keys
        if is_exact:
            # grep -Fx -f enriched control: line order follows the control CSV
            exact.append((rec["chr"], float(rec["decision_v"]),
                          rec["chr"], float(rec["decision_v"])))
        # legacy=True reproduces the upstream grep -Fxv bug: 'remaining'
        # keeps every control peak, exactly-matching ones included.
        if not is_exact or legacy:
            remaining.append(rec)

    pairs = list(exact)
    for direction in (1, -1):          # upstream: higher_* files, then lower_*
        for error in range(1, max_error + 1):
            for rec in remaining:
                dv_c = float(rec["decision_v"])
                dv_shift = dv_c + direction * error
                if dv_shift <= 0:      # upstream awk filter a[2] > 0
                    continue
                if (rec["chr"], dv_shift) in enr_keys:
                    pairs.append((rec["chr"], dv_shift, rec["chr"], dv_c))
    return pairs


def awk_div(num: str, den: str) -> float:
    """gawk division semantics: 0/0 -> nan, x/0 -> +/-inf."""
    n, d = float(num), float(den)
    if d == 0.0:
        if n == 0.0:
            return float("nan")
        return float("inf") if n > 0 else float("-inf")
    return n / d


def annotate_sign(sign: str, paths: dict, threshold: float, max_error: int,
                  legacy: bool) -> list[dict]:
    """Run the full per-sign TSS annotation chain; returns ratio rows."""
    enr = read_clustered(paths["clustered_enr_" + sign])
    ctl = read_clustered(paths["clustered_ctl_" + sign])

    pairs = build_overlap_pairs(enr, ctl, max_error, legacy)

    enr_by_key: dict[tuple, list[dict]] = defaultdict(list)
    for rec in enr:
        enr_by_key[dv_key(rec)].append(rec)
    ctl_by_key: dict[tuple, list[dict]] = defaultdict(list)
    for rec in ctl:
        ctl_by_key[dv_key(rec)].append(rec)

    rows: list[list[str]] = []
    n_incomplete = 0
    for chr_e, dv_e, chr_c, dv_c in pairs:
        e_rows = enr_by_key.get((chr_e, dv_e), [])
        c_rows = ctl_by_key.get((chr_c, dv_c), [])
        for e, c in zip_longest(e_rows, c_rows):
            if e is None or c is None:
                # upstream `paste` would misalign/drop these; skip + warn
                n_incomplete += 1
                continue
            ratio = awk_div(e["RPM"], c["RPM"])
            rows.append([
                e["chr"], e["start_peak"], e["end_peak"], e["decision_v"],
                e["prominence"], e["full_cov_clust"], e["RPM"],
                c["chr"], c["start_peak"], c["end_peak"], c["decision_v"],
                c["prominence"], c["full_cov_clust"], c["RPM"],
                f"{ratio:.6g}",
            ])
    if n_incomplete:
        print(f"[tss] warning: skipped {n_incomplete} pair(s) with missing "
              f"enriched/control counterpart (duplicate decision_v ties)")

    # sort -g -k1,2 (chr, start) then keep ratio > threshold.
    # NOTE: for multi-contig genomes GNU sort -g treats the chrom field as
    # non-numeric (0); we sort by (chr, start) -- identical for the
    # single-contig case and well-defined in general. Ties fall back to the
    # full row (GNU sort's last-resort comparison is whole-line bytes).
    rows.sort(key=lambda r: (r[0], int(float(r[1])), r))
    kept = [r for r in rows if not (r[14] != r[14])  # drop nan
            and float(r[14]) > threshold]

    out_csv = paths["tss_dir"] / f"enr_ratios_{paths['sample']}_{paths['ident']}.{sign}.csv"
    with open(out_csv, "w", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows(kept)
    print(f"[tss] {sign}: {len(kept)}/{len(rows)} peaks pass "
          f"ratio > {threshold}")
    return kept


def write_bed_file(rows: list[dict] | list[list[str]], side: str, sign: str,
                   upstream: int, downstream: int, paths: dict) -> Path:
    """Write the per-condition peaks BED for one strand (upstream
    Pos/NegPeaksToBedFile). `side` is 'enriched' or 'control'."""
    up = upstream
    down = downstream
    prefix = "TSS_POS" if sign == "plus" else "TSS_NEG"
    strand = "+" if sign == "plus" else "-"
    # column offsets into the 15-field ratio row
    chr_i, pos_i = (0, 3) if side == "enriched" else (7, 10)

    out = paths["tss_dir"] / (
        f"{paths['sample']}_{side}_{paths['ident']}_peaks.{sign}.bed")
    with open(out, "w") as fh:
        for i, r in enumerate(rows, start=1):
            pos = int(float(r[pos_i]))
            if sign == "plus":
                start, end = pos - up, pos + down
            else:
                start, end = pos - down, pos + up
            fh.write(f"{r[chr_i]}\t{start}\t{end}\t{prefix}_{i}\t0\t{strand}\n")
    return out


def default_fasta(sample: str) -> Path:
    """Auto-discover the reference genome for a sample name."""
    for cand in (REPO / "input" / "genome_data" / f"{sample}.fasta",
                 REPO / "input" / "genome_data" / sample / f"{sample}.fasta",
                 REPO / f"{sample}.fasta"):
        if cand.exists():
            return cand
    sys.exit(f"ERROR: no reference FASTA found for sample '{sample}' "
             f"(looked in input/genome_data/{sample}.fasta, "
             f"input/genome_data/{sample}/{sample}.fasta, {sample}.fasta); "
             f"pass --fasta explicitly")


def ensure_fai(fasta: Path) -> Path:
    fai = fai_for(fasta)
    if not fai.exists():
        subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    return fai


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True, help="sample name "
                    "(e.g. R7A); drives auto-derived input/output paths")
    ap.add_argument("--id", default=None,
                    help="sample ID (default: --sample)")
    ap.add_argument("--fasta", default=None,
                    help="reference FASTA (default: auto-discover "
                         "input/genome_data/<sample>.fasta)")
    ap.add_argument("--results", default=str(REPO / "results"),
                    help="results directory (default: <repo>/results)")
    ap.add_argument("--peaks-dir", default=None,
                    help="clustered-peak CSV directory "
                         "(default: <results>/peak_calling)")
    ap.add_argument("--outdir", default=None,
                    help="output directory (default: <results>/"
                         "transcript_boundaries/TSS_<sample>/"
                         "TSS_<sample>_<id>)")
    ap.add_argument("--enr-plus", dest="enr_plus", default=None,
                    help="override enriched plus-strand clustered CSV")
    ap.add_argument("--enr-minus", dest="enr_minus", default=None,
                    help="override enriched minus-strand clustered CSV")
    ap.add_argument("--ctl-plus", dest="ctl_plus", default=None,
                    help="override control plus-strand clustered CSV")
    ap.add_argument("--ctl-minus", dest="ctl_minus", default=None,
                    help="override control minus-strand clustered CSV")
    ap.add_argument("--threshold", type=float, default=1.0,
                    help="keep peaks with enrichment ratio > threshold "
                         "(default: 1.0, config.yaml 'TSS Threshold')")
    ap.add_argument("--error", type=int, default=2,
                    help="peak alignment error margin in bp "
                         "(default: 2, config.yaml 'peak alignment error')")
    ap.add_argument("--upstream", type=int, default=40,
                    help="BED window upstream of the TSS, bp "
                         "(default: 40, config.yaml 'TSS sequence "
                         "extraction.upstream')")
    ap.add_argument("--downstream", type=int, default=0,
                    help="BED window downstream of the TSS, bp "
                         "(default: 0, config.yaml 'TSS sequence "
                         "extraction.downstream')")
    ap.add_argument("--legacy-overlap", action="store_true",
                    help="reproduce the upstream grep -Fxv bug (all control "
                         "peaks enter the error-margin search)")
    args = ap.parse_args()

    sample = args.sample
    ident = args.id or sample
    res = Path(args.results)
    peaks_dir = (Path(args.peaks_dir) if args.peaks_dir
                 else res / "peak_calling")
    outdir = (Path(args.outdir) if args.outdir
              else _tss_dir(res, sample, ident))
    outdir.mkdir(parents=True, exist_ok=True)

    fasta = Path(args.fasta) if args.fasta else default_fasta(sample)
    if not fasta.exists():
        sys.exit(f"ERROR: FASTA not found: {fasta}")
    ensure_fai(fasta)

    paths = {
        "sample": sample,
        "ident": ident,
        "tss_dir": outdir,
        "fasta": fasta,
    }
    # key abbreviations must match annotate_sign(): enr / ctl
    overrides = {"enriched": {"plus": args.enr_plus, "minus": args.enr_minus},
                 "control": {"plus": args.ctl_plus, "minus": args.ctl_minus}}
    for cond in ("enriched", "control"):
        abbrev = "enr" if cond == "enriched" else "ctl"
        for sign in ("plus", "minus"):
            p = (Path(overrides[cond][sign]) if overrides[cond][sign]
                 else _clustered_csv(peaks_dir, sample, ident, cond, 5, sign))
            if not p.exists():
                sys.exit(f"ERROR: missing input {p}\n"
                         f"hint: run peaks.py first (it produces the "
                         f"clustered peak CSVs)")
            paths[f"clustered_{abbrev}_{sign}"] = p

    all_rows: dict[str, list] = {}
    for sign in ("plus", "minus"):
        all_rows[sign] = annotate_sign(sign, paths, args.threshold,
                                       args.error, args.legacy_overlap)

    # BED files + combination + sequence extraction, once per condition
    for side in ("enriched", "control"):
        combined = outdir / f"{sample}_{side}_{ident}_peaks.bed"
        with open(combined, "w") as out:
            for sign in ("plus", "minus"):       # upstream: cat plus minus
                bed = write_bed_file(all_rows[sign], side, sign,
                                     args.upstream, args.downstream, paths)
                out.write(bed.read_text())
        fa_out = outdir / f"TSS_seq_{sample}_{side}_{ident}.fa.out"
        subprocess.run(
            ["bedtools", "getfasta", "-fi", str(fasta),
             "-bed", str(combined), "-fo", str(fa_out), "-s", "-name"],
            check=True)
        n = sum(1 for line in open(fa_out) if line.startswith(">"))
        print(f"[tss] {side}: {n} sequences -> {fa_out.name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())