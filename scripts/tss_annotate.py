#!/usr/bin/env python3
"""
Single-pass TSS annotation -- semantics-preserving rewrite of the upstream
annotateTSS.smk rules (getPeaks -> splitOverlappingPeaks ->
getOverlappingPeaksWithError -> getAllOverlappingPeaks ->
getInformationFromOverlappingPeaks -> *PeaksToBedFile ->
combinePosAndNegBedFiles -> extractSequencesTSS).

Why the rewrite: the upstream rules re-scan both clustered-peak CSVs with a
full `awk` pass *per overlapping peak* (bash while-loop). At bacterial
sequencing depth (thousands of peaks) that takes days; this version does the
same computation in linear time with hash lookups.

Upstream column conventions (clustered CSV produced by peak_clustering.r):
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

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from pipeline import load_config  # noqa: E402

CLUSTERED_COLS = [
    "chr", "start_peak", "end_peak", "qvalue", "prominence", "strand_peak",
    "width", "start_cov", "end_cov", "cov", "width_cov", "mapped_reads",
    "full_cov_peak", "decision_v", "index", "index1", "full_cov_clust", "RPM",
]


def read_clustered(path: Path) -> list[dict]:
    """Read a peak_clustering.r output CSV; values kept as raw strings."""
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


def annotate_sign(sign: str, cfg: dict, paths: dict, legacy: bool) -> list[dict]:
    """Run the full per-sign TSS annotation chain; returns ratio rows."""
    enr = read_clustered(paths["clustered_enr_" + sign])
    ctl = read_clustered(paths["clustered_ctl_" + sign])

    pairs = build_overlap_pairs(enr, ctl, cfg["peak alignment error"],
                                legacy)

    enr_by_key: dict[tuple, list[dict]] = defaultdict(list)
    for rec in enr:
        enr_by_key[dv_key(rec)].append(rec)
    ctl_by_key: dict[tuple, list[dict]] = defaultdict(list)
    for rec in ctl:
        ctl_by_key[dv_key(rec)].append(rec)

    threshold = float(cfg["TSS Threshold"])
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
                   cfg: dict, paths: dict) -> Path:
    """Write the per-condition peaks BED for one strand (upstream
    Pos/NegPeaksToBedFile). `side` is 'enriched' or 'control'."""
    up = cfg["TSS sequence extraction"]["upstream"]
    down = cfg["TSS sequence extraction"]["downstream"]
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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=str(REPO / "config.yaml"))
    ap.add_argument("--legacy-overlap", action="store_true",
                    help="reproduce the upstream grep -Fxv bug (all control "
                         "peaks enter the error-margin search)")
    args = ap.parse_args()

    cfg = load_config(Path(args.config))
    sample, ident = cfg["Sample name"], cfg["ID"]
    res = REPO / "results"
    peaks_dir = res / "peak_calling"
    tss_dir = res / "transcript_boundaries" / f"TSS_{sample}" / f"TSS_{sample}_{ident}"
    tss_dir.mkdir(parents=True, exist_ok=True)

    paths = {
        "sample": sample,
        "ident": ident,
        "tss_dir": tss_dir,
        "fasta": REPO / cfg["fasta file"],
    }
    # key abbreviations must match annotate_sign(): enr / ctl
    for cond, abbrev in (("enriched", "enr"), ("control", "ctl")):
        for sign in ("plus", "minus"):
            paths[f"clustered_{abbrev}_{sign}"] = (
                peaks_dir / f"{sample}_{cond}_{ident}.5end.{sign}"
                f".peaks.oracle.narrowPeak.counts.clustered.csv")

    all_rows: dict[str, list] = {}
    for sign in ("plus", "minus"):
        all_rows[sign] = annotate_sign(sign, cfg, paths, args.legacy_overlap)

    # BED files + combination + sequence extraction, once per condition
    for side in ("enriched", "control"):
        combined = paths["tss_dir"] / (
            f"{sample}_{side}_{ident}_peaks.bed")
        with open(combined, "w") as out:
            for sign in ("plus", "minus"):       # upstream: cat plus minus
                bed = write_bed_file(all_rows[sign], side, sign, cfg, paths)
                out.write(bed.read_text())
        fa_out = paths["tss_dir"] / (
            f"TSS_seq_{sample}_{side}_{ident}.fa.out")
        subprocess.run(
            ["bedtools", "getfasta", "-fi", str(paths["fasta"]),
             "-bed", str(combined), "-fo", str(fa_out), "-s", "-name"],
            check=True)
        n = sum(1 for line in open(fa_out) if line.startswith(">"))
        print(f"[tss] {side}: {n} sequences -> {fa_out.name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())