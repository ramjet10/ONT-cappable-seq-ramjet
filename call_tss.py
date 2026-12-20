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

Defaults match the upstream config (threshold 1, error margin 2, extraction
40 bp upstream / 0 bp downstream); --fasta auto-discovers
input/genome_data/<sample>.fasta, every path has an override flag.

Every run also writes an all-peaks enrichment evidence table
(tss_evidence_<sample>_<id>.csv): one row per enriched candidate TSS with
its control match, both RPMs, the raw ratio (NA when no control peak lies
within the error window), a pseudocount log2 ratio and an evidence label
(enriched_only / enriched / not_enriched), plus abundance grading
(abundance_rel = fraction of the sample's strongest peak, and its global
competition rank) so relative expression of neighboring or distant TSSs is
directly comparable, and a per-TSS confidence window (win_start/win_end, the
0-based half-open span of the 5'-most anchor; 'NA' when anchoring was off) so
annotation can render each TSS at its measured precision. Nothing is filtered
out, so the table doubles as the weight-of-evidence input for genome
annotation.
Note: the threshold-filtered outputs above are the upstream-faithful
default; with an rRNA-depleted control and no spike-in the absolute
threshold is not transferable from the paper -- score, don't cut.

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
import bisect
import csv
import math
import subprocess
import sys
from collections import defaultdict, Counter
from itertools import zip_longest
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "scripts"))
from paths import (clustered_csv as _clustered_csv,  # noqa: E402
                   fai_for, read_fai, tss_dir as _tss_dir)

CLUSTERED_COLS = [
    "chr", "start_peak", "end_peak", "qvalue", "prominence", "strand_peak",
    "width", "start_cov", "end_cov", "cov", "width_cov", "mapped_reads",
    "full_cov_peak", "decision_v", "index", "index1", "full_cov_clust", "RPM",
]
# Trailing confidence-window columns emitted by scripts/cluster_peaks.py when
# 5'-anchoring is on ('NA' otherwise); read opportunistically so older
# clustered CSVs (without them) stay readable.
WINDOW_COLS = ["win_start", "win_end"]


def read_clustered(path: Path) -> list[dict]:
    """Read a scripts/cluster_peaks.py output CSV; values kept as raw strings.

    Handles the unnamed row-name column (leading empty header field) with or
    without it, and the optional trailing win_start/win_end confidence-window
    columns. When the window columns are absent every record gets win_start =
    win_end = 'NA', so downstream consumers see a uniform shape.
    """
    with open(path, newline="") as fh:
        header = next(csv.reader(fh))
        rows = [r for r in csv.reader(fh) if r]
    if header and header[0] == "":
        # unnamed row-name column prepended by write.csv
        rows = [r[1:] for r in rows]
        header = header[1:]
    has_window = len(header) == len(CLUSTERED_COLS) + len(WINDOW_COLS)
    if len(header) != len(CLUSTERED_COLS) and not has_window:
        sys.exit(f"{path}: unexpected clustered-CSV layout "
                 f"({len(header)} columns; expected {len(CLUSTERED_COLS)} "
                 f"named columns, with an optional leading row-name column "
                 f"and optional trailing {', '.join(WINDOW_COLS)})")
    out = []
    for r in rows:
        rec = dict(zip(CLUSTERED_COLS, r))
        if has_window:
            rec["win_start"] = r[len(CLUSTERED_COLS)]
            rec["win_end"] = r[len(CLUSTERED_COLS) + 1]
        else:
            rec["win_start"] = "NA"
            rec["win_end"] = "NA"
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


# Columns of the all-peaks enrichment evidence table (one row per enriched
# candidate TSS; nothing is filtered out). See README "Enrichment evidence".
# win_start/win_end are the 0-based half-open confidence window of the
# 5'-most anchor (from the clustered CSV; 'NA' when anchoring was off), so
# annotation can render a per-TSS precision window instead of a fixed one.
EVIDENCE_COLS = [
    "id", "chr", "strand", "position", "start_peak", "end_peak", "span_bp",
    "rpm_enriched", "abundance_rel", "rank", "cov_enriched", "control_match",
    "rpm_control", "cov_control", "ratio", "log2_ratio_pc", "evidence",
    "win_start", "win_end",
]


def build_evidence_rows(enr: list[dict], ctl: list[dict], sign: str,
                        error: int, pseudocount: float,
                        max_rpm: float) -> list[list[str]]:
    """One evidence row per enriched candidate TSS (no ratio filtering).

    Each enriched peak is matched to its best control peak within +/- `error`
    bp: closest position wins, ties broken by higher control RPM, then lower
    control position. Unmatched peaks get control_match='none', control
    RPM/coverage 0, ratio='NA', and a finite log2 ratio via the pseudocount
    -- they are scored, not discarded, so the table is the weight-of-evidence
    input for genome annotation rather than a pass/fail call.

    `max_rpm` is the strongest enriched RPM across BOTH strands (the caller
    computes it) so abundance_rel is a sample-wide relative-expression scale:
    the strongest candidate TSS gets 1.0, every other peak its fraction.
    The `rank` column is left empty here; assign_global_ranks() fills it once
    all strands are concatenated.
    """
    # index control records per chromosome as a sorted (decision_v, rec) list
    ctl_by_chr: dict[str, list[tuple[float, dict]]] = defaultdict(list)
    for rec in ctl:
        ctl_by_chr[rec["chr"]].append((float(rec["decision_v"]), rec))
    ctl_dvs: dict[str, list[float]] = {}
    for chr_, entries in ctl_by_chr.items():
        entries.sort(key=lambda t: t[0])
        ctl_dvs[chr_] = [t[0] for t in entries]

    rows: list[list[str]] = []
    for e in enr:
        chr_e = e["chr"]
        pos_e = float(e["decision_v"])
        rpm_e = float(e["RPM"])
        cov_e = float(e["full_cov_clust"])

        # window [pos_e - error, pos_e + error] via binary search
        entries = ctl_by_chr.get(chr_e, [])
        dvs = ctl_dvs.get(chr_e, [])
        lo = bisect.bisect_left(dvs, pos_e - error)
        hi = bisect.bisect_right(dvs, pos_e + error)

        best = None  # (distance, -rpm_c, dv_c, rec)
        for idx in range(lo, hi):
            dv_c, c = entries[idx]
            rpm_c = float(c["RPM"])
            d = abs(dv_c - pos_e)
            key = (d, -rpm_c, dv_c)
            if best is None or key < best[0]:
                best = (key, dv_c, rpm_c, c)

        if best is None:
            match, rpm_c, cov_c, ratio = "none", 0.0, 0.0, None
            ratio_s = "NA"
            evidence = "enriched_only"
        else:
            _, dv_c, rpm_c, c = best
            cov_c = float(c["full_cov_clust"])
            d = abs(dv_c - pos_e)
            match = "exact" if d == 0 else f"\u00b1{d:g}bp"
            # control RPM is > 0 for any called peak (min-cov gate); guard
            # defensively so a 0 denominator can never crash the table.
            ratio = awk_div(e["RPM"], c["RPM"])
            ratio_s = ("NA" if math.isnan(ratio)
                       else ("inf" if math.isinf(ratio) else f"{ratio:.6g}"))
            if math.isnan(ratio):
                evidence = "enriched_only"
            else:
                evidence = "enriched" if ratio > 1.0 else "not_enriched"

        log2r = math.log2((rpm_e + pseudocount) / (rpm_c + pseudocount))
        pos_s = e["decision_v"]
        span = int(float(e["end_peak"])) - int(float(e["start_peak"])) + 1

        rows.append([
            f"TSS_{sign}_{chr_e}_{pos_s}",
            chr_e, sign, pos_s,
            e["start_peak"], e["end_peak"], str(span),
            f"{rpm_e:.6g}", f"{rpm_e / max_rpm:.6g}", "",  # rank: see below
            f"{cov_e:.6g}",
            match, f"{rpm_c:.6g}", f"{cov_c:.6g}",
            ratio_s, f"{log2r:.6g}", evidence,
            e.get("win_start", "NA"), e.get("win_end", "NA"),
        ])
    return rows


def assign_global_ranks(rows: list[list[str]],
                        cols: list[str] | None = None) -> None:
    """Fill the 'rank' column in place: competition rank by rpm_enriched.

    Rank 1 = strongest enriched peak in the sample (both strands pooled);
    peaks with identical RPM share a rank and the next distinct value is
    skipped (1224-style). Ranks are parsed from the formatted rpm_enriched
    strings, so peaks whose RPMs differ only beyond 6 significant digits
    tie -- immaterial for integer-coverage peaks.

    `cols` defaults to the TSS evidence layout; pass e.g.
    call_tts.TTS_EVIDENCE_COLS to rank another table with the same columns.
    """
    cols = EVIDENCE_COLS if cols is None else cols
    rpm_i = cols.index("rpm_enriched")
    rank_i = cols.index("rank")
    rpms = [float(r[rpm_i]) for r in rows]
    order = sorted(range(len(rows)), key=lambda i: -rpms[i])
    current, prev = 0, None
    for pos, i in enumerate(order, 1):
        if prev is None or rpms[i] != prev:
            current, prev = pos, rpms[i]
        rows[i][rank_i] = str(current)


def annotate_sign(sign: str, enr: list[dict], ctl: list[dict], paths: dict,
                  threshold: float, max_error: int,
                  legacy: bool) -> list[dict]:
    """Run the full per-sign TSS annotation chain; returns ratio rows."""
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
                   upstream: int, downstream: int, paths: dict,
                   chrom_len: dict[str, int] | None = None) -> Path:
    """Write the per-condition peaks BED for one strand (upstream
    Pos/NegPeaksToBedFile). `side` is 'enriched' or 'control'.

    The extraction window is clamped to the molecule [0, chrom_len) when
    chrom_len is given: a TSS called within `upstream` bp of a chromosome
    edge (e.g. right at the origin of the circular R7A chromosome) would
    otherwise yield a negative BED start, which bedtools getfasta rejects.
    Clipped windows are shorter than nominal but stay in range; a window
    that collapses to zero length is skipped (counted + warned)."""
    up = upstream
    down = downstream
    prefix = "TSS_POS" if sign == "plus" else "TSS_NEG"
    strand = "+" if sign == "plus" else "-"
    # column offsets into the 15-field ratio row
    chr_i, pos_i = (0, 3) if side == "enriched" else (7, 10)

    out = paths["tss_dir"] / (
        f"{paths['sample']}_{side}_{paths['ident']}_peaks.{sign}.bed")
    n_clipped = n_skipped = 0
    with open(out, "w") as fh:
        for i, r in enumerate(rows, start=1):
            pos = int(float(r[pos_i]))
            if sign == "plus":
                start, end = pos - up, pos + down
            else:
                start, end = pos - down, pos + up
            if chrom_len is not None:
                clen = chrom_len.get(r[chr_i])
                if clen is not None:
                    c_start, c_end = max(0, start), min(end, clen)
                    if c_start != start or c_end != end:
                        n_clipped += 1
                    start, end = c_start, c_end
                    if start >= end:      # collapsed at a molecule edge
                        n_skipped += 1
                        continue
            fh.write(f"{r[chr_i]}\t{start}\t{end}\t{prefix}_{i}\t0\t{strand}\n")
    if n_clipped or n_skipped:
        print(f"[tss] {paths['sample']}_{side}_{paths['ident']} {sign}: "
              f"clipped {n_clipped} window(s) to the molecule edge"
              + (f", skipped {n_skipped} collapsed" if n_skipped else ""))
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
                         "(default: 1.0, upstream 'TSS Threshold')")
    ap.add_argument("--error", type=int, default=2,
                    help="peak alignment error margin in bp "
                         "(default: 2, upstream 'peak alignment error')")
    ap.add_argument("--upstream", type=int, default=40,
                    help="BED window upstream of the TSS, bp "
                         "(default: 40, upstream 'TSS sequence "
                         "extraction.upstream')")
    ap.add_argument("--downstream", type=int, default=0,
                    help="BED window downstream of the TSS, bp "
                         "(default: 0, upstream 'TSS sequence "
                         "extraction.downstream')")
    ap.add_argument("--legacy-overlap", action="store_true",
                    help="reproduce the upstream grep -Fxv bug (all control "
                         "peaks enter the error-margin search)")
    ap.add_argument("--pseudocount", type=float, default=1.0,
                    help="pseudocount added to both RPM values before the "
                          "log2 enrichment ratio in the evidence table "
                          "(default: 1.0)")
    args = ap.parse_args()

    if args.pseudocount <= 0:
        sys.exit("ERROR: --pseudocount must be > 0 (log2 ratio is "
                 "undefined otherwise)")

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
    chrom_len = read_fai(ensure_fai(fasta))

    paths = {
        "sample": sample,
        "ident": ident,
        "tss_dir": outdir,
        "fasta": fasta,
    }
    # path keys use the enr/ctl abbreviations (reused when loading below)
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

    # load all four clustered CSVs once; reused by annotate_sign and the
    # all-peaks evidence table below
    clustered: dict[tuple[str, str], list[dict]] = {}
    for cond, abbrev in (("enriched", "enr"), ("control", "ctl")):
        for sign in ("plus", "minus"):
            clustered[(cond, sign)] = read_clustered(
                paths[f"clustered_{abbrev}_{sign}"])

    all_rows: dict[str, list] = {}
    for sign in ("plus", "minus"):
        all_rows[sign] = annotate_sign(sign, clustered[("enriched", sign)],
                                       clustered[("control", sign)], paths,
                                       args.threshold, args.error,
                                       args.legacy_overlap)

    # all-peaks enrichment evidence table: one row per enriched candidate TSS,
    # scored (not filtered) -- the weight-of-evidence input for annotation
    max_rpm = max(float(e["RPM"])
                  for sign in ("plus", "minus")
                  for e in clustered[("enriched", sign)])
    ev_rows: list[list[str]] = []
    for sign in ("plus", "minus"):
        ev_rows += build_evidence_rows(clustered[("enriched", sign)],
                                       clustered[("control", sign)], sign,
                                       args.error, args.pseudocount,
                                       max_rpm)
    assign_global_ranks(ev_rows)
    ev_rows.sort(key=lambda r: (r[1], r[2], int(float(r[3])), r[0]))
    ev_csv = outdir / f"tss_evidence_{sample}_{ident}.csv"
    with open(ev_csv, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(EVIDENCE_COLS)
        w.writerows(ev_rows)
    ev_idx = EVIDENCE_COLS.index("evidence")
    counts = Counter(r[ev_idx] for r in ev_rows)
    print(f"[tss] evidence: {len(ev_rows)} candidate TSSs "
          f"({counts.get('enriched_only', 0)} enriched_only, "
          f"{counts.get('enriched', 0)} enriched, "
          f"{counts.get('not_enriched', 0)} not_enriched) -> {ev_csv.name}")

    # BED files + combination + sequence extraction, once per condition
    for side in ("enriched", "control"):
        combined = outdir / f"{sample}_{side}_{ident}_peaks.bed"
        with open(combined, "w") as out:
            for sign in ("plus", "minus"):       # upstream: cat plus minus
                bed = write_bed_file(all_rows[sign], side, sign,
                                     args.upstream, args.downstream, paths,
                                     chrom_len)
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