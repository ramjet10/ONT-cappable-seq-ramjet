#!/usr/bin/env python3
"""
Cluster per-base peak intersections into representative TSS/TTS peaks.

Original implementation of the peak-clustering step of the upstream
ONT-cappable-seq workflow (see ATTRIBUTION.md / README.md for the scientific
credit); no code is taken from upstream. Replaces the former R/dplyr script
with pure Python so the pipeline needs a single language runtime.

Input
-----
The `bedtools intersect -wao` expansion of the called narrowPeak file against
the per-base bedgraph, with a trailing column holding the total number of
mapped reads (the `.counts.withTR` file). Whitespace separated, 16 columns,
no header:

    0 chrom            1 peak_start     2 peak_end       3 name (".")
    4 prominence       5 peak_strand    6 thickStart     7 thickEnd
    8 itemRgb ("-1")   9 blockCount    10 bed_chrom     11 bed_start
   12 bed_end         13 depth (cov)   14 overlap_bp    15 total_mapped

Algorithm (per chromosome)
--------------------------
1. Group the intersect rows by peak (chrom, peak_start, peak_end). For each
   peak: full_cov_peak = sum of depth over all its rows; keep only the rows
   at the peak's maximum depth; the decision position is the smallest bed_end
   on + strand (largest on - strand) among those rows; keep the rows whose
   bed_end equals it. (Upstream grouped by (peak_start, peak_end) only; the
   extra chrom key is equivalent for single-chromosome inputs and correct in
   general.)
2. Sort the surviving "decision" rows by (chrom, bed_end).
3. Single-linkage clustering along bed_end with gap `merge_w`: walking the
   sorted rows, a row joins the previous cluster when
   prev_bed_end + merge_w >= its bed_start, otherwise it opens a new cluster.
4. Per cluster: full_cov_clust = sum of full_cov_peak over the cluster's
   decision rows; keep the row(s) at the cluster's maximum depth provided that
   depth >= cov_min; RPM = 1e6 * full_cov_clust / total_mapped.

5'-most anchor + confidence window (opt-in, 5' chains only)
-----------------------------------------------------------
With --min-5p-support K > 0 the called position of each kept cluster is moved
off the max-depth position onto the most-5' supported 5' start, because 5'
coverage is asymmetric: downstream pile-ups are often degradation/processing
products, so the max-depth base is not necessarily the true transcription
start. For each kept cluster:

  * the cluster's per-base 5'-start profile is rebuilt from the intersect
    rows of ALL its peaks (intervals de-duplicated by (bed_start, bed_end),
    since one bedgraph interval can span two peaks of the same cluster);
  * anchor: starting at the max-depth base (ties -> most-5'), walk 5' while
    the per-base depth >= K. A contiguous walk (rather than the global most-5'
    base with depth >= K) deliberately refuses to jump across zero/low-support
    gaps to isolated noise blips;
  * the anchor replaces decision_v, expressed in the same bed_end frame
    (0-based base + 1) so every downstream consumer is unchanged;
  * confidence window: from the anchor, walk downstream while accumulating
    5'-start depth until >= 90% of the cluster's total starts are covered,
    stopping at a zero-depth base (signal break) and capped at --max-window.
    The window is a concentration span of the actual start data, NOT the peak
    geometry and NOT a depth>=1 contiguous run (which over-extends along long
    degradation tails).

The coverage gate is untouched: a cluster is kept iff its max-depth per-base
coverage >= cov_min; only the reported position and the window move. With
--min-5p-support 0 (the default) anchoring is disabled and decision_v stays at
the max-depth position, so 3' (TTS) chains and plain invocations keep the
original behaviour bit-for-bit.

Output
------
CSV matching the layout the TSS/TTS annotation tools read positionally:
an unnamed row-name column, then chrom, start_peak, end_peak, prominence,
strand_peak, V9, width, start_cov, end_cov, cov, width_cov, mapped_reads,
full_cov_peak, decision_v, index, index1, full_cov_clust, RPM, win_start,
win_end. Character columns (row name, chrom, strand_peak) are quoted; numbers
are not, and integer-valued numbers carry no decimal point. win_start/win_end
are the 0-based half-open confidence-window span ('NA' when anchoring is
disabled); they are always emitted so the schema is uniform.

Usage: python cluster_peaks.py <counts.withTR> <+|-> <merge_w> <cov_min>
       <out.csv> [--min-5p-support K] [--max-window W]
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from itertools import groupby

# Fraction of a cluster's 5'-start depth the confidence window must cover.
WINDOW_FRACTION = 0.9

# Column indices into a counts.withTR line (see module docstring).
C_CHROM, C_PSTART, C_PEND = 0, 1, 2
C_PROM, C_STRAND, C_V9, C_WIDTH = 4, 5, 8, 9
C_BSTART, C_BEND, C_COV, C_WCOV, C_TOTAL = 11, 12, 13, 14, 15

HEADER = ['""', '"chr"', '"start_peak"', '"end_peak"', '"prominence"',
          '"strand_peak"', '"V9"', '"width"', '"start_cov"', '"end_cov"',
          '"cov"', '"width_cov"', '"mapped_reads"', '"full_cov_peak"',
          '"decision_v"', '"index"', '"index1"', '"full_cov_clust"', '"RPM"',
          '"win_start"', '"win_end"']


def read_counts(path: str) -> list[dict]:
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) <= C_TOTAL:
                continue
            rows.append({
                "chrom": f[C_CHROM],
                "start_peak": int(f[C_PSTART]),
                "end_peak": int(f[C_PEND]),
                "prominence": float(f[C_PROM]),
                "strand_peak": f[C_STRAND],
                "V9": f[C_V9],
                "width": int(f[C_WIDTH]),
                "start_cov": int(f[C_BSTART]),
                "end_cov": int(f[C_BEND]),
                "cov": int(f[C_COV]),
                "width_cov": int(f[C_WCOV]),
                "mapped_reads": int(f[C_TOTAL]),
            })
    return rows


def decision_rows(rows: list[dict], strand: str) -> list[dict]:
    """Reduce intersect rows to one row per peak decision position."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        groups[(r["chrom"], r["start_peak"], r["end_peak"])].append(r)

    out = []
    for grp in groups.values():
        full_cov_peak = sum(r["cov"] for r in grp)
        max_cov = max(r["cov"] for r in grp)
        top = [r for r in grp if r["cov"] == max_cov]
        ends = [r["end_cov"] for r in top]
        decision_v = min(ends) if strand == "+" else max(ends)
        for r in top:
            if r["end_cov"] != decision_v:
                continue
            r = dict(r)
            r["full_cov_peak"] = full_cov_peak
            r["decision_v"] = decision_v
            out.append(r)
    # stable sort by (chrom, bed_end); ties keep input order
    out.sort(key=lambda r: (r["chrom"], r["end_cov"]))
    return out


def assign_clusters(rows: list[dict], merge_w: int) -> None:
    """Set index/index1 per row (single-linkage clustering along bed_end)."""
    for _, chrom_rows in groupby(rows, key=lambda r: r["chrom"]):
        chrom_rows = list(chrom_rows)      # already sorted by bed_end
        prev_end = 1                       # lag(end_cov, default = 1)
        cum = 0
        for r in chrom_rows:
            index = prev_end + merge_w
            cum += 0 if index >= r["start_cov"] else 1
            r["index"] = index
            r["index1"] = cum + 1
            prev_end = r["end_cov"]


def select_representatives(rows: list[dict], cov_min: float) -> list[dict]:
    """Per cluster keep max-depth rows with depth >= cov_min; add RPM."""
    kept = []
    for _, chrom_rows in groupby(rows, key=lambda r: r["chrom"]):
        chrom_rows = list(chrom_rows)
        clusters: dict[int, list[dict]] = defaultdict(list)
        for r in chrom_rows:
            clusters[r["index1"]].append(r)
        for cgrp in clusters.values():
            full_cov_clust = sum(r["full_cov_peak"] for r in cgrp)
            max_cov = max(r["cov"] for r in cgrp)
            for r in cgrp:
                r["full_cov_clust"] = full_cov_clust
                if r["cov"] == max_cov and r["cov"] >= cov_min:
                    r["RPM"] = 1000000 * full_cov_clust / r["mapped_reads"]
                    kept.append(r)
    # chrom_rows order == sorted (chrom, bed_end); kept preserves it
    return kept


def build_peak_intervals(rows: list[dict]) -> dict:
    """{(chrom, start_peak, end_peak): {(bed_start, bed_end): depth}}.

    Raw per-peak intersect intervals, kept separate (not pre-merged) so a
    cluster profile can de-duplicate intervals shared between its peaks.
    """
    peak_iv: dict[tuple, dict] = defaultdict(dict)
    for r in rows:
        key = (r["chrom"], r["start_peak"], r["end_peak"])
        peak_iv[key][(r["start_cov"], r["end_cov"])] = r["cov"]
    return dict(peak_iv)


def cluster_profile(peak_iv: dict, peak_keys) -> dict:
    """Per-base 5'-start depth profile {pos: depth} for one cluster.

    Merges the cluster's peaks' intervals, de-duplicating by
    (bed_start, bed_end) -- one bedgraph interval can span two peaks of the
    same cluster and must only be counted once -- then expands each interval
    to per-base depth.
    """
    seen: dict[tuple, int] = {}
    for pk in peak_keys:
        for (bs, be), depth in peak_iv.get(pk, {}).items():
            seen[(bs, be)] = depth
    profile: dict[int, int] = defaultdict(int)
    for (bs, be), depth in seen.items():
        for p in range(bs, be):
            profile[p] += depth
    return dict(profile)


def anchor_and_window(profile: dict, strand: str, min_support: int,
                      max_window: int) -> tuple | None:
    """(anchor_v, win_start, win_end, width) for one cluster's start profile.

    anchor_v replaces decision_v (bed_end frame: 0-based anchor base + 1).
    win_start/win_end are the 0-based half-open confidence-window span.
    Returns None for an empty profile. See the module docstring for the
    contiguous-walk anchor and the 90%-concentration window.
    """
    if not profile:
        return None
    positions = sorted(profile)
    lo, hi = positions[0], positions[-1]
    max_depth = max(profile.values())
    # max-depth base; ties resolved to the most-5' one
    tied = [p for p in positions if profile[p] == max_depth]
    anchor = min(tied) if strand == "+" else max(tied)
    # contiguous 5' walk while the per-base depth is supported (>= K); a gap
    # or a sub-K base stops the walk, so isolated upstream noise is never
    # picked up across it.
    if min_support > 0:
        step0 = -1 if strand == "+" else 1
        p = anchor
        while (p + step0) >= lo and (p + step0) <= hi \
                and profile.get(p + step0, 0) >= min_support:
            p += step0
        anchor = p
    # concentration window: downstream run from the anchor covering >= 90% of
    # the cluster's total 5' starts, stopping at a zero-depth base and capped.
    total = sum(profile.values())
    target = WINDOW_FRACTION * total
    step = 1 if strand == "+" else -1
    cum = 0
    width = 0
    p = anchor
    while width < max_window:
        cum += profile.get(p, 0)
        width += 1
        if cum >= target:
            break
        p += step
        if profile.get(p, 0) == 0 and cum < target:
            break
    if strand == "+":
        win_start, win_end = anchor, anchor + width
    else:
        win_start, win_end = anchor - width + 1, anchor + 1
    return anchor + 1, win_start, win_end, width


def fmt_num(x) -> str:
    """R write.csv number style: no decimal point for integer values."""
    f = float(x)
    if f == int(f):
        return str(int(f))
    return format(f, ".15g")


def write_csv(rows: list[dict], out_path: str) -> None:
    with open(out_path, "w", newline="") as fh:
        fh.write(",".join(HEADER) + "\n")
        for i, r in enumerate(rows, start=1):
            fh.write(",".join([
                f'"{i}"',                      # row name (quoted)
                f'"{r["chrom"]}"',            # chrom (quoted)
                str(r["start_peak"]),
                str(r["end_peak"]),
                fmt_num(r["prominence"]),
                f'"{r["strand_peak"]}"',      # strand_peak (quoted)
                str(r["V9"]),
                str(r["width"]),
                str(r["start_cov"]),
                str(r["end_cov"]),
                str(r["cov"]),
                str(r["width_cov"]),
                str(r["mapped_reads"]),
                str(r["full_cov_peak"]),
                str(r["decision_v"]),
                str(r["index"]),
                str(r["index1"]),
                str(r["full_cov_clust"]),
                fmt_num(r["RPM"]),
                str(r["win_start"]),
                str(r["win_end"]),
            ]) + "\n")


def apply_anchors(kept: list[dict], dec: list[dict], rows: list[dict],
                  strand: str, min_support: int, max_window: int) -> None:
    """Set decision_v (5'-most anchor) + win_start/win_end on kept rows.

    No-op on the gate; only the reported position and window move. When
    min_support <= 0 the anchor is disabled: decision_v stays at the max-depth
    position and win_start/win_end are 'NA'.
    """
    if min_support <= 0:
        for r in kept:
            r["win_start"] = "NA"
            r["win_end"] = "NA"
        return
    peak_iv = build_peak_intervals(rows)
    cluster_peaks: dict[tuple, set] = defaultdict(set)
    for r in dec:
        cluster_peaks[(r["chrom"], r["index1"])].add(
            (r["chrom"], r["start_peak"], r["end_peak"]))
    aw_cache: dict[tuple, tuple | None] = {}
    for r in kept:
        ckey = (r["chrom"], r["index1"])
        if ckey not in aw_cache:
            profile = cluster_profile(peak_iv, cluster_peaks[ckey])
            aw_cache[ckey] = anchor_and_window(profile, strand,
                                               min_support, max_window)
        aw = aw_cache[ckey]
        if aw is None:                       # empty profile: keep position
            r["win_start"] = "NA"
            r["win_end"] = "NA"
            continue
        anchor_v, win_start, win_end, _width = aw
        r["decision_v"] = anchor_v
        r["win_start"] = win_start
        r["win_end"] = win_end


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(
        description="Cluster per-base peak intersections into representative "
                    "TSS/TTS peaks (see module docstring).")
    ap.add_argument("counts", help="counts.withTR file (module docstring)")
    ap.add_argument("strand", choices=["+", "-"], help="peak strand")
    ap.add_argument("merge_w", type=int, help="cluster merge width (bp)")
    ap.add_argument("cov_min", type=float, help="minimum coverage gate")
    ap.add_argument("out", help="output clustered CSV path")
    ap.add_argument("--min-5p-support", type=int, default=0, metavar="K",
                    help="enable the 5'-most anchor: contiguous 5' walk "
                         "requires >= K supported 5' starts (default: 0 = "
                         "anchor disabled, decision_v stays at max depth)")
    ap.add_argument("--max-window", type=int, default=25, metavar="W",
                    help="maximum confidence-window width in bp (default: 25)")
    args = ap.parse_args(argv[1:])

    rows = read_counts(args.counts)
    dec = decision_rows(rows, args.strand)
    assign_clusters(dec, args.merge_w)
    kept = select_representatives(dec, args.cov_min)
    apply_anchors(kept, dec, rows, args.strand,
                  args.min_5p_support, args.max_window)
    write_csv(kept, args.out)
    print(f"[cluster_peaks] {len(rows)} intersect rows -> {len(dec)} decision "
          f"rows -> {len(kept)} clustered peaks "
          f"(anchor {'on' if args.min_5p_support > 0 else 'off'}) -> "
          f"{args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))