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

Output
------
CSV matching the layout the TSS/TTS annotation tools read positionally:
an unnamed row-name column, then chrom, start_peak, end_peak, prominence,
strand_peak, V9, width, start_cov, end_cov, cov, width_cov, mapped_reads,
full_cov_peak, decision_v, index, index1, full_cov_clust, RPM. Character
columns (row name, chrom, strand_peak) are quoted; numbers are not, and
integer-valued numbers carry no decimal point.

Usage: python cluster_peaks.py <counts.withTR> <+|-> <merge_w> <cov_min> <out.csv>
"""

from __future__ import annotations

import sys
from collections import defaultdict
from itertools import groupby

# Column indices into a counts.withTR line (see module docstring).
C_CHROM, C_PSTART, C_PEND = 0, 1, 2
C_PROM, C_STRAND, C_V9, C_WIDTH = 4, 5, 8, 9
C_BSTART, C_BEND, C_COV, C_WCOV, C_TOTAL = 11, 12, 13, 14, 15

HEADER = ['""', '"chr"', '"start_peak"', '"end_peak"', '"prominence"',
          '"strand_peak"', '"V9"', '"width"', '"start_cov"', '"end_cov"',
          '"cov"', '"width_cov"', '"mapped_reads"', '"full_cov_peak"',
          '"decision_v"', '"index"', '"index1"', '"full_cov_clust"', '"RPM"']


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
            ]) + "\n")


def main(argv: list[str]) -> int:
    if len(argv) != 6:
        sys.exit(f"usage: {argv[0]} <counts.withTR> <+|-> <merge_w> "
                 f"<cov_min> <out.csv>")
    in_path, strand, merge_w, cov_min, out_path = argv[1:6]
    rows = read_counts(in_path)
    dec = decision_rows(rows, strand)
    assign_clusters(dec, int(merge_w))
    kept = select_representatives(dec, float(cov_min))
    write_csv(kept, out_path)
    print(f"[cluster_peaks] {len(rows)} intersect rows -> {len(dec)} decision "
          f"rows -> {len(kept)} clustered peaks -> {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))