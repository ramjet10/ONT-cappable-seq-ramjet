#!/usr/bin/env python3
"""
Peak calling on a per-base coverage bedgraph (bedtools genomecov -bga format).

Original implementation of the termseq-style peak-calling approach used by
the upstream ONT-cappable-seq workflow (see ATTRIBUTION.md / README.md for
the scientific credit); no code is taken from upstream.

Algorithm
---------
1. Read the bedgraph (chrom, start, end, depth). Every row is one contiguous
   interval with a constant depth; rows of a chromosome tile the genome.
2. Per chromosome, treat the depth column as a 1-D signal sampled once per
   row and find its local maxima with scipy.signal.find_peaks
   (prominence computed for every candidate, minimum width 1 row at
   rel_height 0.75).
3. Each peak's "feet" (left_ips / right_ips) are row-index coordinates at
   the rel_height threshold. Map feet and the scipy peak index back to
   genomic coordinates by piecewise-linear interpolation over the row start
   positions (np.interp), rounding to the nearest integer. Drop peaks whose
   left foot maps past the right foot (end-of-chromosome artifacts).
4. Merge peaks that are bookended or separated by <= 1 bp (the semantics of
   `bedtools merge -d 1`), carrying the maximum prominence of the merged
   group as the score.
5. Emit narrowPeak lines sorted by score, descending (stable: ties keep
   coordinate order).

Output columns (tab separated, no header):
    chrom, start, end, name=".", score=max prominence, strand,
    thickStart=score, thickEnd=score, itemRgb=-1, blockCount=(end-start)//2

This matches the format consumed by cluster_peaks.py (which reads the
`bedtools intersect -wao` expansion of these lines against the bedgraph).

Usage: python call_peaks.py <bedgraph> <out.narrowPeak> <+|->
"""

from __future__ import annotations

import sys

import numpy as np
from scipy.signal import find_peaks

MAX_MERGE_GAP = 1  # bp; `bedtools merge -d 1` semantics


def read_bedgraph(path: str):
    """Return {chrom: (starts, depths)} preserving file order per chrom."""
    chroms: dict[str, list] = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.split()
            chrom = f[0]
            entry = chroms.setdefault(chrom, ([], []))
            entry[0].append(int(f[1]))
            entry[1].append(float(f[3]))
    return chroms


def peaks_for_chrom(starts: list[int], depths: list[float]):
    """Local maxima of the depth signal -> (start, stop, prominence) rows.

    `starts`/`depths` are per-row coordinates/values in file order; the
    signal is sampled once per row, so scipy works on row indices and the
    feet are mapped back to genomic positions by interpolation.
    """
    x = np.asarray(depths)
    starts_arr = np.asarray(starts)
    peaks, props = find_peaks(x, prominence=(None, None), width=(1, None),
                              rel_height=0.75)
    xp = np.arange(len(starts_arr))
    # feet are row indices (possibly fractional); map to genomic starts
    ileft = np.interp(props["left_ips"], xp, starts_arr).round().astype(int)
    iright = np.interp(props["right_ips"], xp, starts_arr).round().astype(int)
    prominences = props["prominences"]
    keep = ileft <= iright  # drop end-of-chromosome artifacts
    return [(int(s), int(e), float(p))
            for s, e, p in zip(ileft[keep], iright[keep], prominences[keep])]


def merge_intervals(rows, max_gap: int = MAX_MERGE_GAP):
    """Merge bookended/<=max_gap-apart intervals per chrom (bedtools merge
    -d semantics); the merged score is the max prominence of the group.

    rows: iterable of (chrom, start, stop, prominence). Returns a list in
    (chrom, start) order.
    """
    ordered = sorted(rows, key=lambda r: (r[0], r[1]))
    merged = []
    for chrom, s, e, p in ordered:
        if (merged and merged[-1][0] == chrom
                and s - merged[-1][2] <= max_gap):
            _, ms, me, mp = merged[-1]
            merged[-1] = (chrom, ms, max(me, e), max(mp, p))
        else:
            merged.append((chrom, s, e, p))
    return merged


def fmt_score(p) -> str:
    """Format a prominence for narrowPeak output.

    Prominences derive from integer per-base depths, so they are always
    integer-valued; emit them without a decimal point (this is what the
    bedtools `merge -o max` normalization in the original pipeline yields).
    """
    f = float(p)
    if f == int(f):
        return str(int(f))
    return format(f, ".15g")


def write_narrowpeak(merged, strand: str, out_path: str) -> None:
    # sort by score descending (numeric); ties keep coordinate order
    ordered = sorted(merged, key=lambda r: -r[3])
    with open(out_path, "w") as fh:
        for chrom, s, e, p in ordered:
            score = fmt_score(p)
            fh.write(f"{chrom}\t{s}\t{e}\t.\t{score}\t{strand}\t{score}\t"
                     f"{score}\t-1\t{(e - s) // 2}\n")


def main(argv: list[str]) -> int:
    if len(argv) != 4:
        sys.exit(f"usage: {argv[0]} <bedgraph> <out.narrowPeak> <+|->")
    bedgraph, out_path, strand = argv[1], argv[2], argv[3]

    rows = []
    for chrom, (starts, depths) in read_bedgraph(bedgraph).items():
        for s, e, p in peaks_for_chrom(starts, depths):
            rows.append((chrom, s, e, p))

    merged = merge_intervals(rows)
    write_narrowpeak(merged, strand, out_path)
    print(f"[call_peaks] {len(rows)} raw peaks -> {len(merged)} merged "
          f"peaks -> {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))