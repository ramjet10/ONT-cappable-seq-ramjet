#!/usr/bin/env python3
"""
Single-pass TTS annotation -- semantics-preserving rewrite of the upstream
annotateTTS.smk rules PosEffRatios / NegEffRatios (plus the downstream
bed-building, negative-value correction and sequence extraction).

Why the rewrite: upstream re-runs `bedtools bamtobed` + `bedtools genomecov`
over the *entire* BAM/bed file once per peak inside a bash while-loop. At
bacterial sequencing depth that takes days; this version converts the BAM to
per-base depth once and answers each peak's question in O(log G) with a
range-update/range-sum Fenwick tree, sweeping peaks in ascending position.

Upstream semantics reproduced exactly (verified by tests/test_equivalence.py):

* Peak list: enriched 3end clustered CSV, column decision_v (awk $15 with the
  write.csv row-name column), numerically sorted ascending, de-duplicated by
  decision_v (upstream `sort -t',' -k15 -n -u`), header skipped.
* Eligible reads per peak: bamtobed records of the given strand with
  start < P-10 (plus) / start < P+10 (minus), where P = decision_v.
* Coverage windows: upstream filters `bedtools genomecov -d` output, whose
  position column is 1-BASED (verified empirically). The awk conditions
  `$2 >= P-20 && $2 < P` / `$2 > P && $2 <= P+20` therefore correspond to
  0-based half-open windows [P-21, P-1) and [P, P+20). The -g genome file
  makes genomecov emit every position 1..L, so every in-genome window
  position is "present" (zero-depth positions included); NR = window size
  clipped to the chromosome.
* Averages: mean = window depth sum / NR. Upstream awk prints numbers with
  %.6g (CONVFMT), and later awk stages re-parse those rounded strings, so
  the ratio is computed from the ROUNDED means and the threshold compares
  the ROUNDED drop. This script mirrors that rounding chain exactly.
* Gating (upstream `bc -l` test): a peak is skipped when the gate mean
  (upstream window mean for plus; the P..P+20 mean for minus) is 0 or its
  window is empty. An empty window yields awk "nan" (0/0), and `nan >= t`
  is false in awk, so such peaks are dropped; mirrored here.
* Output line (space separated, no header), plus strand:
      chr P (P-20) mean_up P (P+20) mean_down ratio drop
  minus strand (note field order/labels differ upstream):
      chr P (P+20) mean_B P (P-20) mean_A ratio drop
  with ratio = mean_down/mean_up (plus) or mean_A/mean_B (minus),
  drop = 1 - ratio, kept iff drop >= TTS threshold.
* Chromosome names are written unquoted (upstream emits the quoted CSV value
  and strips quotes later with sed).

Upstream's `results/transcript_boundaries/gfiles/` checkpoint (per-chromosome
genome files for the per-peak genomecov calls) is not needed here and is not
produced; the fai is still used for chromosome lengths.
"""

from __future__ import annotations

import argparse
import bisect
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from pipeline import load_config  # noqa: E402
from tss_annotate import read_clustered  # noqa: E402  (shared CSV reader)


class RangeBIT:
    """Fenwick tree supporting range-add / range-sum over 0-based [0, n)."""

    __slots__ = ("n", "b1", "b2")

    def __init__(self, n: int):
        self.n = n
        self.b1 = [0] * (n + 2)
        self.b2 = [0] * (n + 2)

    def _add(self, b: list, i: int, v: int) -> None:
        n = self.n
        while i <= n:
            b[i] += v
            i += i & -i

    def range_add(self, l: int, r: int, v: int) -> None:
        """Add v to every position in 0-based [l, r)."""
        if l >= r:
            return
        r = min(r, self.n)
        if l >= self.n:
            return
        self._add(self.b1, l + 1, v)
        self._add(self.b1, r + 1, -v)
        self._add(self.b2, l + 1, v * l)
        self._add(self.b2, r + 1, -v * r)

    def prefix(self, x: int) -> int:
        """Sum of 0-based [0, x)."""
        if x > self.n:
            x = self.n
        s1 = s2 = 0
        i = x
        while i > 0:
            s1 += self.b1[i]
            s2 += self.b2[i]
            i -= i & -i
        return s1 * x - s2

    def range_sum(self, l: int, r: int) -> int:
        if l >= r:
            return 0
        return self.prefix(r) - self.prefix(l)


def read_fai(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        lengths[f[0]] = int(f[1])
    return lengths


def read_bam_bed(bam: Path) -> dict[str, dict[str, list]]:
    """bedtools bamtobed -> {strand: {chrom: [(start, end), ...]}} sorted by
    start. Unmapped records and chromosomes absent from the reference are
    dropped (upstream's awk '$1 == chr' filter does the same)."""
    proc = subprocess.run(
        ["bedtools", "bamtobed", "-i", str(bam)],
        check=True, capture_output=True, text=True)
    out: dict[str, dict[str, list]] = {"+": {}, "-": {}}
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 6:
            continue
        chrom, strand = f[0], f[5]
        if chrom == "*" or strand not in ("+", "-"):
            continue
        out[strand].setdefault(chrom, []).append((int(f[1]), int(f[2])))
    for strand in out:
        for chrom in out[strand]:
            out[strand][chrom].sort()
    return out


def fmt(x: float) -> str:
    """awk CONVFMT (%.6g) numeric formatting."""
    return f"{x:.6g}"


def compute_ratios(peaks: list[tuple[str, float, str]],
                   reads: list, chrom_len: dict[str, int],
                   sign: str, threshold: float) -> list[str]:
    """peaks: (chr, dv_numeric, dv_raw_string) in upstream processing order.
    reads: start-sorted (start, end) list for this strand (single chrom).
    Returns the output lines (post-threshold is applied here)."""
    bit = RangeBIT(max(chrom_len.values(), default=0) + 2)
    ptr = 0                      # index of next read to add (start-sorted)
    n = len(reads)
    starts = [r[0] for r in reads]

    lines: list[str] = []
    for chrom, dv, dv_raw in peaks:
        P = int(dv)
        L = chrom_len.get(chrom, 0)
        # eligible reads: start < P-10 (plus) / start < P+10 (minus)
        thresh = P - 10 if sign == "plus" else P + 10
        while ptr < n and starts[ptr] < thresh:
            s, e = reads[ptr]
            bit.range_add(s, e, 1)
            ptr += 1

        # 0-based windows derived from upstream's 1-based genomecov filters
        wA = (max(0, P - 21), min(P - 1, L))     # awk: $2 >= P-20 && $2 < P
        wB = (P, min(P + 20, L))                 # awk: $2 > P && $2 <= P+20
        nrA = max(0, wA[1] - wA[0])
        nrB = max(0, wB[1] - wB[0])
        totA = bit.range_sum(*wA)
        totB = bit.range_sum(*wB)
        meanA = totA / nrA if nrA else None
        meanB = totB / nrB if nrB else None

        if sign == "plus":
            # gate: mean over wA ("upstream") must exist and be > 0
            if meanA is None or meanA == 0:
                continue
            if meanB is None:
                # empty window (P >= L): awk total/NR -> nan, and nan >= t
                # is false upstream, so the peak is dropped.
                continue
            meanB_s = fmt(meanB)
            ratio = float(meanB_s) / float(fmt(meanA))
            drop = 1.0 - ratio
            drop_s = fmt(drop)
            if float(drop_s) < threshold:
                continue
            lines.append(f"{chrom} {P} {P - 20} {fmt(meanA)} "
                         f"{P} {P + 20} {meanB_s} {fmt(ratio)} {drop_s}")
        else:
            # gate: mean over wB (upstream's 'upstreamTTSaverageCoverage')
            if meanB is None or meanB == 0:
                continue
            if meanA is None:      # unreachable for P >= 1; kept for safety
                continue
            meanA_s = fmt(meanA)
            ratio = float(meanA_s) / float(fmt(meanB))
            drop = 1.0 - ratio
            drop_s = fmt(drop)
            if float(drop_s) < threshold:
                continue
            lines.append(f"{chrom} {P} {P + 20} {fmt(meanB)} "
                         f"{P} {P - 20} {meanA_s} {fmt(ratio)} {drop_s}")
    return lines


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=str(REPO / "config.yaml"))
    args = ap.parse_args()

    cfg = load_config(Path(args.config))
    threshold = float(cfg["TTS threshold"])
    sample, ident = cfg["Sample name"], cfg["ID"]
    res = REPO / "results"
    peaks_dir = res / "peak_calling"
    tts_dir = res / "transcript_boundaries" / f"TTS_{sample}" / f"TTS_{sample}_{ident}"
    tts_dir.mkdir(parents=True, exist_ok=True)

    fasta = REPO / cfg["fasta file"]
    fai = Path(str(fasta) + ".fai")
    chrom_len = read_fai(fai)
    bam = res / "alignments" / f"BAM_files_{sample}" / f"{sample}_enriched_{ident}.sorted.bam"

    bed = read_bam_bed(bam)

    eff_files: dict[str, Path] = {}
    for sign in ("plus", "minus"):
        clustered = (peaks_dir / f"{sample}_enriched_{ident}.3end.{sign}"
                     f".peaks.oracle.narrowPeak.counts.clustered.csv")
        rows = read_clustered(clustered)
        # upstream: sort -t',' -k15 -n -u (numeric on decision_v, unique by
        # that key) then skip header; de-dup keeps the first row per value.
        seen: set[float] = set()
        peaks: list[tuple[str, float, str]] = []
        for rec in rows:
            dv = float(rec["decision_v"])
            if dv in seen:
                continue
            seen.add(dv)
            peaks.append((rec["chr"], dv, rec["decision_v"]))
        peaks.sort(key=lambda t: t[1])

        print(f"[tts] {sign}: {len(peaks)} unique peak positions")
        # read_bam_bed keys by BED strand symbol, not by chain name
        bed_strand = bed.get("+" if sign == "plus" else "-", {})
        if len(chrom_len) == 1:
            chrom = next(iter(chrom_len))
            lines = compute_ratios(peaks, bed_strand.get(chrom, []),
                                   chrom_len, sign, threshold)
        else:
            lines = _multi_chrom(peaks, bed_strand, chrom_len, sign,
                                 threshold)
        out = tts_dir / f"eff_ratios_{sample}_{ident}.{sign}.drop.coverage"
        out.write_text("".join(l + "\n" for l in lines))
        eff_files[sign] = out
        print(f"[tts] {sign}: {len(lines)} peaks pass drop >= {threshold}")

    # ---- bed files, correction, sequence extraction ------------------------
    up = cfg["TTS sequence extraction"]["upstream"]
    down = cfg["TTS sequence extraction"]["downstream"]
    combined = tts_dir / f"TTS_{sample}_{ident}.bed"
    with open(combined, "w") as fh:
        for sign, prefix, strand in (("plus", "TTS_POS", "+"),
                                     ("minus", "TTS_NEG", "-")):
            for i, line in enumerate(
                    eff_files[sign].read_text().splitlines(), start=1):
                f = line.split(" ")
                chrom, P = f[0], int(f[1])
                if sign == "plus":
                    start, end = P - up, P + down
                else:
                    start, end = P - down, P + up
                fh.write(f"{chrom}\t{start}\t{end}\t{prefix}_{i}\t0\t{strand}\n")

    corrected = tts_dir / f"TTS_{sample}_{ident}_corrected.bed"
    with open(combined) as fin, open(corrected, "w") as fout:
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            if int(parts[1]) < 0:
                parts[1] = "0"
            fout.write("\t".join(parts) + "\n")

    fa_out = tts_dir / f"TTS_seq_{sample}_{ident}.fa.out"
    subprocess.run(
        ["bedtools", "getfasta", "-fi", str(fasta), "-bed", str(corrected),
         "-fo", str(fa_out), "-s", "-name"], check=True)
    n = sum(1 for line in open(fa_out) if line.startswith(">"))
    print(f"[tts] extracted {n} sequences -> {fa_out.name}")
    return 0


def _multi_chrom(peaks, bed_by_strand, chrom_len, sign, threshold):
    """Fallback for multi-contig references: one Fenwick tree per chrom."""
    # Run compute_ratios per chrom, then re-sort combined lines by peak
    # position to mimic upstream's global numeric peak order.
    all_lines = []
    per_chrom: dict[str, list] = {}
    for chrom, dv, dv_raw in peaks:
        per_chrom.setdefault(chrom, []).append((chrom, dv, dv_raw))
    for chrom, pl in per_chrom.items():
        if not pl:
            continue
        reads = bed_by_strand.get(chrom, [])
        all_lines.extend(compute_ratios(pl, reads, {chrom: chrom_len[chrom]},
                                        sign, threshold))
    all_lines.sort(key=lambda l: int(l.split(" ")[1]))
    return all_lines


if __name__ == "__main__":
    sys.exit(main())