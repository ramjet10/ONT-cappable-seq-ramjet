#!/usr/bin/env python3
"""
ONT cappable-seq: TTS calling (stage 4 of 4) -- standalone, flag-driven.

Single-pass TTS annotation -- semantics-preserving rewrite of the upstream
annotateTTS.smk rules PosEffRatios / NegEffRatios (plus the downstream
bed-building, negative-value correction and sequence extraction).

Consumes the clustered 3' end peak CSVs (enriched only) and the enriched
BAM produced by peaks.py / readprepmap.py, and writes efficiency-ratio
tables, BED files and extracted sequences under
results/transcript_boundaries/TTS_<sample>/TTS_<sample>_<id>/.

All tunables are CLI flags (no config file), so TTS calling can be
iterated as often as wanted without re-processing anything upstream:

  python call_tts.py --sample R7A --id R7A
  python call_tts.py --sample R7A --threshold 0.3 --upstream 30 --downstream 30

Defaults match the upstream config (drop threshold 0.20, extraction 30 bp
upstream / 30 bp downstream); --fasta auto-discovers
input/genome_data/<sample>.fasta, every path has an override flag.

Every run also writes an all-peaks evidence table (tts_evidence_<sample>
_<id>.csv): one row per enriched 3'-end peak with gene-oriented window
means, ratio, drop and a status label (passed / dropped / gated), plus
abundance grading (fraction of the sample's strongest 3'-end peak and its
global rank). Nothing is filtered out -- unlike TSS calling, TTS never
uses the control, so the drop threshold is the only place candidates can
be lost; the table keeps them all as the weight-of-evidence input for
annotation. The threshold-filtered eff_ratios tables stay upstream-faithful.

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
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))
from call_tss import (assign_global_ranks,  # noqa: E402
                      default_fasta, ensure_fai, read_clustered)
from paths import (clustered_csv as _clustered_csv,  # noqa: E402
                   sorted_bam, tts_dir as _tts_dir)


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


def sweep_peaks(peaks: list[tuple[str, float, str]],
                reads: list, chrom_len: dict[str, int],
                sign: str) -> list[dict]:
    """Per-peak window statistics for one sign, in the given peak order.

    Nothing is filtered here -- every peak gets a dict so the all-peaks
    evidence table can score what the threshold-filtered eff_ratios drop.
    Means are gene-oriented: the window on the transcript's 5' side is
    'upstream' for BOTH strands (plus: wA, minus: wB); ratio =
    downstream/upstream and drop = 1 - ratio likewise. The upstream rounding
    chain is mirrored exactly: ratio is computed from the %.6g-formatted
    means and drop from the resulting ratio.

    status per peak:
      * 'scored'      -- gate mean exists and is > 0, both windows present
      * 'gated_zero'  -- gate mean is 0 (upstream: peak silently dropped)
      * 'gated_empty' -- gate window empty, or (plus strand) downstream
                         window empty at the chromosome end: awk total/NR
                         -> nan, and nan >= t is false upstream, so the
                         peak is dropped

    peaks: (chr, dv_numeric, dv_raw_string); reads: start-sorted
    (start, end) list for this strand (single chrom).
    """
    bit = RangeBIT(max(chrom_len.values(), default=0) + 2)
    ptr = 0                      # index of next read to add (start-sorted)
    n = len(reads)
    starts = [r[0] for r in reads]

    out: list[dict] = []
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

        # gene orientation: plus strand runs left->right so wA is upstream;
        # minus strand runs right->left so wB is the transcript's 5' side
        m_up, m_down = (meanA, meanB) if sign == "plus" else (meanB, meanA)

        p = {"chr": chrom, "P": P, "dv_raw": dv_raw,
             "mean_up": m_up, "mean_down": m_down,
             "mean_up_s": fmt(m_up) if m_up is not None else None,
             "mean_down_s": fmt(m_down) if m_down is not None else None,
             "ratio_s": "NA", "drop_s": "NA", "status": "scored"}
        if m_up is None:
            p["status"] = "gated_empty"
        elif m_up == 0:
            p["status"] = "gated_zero"
        elif m_down is None:
            p["status"] = "gated_empty"
        else:
            ratio = float(p["mean_down_s"]) / float(p["mean_up_s"])
            drop = 1.0 - ratio
            p["ratio_s"] = fmt(ratio)
            p["drop_s"] = fmt(drop)
        out.append(p)
    return out


def sweep_lines(sweep: list[dict], sign: str, threshold: float) -> list[str]:
    """Apply the gates + drop threshold and emit upstream's output lines.

    Line format (space separated, no header), plus strand:
        chr P (P-20) mean_up P (P+20) mean_down ratio drop
    minus strand (field order/labels differ upstream):
        chr P (P+20) mean_up P (P-20) mean_down ratio drop
    """
    lines: list[str] = []
    for p in sweep:
        if p["status"] != "scored":
            continue
        if float(p["drop_s"]) < threshold:
            continue
        chrom, P = p["chr"], p["P"]
        if sign == "plus":
            lines.append(f"{chrom} {P} {P - 20} {p['mean_up_s']} "
                         f"{P} {P + 20} {p['mean_down_s']} "
                         f"{p['ratio_s']} {p['drop_s']}")
        else:
            lines.append(f"{chrom} {P} {P + 20} {p['mean_up_s']} "
                         f"{P} {P - 20} {p['mean_down_s']} "
                         f"{p['ratio_s']} {p['drop_s']}")
    return lines


def sweep_sign(peaks: list[tuple[str, float, str]],
               bed_by_strand: dict[str, list], chrom_len: dict[str, int],
               sign: str) -> list[dict]:
    """Sweep results for one sign across the whole reference.

    Single-chrom references sweep once; multi-contig references sweep per
    chromosome and re-sort by peak position to mimic upstream's global
    numeric peak order (`sort -k15 -n` ignores the chromosome)."""
    if len(chrom_len) == 1:
        chrom = next(iter(chrom_len))
        return sweep_peaks(peaks, bed_by_strand.get(chrom, []), chrom_len,
                           sign)
    per_chrom: dict[str, list] = {}
    for p in peaks:
        per_chrom.setdefault(p[0], []).append(p)
    out: list[dict] = []
    for chrom, pl in per_chrom.items():
        out.extend(sweep_peaks(pl, bed_by_strand.get(chrom, []),
                               {chrom: chrom_len[chrom]}, sign))
    out.sort(key=lambda d: d["P"])
    return out


def compute_ratios(peaks: list[tuple[str, float, str]],
                   reads: list, chrom_len: dict[str, int],
                   sign: str, threshold: float) -> list[str]:
    """peaks: (chr, dv_numeric, dv_raw_string) in upstream processing order.
    reads: start-sorted (start, end) list for this strand (single chrom).
    Returns the output lines (post-threshold is applied here)."""
    return sweep_lines(sweep_peaks(peaks, reads, chrom_len, sign), sign,
                       threshold)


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
    ap.add_argument("--bam", default=None,
                    help="enriched sorted BAM (default: <results>/"
                         "alignments/BAM_files_<sample>/"
                         "<sample>_enriched_<id>.sorted.bam)")
    ap.add_argument("--outdir", default=None,
                    help="output directory (default: <results>/"
                         "transcript_boundaries/TTS_<sample>/"
                         "TTS_<sample>_<id>)")
    ap.add_argument("--threshold", type=float, default=0.20,
                    help="keep peaks with coverage drop >= threshold "
                         "(default: 0.20, upstream 'TTS threshold')")
    ap.add_argument("--upstream", type=int, default=30,
                    help="BED window upstream of the TTS, bp "
                         "(default: 30, upstream 'TTS sequence "
                         "extraction.upstream')")
    ap.add_argument("--downstream", type=int, default=30,
                    help="BED window downstream of the TTS, bp "
                         "(default: 30, upstream 'TTS sequence "
                         "extraction.downstream')")
    args = ap.parse_args()

    sample = args.sample
    ident = args.id or sample
    res = Path(args.results)
    peaks_dir = (Path(args.peaks_dir) if args.peaks_dir
                 else res / "peak_calling")
    outdir = (Path(args.outdir) if args.outdir
              else _tts_dir(res, sample, ident))
    outdir.mkdir(parents=True, exist_ok=True)

    fasta = Path(args.fasta) if args.fasta else default_fasta(sample)
    if not fasta.exists():
        sys.exit(f"ERROR: FASTA not found: {fasta}")
    chrom_len = read_fai(ensure_fai(fasta))

    bam = (Path(args.bam) if args.bam
           else sorted_bam(res, sample, ident, "enriched"))
    if not bam.exists():
        sys.exit(f"ERROR: missing input {bam}\n"
                 f"hint: run readprepmap.py first (it produces the BAMs)")

    bed = read_bam_bed(bam)

    eff_files: dict[str, Path] = {}
    ev_inputs: list[tuple[str, list[dict], list[dict]]] = []
    for sign in ("plus", "minus"):
        clustered = _clustered_csv(peaks_dir, sample, ident, "enriched", 3,
                                   sign)
        if not clustered.exists():
            sys.exit(f"ERROR: missing input {clustered}\n"
                     f"hint: run peaks.py first (it produces the clustered "
                     f"peak CSVs)")
        rows = read_clustered(clustered)
        # upstream: sort -t',' -k15 -n -u (numeric on decision_v, unique by
        # that key) then skip header; de-dup keeps the first row per value.
        # peaks and recs stay parallel (same order) for the evidence table.
        seen: set[float] = set()
        pairs: list[tuple[tuple[str, float, str], dict]] = []
        for rec in rows:
            dv = float(rec["decision_v"])
            if dv in seen:
                continue
            seen.add(dv)
            pairs.append(((rec["chr"], dv, rec["decision_v"]), rec))
        pairs.sort(key=lambda t: t[0][1])
        peaks = [p for p, _ in pairs]
        recs = [r for _, r in pairs]

        print(f"[tts] {sign}: {len(peaks)} unique peak positions")
        # read_bam_bed keys by BED strand symbol, not by chain name
        bed_strand = bed.get("+" if sign == "plus" else "-", {})
        sweep = sweep_sign(peaks, bed_strand, chrom_len, sign)
        lines = sweep_lines(sweep, sign, args.threshold)
        out = outdir / f"eff_ratios_{sample}_{ident}.{sign}.drop.coverage"
        out.write_text("".join(l + "\n" for l in lines))
        eff_files[sign] = out
        print(f"[tts] {sign}: {len(lines)} peaks pass drop >= "
              f"{args.threshold}")
        ev_inputs.append((sign, sweep, recs))

    # all-peaks evidence table: one row per enriched 3'-end candidate,
    # scored (not filtered) -- the weight-of-evidence input for annotation.
    # Unlike TSS calling, TTS never uses the control, so the drop threshold
    # is the only place candidates can be lost; the table keeps them all.
    max_rpm = max(float(r["RPM"]) for _, _, recs in ev_inputs for r in recs)
    ev_rows: list[list[str]] = []
    for sign, sweep, recs in ev_inputs:
        ev_rows += build_tts_evidence_rows(sweep, recs, sign,
                                           args.threshold, max_rpm)
    assign_global_ranks(ev_rows, TTS_EVIDENCE_COLS)
    ev_rows.sort(key=lambda r: (r[1], r[2], int(float(r[3])), r[0]))
    ev_csv = outdir / f"tts_evidence_{sample}_{ident}.csv"
    with open(ev_csv, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(TTS_EVIDENCE_COLS)
        w.writerows(ev_rows)
    counts = Counter(r[-1] for r in ev_rows)
    gated = counts.get("gated_zero", 0) + counts.get("gated_empty", 0)
    print(f"[tts] evidence: {len(ev_rows)} candidate 3' ends "
          f"({counts.get('passed', 0)} passed, "
          f"{counts.get('dropped', 0)} dropped, "
          f"{gated} gated) -> {ev_csv.name}")

    # ---- bed files, correction, sequence extraction ------------------------
    up = args.upstream
    down = args.downstream
    combined = outdir / f"TTS_{sample}_{ident}.bed"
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

    corrected = outdir / f"TTS_{sample}_{ident}_corrected.bed"
    with open(combined) as fin, open(corrected, "w") as fout:
        for line in fin:
            parts = line.rstrip("\n").split("\t")
            if int(parts[1]) < 0:
                parts[1] = "0"
            fout.write("\t".join(parts) + "\n")

    fa_out = outdir / f"TTS_seq_{sample}_{ident}.fa.out"
    subprocess.run(
        ["bedtools", "getfasta", "-fi", str(fasta), "-bed", str(corrected),
         "-fo", str(fa_out), "-s", "-name"], check=True)
    n = sum(1 for line in open(fa_out) if line.startswith(">"))
    print(f"[tts] extracted {n} sequences -> {fa_out.name}")
    return 0


# Columns of the all-peaks TTS evidence table (one row per enriched 3'-end
# candidate peak; nothing is filtered out). Gene-oriented means: 'upstream'
# is the transcript's 5' side for both strands. See README "TTS evidence".
TTS_EVIDENCE_COLS = [
    "id", "chr", "strand", "position",
    "rpm_enriched", "abundance_rel", "rank",
    "mean_upstream", "mean_downstream", "ratio", "drop", "status",
]


def build_tts_evidence_rows(sweep: list[dict], recs: list[dict], sign: str,
                            threshold: float,
                            max_rpm: float) -> list[list[str]]:
    """One evidence row per enriched 3'-end candidate peak (no filtering).

    `sweep` and `recs` are parallel lists in the same (upstream processing)
    order: the sweep dicts from sweep_sign()/sweep_peaks() and the
    de-duplicated clustered-CSV records the peaks were drawn from. The
    status label merges the gate outcome with the threshold decision
    (passed / dropped / gated_zero / gated_empty); abundance_rel is the
    peak's RPM fraction of the sample's strongest 3'-end peak (both strands
    pooled), and `rank` is left empty -- assign_global_ranks() fills it once
    both strands are concatenated.
    """
    rows: list[list[str]] = []
    for p, rec in zip(sweep, recs):
        rpm = float(rec["RPM"])
        status = p["status"]
        if status == "scored":
            status = ("passed" if float(p["drop_s"]) >= threshold
                      else "dropped")
        rows.append([
            f"TTS_{sign}_{p['chr']}_{p['dv_raw']}",
            p["chr"], sign, p["dv_raw"],
            f"{rpm:.6g}", f"{rpm / max_rpm:.6g}", "",  # rank: see below
            p["mean_up_s"] or "NA", p["mean_down_s"] or "NA",
            p["ratio_s"], p["drop_s"], status,
        ])
    return rows


if __name__ == "__main__":
    sys.exit(main())