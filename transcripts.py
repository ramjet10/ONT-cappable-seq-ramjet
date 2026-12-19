#!/usr/bin/env python3
"""
ONT cappable-seq: transcript annotation (stage 5) -- standalone, flag-driven.

Pairs the called TSS and TTS boundaries (from the all-peaks evidence tables
written by call_tss.py / call_tts.py) with the full-length ONT reads of the
enriched library that connect them, and annotates the sample's transcript
repertoire:

  python transcripts.py --sample R7A --id R7A

Method
------
Every mapped read contributes its 5' and 3' alignment ends. A read supports
a transcript when its 5' end falls within +/- --tolerance bp of a called TSS
and its 3' end within the same window of a called TTS on the same strand, in
transcript orientation (TSS upstream of TTS). Each such read adds one
observation to the (TSS, TTS) pair; pairs with >= --min-spanning observations
become observed transcripts. A boundary that appears in no observed pair is
annotated as a predicted transcript (linkage tss_only / tts_only) carrying
its boundary evidence: missing full-length reads are common (ONT reads are
frequently truncated) and are NOT treated as evidence against a transcript --
spanning reads only ever add evidence, they are never required for a
boundary to be annotated.

The default tolerance of 15 bp reflects the empirical end-offset
distribution on validation data: both ends peak sharply within ~5 bp of the
called decision position, with a flat alignment-noise tail beyond ~10 bp.

Outputs (results/transcripts/<sample>/<ident>/):
  * transcripts_<sample>_<id>.csv -- one row per annotated transcript
    (observed + predicted), sorted by spanning-read support. Every row
    inherits its boundaries' weight of evidence from the two evidence
    tables (TSS enrichment ratio + evidence label, TTS drop + status, RPM
    and global rank for both ends) plus one-end read counts, so relative
    expression of linked and unlinked transcripts is directly comparable.
    n_tss_partners / n_tts_partners flag endpoints shared with another
    transcript row (alternative promoters / terminators), which are kept
    as distinct annotations. Nothing is filtered out by default.
  * transcripts_<sample>_<id>.bed -- observed transcripts only, for genome
    browsers (score = spanning-read count; BED spans use the same
    decision-point coordinates as the peaks.py / call_tss.py / call_tts.py
    outputs).

Read names are not emitted (counts only). The tool is a pure consumer of
existing outputs and keeps no resume state: re-run it as often as wanted.
"""

from __future__ import annotations

import argparse
import csv
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))
from call_tts import read_bam_bed  # noqa: E402
from paths import (sorted_bam,  # noqa: E402
                   tx_dir as _tx_dir, tts_dir as _tts_dir,
                   tss_dir as _tss_dir)

# Columns of the transcript annotation table (one row per annotated
# transcript: observed pairs + predicted unlinked boundaries). See README
# "Transcript annotation".
TX_COLS = [
    "id", "chr", "strand", "tss", "tts", "length",
    "linkage",                      # observed | tss_only | tts_only
    "spanning_reads", "rank",      # rank: observed rows only, by spanning_reads
    "tss_5prime_reads", "tts_3prime_reads",
    "tss_id", "tts_id",            # join keys into the evidence tables
    "tss_evidence", "tss_ratio", "tss_rpm_enriched", "tss_rank",
    "tts_status", "tts_drop", "tts_rpm_enriched", "tts_rank",
    "n_tss_partners", "n_tts_partners",
]


def load_evidence_csv(path: Path) -> list[dict]:
    """Read an evidence table (tss_evidence_*.csv / tts_evidence_*.csv)."""
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def index_boundaries(rows: list[dict]) -> tuple[dict, dict]:
    """Evidence rows -> (by_key, positions).

    by_key: {(strand, chr, pos): row}; on duplicate positions the first row
    wins (same convention as the upstream de-duplication). positions:
    {(strand, chr): sorted unique positions}.
    """
    by_key: dict[tuple[str, str, int], dict] = {}
    pos_sets: dict[tuple[str, str], set] = defaultdict(set)
    for r in rows:
        pos = int(float(r["position"]))
        by_key.setdefault((r["strand"], r["chr"], pos), r)
        pos_sets[(r["strand"], r["chr"])].add(pos)
    positions = {k: sorted(v) for k, v in pos_sets.items()}
    return by_key, positions


def pair_all(ends: list[tuple[int, int]], tss_pos: list[int],
             tts_pos: list[int], tol: int, plus: bool):
    """Pair reads with boundaries for one (strand, chrom) group.

    ends: [(five_prime, three_prime), ...] in genomic coordinates; windows
    are inclusive: a match at exactly +/- tol counts. Returns
    (pair_counts, tss_5p, tts_3p, discordant) with

      pair_counts  {(tss, tts): n}   concordant pair observations
      tss_5p/tts_3p {pos: n}         one-end read support (any read whose
                                     5'/3' end matches the boundary, paired
                                     or not)
      discordant   n                 both ends matched but in the wrong
                                     orientation (TSS downstream of TTS on
                                     plus, or equal positions)

    A read matching several boundaries within tolerance contributes to every
    combination (boundary support is counted per matching boundary).
    """
    pair_counts: Counter = Counter()
    tss_5p: Counter = Counter()
    tts_3p: Counter = Counter()
    discordant = 0
    for fp, tt in ends:
        lo = bisect_left(tss_pos, fp - tol)
        hi = bisect_right(tss_pos, fp + tol)
        clo = bisect_left(tts_pos, tt - tol)
        chi = bisect_right(tts_pos, tt + tol)
        for i in range(lo, hi):
            tss_5p[tss_pos[i]] += 1
        for j in range(clo, chi):
            tts_3p[tts_pos[j]] += 1
        if lo == hi or clo == chi:
            continue
        for i in range(lo, hi):
            a = tss_pos[i]
            for j in range(clo, chi):
                b = tts_pos[j]
                if (a < b) if plus else (a > b):
                    pair_counts[(a, b)] += 1
                else:
                    discordant += 1
    return pair_counts, tss_5p, tts_3p, discordant


def pair_groups(bed: dict, tss_pos: dict, tts_pos: dict,
                tol: int):
    """Pair over every (strand, chrom) group of a read_bam_bed() result.

    bed: {strand_symbol: {chrom: [(start, end), ...]}}. Read orientation is
    resolved here: on '+' the 5' end is the alignment start, on '-' the
    alignment end. Groups without boundaries on either side are skipped.
    """
    pair_counts: dict[tuple[str, str, int, int], int] = {}
    tss_5p: dict[tuple[str, str, int], int] = {}
    tts_3p: dict[tuple[str, str, int], int] = {}
    discordant = 0
    for strand, sym in (("plus", "+"), ("minus", "-")):
        for chrom, reads in bed.get(sym, {}).items():
            tp = tss_pos.get((strand, chrom))
            cp = tts_pos.get((strand, chrom))
            if not tp and not cp:
                continue
            ends = ([(s, e) for s, e in reads] if strand == "plus"
                    else [(e, s) for s, e in reads])
            pc, t5, t3, disc = pair_all(ends, tp or [], cp or [], tol,
                                        strand == "plus")
            for (a, b), n in pc.items():
                pair_counts[(strand, chrom, a, b)] = n
            for p, n in t5.items():
                tss_5p[(strand, chrom, p)] = n
            for p, n in t3.items():
                tts_3p[(strand, chrom, p)] = n
            discordant += disc
    return pair_counts, tss_5p, tts_3p, discordant


def assemble_tx_rows(pair_counts: dict, tss_by_key: dict, tts_by_key: dict,
                     tss_5p: dict, tts_3p: dict,
                     min_spanning: int) -> list[list[str]]:
    """Build every transcript row (observed + predicted), ranked and sorted.

    Observed: one row per (TSS, TTS) pair with >= min_spanning concordant
    read observations. Predicted: every boundary appearing in no observed
    pair gets its own row (linkage tss_only / tts_only) carrying the
    boundary's evidence columns and one-end read counts, with the missing
    partner column empty -- an unlinked boundary is a transcript whose other
    end is simply not observed, not a negative result.

    n_tss_partners / n_tts_partners count distinct partner positions over
    the annotated (post-filter) pair graph, so >= 2 flags an endpoint shared
    by several transcripts (alternative promoter / terminator). `rank` is a
    competition rank by spanning_reads over observed rows only (ties share
    a rank); predicted rows leave it empty.
    """
    obs = {k: n for k, n in pair_counts.items() if n >= min_spanning}
    n_tss_partners: Counter = Counter()
    n_tts_partners: Counter = Counter()
    for (strand, chrom, a, b) in obs:
        n_tss_partners[(strand, chrom, a)] += 1
        n_tts_partners[(strand, chrom, b)] += 1

    link_i = TX_COLS.index("linkage")
    span_i = TX_COLS.index("spanning_reads")
    tss_i = TX_COLS.index("tss")
    tts_i = TX_COLS.index("tts")
    chr_i = TX_COLS.index("chr")
    strand_i = TX_COLS.index("strand")
    id_i = TX_COLS.index("id")
    rank_i = TX_COLS.index("rank")

    rows: list[list[str]] = []
    used_tss: set = set()
    used_tts: set = set()
    for (strand, chrom, a, b), n in obs.items():
        trow = tss_by_key[(strand, chrom, a)]
        drow = tts_by_key[(strand, chrom, b)]
        used_tss.add((strand, chrom, a))
        used_tts.add((strand, chrom, b))
        rows.append([
            f"TX_{strand}_{chrom}_{trow['position']}_{drow['position']}",
            chrom, strand, trow["position"], drow["position"],
            str(abs(b - a)),
            "observed", str(n), "",                       # rank: below
            str(tss_5p.get((strand, chrom, a), 0)),
            str(tts_3p.get((strand, chrom, b), 0)),
            trow["id"], drow["id"],
            trow["evidence"], trow["ratio"], trow["rpm_enriched"],
            trow["rank"],
            drow["status"], drow["drop"], drow["rpm_enriched"],
            drow["rank"],
            str(n_tss_partners[(strand, chrom, a)]),
            str(n_tts_partners[(strand, chrom, b)]),
        ])
    # predicted rows: boundaries in no observed pair (nothing is dropped)
    for (strand, chrom, pos), trow in tss_by_key.items():
        if (strand, chrom, pos) in used_tss:
            continue
        rows.append([
            f"TX_{strand}_{chrom}_{trow['position']}_NA",
            chrom, strand, trow["position"], "", "",
            "tss_only", "0", "",
            str(tss_5p.get((strand, chrom, pos), 0)), "",
            trow["id"], "",
            trow["evidence"], trow["ratio"], trow["rpm_enriched"],
            trow["rank"],
            "", "", "", "",               # no observed TTS partner
            "0", "0",
        ])
    for (strand, chrom, pos), drow in tts_by_key.items():
        if (strand, chrom, pos) in used_tts:
            continue
        rows.append([
            f"TX_{strand}_{chrom}_NA_{drow['position']}",
            chrom, strand, "", drow["position"], "",
            "tts_only", "0", "",
            "", str(tts_3p.get((strand, chrom, pos), 0)),
            "", drow["id"],
            "", "", "", "",
            drow["status"], drow["drop"], drow["rpm_enriched"],
            drow["rank"],
            "0", "0",
        ])

    # competition rank by spanning reads, observed rows only
    idxs = [i for i, r in enumerate(rows) if r[link_i] == "observed"]
    idxs.sort(key=lambda i: -int(rows[i][span_i]))
    cur, prev = 0, None
    for pos, i in enumerate(idxs, 1):
        n = int(rows[i][span_i])
        if prev is None or n != prev:
            cur, prev = pos, n
        rows[i][rank_i] = str(cur)

    def sort_key(r):
        t = int(r[tss_i]) if r[tss_i] else -1
        d = int(r[tts_i]) if r[tts_i] else -1
        return (-int(r[span_i]), r[chr_i], r[strand_i], t, d, r[id_i])

    rows.sort(key=sort_key)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True, help="sample name "
                    "(e.g. R7A); drives auto-derived input/output paths")
    ap.add_argument("--id", default=None,
                    help="sample ID (default: --sample)")
    ap.add_argument("--results", default=str(REPO / "results"),
                    help="results directory (default: <repo>/results)")
    ap.add_argument("--outdir", default=None,
                    help="output directory (default: <results>/transcripts/"
                         "<sample>/<id>)")
    ap.add_argument("--bam", default=None,
                    help="enriched sorted BAM (default: <results>/"
                         "alignments/BAM_files_<sample>/"
                         "<sample>_enriched_<id>.sorted.bam)")
    ap.add_argument("--tss-evidence", dest="tss_evidence", default=None,
                    help="TSS evidence CSV (default: <results>/"
                         "transcript_boundaries/TSS_<sample>/"
                         "TSS_<sample>_<id>/tss_evidence_<sample>_<id>.csv)")
    ap.add_argument("--tts-evidence", dest="tts_evidence", default=None,
                    help="TTS evidence CSV (default: <results>/"
                         "transcript_boundaries/TTS_<sample>/"
                         "TTS_<sample>_<id>/tts_evidence_<sample>_<id>.csv)")
    ap.add_argument("--tolerance", type=int, default=15,
                    help="end-matching window around a called boundary, bp "
                         "(default: 15; read 5'/3' ends must fall within "
                         "+/- this of the TSS/TTS position)")
    ap.add_argument("--min-spanning", dest="min_spanning", type=int,
                    default=1,
                    help="minimum concordant reads for a pair to be an "
                         "observed transcript (default: 1; higher values "
                         "suppress weak pairs, whose boundaries then appear "
                         "as predicted tss_only/tts_only rows)")
    args = ap.parse_args()

    sample = args.sample
    ident = args.id or sample
    res = Path(args.results)
    outdir = (Path(args.outdir) if args.outdir
              else _tx_dir(res, sample, ident))
    outdir.mkdir(parents=True, exist_ok=True)

    tss_csv = (Path(args.tss_evidence) if args.tss_evidence else
               _tss_dir(res, sample, ident) /
               f"tss_evidence_{sample}_{ident}.csv")
    tts_csv = (Path(args.tts_evidence) if args.tts_evidence else
               _tts_dir(res, sample, ident) /
               f"tts_evidence_{sample}_{ident}.csv")
    for p, hint in ((tss_csv, "call_tss.py"), (tts_csv, "call_tts.py")):
        if not p.exists():
            sys.exit(f"ERROR: missing input {p}\n"
                     f"hint: run {hint} first (it writes the evidence "
                     f"tables this tool consumes)")

    bam = (Path(args.bam) if args.bam
           else sorted_bam(res, sample, ident, "enriched"))
    if not bam.exists():
        sys.exit(f"ERROR: missing input {bam}\n"
                 f"hint: run readprepmap.py first (it produces the BAMs)")

    tss_rows = load_evidence_csv(tss_csv)
    tts_rows = load_evidence_csv(tts_csv)
    tss_by_key, tss_pos = index_boundaries(tss_rows)
    tts_by_key, tts_pos = index_boundaries(tts_rows)
    print(f"[tx] boundaries: {len(tss_rows)} TSS, {len(tts_rows)} TTS "
          f"candidates")

    bed = read_bam_bed(bam)
    n_reads = sum(len(v) for cs in bed.values() for v in cs.values())
    pair_counts, tss_5p, tts_3p, discordant = pair_groups(
        bed, tss_pos, tts_pos, args.tolerance)
    print(f"[tx] reads: {n_reads} mapped; tol={args.tolerance}: "
          f"{len(pair_counts)} distinct TSS-TTS pairs, {discordant} "
          f"discordant read pairs")

    rows = assemble_tx_rows(pair_counts, tss_by_key, tts_by_key,
                            tss_5p, tts_3p, args.min_spanning)
    link_i = TX_COLS.index("linkage")
    span_i = TX_COLS.index("spanning_reads")
    counts = Counter(r[link_i] for r in rows)

    tx_csv = outdir / f"transcripts_{sample}_{ident}.csv"
    with open(tx_csv, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(TX_COLS)
        w.writerows(rows)

    tx_bed = outdir / f"transcripts_{sample}_{ident}.bed"
    with open(tx_bed, "w") as fh:
        for r in rows:
            if r[link_i] != "observed":
                continue
            chrom, strand = r[1], r[2]
            t, d = int(r[TX_COLS.index("tss")]), int(r[TX_COLS.index("tts")])
            start, end = (t, d) if strand == "plus" else (d, t)
            fh.write(f"{chrom}\t{start}\t{end}\t{r[0]}\t{r[span_i]}\t"
                     f"{'+' if strand == 'plus' else '-'}\n")

    print(f"[tx] transcripts: {counts.get('observed', 0)} observed, "
          f"{counts.get('tss_only', 0)} tss_only, "
          f"{counts.get('tts_only', 0)} tts_only -> {tx_csv.name}")
    obs_rows = [r for r in rows if r[link_i] == "observed"]
    if obs_rows:
        top = obs_rows[0]          # rows are sorted by spanning reads desc
        print(f"[tx] top: {top[0]} length={top[TX_COLS.index('length')]} "
              f"spanning={top[span_i]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())