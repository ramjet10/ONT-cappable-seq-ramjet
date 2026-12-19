#!/usr/bin/env python3
"""Detect and verify ONT cDNA kit primers against sequencing reads.

readprepmap.py hands pychopper the kit's reverse-transcription (RT) and
strand-switching (SSPII) primers to filter full-length cDNA. The wrong primer
file silently ruins a run, so this module answers -- before pychopper starts:

  1. Which candidate primer FASTA actually matches the reads?
     A sample of the enriched FASTQ is scanned with edlib (each primer searched
     forward *and* reverse-complement, infix, within `max_edit` edits); every
     candidate in --primers-dir is ranked by the fraction of reads carrying the
     complete primer pair.
  2. Are the chosen primers really present?
     Per-primer hit rates for the winner are reported.
  3. Do those primers correspond to a known ONT kit?
     The winner's sequences are cross-checked against KNOWN_KITS below. A
     perfect match is strong evidence the primer file suits this library.

detect() returns a dict; format_report() renders it. readprepmap.py logs and
echoes the report so each run records *why* a primer set was chosen. This
module is pure (no results/ side effects) and also runs standalone:

  python scripts/detect_primers.py \
      --fastq input/fastq_data/R7A_enrich_notrim_sup.fastq \
      [--candidates input/] [--sample-reads 20000] [--max-edit 4]
"""

from __future__ import annotations

import argparse
import glob
import gzip
import json
import sys
from pathlib import Path

try:
    import edlib
except ImportError:  # pragma: no cover - exercised only if dep is missing
    edlib = None

REPO = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# Known ONT cDNA kits (reference primer sequences)
# ---------------------------------------------------------------------------
# Curated reference of kit primer sequences used for confidence matching.
# These are biological reagent facts, not code. To add a kit, append an entry:
#   "kit-id": {
#       "name":        human-readable kit name,
#       "primers":     {primer_name: sequence, ...},
#       "orientation": pychopper -c string (for a consistency check),
#       "note":        source / remarks,
#   }
KNOWN_KITS = {
    "SQK-PCB111.24": {
        "name": "PCR-cDNA Barcoding Kit 24 V14 "
                "(SQK-PCB111.24 / SQK-PCB114.24)",
        "primers": {
            "RT": "CTTGCCTGTCGCTCTATCTTCAGAGGAG",
            "SSPII": "TTTCTGTTGGTGCTGATATTGC",
        },
        "orientation": "+:SSPII,-RT|-:RT,-SSPII",
        "note": "ONT PCR-cDNA barcoding: RT primer + Strand-Switching "
                "Primer II; matches input/PCB114_24_primers.fas.",
    },
}

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """Reverse complement (upper/lower safe; non-ACGTN pass through)."""
    return seq.translate(_COMP)[::-1]


# ---------------------------------------------------------------------------
# FASTA / FASTQ helpers
# ---------------------------------------------------------------------------

def _open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") \
        else open(path, "rt")


def read_fasta(path: Path) -> dict[str, str]:
    """Parse a FASTA file into {name: sequence}; names are the first token of
    each '>' header, sequences upper-cased."""
    seqs: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    with _open_text(Path(path)) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                header = line[1:].strip()
                name = header.split()[0] if header else f"seq{len(seqs)}"
                chunks = []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def sample_reads(fastq: Path, n: int) -> list[str]:
    """Return up to `n` read sequences (quality lines dropped) from a FASTQ.

    Takes the first `n` reads: a fast, cheap pre-check. Primer presence is a
    library-wide property, so a head sample is representative; raise
    --sample-reads (or switch to a reservoir) if you need an unbiased estimate.
    Handles .gz.
    """
    reads: list[str] = []
    with _open_text(Path(fastq)) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:  # 0 header, 1 sequence, 2 '+', 3 quality
                reads.append(line.strip().upper())
                if len(reads) >= n:
                    break
    return reads


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------

def _dist(query: str, target: str, k: int) -> int:
    """edlib infix edit distance of `query` within `target`; -1 if > k."""
    return edlib.align(query, target, mode="HW", task="distance", k=k)[
        "editDistance"]


def score_candidate(reads: list[str], primers: dict[str, str],
                    k: int) -> dict:
    """Score one candidate primer set against sampled reads in a single pass.

    Returns {"per_primer_hit": {name: fraction}, "full_set_rate": fraction of
    reads carrying EVERY primer (each found forward or reverse-complement)}.
    """
    names = list(primers)
    seqs = [primers[nm] for nm in names]
    rcseqs = [revcomp(s) for s in seqs]
    per = [0] * len(seqs)
    full = 0
    total = len(reads) or 1
    for read in reads:
        all_ok = True
        for j, s in enumerate(seqs):
            if _dist(s, read, k) != -1 or _dist(rcseqs[j], read, k) != -1:
                per[j] += 1
            else:
                all_ok = False
        if all_ok:
            full += 1
    return {
        "per_primer_hit": {names[j]: per[j] / total for j in range(len(names))},
        "full_set_rate": full / total,
    }


def match_known_kits(primers: dict[str, str]) -> list[dict]:
    """Cross-check a candidate's primer sequences against KNOWN_KITS.

    A kit primer counts as 'found' when its sequence (forward or revcomp) is
    present among the candidate's primer sequences (exact match). Returns every
    kit with >=1 primer found, best similarity first. similarity == 1.0 means
    all of that kit's primers were found.
    """
    cand = {s.upper() for s in primers.values()}
    cand_rc = {revcomp(s) for s in cand}
    matches = []
    for kit_id, kit in KNOWN_KITS.items():
        found = [pname for pname, pseq in kit["primers"].items()
                 if pseq.upper() in cand or pseq.upper() in cand_rc]
        if found:
            total = len(kit["primers"])
            matches.append({
                "kit_id": kit_id,
                "name": kit["name"],
                "similarity": len(found) / total,
                "found": found,
                "total": total,
                "orientation": kit.get("orientation"),
                "note": kit.get("note"),
            })
    matches.sort(key=lambda m: -m["similarity"])
    return matches


# ---------------------------------------------------------------------------
# Detection entry point
# ---------------------------------------------------------------------------

def detect(fastq: Path, candidates: list[Path], sample_n: int = 20000,
           max_edit: int = 4) -> dict:
    """Scan `fastq` against every candidate primer FASTA; return a report dict.

    Selection: highest full-primer-pair hit rate, tie-broken by the highest
    weakest per-primer rate. The winner is then cross-checked against
    KNOWN_KITS. `known_kit` is set only for a perfect (all-primer) match.
    """
    if edlib is None:
        raise RuntimeError(
            "edlib is required for primer detection (pixi install provides "
            "it via pychopper)")
    candidates = [Path(c) for c in candidates]
    if not candidates:
        raise ValueError("no candidate primer FASTAs given")

    reads = sample_reads(fastq, sample_n)
    cand_reports: dict[str, dict] = {}
    for cand in candidates:
        primers = read_fasta(cand)
        if not primers:
            continue
        cand_reports[str(cand)] = {
            "primers": list(primers),
            **score_candidate(reads, primers, max_edit),
        }
    if not cand_reports:
        raise ValueError("no candidate FASTA contained any primers")

    def rank(item):
        rep = item[1]
        weakest = min(rep["per_primer_hit"].values()) \
            if rep["per_primer_hit"] else 0.0
        return (rep["full_set_rate"], weakest)

    selected, selected_rep = max(cand_reports.items(), key=rank)
    selected_primers = read_fasta(Path(selected))
    kit_matches = match_known_kits(selected_primers)
    perfect = [m for m in kit_matches if m["similarity"] == 1.0]
    return {
        "fastq": str(fastq),
        "sample_reads": len(reads),
        "max_edit": max_edit,
        "candidates": cand_reports,
        "selected": selected,
        "selected_primers": list(selected_primers),
        "full_set_rate": selected_rep["full_set_rate"],
        "per_primer_hit": selected_rep["per_primer_hit"],
        "known_kit": perfect[0] if perfect else None,
        "known_kit_matches": kit_matches,
    }


def format_report(report: dict) -> str:
    """Human-readable summary of a detect() report (for stdout + the log)."""
    lines = [
        "Primer detection",
        f"  reads scanned : {report['sample_reads']} "
        f"from {Path(report['fastq']).name}",
        f"  edlib max edit: {report['max_edit']}",
        f"  candidates    : {len(report['candidates'])}",
    ]
    ranked = sorted(report["candidates"].items(),
                    key=lambda kv: -kv[1]["full_set_rate"])
    for path, rep in ranked:
        star = "  <- selected" if path == report["selected"] else ""
        rates = ", ".join(f"{nm} {r:.1%}"
                          for nm, r in rep["per_primer_hit"].items())
        lines.append(f"    {Path(path).name}: full pair {rep['full_set_rate']:.1%}"
                     f" [{rates}]{star}")
    lines.append(
        f"  chosen primers: {', '.join(report['selected_primers'])} "
        f"({Path(report['selected']).name})")
    kit = report.get("known_kit")
    if kit:
        lines.append(f"  known kit     : {kit['name']} "
                     f"-- all {kit['total']} primers match (high confidence)")
    else:
        partial = report.get("known_kit_matches") or []
        if partial:
            b = partial[0]
            lines.append(f"  known kit     : PARTIAL {b['name']} "
                         f"({len(b['found'])}/{b['total']} primers match)")
        else:
            lines.append("  known kit     : none -- custom/unlisted primers "
                         "(confirmed present in reads, but no kit match)")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Candidate collection + CLI
# ---------------------------------------------------------------------------

def collect_candidates(patterns: list[str] | None) -> list[Path]:
    """Expand files / globs / directories (each contributing *.fas|*.fasta)
    into a de-duplicated, order-preserving candidate list. Defaults to the
    repo's input/ directory."""
    if not patterns:
        patterns = [str(REPO / "input")]
    out: list[Path] = []
    seen: set[str] = set()
    for pat in patterns:
        p = Path(pat)
        if p.is_dir():
            found = sorted(list(p.glob("*.fas")) + list(p.glob("*.fasta")))
        elif any(ch in pat for ch in "*?["):
            found = [Path(g) for g in sorted(glob.glob(pat))]
        elif p.exists():
            found = [p]
        else:
            found = []
        for f in found:
            key = str(f.resolve())
            if key not in seen:
                seen.add(key)
                out.append(f)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq", required=True,
                    help="FASTQ to scan (the enriched library)")
    ap.add_argument("--candidates", action="append", default=None,
                    help="primer FASTA file, glob, or directory (repeatable; "
                         "default: repo input/)")
    ap.add_argument("--sample-reads", type=int, default=20000,
                    help="reads to sample from the head of --fastq "
                         "(default: 20000)")
    ap.add_argument("--max-edit", type=int, default=4,
                    help="edlib max edit distance per primer, forward or "
                         "reverse-complement (default: 4)")
    ap.add_argument("--json", metavar="PATH",
                    help="also write the report as JSON to PATH")
    args = ap.parse_args(argv)

    cands = collect_candidates(args.candidates)
    if not cands:
        print("no candidate primer FASTAs found", file=sys.stderr)
        return 1
    report = detect(Path(args.fastq), cands, args.sample_reads, args.max_edit)
    print(format_report(report))
    if args.json:
        Path(args.json).write_text(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())