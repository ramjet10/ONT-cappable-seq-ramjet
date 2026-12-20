#!/usr/bin/env python3
"""
ONT cappable-seq: genome annotation (stage 6) -- standalone, flag-driven.

Turns the called transcript boundaries into an annotated genome ready for NCBI
submission. Consumes the reference GenBank flatfile plus the TSS / TTS /
transcript tables written by call_tss.py, call_tts.py and transcripts.py, and
emits the submission artifact set:

  python annotate.py --sample R7A --id R7A

Method
------
The transcripts table is the single source of transcript truth: every row is
one annotated transcript candidate with its weight of evidence already joined
in (TSS enrichment ratio + label, TTS drop + status, RPM and competition rank
for both ends, one-end and spanning-read counts). This tool adds NO new
calling logic -- it only maps those rows onto genome features.

Transcript representation (one transcript per TSS):
  * observed rows are grouped by their TSS. The terminator with the most
    spanning reads is the transcript's "top hit" and becomes its 3' end; the
    transcript is annotated from the TSS to that terminator.
  * the remaining (non-top-hit) observed terminators for the same TSS are
    alternative termination sites: each is annotated as its own NCBI-standard
    regulatory feature (/regulatory_class="terminator") whose name carries the
    evidence values (drop, spanning reads, RPM, rank) so neighbouring and
    distant TSSs stay directly comparable in the browser.
  * tss_only rows (TSS with no observed terminator) become predicted-length
    transcripts (--predicted-length, default 1000 bp) clearly marked as
    predicted; a missing 3' end is NOT evidence against the transcript.
  * tts_only rows (terminator with no TSS partner) become terminator
    annotations. Nothing is dropped by default; --only-observed restricts the
    output to fully-linked transcripts.

Transcript feature key (coding vs non-coding): a transcript that overlaps a
protein-coding sequence (CDS) on the SAME strand contains coding sequence and
is annotated as an mRNA; transcripts with no coding overlap are annotated as
ncRNA. No gene wrapper is added (many of these RNAs are non-coding). Override
the split with --coding-key / --noncoding-key, or pin every transcript to one
key with --tx-key.

Transcript-noise reduction (annotation layer only): overlapping mRNA/ncRNA
predictions pile up where several TSSs share a terminator or transcripts
overlap the same CDS. Four non-arbitrary rules suppress the redundancy
without destroying evidence -- the evidence CSVs stay exhaustive, and
--keep-all-transcripts restores the full view:
  * Rule A (re-key): a transcript that overlaps a same-strand CDS but contains
    NONE of its start codons cannot be that CDS's mRNA (its TSS sits inside
    the CDS, past the ATG). It is re-keyed mRNA -> ncRNA with an explanatory
    note -- not deleted, so strong signals stay visible.
  * Rule B (collapse): transcripts sharing a (chromosome, strand, TTS) or a
    fully-covered CDS are redundant. One representative per cluster is kept --
    a start-codon-containing transcript first, then the strongest TSS abundance
    (rpm), then the 5'-most TSS, then the most spanning reads -- and the rest
    are dropped from the annotation.
  * Lever 1 (flag): survivors whose TSS is not enriched (ratio < 1) carry a
    FLAG note; they are kept because the ratio depends on control-library
    normalization, which may not transfer across libraries.
  * Lever 2 (drop): --min-tx-5p drops the weakest predicted (tss_only)
    transcripts by 5'-end read count (default 0 = disabled, so weak regions
    keep their predictions).

TSS / TTS site annotations: in addition to the transcript spans, every unique
TSS and every unique TTS gets its own standalone site feature (default key
'misc_feature', --site-key). A TSS site spans the measured 5' confidence window
from clustering (tight 1-2 bp up to the --site-window cap) so its precision is
visible; a TTS site uses a centred --site-window display box. Each site feature
is NAMED with its evidence statistics so sites can be ranked by likelihood,
relative expression and start precision without opening the /note:
  TSS: tss_<pos>_<evidence>_ratio<ratio>_abund<abundance>_rank<rank>[_<precision>_win<w>]
  TTS: tts_<pos>_<status>_drop<drop>_abund<abundance>_rank<rank>
Likelihood = TSS evidence/ratio or TTS status/drop; relative expression =
abundance + global rank; precision = tight/moderate/diffuse confidence-window
width. These sit ALONGSIDE the transcript/terminator
features (which are kept), so a browser can filter by feature type.

Feature order: the annotated record keeps every pre-existing feature and
interleaves the new ones by genomic position (source first), not appended at
the end.

Spanning reads only ever ADD evidence. Coordinates: pipeline positions are
0-based BED decision points; GenBank/GFF features are 1-based inclusive, so a
plus-strand transcript spanning [tss, tts) is written (tss+1)..(tts) and a
minus-strand transcript spanning [tts, tss) is written complement(tts+1)..(tss).

Outputs (results/annotation/<sample>/<ident>/):
  * <sample>_annotated.gb        -- reference GenBank + new mRNA/ncRNA / regulatory
                                    / misc_feature (TSS/TTS site) features
                                    (all pre-existing features kept)
  * <sample>_annotation.gff      -- combined GFF3: official RefSeq track
                                    (source=RefSeq) + predictions (source=
                                    cappable-seq), two toggleable IGV tracks
  * <sample>_genome.fna          -- genome FASTA for submission
  * <sample>.tbl                 -- table2asn feature table (best effort)
  * <sample>_submission_notes.txt-- what was added, evidence summary, NCBI
                                    submission checklist

The tool is a pure consumer of existing outputs and keeps no resume state.
"""

from __future__ import annotations

import argparse
import csv
import glob
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from Bio import SeqIO  # noqa: E402
from Bio.SeqFeature import (CompoundLocation,  # noqa: E402
                            FeatureLocation, SeqFeature)
from paths import (annotation_dir as _ann_dir,  # noqa: E402
                   tss_dir as _tss_dir, tts_dir as _tts_dir,
                   tx_dir as _tx_dir)

# --- feature keys / naming defaults (see README "Genome annotation") --------
CODING_KEY = "mRNA"              # transcript overlapping a same-strand CDS
NONCODING_KEY = "ncRNA"          # transcript with no coding overlap
TX_KEY = None                    # --tx-key: pin ALL transcripts to one key
TERM_KEY = "regulatory"          # terminators: regulatory + class=terminator
TERM_CLASS = "terminator"        # /regulatory_class value
PRED_SOURCE = "cappable-seq"     # GFF source column for predicted features
REF_SOURCE = "RefSeq"            # GFF source for the reference track
DEFAULT_PRED_LEN = 1000          # bp, tss_only predicted 3' extent
DEFAULT_TERM_WINDOW = 25         # bp display window for terminator features
SITE_KEY = "misc_feature"        # TSS/TTS site annotations (--site-key)
DEFAULT_SITE_WINDOW = 25         # bp display window for TSS/TTS site features


# --- coordinate helpers -----------------------------------------------------
# Pipeline positions are 0-based BED decision points. A plus-strand transcript
# spans [tss, tts) (tss < tts); a minus-strand transcript spans [tts, tss)
# (tts < tss). BioPython FeatureLocation also takes 0-based half-open coords
# and writes complement(...) automatically for strand=-1.

def tx_location(tss: int, tts: int, strand: str) -> FeatureLocation:
    """0-based half-open FeatureLocation for a TSS->TTS transcript span."""
    if strand == "plus":
        return FeatureLocation(min(tss, tts), max(tss, tts), strand=1)
    return FeatureLocation(min(tss, tts), max(tss, tts), strand=-1)


def term_location(tts: int, strand: str, window: int, genome_len: int):
    """0-based half-open FeatureLocation for a terminator display window.

    The window is centred on the TTS decision point and clamped to the
    molecule; it is a browser display convenience, not a measured extent.
    """
    half = window // 2
    start = max(0, min(tts - half, genome_len - window))
    strand_i = 1 if strand == "plus" else -1
    return FeatureLocation(start, start + window, strand=strand_i)


def clamp_span(start: int, end: int, genome_len: int):
    return max(0, start), max(0, min(end, genome_len))


# --- evidence tables (optional enrichment) ---------------------------------

def load_csv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def index_by_pos(rows: list[dict]) -> dict:
    """{(chr, strand, position:int): row}; first row wins on duplicates."""
    out: dict = {}
    for r in rows:
        try:
            pos = int(float(r["position"]))
        except (KeyError, ValueError):
            continue
        out.setdefault((r.get("chr"), r.get("strand"), pos), r)
    return out


def fnum(row: dict, key: str, fmt: str = "%g") -> str:
    """Format an optional numeric evidence column, '' when absent."""
    v = (row or {}).get(key, "")
    if v in (None, "", "NA"):
        return ""
    try:
        return fmt % float(v)
    except ValueError:
        return str(v)


def _int_or_zero(v) -> int:
    """int(float(v)) with a 0 fallback for missing/NA values."""
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return 0


def _fnum_or_none(v):
    """float(v) or None for missing/NA values."""
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# --- GFF3 attribute escaping ------------------------------------------------

_GFF_ESCAPES = {"%": "%25", ";": "%3B", "=": "%3D", ",": "%2C",
                "&": "%26", " ": "%20", "\t": "%09"}


def gff_escape(value: str) -> str:
    """Percent-encode GFF3 attribute-value delimiters (order matters: % first)."""
    out = []
    for ch in value:
        out.append(_GFF_ESCAPES.get(ch, ch))
    return "".join(out)


# --- prediction building ----------------------------------------------------

def _tx_note(r: dict, tss_ev: dict, linkage: str) -> str:
    """Human-readable /note for a transcript feature (GenBank, quoted)."""
    tss = tss_ev.get((r["chr"], r["strand"], int(float(r["tss"])))) if tss_ev else None
    parts = [f"cappable-seq transcript (linkage={linkage})"]
    if r["linkage"] == "observed":
        parts.append(f"spanning_reads={r['spanning_reads']}")
        if r.get("rank"):
            parts.append(f"tx_rank={r['rank']}")
    else:
        parts.append("3' end not observed; predicted extent")
        parts.append(f"5prime_reads={r.get('tss_5prime_reads', '')}")
    # TSS weight of evidence
    tss_bits = [f"TSS={r['tss']}"]
    if r.get("tss_evidence"):
        tss_bits.append(f"evidence={r['tss_evidence']}")
    if r.get("tss_ratio"):
        tss_bits.append(f"ratio={fnum(r, 'tss_ratio')}")
    if tss_ev and tss:
        ab = fnum(tss, "abundance_rel")
        if ab:
            tss_bits.append(f"abundance={ab}")
    if r.get("tss_rank"):
        tss_bits.append(f"tss_rank={r['tss_rank']}")
    parts.append("; ".join(tss_bits))
    # TTS weight of evidence (observed transcripts only)
    if r["linkage"] == "observed" and r.get("tts"):
        tts_bits = [f"TTS={r['tts']}"]
        if r.get("tts_status"):
            tts_bits.append(f"status={r['tts_status']}")
        if r.get("tts_drop"):
            tts_bits.append(f"drop={fnum(r, 'tts_drop')}")
        if r.get("tts_rpm_enriched"):
            tts_bits.append(f"rpm={fnum(r, 'tts_rpm_enriched')}")
        if r.get("tts_rank"):
            tts_bits.append(f"tts_rank={r['tts_rank']}")
        parts.append("; ".join(tts_bits))
    parts.append("inference=ONT cappable-seq TSS/TTS mapping")
    return "; ".join(parts)


def _term_note(r: dict, kind: str, tts_ev: dict = None) -> str:
    """/note for a terminator feature. kind: alt | no_tss."""
    label = ("alternative terminator (non-top-hit for a linked TSS)"
             if kind == "alt" else
             "terminator (no linked TSS)")
    parts = [f"cappable-seq {label}"]
    if r.get("spanning_reads") and r["spanning_reads"] != "0":
        parts.append(f"spanning_reads={r['spanning_reads']}")
    if r.get("tts_3prime_reads"):
        parts.append(f"3prime_reads={r['tts_3prime_reads']}")
    if r.get("tts_drop"):
        parts.append(f"drop={fnum(r, 'tts_drop')}")
    if r.get("tts_status"):
        parts.append(f"status={r['tts_status']}")
    if r.get("tts_rpm_enriched"):
        parts.append(f"rpm={fnum(r, 'tts_rpm_enriched')}")
    if r.get("tts_rank"):
        parts.append(f"tts_rank={r['tts_rank']}")
    if tts_ev and r.get("tts"):
        trow = tts_ev.get((r["chr"], r["strand"], int(float(r["tts"]))))
        ab = fnum(trow, "abundance_rel")
        if ab:
            parts.append(f"abundance={ab}")
    parts.append("inference=ONT cappable-seq TSS/TTS mapping")
    return "; ".join(parts)


def build_predictions(rows: list[dict], tss_ev: dict, tts_ev: dict, args,
                      genome_len: int):
    """Map transcript-table rows onto genome-feature prediction dicts.

    Returns a list of dicts with keys: kind (tx|term), chr, strand, loc
    (FeatureLocation), start_0, end_0, note, name, is_term, linkage.
    """
    preds: list[dict] = []
    seen_term: set = set()          # dedup terminators by (chr, strand, pos)

    def add_term(r: dict, kind: str):
        strand = r["strand"]
        pos = int(float(r["tts"]))
        key = (r["chr"], strand, pos)
        if key in seen_term:
            return
        seen_term.add(key)
        loc = term_location(pos, strand, args.term_window, genome_len)
        drop = fnum(r, "tts_drop") or "NA"
        span = r.get("spanning_reads") or r.get("tts_3prime_reads") or "0"
        preds.append({
            "kind": "term", "chr": r["chr"], "strand": strand, "loc": loc,
            "start_0": loc.start, "end_0": loc.end,
            "note": _term_note(r, kind, tts_ev),
            "name": f"term_{pos}_drop{drop}_span{span}",
            "is_term": True, "linkage": r["linkage"],
        })

    # group observed rows by TSS -> one transcript per TSS
    if args.only_observed:
        rows = [r for r in rows if r["linkage"] == "observed"]
    by_tss: dict = defaultdict(list)
    for r in rows:
        if r["linkage"] == "observed" and r.get("tss") and r.get("tts"):
            by_tss[(r["chr"], r["strand"], int(float(r["tss"])))] .append(r)

    for (chrom, strand, tss), grp in by_tss.items():
        # top hit = most spanning reads; tie -> smaller TTS (deterministic)
        grp.sort(key=lambda r: (-int(r["spanning_reads"]), int(float(r["tts"]))))
        top = grp[0]
        t1, t2 = int(float(top["tss"])), int(float(top["tts"]))
        s0, e0 = clamp_span(min(t1, t2), max(t1, t2), genome_len)
        loc = FeatureLocation(s0, e0, strand=1 if strand == "plus" else -1)
        preds.append({
            "kind": "tx", "chr": chrom, "strand": strand, "loc": loc,
            "start_0": s0, "end_0": e0,
            "note": _tx_note(top, tss_ev, "observed"),
            "name": f"tx_{tss}_span{top['spanning_reads']}",
            "is_term": False, "linkage": "observed",
            # fields consumed by apply_noise_reduction (annotation layer only)
            "tss": t1, "tts": t2,
            "span": _int_or_zero(top.get("spanning_reads")),
            "five_prime": _int_or_zero(top.get("tss_5prime_reads")),
            "tss_rpm": _fnum_or_none(top.get("tss_rpm_enriched")),
            "tss_evidence": top.get("tss_evidence", ""),
        })
        for r in grp[1:]:                  # non-top-hit terminators
            add_term(r, "alt")

    # tss_only -> predicted-length transcripts; tts_only -> terminators
    for r in rows:
        link = r["linkage"]
        if link == "tss_only":
            strand = r["strand"]
            tss = int(float(r["tss"]))
            if strand == "plus":
                s0, e0 = clamp_span(tss, tss + args.predicted_length, genome_len)
            else:
                s0, e0 = clamp_span(tss - args.predicted_length, tss, genome_len)
            loc = FeatureLocation(s0, e0, strand=1 if strand == "plus" else -1)
            preds.append({
                "kind": "tx", "chr": r["chr"], "strand": strand, "loc": loc,
                "start_0": s0, "end_0": e0,
                "note": _tx_note(r, tss_ev, "tss_only"),
                "name": f"tx_{tss}_predicted",
                "is_term": False, "linkage": "tss_only",
                # fields consumed by apply_noise_reduction (annotation layer only)
                "tss": tss, "tts": None,
                "span": 0,
                "five_prime": _int_or_zero(r.get("tss_5prime_reads")),
                "tss_rpm": _fnum_or_none(r.get("tss_rpm_enriched")),
                "tss_evidence": r.get("tss_evidence", ""),
            })
        elif link == "tts_only":
            add_term(r, "no_tss")

    # deterministic order: genomic position, then kind, then name
    preds.sort(key=lambda p: (p["chr"], p["strand"], p["start_0"], p["end_0"],
                              p["kind"], p["name"]))
    return preds


def assign_locus_tags(preds: list[dict], prefix: str, sample: str) -> None:
    """Give every prediction a unique locus_tag in genomic order (in place)."""
    for i, p in enumerate(preds, 1):
        p["locus_tag"] = f"{prefix}_{sample}_{i:05d}"


# --- coding / non-coding classification ------------------------------------
# A transcript that overlaps a protein-coding sequence on the SAME strand
# contains coding sequence and is annotated as an mRNA; the rest are ncRNA.
# (Opposite-strand overlap is antisense, not "containing" the CDS.)

def _loc_bounds(loc):
    """(start, end) 0-based for a location, including compound (join) ones."""
    try:
        return int(loc.start), int(loc.end)
    except (AttributeError, TypeError, ValueError):
        parts = list(loc.parts)
        return (min(int(p.start) for p in parts),
                max(int(p.end) for p in parts))


def collect_cds_intervals(rec) -> dict:
    """{strand(+/-1): [(start, end), ...]} of CDS features, 0-based."""
    cds: dict = {1: [], -1: []}
    for f in rec.features:
        if f.type != "CDS":
            continue
        s, e = _loc_bounds(f.location)
        strand = f.location.strand
        if strand == 1:
            cds[1].append((s, e))
        elif strand == -1:
            cds[-1].append((s, e))
    return cds


def overlaps_cds(start: int, end: int, strand: int, cds: dict) -> bool:
    """True if [start, end) 0-based overlaps any same-strand CDS by >=1 bp."""
    for cs, ce in cds.get(strand, ()):
        if cs < end and start < ce:
            return True
    return False


def classify_transcripts(preds: list[dict], cds: dict,
                         coding_key: str = "mRNA",
                         noncoding_key: str = "ncRNA",
                         force_key: str = None,
                         site_key: str = SITE_KEY) -> None:
    """Set p["type"] (and p["coding"]) for every prediction (in place).

    force_key (e.g. --tx-key) pins every transcript to one key and disables
    the coding/non-coding split. TSS/TTS site features get site_key.
    """
    for p in preds:
        if p["kind"] in ("tss_site", "tts_site"):
            p["type"] = site_key
            p["coding"] = None
        elif p["is_term"]:
            p["type"] = TERM_KEY
            p["coding"] = None
        elif force_key:
            p["type"] = force_key
            p["coding"] = None
        else:
            ov = overlaps_cds(p["start_0"], p["end_0"], p["loc"].strand, cds)
            p["coding"] = ov
            p["type"] = coding_key if ov else noncoding_key


# --- transcript-noise reduction (annotation layer only) --------------------
# Overlapping mRNA/ncRNA predictions pile up where several TSSs share a
# terminator or one CDS. These rules reduce the ANNOTATION (what IGV shows);
# the upstream evidence CSVs stay exhaustive, so nothing is ever destroyed and
# --keep-all-transcripts restores the unfiltered view.
#
#   Rule A (re-key)   : a transcript that overlaps a same-strand CDS but
#                       contains NONE of its start codons cannot be that CDS's
#                       mRNA -> re-key mRNA->ncRNA + note (kept, not dropped).
#   Rule B (collapse) : transcripts sharing a (chr, strand, TTS) or a
#                       fully-covered CDS are redundant. Keep one representative
#                       -- a start-codon-containing transcript first, then the
#                       strongest TSS abundance (rpm), 5'-most TSS, most
#                       spanning reads -- and drop the rest from the annotation.
#   Lever 1 (flag)    : survivors whose TSS is not_enriched (ratio < 1) get a
#                       background flag (kept: ratio depends on control-library
#                       normalization, which may not transfer across libraries).
#   Lever 2 (drop)    : tss_only transcripts with fewer than --min-tx-5p 5'-end
#                       reads are dropped (0 = disabled; protects weak regions).

def _overlapping_cds(start: int, end: int, strand: int, cds: dict) -> list:
    """Same-strand CDS intervals (cs, ce) overlapping [start, end) by >=1 bp."""
    return [(cs, ce) for cs, ce in cds.get(strand, ())
            if cs < end and start < ce]


def _contains_cds_start(start: int, end: int, strand: int, ov: list) -> bool:
    """True if [start, end) contains the start codon of any CDS in ov.

    Plus strand: the ATG is at the CDS start (cs), so the transcript must begin
    at/above it (start <= cs). Minus strand: the ATG is at the CDS end (ce-1),
    so the transcript must end at/below it (end >= ce).
    """
    for cs, ce in ov:
        if strand == 1:
            if start <= cs:
                return True
        else:
            if end >= ce:
                return True
    return False


def apply_noise_reduction(preds: list, tss_ev: dict, cds: dict, args) -> dict:
    """Apply the transcript-noise rules in place; return a stats dict.

    Mutates p["type"]/p["note"] (Rule A, Lever 1) and sets p["dropped"]
    (Rule B, Lever 2). Only transcripts (kind == "tx") are touched; terminators
    and TSS/TTS site features are always preserved.
    """
    stats = defaultdict(int)
    if getattr(args, "keep_all", False):
        return stats
    tx = [p for p in preds if p["kind"] == "tx"]

    # --- per-transcript geometry + evidence (for all rules) ---------------
    for p in tx:
        istrand = p["loc"].strand                     # +1 / -1
        ov = _overlapping_cds(p["start_0"], p["end_0"], istrand, cds)
        p["_ov_cds"] = ov
        p["_has_atg"] = _contains_cds_start(p["start_0"], p["end_0"],
                                            istrand, ov)
        # TSS abundance: prefer the row-joined rpm, fall back to the evidence
        # table (keyed by chr/strand/TSS position).
        rpm = p.get("tss_rpm")
        if rpm is None and p.get("tss") is not None and tss_ev:
            ev_row = tss_ev.get((p["chr"], p["strand"], p["tss"])) or {}
            rpm = _fnum_or_none(ev_row.get("rpm_enriched"))
        p["_rpm"] = rpm
        ev = p.get("tss_evidence", "")
        if not ev and p.get("tss") is not None and tss_ev:
            ev = (tss_ev.get((p["chr"], p["strand"], p["tss"])) or {}).get(
                "evidence", "")
        p["_ev"] = ev

    # --- Rule A: re-key mRNAs that contain no CDS start codon --------------
    if not args.tx_key:
        for p in tx:
            if (p["type"] == args.coding_key and p["_ov_cds"]
                    and not p["_has_atg"]):
                p["type"] = args.noncoding_key
                p["note"] += ("; TSS inside overlapping CDS but no start codon "
                              "contained; truncated/alt-TSS candidate, not that "
                              "CDS's mRNA")
                stats["rule_a_rekeyed"] += 1

    # --- Rule B: collapse redundant transcripts (shared TTS / shared CDS) --
    # Union-find over transcript indices: same (chr, strand, TTS) or same
    # fully-covered CDS links two transcripts.
    parent = list(range(len(tx)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    tts_groups: dict = defaultdict(list)
    fullcds_groups: dict = defaultdict(list)
    for i, p in enumerate(tx):
        if p.get("tts") is not None:
            tts_groups[(p["chr"], p["strand"], p["tts"])].append(i)
        for cs, ce in p["_ov_cds"]:
            if p["start_0"] <= cs and p["end_0"] >= ce:   # fully covers CDS
                fullcds_groups[(p["chr"], p["loc"].strand, cs, ce)].append(i)
    for groups in (tts_groups, fullcds_groups):
        for grp in groups.values():
            for q in grp[1:]:
                union(grp[0], q)

    clusters: dict = defaultdict(list)
    for i, p in enumerate(tx):
        clusters[find(i)].append(p)

    def rep_key(p):
        # 5'-most TSS sorts first: plus -> lower coord, minus -> higher.
        five_prime_pos = (p["tss"] if p["strand"] == "plus" else -p["tss"])
        rpm = p["_rpm"] if p["_rpm"] is not None else -1.0
        return (0 if p["_has_atg"] else 1,     # valid mRNA preferred
                -rpm,                          # strongest TSS abundance
                five_prime_pos,               # then 5'-most TSS
                -p.get("span", 0))            # then most spanning reads

    for members in clusters.values():
        if len(members) < 2:
            continue
        stats["rule_b_clusters"] += 1
        members.sort(key=rep_key)
        for p in members[1:]:
            p["dropped"] = True
            stats["rule_b_dropped"] += 1

    # --- Lever 1: flag not_enriched survivors (kept) ------------------------
    for p in tx:
        if p.get("dropped"):
            continue
        if p.get("_ev") == "not_enriched":
            p["note"] += "; FLAG=not_enriched(ratio<1; background)"
            stats["lever1_flagged"] += 1

    # --- Lever 2: drop weak tss_only predictions (--min-tx-5p) -------------
    min_5p = getattr(args, "min_tx_5p", 0) or 0
    if min_5p > 0:
        for p in tx:
            if p.get("dropped"):
                continue
            if (p["linkage"] == "tss_only"
                    and p.get("five_prime", 0) < min_5p):
                p["dropped"] = True
                stats["lever2_dropped"] += 1

    return stats


# --- TSS / TTS site annotations --------------------------------------------
# Standalone site features (misc_feature) for every unique TSS and TTS, named
# with their evidence statistics so sites can be ranked by likelihood (TSS
# evidence/ratio, TTS status/drop) and relative expression (abundance, rank).

def _fmt(v, fmt: str = "%g") -> str:
    """Format an optional numeric for a feature name; 'NA' when absent."""
    if v is None or v == "" or v == "NA":
        return "NA"
    try:
        return fmt % float(v)
    except (TypeError, ValueError):
        return str(v)


def _pick(ev: dict, r: dict, ev_key: str, r_key: str):
    """First present value from the evidence row, else the transcripts row."""
    if ev:
        v = ev.get(ev_key)
        if v not in (None, "", "NA"):
            return v
    return r.get(r_key, "")


def _tss_stats(r: dict, ev: dict) -> dict:
    ev = ev or {}
    return {
        "evidence": _pick(ev, r, "evidence", "tss_evidence") or "NA",
        "ratio": _fmt(_pick(ev, r, "ratio", "tss_ratio")),
        "abundance": _fmt(ev.get("abundance_rel")),
        "rank": _fmt(_pick(ev, r, "rank", "tss_rank"), "%d"),
        "rpm": _fmt(_pick(ev, r, "rpm_enriched", "tss_rpm_enriched")),
    }


def _tts_stats(r: dict, ev: dict) -> dict:
    ev = ev or {}
    return {
        "status": _pick(ev, r, "status", "tts_status") or "NA",
        "drop": _fmt(_pick(ev, r, "drop", "tts_drop")),
        "abundance": _fmt(ev.get("abundance_rel")),
        "rank": _fmt(_pick(ev, r, "rank", "tts_rank"), "%d"),
        "rpm": _fmt(_pick(ev, r, "rpm_enriched", "tts_rpm_enriched")),
    }


def _precision_grade(width: int) -> str:
    """Precision tier for a TSS confidence-window width (bp).

    tight = the 5' start is localized to 1-2 bp; moderate = a few bp of
    spread; diffuse = a broad start region (up to the clustering --max-window
    cap). Derived from the measured start-concentration width, not the display
    window, so it reflects how precisely the TSS was called.
    """
    if width <= 2:
        return "tight"
    if width <= 8:
        return "moderate"
    return "diffuse"


def _tss_site_window(ev, pos: int, strand: str, site_window: int,
                     genome_len: int):
    """(FeatureLocation, width, grade) for a TSS site feature.

    Uses the evidence row's measured confidence window (win_start/win_end,
    0-based half-open, from scripts/cluster_peaks.py) when present, so the
    feature spans the region the 5' starts actually concentrate in rather than
    a fixed box. The window is trimmed to the --site-window ceiling from its 5'
    end (keeping the TSS position inside) and clamped to the molecule. With no
    measured window the legacy centred --site-window box is used and grade is
    'NA' (no precision claim).
    """
    ws = we = None
    if ev:
        try:
            ws = int(float(ev.get("win_start")))
            we = int(float(ev.get("win_end")))
        except (TypeError, ValueError):
            ws = we = None
    strand_i = 1 if strand == "plus" else -1
    if ws is None or we is None or we <= ws:
        loc = term_location(pos, strand, site_window, genome_len)
        return loc, site_window, "NA"
    # precision reflects the measured start-concentration width, before any
    # display trim, so the grade is a property of the call, not of --site-window
    width = we - ws
    grade = _precision_grade(width)
    # trim to the display ceiling from the 5' (TSS) end so the position stays
    # inside, then clamp to the molecule
    if width > site_window:
        if strand == "plus":
            we = ws + site_window
        else:
            ws = we - site_window
    start = max(0, ws)
    end = min(we, genome_len)
    return FeatureLocation(start, end, strand=strand_i), width, grade


def build_site_predictions(rows: list[dict], tss_ev: dict, tts_ev: dict,
                           args, genome_len: int):
    """One misc_feature per unique TSS and TTS, named with its statistics.

    Sites are deduplicated by (chr, strand, position); the first row that
    references a site supplies its transcripts-table fallback statistics (the
    evidence tables are the primary source and are position-keyed).
    """
    if args.only_observed:
        rows = [r for r in rows if r["linkage"] == "observed"]
    preds: list[dict] = []
    seen_tss: set = set()
    seen_tts: set = set()
    for r in rows:
        chrom, strand = r["chr"], r["strand"]
        if r.get("tss"):
            pos = int(float(r["tss"]))
            key = (chrom, strand, pos)
            if key not in seen_tss:
                seen_tss.add(key)
                ev = (tss_ev or {}).get(key)
                loc, win_width, grade = _tss_site_window(
                    ev, pos, strand, args.site_window, genome_len)
                s = _tss_stats(r, ev)
                # precision grade + measured window width in the name only when
                # a window was actually measured (keeps no-window names stable)
                win_token = f"_{grade}_win{win_width}" if grade != "NA" else ""
                note_bits = [
                    f"cappable-seq transcription start site (TSS={pos})",
                    f"evidence={s['evidence']}", f"ratio={s['ratio']}",
                    f"abundance={s['abundance']}", f"rank={s['rank']}",
                    f"rpm={s['rpm']}",
                ]
                if grade != "NA":
                    note_bits.append(f"precision={grade}")
                    note_bits.append(
                        f"confidence_window={loc.start}-{loc.end} "
                        f"(0-based, {win_width} bp)")
                note_bits.append("inference=ONT cappable-seq TSS/TTS mapping")
                preds.append({
                    "kind": "tss_site", "chr": chrom, "strand": strand,
                    "loc": loc, "start_0": loc.start, "end_0": loc.end,
                    "name": (f"tss_{pos}_{s['evidence']}_ratio{s['ratio']}"
                             f"_abund{s['abundance']}_rank{s['rank']}"
                             f"{win_token}"),
                    "note": "; ".join(note_bits),
                    "is_term": False, "linkage": r.get("linkage", ""),
                })
        if r.get("tts"):
            pos = int(float(r["tts"]))
            key = (chrom, strand, pos)
            if key not in seen_tts:
                seen_tts.add(key)
                ev = (tts_ev or {}).get(key)
                loc = term_location(pos, strand, args.site_window, genome_len)
                s = _tts_stats(r, ev)
                preds.append({
                    "kind": "tts_site", "chr": chrom, "strand": strand,
                    "loc": loc, "start_0": loc.start, "end_0": loc.end,
                    "name": (f"tts_{pos}_{s['status']}_drop{s['drop']}"
                             f"_abund{s['abundance']}_rank{s['rank']}"),
                    "note": ("; ".join([
                        f"cappable-seq transcription terminator site (TTS={pos})",
                        f"status={s['status']}", f"drop={s['drop']}",
                        f"abundance={s['abundance']}", f"rank={s['rank']}",
                        f"rpm={s['rpm']}",
                        "inference=ONT cappable-seq TSS/TTS mapping"])),
                    "is_term": False, "linkage": r.get("linkage", ""),
                })
    preds.sort(key=lambda p: (p["chr"], p["strand"], p["start_0"], p["end_0"],
                              p["kind"], p["name"]))
    return preds


# --- output writers ---------------------------------------------------------

def add_features_to_record(rec, preds: list[dict]) -> None:
    """Attach the predicted features to the GenBank record (in place).

    Each prediction must already carry p["type"] (see classify_transcripts).
    """
    for p in preds:
        feat = SeqFeature(p["loc"], type=p["type"], qualifiers={
            "locus_tag": [p["locus_tag"]],
            "note": [p["note"]],
        })
        if p["is_term"]:
            feat.qualifiers["regulatory_class"] = [TERM_CLASS]
        rec.features.append(feat)


def sort_features_by_position(rec) -> None:
    """Reorder rec.features by genomic position (source stays first).

    Stable sort: features sharing a start keep their relative order, so the
    reference record's existing conventions are preserved and the newly
    appended predictions are interleaved in location order.
    """
    source = [f for f in rec.features if f.type == "source"]
    rest = [f for f in rec.features if f.type != "source"]
    rest.sort(key=lambda f: _loc_bounds(f.location)[0])
    rec.features = source + rest


def write_combined_gff(ref_gff, preds, rec, out_path) -> bool:
    """RefSeq track (official GFF) + cappable-seq prediction track, one file.

    Returns True if a reference track was included.
    """
    seqid = rec.id
    lines: list[str] = []
    have_ref = bool(ref_gff and ref_gff.exists())
    if have_ref:
        lines.extend(ref_gff.read_text().splitlines())
    else:
        lines.append("##gff-version 3")
        lines.append(f"##sequence-region {seqid} 1 {len(rec.seq)}")
    for p in preds:
        start1 = p["loc"].start + 1            # 0-based -> 1-based inclusive
        end1 = p["loc"].end                    # 0-based excl == 1-based incl
        strand = "+" if p["loc"].strand == 1 else "-"
        ftype = p["type"]
        attrs = [f"ID={p['locus_tag']}",
                 f"Name={gff_escape(p['name'])}",
                 f"locus_tag={p['locus_tag']}",
                 f"note={gff_escape(p['note'])}"]
        if p["is_term"]:
            attrs.append(f"regulatory_class={TERM_CLASS}")
        lines.append(f"{seqid}\t{PRED_SOURCE}\t{ftype}\t{start1}\t{end1}\t"
                     f".\t{strand}\t.\t" + ";".join(attrs))
    out_path.write_text("\n".join(lines) + "\n")
    return have_ref


def write_fna(rec, out_path) -> None:
    with open(out_path, "w") as fh:
        fh.write(f">{rec.id} {rec.description}\n")
        seq = str(rec.seq)
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")


def write_tbl(rec, out_path) -> int:
    """table2asn feature table (best effort). Returns # compound features skipped."""
    def clean(v: str) -> str:
        return v.replace("\t", " ").replace("\n", " ").replace("\r", " ")

    lines = [f">Feature {rec.id}"]
    skipped = 0
    for f in rec.features:
        if f.type == "source":
            continue
        loc = f.location
        if isinstance(loc, CompoundLocation):
            skipped += 1                       # join() not representable simply
            continue
        start1, end1 = loc.start + 1, loc.end
        if loc.strand == -1:                   # feature orientation: 5' first
            lines.append(f"{end1}\t{start1}\t{f.type}")
        else:
            lines.append(f"{start1}\t{end1}\t{f.type}")
        for qk in sorted(f.qualifiers):
            for v in f.qualifiers[qk]:
                lines.append(f"\t\t\t{qk}\t{clean(v)}")
    out_path.write_text("\n".join(lines) + "\n")
    return skipped


def write_notes(out_path, rec, preds, args, counts, skipped_compound,
                inputs, have_ref, nr_stats=None) -> None:
    n_tx = counts.get("tx_observed", 0) + counts.get("tx_pred", 0)
    lines = [
        "Cappable-seq genome annotation -- submission notes",
        "=" * 52,
        f"Sample: {args.sample}   ID: {args.id or args.sample}",
        f"Reference record: {rec.id} ({rec.description})",
        f"Genome length: {len(rec.seq):,} bp",
        "",
        "Inputs consumed:",
    ]
    for label, path in inputs:
        lines.append(f"  {label}: {path}")
    lines += [
        "",
        "Features added by cappable-seq (source=cappable-seq):",
        f"  transcripts (observed, TSS->top-hit terminator): {counts.get('tx_observed', 0)}",
        f"  transcripts (predicted, tss_only, --predicted-length "
        f"{args.predicted_length} bp): {counts.get('tx_pred', 0)}",
        f"  terminators (alternative, non-top-hit): {counts.get('term_alt', 0)}",
        f"  terminators (no linked TSS, tts_only): {counts.get('term_no_tss', 0)}",
        f"  TSS sites ({args.site_key}): {counts.get('tss_site', 0)}",
        f"  TTS sites ({args.site_key}): {counts.get('tts_site', 0)}",
        f"  total new features: {len(preds)}",
        "",
        "Transcript feature keys (one transcript per TSS; the top-hit",
        "terminator, most spanning reads, is the 3' end):",
        f"  '{args.coding_key}'  : {counts.get(args.coding_key, 0)} transcripts "
        "overlap a same-strand CDS (contain coding sequence)",
        f"  '{args.noncoding_key}': {counts.get(args.noncoding_key, 0)} transcripts "
        "with no coding overlap (non-coding)",
        (f"  (pinned: --tx-key '{args.tx_key}' overrides the split)"
         if args.tx_key else ""),
        "",
        "Transcript-noise reduction (annotation layer only; the evidence CSVs",
        "  remain exhaustive, and --keep-all-transcripts restores the full view):",
        f"  Rule A (re-key)     : {nr_stats.get('rule_a_rekeyed', 0) if nr_stats else 0} "
        "transcript(s) re-keyed mRNA->ncRNA whose TSS sits inside every CDS they",
        "                         overlap (no start codon contained -> cannot be",
        "                         that CDS's mRNA; kept, not deleted).",
        f"  Rule B (collapse)   : {nr_stats.get('rule_b_clusters', 0) if nr_stats else 0} "
        "redundant cluster(s) of transcripts sharing a (chromosome, strand, TTS)",
        f"                         or a fully-covered CDS; {nr_stats.get('rule_b_dropped', 0) if nr_stats else 0} "
        "non-representative(s)",
        "                         dropped (representative = start-codon-containing",
        "                         transcript first, then strongest TSS rpm, then",
        "                         5'-most TSS, then most spanning reads).",
        f"  Lever 1 (flag)      : {nr_stats.get('lever1_flagged', 0) if nr_stats else 0} "
        "survivor(s) with a not-enriched TSS (ratio < 1) carry a FLAG note",
        "                         (kept: the ratio depends on control-library",
        "                         normalization, which may not transfer).",
        f"  Lever 2 (drop)      : --min-tx-5p {args.min_tx_5p} "
        f"({nr_stats.get('lever2_dropped', 0) if nr_stats else 0} weak tss_only "
        "prediction(s) dropped; 0 = disabled).",
        "",
        "Feature representation:",
        f"  transcripts  -> '{args.coding_key}' / '{args.noncoding_key}' by coding",
        "                   overlap (see above); no gene wrapper is added.",
        f"  terminators  -> '{TERM_KEY}' /regulatory_class=\"{TERM_CLASS}\";",
        "                   non-top-hit and unlinked terminators carry their",
        "                   evidence values (drop / spanning reads / RPM / rank)",
        "                   in the feature name and /note.",
        f"  TSS/TTS sites-> '{args.site_key}' features, one per unique TSS / TTS.",
        "                   A TSS site spans its measured 5' confidence window",
        f"                   (tight 1-2 bp up to the --site-window {args.site_window}",
        "                   bp cap); a TTS site is a centred display box. Each",
        "                   site is NAMED with its statistics so sites can be",
        "                   ranked:",
        "                     TSS: tss_<pos>_<evidence>_ratio<ratio>_abund<ab>_rank<rank>[_<prec>_win<w>]",
        "                     TTS: tts_<pos>_<status>_drop<drop>_abund<ab>_rank<rank>",
        "                   (likelihood = TSS evidence/ratio or TTS status/drop;",
        "                    relative expression = abundance + global rank;",
        "                    precision = tight/moderate/diffuse confidence-window",
        "                    width, so neighboring or distant TSSs are directly",
        "                    comparable).",
        "  locus_tags    -> "
        f"{args.locus_prefix}_{args.sample}_<NNNNN> (unique, genomic order).",
        "  feature order -> features are interleaved by genomic position",
        "                   (source first), not appended at the end.",
        "",
        "Coordinate convention:",
        "  pipeline positions are 0-based BED decision points; GenBank/GFF",
        "  features are 1-based inclusive. A plus-strand transcript [tss,tts)",
        "  is written (tss+1)..(tts); minus-strand [tts,tss) is written",
        "  complement(tts+1)..(tss). Terminator windows are centred on the TTS",
        f"  decision point (--terminator-window {args.term_window} bp) for browser",
        "  display only.",
        "",
        "Evidence: every feature's /note carries the weight of evidence joined",
        "  in by transcripts.py (TSS enrichment ratio/label/abundance/rank,",
        "  TTS drop/status/RPM/rank, spanning and one-end read counts). Lack of",
        "  spanning reads is never treated as evidence against a transcript.",
        "",
        "Generated files:",
        f"  {args.sample}_annotated.gb     annotated GenBank (authoritative)",
        f"  {args.sample}_annotation.gff   combined GFF3 "
        + ("(RefSeq + cappable-seq tracks)" if have_ref
           else "(predictions only -- reference GFF not found)"),
        f"  {args.sample}_genome.fna       genome FASTA",
        f"  {args.sample}.tbl              table2asn feature table",
        "",
        "NCBI submission checklist:",
        "  1. Review the annotated .gb (locus_tags, evidence in /note).",
        "  2. Validate/convert with table2asn, e.g.:",
        f"       table2asn -l {args.sample}.tbl -N new -t '' \\",
        f"          -f '{rec.id}' {args.sample}_genome.fna",
        "     (table2asn can also read the annotated .gb directly.)",
        "  3. Submit the resulting .sqn/.ptn via the NCBI Submitter portal.",
        "",
        "Caveats:",
        "  * Predicted (tss_only) transcripts have a 3' extent of "
        f"--predicted-length ({args.predicted_length} bp); their true terminators",
        "    were not observed by spanning reads.",
        "  * Alternative terminators are real observations kept as separate",
        "    regulatory features, not merged into the transcript.",
        f"  * The .tbl omits {skipped_compound} compound (join) CDS features "
        "that are preserved in the .gb;",
        "    prefer the .gb (or table2asn -i on it) if those must round-trip.",
    ]
    out_path.write_text("\n".join(lines) + "\n")


# --- input auto-discovery ---------------------------------------------------

def default_gbk(sample: str) -> Path:
    """Auto-discover the reference GenBank flatfile for a sample."""
    gd = REPO / "input" / "genome_data"
    cands = sorted(glob.glob(str(gd / "*.gbff")) + glob.glob(str(gd / "*.gb")))
    if not cands:
        sys.exit(f"ERROR: no GenBank flatfile found in {gd}/\n"
                 f"hint: place the reference .gbff/.gb there or pass --gbk")
    if len(cands) > 1:
        sys.exit("ERROR: multiple GenBank flatfiles found; pass --gbk:\n  " +
                 "\n  ".join(cands))
    return Path(cands[0])


def default_ref_gff():
    """Auto-discover the official RefSeq GFF (combined-GFF reference track)."""
    gd = REPO / "input" / "genome_data"
    cands = sorted(glob.glob(str(gd / "ncbi_dataset" / "data" / "*" /
                                    "genomic.gff")))
    if not cands:
        cands = sorted(glob.glob(str(gd / "**" / "genomic.gff"),
                                 recursive=True))
    return Path(cands[0]) if cands else None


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
                    help="output directory (default: <results>/annotation/"
                         "<sample>/<id>)")
    ap.add_argument("--gbk", default=None,
                    help="reference GenBank flatfile (default: auto-discover "
                         "input/genome_data/*.gbff|*.gb)")
    ap.add_argument("--tx", default=None,
                    help="transcripts CSV (default: <results>/transcripts/"
                         "<sample>/<id>/transcripts_<sample>_<id>.csv)")
    ap.add_argument("--tss-evidence", dest="tss_evidence", default=None,
                    help="TSS evidence CSV for the abundance grade (default: "
                         "auto-derived; optional)")
    ap.add_argument("--tts-evidence", dest="tts_evidence", default=None,
                    help="TTS evidence CSV for terminator abundance (default: "
                         "auto-derived; optional)")
    ap.add_argument("--ref-gff", dest="ref_gff", default=None,
                    help="official RefSeq GFF for the combined track "
                         "(default: auto-discover input/genome_data/ncbi_"
                         "dataset/**/genomic.gff; optional)")
    ap.add_argument("--coding-key", dest="coding_key", default=CODING_KEY,
                    help=f"feature key for transcripts that overlap a same-"
                         f"strand CDS (default: {CODING_KEY})")
    ap.add_argument("--noncoding-key", dest="noncoding_key",
                    default=NONCODING_KEY,
                    help=f"feature key for transcripts with no coding overlap "
                         f"(default: {NONCODING_KEY})")
    ap.add_argument("--tx-key", dest="tx_key", default=TX_KEY,
                    help="pin ALL transcripts to this one feature key, "
                         "disabling the mRNA/ncRNA split (default: auto)")
    ap.add_argument("--site-key", dest="site_key", default=SITE_KEY,
                    help=f"feature key for the standalone TSS/TTS site "
                         f"annotations (default: {SITE_KEY})")
    ap.add_argument("--site-window", dest="site_window", type=int,
                    default=DEFAULT_SITE_WINDOW,
                    help="display window (bp) for TSS/TTS site features "
                         f"(default: {DEFAULT_SITE_WINDOW})")
    ap.add_argument("--locus-prefix", dest="locus_prefix", default="cappable",
                    help="locus_tag prefix (default: cappable -> "
                         "cappable_<sample>_<NNNNN>)")
    ap.add_argument("--predicted-length", dest="predicted_length", type=int,
                    default=DEFAULT_PRED_LEN,
                    help="3' extent (bp) of predicted tss_only transcripts "
                         f"(default: {DEFAULT_PRED_LEN})")
    ap.add_argument("--terminator-window", dest="term_window", type=int,
                    default=DEFAULT_TERM_WINDOW,
                    help="display window (bp) for terminator features "
                         f"(default: {DEFAULT_TERM_WINDOW})")
    ap.add_argument("--only-observed", dest="only_observed", action="store_true",
                    help="annotate only fully-linked (observed) transcripts and "
                         "their terminators; skip predicted tss_only / unlinked "
                         "tts_only features")
    ap.add_argument("--keep-all-transcripts", dest="keep_all",
                    action="store_true",
                    help="disable transcript-noise reduction (Rule A re-key, "
                         "Rule B redundancy collapse, not-enriched flags, weak "
                         "prediction drops); annotate every transcript row as "
                         "found. Evidence CSVs are exhaustive either way")
    ap.add_argument("--min-tx-5p", dest="min_tx_5p", type=int, default=0,
                    help="minimum 5'-end reads a predicted (tss_only) "
                         "transcript needs to stay in the annotation; weaker "
                         "ones are dropped (0 = keep all predictions, the "
                         "default)")
    args = ap.parse_args()

    sample = args.sample
    ident = args.id or sample
    res = Path(args.results)
    outdir = (Path(args.outdir) if args.outdir
              else _ann_dir(res, sample, ident))
    outdir.mkdir(parents=True, exist_ok=True)

    # --- inputs -------------------------------------------------------------
    gbk = Path(args.gbk) if args.gbk else default_gbk(sample)
    if not gbk.exists():
        sys.exit(f"ERROR: missing GenBank flatfile {gbk}")
    tx_csv = (Path(args.tx) if args.tx else
              _tx_dir(res, sample, ident) / f"transcripts_{sample}_{ident}.csv")
    if not tx_csv.exists():
        sys.exit(f"ERROR: missing transcripts CSV {tx_csv}\n"
                 f"hint: run transcripts.py first (it writes the table this "
                 f"tool consumes)")

    rec = next(SeqIO.parse(gbk, "genbank"))
    n_existing = len(rec.features)
    genome_len = len(rec.seq)
    rows = load_csv(tx_csv)

    tss_csv = (Path(args.tss_evidence) if args.tss_evidence else
               _tss_dir(res, sample, ident) /
               f"tss_evidence_{sample}_{ident}.csv")
    tts_csv = (Path(args.tts_evidence) if args.tts_evidence else
               _tts_dir(res, sample, ident) /
               f"tts_evidence_{sample}_{ident}.csv")
    tss_ev = index_by_pos(load_csv(tss_csv)) if tss_csv.exists() else {}
    tts_ev = index_by_pos(load_csv(tts_csv)) if tts_csv.exists() else {}
    if not tss_ev:
        print(f"[ann] note: TSS evidence table not found ({tss_csv.name}); "
              f"abundance grade omitted from transcript notes")

    print(f"[ann] record {rec.id}: {n_existing:,} existing features, "
          f"{genome_len:,} bp; {len(rows)} transcript rows")

    # --- build + classify + noise-reduce predictions -----------------------
    preds = build_predictions(rows, tss_ev, tts_ev, args, genome_len)
    site_preds = build_site_predictions(rows, tss_ev, tts_ev, args, genome_len)
    preds = preds + site_preds
    preds.sort(key=lambda p: (p["chr"], p["strand"], p["start_0"], p["end_0"],
                              p["kind"], p["name"]))
    cds = collect_cds_intervals(rec)
    classify_transcripts(preds, cds, coding_key=args.coding_key,
                         noncoding_key=args.noncoding_key, force_key=args.tx_key,
                         site_key=args.site_key)
    nr_stats = apply_noise_reduction(preds, tss_ev, cds, args)
    n_dropped = sum(1 for p in preds if p.get("dropped"))
    if n_dropped:
        preds = [p for p in preds if not p.get("dropped")]
    assign_locus_tags(preds, args.locus_prefix, sample)   # after filtering
    counts = defaultdict(int)
    for p in preds:
        if p["kind"] == "tss_site":
            counts["tss_site"] += 1
        elif p["kind"] == "tts_site":
            counts["tts_site"] += 1
        elif p["is_term"]:
            counts["term_alt" if "alternative" in p["note"] else "term_no_tss"] += 1
        else:
            counts[p["type"]] += 1
            counts["tx_observed" if p["linkage"] == "observed" else "tx_pred"] += 1
    print(f"[ann] predictions: {counts['tx_observed']} observed transcripts, "
          f"{counts['tx_pred']} predicted (tss_only), "
          f"{counts['term_alt']} alt terminators, "
          f"{counts['term_no_tss']} unlinked terminators -> "
          f"{len(preds) - counts['tss_site'] - counts['tts_site']} features")
    print(f"[ann] site annotations: {counts['tss_site']} TSS sites, "
          f"{counts['tts_site']} TTS sites ({args.site_key})")
    if not args.tx_key:
        print(f"[ann] transcript keys: {counts.get(args.coding_key, 0)} "
              f"'{args.coding_key}' (coding overlap) / "
              f"{counts.get(args.noncoding_key, 0)} '{args.noncoding_key}'")
    if nr_stats:
        print(f"[ann] noise reduction: Rule A re-keyed "
              f"{nr_stats['rule_a_rekeyed']} transcript(s) mRNA->ncRNA (TSS "
              f"inside CDS, no start codon); Rule B collapsed "
              f"{nr_stats['rule_b_clusters']} redundant cluster(s) and dropped "
              f"{nr_stats['rule_b_dropped']}; Lever 1 flagged "
              f"{nr_stats['lever1_flagged']} not-enriched survivor(s); Lever 2 "
              f"dropped {nr_stats['lever2_dropped']} weak tss_only "
              f"(--min-tx-5p {args.min_tx_5p})")

    # --- write outputs ------------------------------------------------------
    add_features_to_record(rec, preds)
    sort_features_by_position(rec)
    gbk_out = outdir / f"{sample}_annotated.gb"
    with open(gbk_out, "w") as fh:
        SeqIO.write(rec, fh, "genbank")

    ref_gff = Path(args.ref_gff) if args.ref_gff else default_ref_gff()
    gff_out = outdir / f"{sample}_annotation.gff"
    have_ref = write_combined_gff(ref_gff, preds, rec, gff_out)
    if not have_ref:
        print(f"[ann] WARNING: no reference GFF found; {gff_out.name} has "
              f"predictions only")

    fna_out = outdir / f"{sample}_genome.fna"
    write_fna(rec, fna_out)

    tbl_out = outdir / f"{sample}.tbl"
    skipped = write_tbl(rec, tbl_out)
    if skipped:
        print(f"[ann] WARNING: .tbl skips {skipped} compound (join) features "
              f"(preserved in the .gb)")

    inputs = [("GenBank", gbk), ("transcripts", tx_csv),
              ("TSS evidence", tss_csv if tss_ev else "n/a"),
              ("TTS evidence", tts_csv if tts_ev else "n/a"),
              ("RefSeq GFF", ref_gff if have_ref else "n/a")]
    notes_out = outdir / f"{sample}_submission_notes.txt"
    write_notes(notes_out, rec, preds, args, counts, skipped, inputs, have_ref,
                nr_stats)

    print(f"[ann] wrote: {gbk_out.name}, {gff_out.name}, {fna_out.name}, "
          f"{tbl_out.name}, {notes_out.name} -> {outdir}")
    print(f"[ann] total features after annotation: {len(rec.features):,} "
          f"({n_existing:,} existing + {len(preds)} new)")
    return 0


if __name__ == "__main__":
    sys.exit(main())