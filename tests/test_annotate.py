#!/usr/bin/env python3
"""Tests for annotate.py: coordinate mapping, prediction assembly, and the
submission writers.

Covers the 0-based BED -> 1-based GenBank/GFF conversion (both strands),
terminator window centring/clamping, GFF attribute escaping, evidence
indexing, and the transcript->feature logic: one transcript per TSS with the
top-hit (most spanning reads) terminator as its 3' end, non-top-hit terminators
as separate regulatory features, predicted tss_only transcripts, unlinked
tts_only terminators, --only-observed filtering and terminator de-duplication.
Also checks locus_tag assignment, GenBank feature attachment + round-trip, the
combined GFF3 (RefSeq + cappable-seq tracks), the table2asn .tbl orientation,
and the FASTA writer.

Run with: pixi run test
"""

from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import transcripts  # noqa: E402
from Bio import SeqIO  # noqa: E402
from Bio.Seq import Seq  # noqa: E402
from Bio.SeqFeature import CompoundLocation, FeatureLocation  # noqa: E402
from Bio.SeqRecord import SeqRecord  # noqa: E402

import annotate  # noqa: E402


# --- helpers ----------------------------------------------------------------

def tx_row(tss, tts, strand="plus", chr_="chr1", linkage="observed",
           spanning="10", **kw):
    """Minimal transcripts-table row (all TX_COLS keys present)."""
    row = {c: "" for c in transcripts.TX_COLS}
    row.update({
        "chr": chr_, "strand": strand, "linkage": linkage,
        "spanning_reads": str(spanning),
        "tss_5prime_reads": str(spanning), "tts_3prime_reads": str(spanning),
    })
    if tss is not None:
        row["tss"] = str(tss)
    if tts is not None:
        row["tts"] = str(tts)
        row["length"] = str(abs(int(tts) - int(tss))) if tss is not None else ""
    row.update(kw)
    return row


def make_args(**kw):
    base = dict(only_observed=False, predicted_length=1000, term_window=25,
                tx_key="ncRNA", locus_prefix="cappable",
                site_key="misc_feature", site_window=25,
                coding_key="mRNA", noncoding_key="ncRNA",
                keep_all=False, min_tx_5p=0)
    base.update(kw)
    return argparse.Namespace(**base)


def make_record(length=500):
    rec = SeqRecord(Seq("A" * length), id="TEST.1", name="TEST",
                    description="test chromosome")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["topology"] = "circular"
    rec.annotations["data_file_division"] = "BCT"
    return rec


# --- coordinate helpers ----------------------------------------------------

def test_tx_location_plus():
    loc = annotate.tx_location(100, 200, "plus")
    assert (loc.start, loc.end, loc.strand) == (100, 200, 1)


def test_tx_location_minus_swaps():
    # minus-strand transcript: TSS(200) > TTS(100); span is [100, 200)
    loc = annotate.tx_location(200, 100, "minus")
    assert (loc.start, loc.end, loc.strand) == (100, 200, -1)


def test_term_location_centred():
    loc = annotate.term_location(100, "plus", 25, 10_000)
    # half = 25 // 2 = 12 -> [88, 113)
    assert (loc.start, loc.end, loc.strand) == (88, 113, 1)
    loc_m = annotate.term_location(100, "minus", 25, 10_000)
    assert loc_m.strand == -1 and (loc_m.start, loc_m.end) == (88, 113)


def test_term_location_clamp_low():
    loc = annotate.term_location(5, "plus", 25, 10_000)
    assert (loc.start, loc.end) == (0, 25)          # clamped at molecule start


def test_term_location_clamp_high():
    loc = annotate.term_location(998, "plus", 25, 1000)
    assert (loc.start, loc.end) == (975, 1000)      # clamped at molecule end


def test_clamp_span():
    assert annotate.clamp_span(-5, 10, 100) == (0, 10)
    assert annotate.clamp_span(90, 200, 100) == (90, 100)
    assert annotate.clamp_span(10, 20, 100) == (10, 20)


def test_gff_escape():
    assert annotate.gff_escape("a;b=c") == "a%3Bb%3Dc"
    assert annotate.gff_escape("50%") == "50%25"
    assert annotate.gff_escape("x y,z&w") == "x%20y%2Cz%26w"
    assert annotate.gff_escape("plain_value-1.2") == "plain_value-1.2"


def test_index_by_pos_first_wins():
    rows = [{"chr": "c", "strand": "+", "position": "10", "v": "a"},
            {"chr": "c", "strand": "+", "position": "10", "v": "b"},
            {"chr": "c", "strand": "+", "position": "20", "v": "c"}]
    idx = annotate.index_by_pos(rows)
    assert idx[("c", "+", 10)]["v"] == "a"
    assert idx[("c", "+", 20)]["v"] == "c"


def test_fnum():
    assert annotate.fnum({"x": "3.14"}, "x") == "3.14"
    assert annotate.fnum({"x": ""}, "x") == ""
    assert annotate.fnum({}, "x") == ""
    assert annotate.fnum({"x": "NA"}, "x") == ""


# --- prediction assembly ---------------------------------------------------

def test_observed_top_hit_becomes_3prime_end():
    # same TSS=100, two terminators: 200 (10 reads) vs 300 (5 reads)
    rows = [tx_row(100, 200, spanning="10"),
            tx_row(100, 300, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    txs = [p for p in preds if p["kind"] == "tx"]
    terms = [p for p in preds if p["kind"] == "term"]
    assert len(txs) == 1
    # transcript runs TSS -> top-hit terminator (200), not 300
    assert (txs[0]["loc"].start, txs[0]["loc"].end) == (100, 200)
    assert txs[0]["linkage"] == "observed"
    # the weaker terminator is annotated separately as alternative
    assert len(terms) == 1
    assert terms[0]["loc"].start <= 300 < terms[0]["loc"].end
    assert "alternative" in terms[0]["note"]


def test_tie_breaks_to_smaller_tts():
    rows = [tx_row(100, 300, spanning="7"),
            tx_row(100, 200, spanning="7")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    tx = [p for p in preds if p["kind"] == "tx"][0]
    assert (tx["loc"].start, tx["loc"].end) == (100, 200)


def test_tss_only_predicted_length():
    rows = [tx_row(500, None, linkage="tss_only", spanning="0")]
    preds = annotate.build_predictions(
        rows, {}, {}, make_args(predicted_length=200), 10_000)
    tx = [p for p in preds if p["kind"] == "tx"]
    assert len(tx) == 1
    # plus strand: extends right from the TSS
    assert (tx[0]["loc"].start, tx[0]["loc"].end) == (500, 700)
    assert tx[0]["linkage"] == "tss_only"
    assert "not observed" in tx[0]["note"]


def test_tss_only_minus_extends_left():
    rows = [tx_row(500, None, strand="minus", linkage="tss_only", spanning="0")]
    preds = annotate.build_predictions(
        rows, {}, {}, make_args(predicted_length=200), 10_000)
    tx = [p for p in preds if p["kind"] == "tx"][0]
    # minus strand: 5' end at 500, transcript extends toward lower coords
    assert (tx["loc"].start, tx["loc"].end) == (300, 500)
    assert tx["loc"].strand == -1


def test_tts_only_becomes_terminator():
    rows = [tx_row(None, 400, linkage="tts_only", spanning="0",
                   tts_3prime_reads="3")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    assert len(preds) == 1
    assert preds[0]["kind"] == "term"
    assert "no linked TSS" in preds[0]["note"]


def test_only_observed_drops_unlinked():
    rows = [tx_row(100, 200, linkage="observed", spanning="5"),
            tx_row(300, None, linkage="tss_only", spanning="0"),
            tx_row(None, 400, linkage="tts_only", spanning="0")]
    preds = annotate.build_predictions(
        rows, {}, {}, make_args(only_observed=True), 10_000)
    assert len(preds) == 1
    assert preds[0]["kind"] == "tx" and preds[0]["linkage"] == "observed"


def test_terminator_dedup_by_position():
    # the same alternative TTS position for two different TSSs -> one feature
    rows = [tx_row(100, 200, spanning="9"), tx_row(100, 300, spanning="4"),
            tx_row(150, 250, spanning="9"), tx_row(150, 300, spanning="2")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    terms = [p for p in preds if p["kind"] == "term"]
    # TTS 300 appears twice as a non-top-hit but must collapse to one feature
    assert len([t for t in terms if t["loc"].start <= 300 < t["loc"].end]) == 1


def test_locus_tags_unique_and_ordered():
    rows = [tx_row(100, 200, spanning="5"), tx_row(50, 90, spanning="3")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    annotate.assign_locus_tags(preds, "cappable", "S1")
    tags = [p["locus_tag"] for p in preds]
    assert len(tags) == len(set(tags))
    # sorted by genomic start -> the 50..90 transcript is first
    assert preds[0]["loc"].start == 50
    assert tags[0] == "cappable_S1_00001"
    assert tags[1] == "cappable_S1_00002"


# --- coding / non-coding classification -----------------------------------

def test_classify_mrna_vs_ncrna():
    # transcript at [100,200) plus-strand; CDS at [150,300) plus-strand ->
    # same-strand overlap -> mRNA. A second transcript at [400,500) has no
    # CDS overlap -> ncRNA.
    rows = [tx_row(100, 200, spanning="5"), tx_row(400, 500, spanning="3")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    cds = {1: [(150, 300)], -1: []}
    annotate.classify_transcripts(preds, cds)
    by_start = {p["start_0"]: p for p in preds}
    assert by_start[100]["type"] == "mRNA" and by_start[100]["coding"] is True
    assert by_start[400]["type"] == "ncRNA" and by_start[400]["coding"] is False


def test_classify_opposite_strand_is_ncrna():
    # plus-strand transcript overlapping a MINUS-strand CDS is antisense,
    # not "containing" the CDS -> stays ncRNA.
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    cds = {1: [], -1: [(150, 300)]}
    annotate.classify_transcripts(preds, cds)
    assert preds[0]["type"] == "ncRNA" and preds[0]["coding"] is False


def test_classify_custom_keys_and_force():
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    cds = {1: [(150, 300)], -1: []}
    annotate.classify_transcripts(preds, cds, coding_key="protein_coding",
                                  noncoding_key="lncRNA")
    assert preds[0]["type"] == "protein_coding"
    # force_key pins everything to one key, ignoring the split
    preds2 = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds2, "cap", "S1")
    annotate.classify_transcripts(preds2, cds, force_key="ncRNA")
    assert preds2[0]["type"] == "ncRNA" and preds2[0]["coding"] is None


def test_classify_terminator_keeps_regulatory():
    rows = [tx_row(None, 400, linkage="tts_only", spanning="0")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {1: [(0, 1000)], -1: []})
    assert preds[0]["is_term"] and preds[0]["type"] == "regulatory"


# --- transcript-noise reduction (annotation layer) --------------------------

def _noise_preds(rows, cds, **arg_kw):
    """Build + classify preds for noise tests with the mRNA/ncRNA split ON."""
    args = make_args(tx_key=None, **arg_kw)
    preds = annotate.build_predictions(rows, {}, {}, args, 10_000)
    annotate.classify_transcripts(preds, cds, coding_key="mRNA",
                                  noncoding_key="ncRNA", force_key=None,
                                  site_key="misc_feature")
    return preds, args


def test_noise_rule_a_rekeys_no_start_codon():
    # plus strand: transcript [200,400) overlaps CDS [150,300) but starts AFTER
    # the ATG (200 > 150) -> contains no start codon -> re-keyed mRNA->ncRNA.
    cds = {1: [(150, 300)], -1: []}
    rows = [tx_row(200, 400, spanning="5")]
    preds, args = _noise_preds(rows, cds)
    assert preds[0]["type"] == "mRNA"              # mRNA before noise reduction
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    assert stats["rule_a_rekeyed"] == 1
    assert preds[0]["type"] == "ncRNA"
    assert "no start codon" in preds[0]["note"]
    assert not preds[0].get("dropped")             # re-keyed, NOT dropped


def test_noise_rule_a_keeps_start_codon():
    # plus strand: transcript [100,400) overlaps CDS [150,300) and starts BEFORE
    # the ATG (100 <= 150) -> contains the start codon -> stays mRNA.
    cds = {1: [(150, 300)], -1: []}
    rows = [tx_row(100, 400, spanning="5")]
    preds, args = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    assert stats["rule_a_rekeyed"] == 0
    assert preds[0]["type"] == "mRNA"


def test_noise_rule_a_minus_strand():
    # minus strand: CDS [150,300), ATG at ce-1. Transcript [100,250) ends at 250
    # < 300 -> contains no start codon -> re-keyed; its TSS (5' end = 250) sits
    # inside the CDS.
    cds = {1: [], -1: [(150, 300)]}
    rows = [tx_row(250, 100, strand="minus", spanning="5")]
    preds, args = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    assert stats["rule_a_rekeyed"] == 1
    assert preds[0]["type"] == "ncRNA"


def test_noise_rule_b_shared_tts_collapses():
    # two transcripts sharing TTS=500 (different TSSs): the stronger TSS (higher
    # rpm) is kept, the weaker dropped.
    cds = {1: [], -1: []}
    rows = [tx_row(100, 500, spanning="5", tss_rpm_enriched="100"),
            tx_row(200, 500, spanning="50", tss_rpm_enriched="10")]
    preds, args = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    assert stats["rule_b_clusters"] == 1
    kept = [p for p in preds if p["kind"] == "tx" and not p.get("dropped")]
    assert len(kept) == 1
    assert kept[0]["tss"] == 100                   # higher rpm kept


def test_noise_rule_b_shared_cds_collapses():
    # two transcripts fully covering the same CDS [200,400) but with different
    # TTSs: collapsed by shared full-CDS cover.
    cds = {1: [(200, 400)], -1: []}
    rows = [tx_row(100, 600, spanning="5", tss_rpm_enriched="10"),
            tx_row(150, 700, spanning="5", tss_rpm_enriched="100")]
    preds, args = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    kept = [p for p in preds if p["kind"] == "tx" and not p.get("dropped")]
    assert len(kept) == 1
    assert kept[0]["tss"] == 150                   # higher rpm kept


def test_noise_rule_b_keeper_prefers_start_codon():
    # a valid mRNA (contains the CDS ATG) with LOWER rpm beats a stronger
    # internal-start transcript (no ATG) that shares the same TTS.
    cds = {1: [(200, 400)], -1: []}
    rows = [tx_row(100, 500, spanning="5", tss_rpm_enriched="10"),
            tx_row(250, 500, spanning="50", tss_rpm_enriched="100")]
    preds, args = _noise_preds(rows, cds)
    annotate.apply_noise_reduction(preds, {}, cds, args)
    kept = [p for p in preds if p["kind"] == "tx" and not p.get("dropped")]
    assert len(kept) == 1
    assert kept[0]["tss"] == 100                   # valid mRNA kept, lower rpm
    assert kept[0]["type"] == "mRNA"


def test_noise_lever1_flags_not_enriched():
    # a survivor whose TSS is not_enriched gets a FLAG note but is kept.
    cds = {1: [], -1: []}
    rows = [tx_row(100, 500, spanning="5", tss_evidence="not_enriched")]
    preds, args = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(preds, {}, cds, args)
    assert stats["lever1_flagged"] == 1
    assert not preds[0].get("dropped")
    assert "FLAG=not_enriched" in preds[0]["note"]


def test_noise_lever2_drops_weak_tss_only():
    # --min-tx-5p drops a predicted transcript below the 5'-support threshold.
    cds = {1: [], -1: []}
    rows = [tx_row(100, None, linkage="tss_only", spanning="2",
                   tss_5prime_reads="2", tss_evidence="enriched")]
    preds, _ = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(
        preds, {}, cds, make_args(tx_key=None, min_tx_5p=5))
    assert stats["lever2_dropped"] == 1
    assert preds[0].get("dropped") is True


def test_noise_keep_all_disables_everything():
    # --keep-all-transcripts: no re-key, no collapse, no flag.
    cds = {1: [(150, 300)], -1: []}
    rows = [tx_row(200, 500, spanning="5"),          # Rule A + B candidate
            tx_row(250, 500, spanning="5", tss_evidence="not_enriched")]
    preds, _ = _noise_preds(rows, cds)
    stats = annotate.apply_noise_reduction(
        preds, {}, cds, make_args(tx_key=None, keep_all=True))
    assert dict(stats) == {}
    assert all(not p.get("dropped") for p in preds)
    assert all(p["type"] == "mRNA" for p in preds if p["kind"] == "tx")


def test_noise_terminators_untouched():
    # Rule B only touches transcripts (kind == "tx"); terminators survive.
    cds = {1: [], -1: []}
    rows = [tx_row(100, 500, spanning="5", tss_rpm_enriched="100"),
            tx_row(200, 500, spanning="5", tss_rpm_enriched="10")]
    preds, args = _noise_preds(rows, cds)
    preds.append({"kind": "term", "chr": "chr1", "strand": "plus",
                  "loc": FeatureLocation(490, 510), "start_0": 490, "end_0": 510,
                  "note": "terminator", "name": "term_500", "is_term": True,
                  "linkage": "observed"})
    annotate.apply_noise_reduction(preds, {}, cds, args)
    terms = [p for p in preds if p["kind"] == "term"]
    assert len(terms) == 1 and not terms[0].get("dropped")


# --- TSS / TTS site annotations --------------------------------------------

def test_site_predictions_one_per_unique_position():
    # TSS 100 shared by two transcripts, TTS 200/300 distinct -> 2 tss? no:
    # TSS 100 dedups to ONE site; TTS 200 and 300 are two sites.
    rows = [tx_row(100, 200, spanning="9"),
            tx_row(100, 300, spanning="4")]
    preds = annotate.build_site_predictions(rows, {}, {}, make_args(), 10_000)
    tss_sites = [p for p in preds if p["kind"] == "tss_site"]
    tts_sites = [p for p in preds if p["kind"] == "tts_site"]
    assert len(tss_sites) == 1 and tss_sites[0]["start_0"] <= 100 < tss_sites[0]["end_0"]
    assert len(tts_sites) == 2
    assert sorted(p["start_0"] for p in tts_sites) == [188, 288]  # 25bp windows


def test_site_name_format_tss_and_tts():
    rows = [tx_row(100, 200, spanning="9", tss_evidence="enriched",
                   tss_ratio="5.3", tss_rank="42",
                   tts_status="passed", tts_drop="0.37", tts_rank="7")]
    preds = annotate.build_site_predictions(rows, {}, {}, make_args(), 10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    tts_p = [p for p in preds if p["kind"] == "tts_site"][0]
    assert tss["name"] == "tss_100_enriched_ratio5.3_abundNA_rank42"
    assert tts_p["name"] == "tts_200_passed_drop0.37_abundNA_rank7"
    assert "evidence=enriched" in tss["note"] and "ratio=5.3" in tss["note"]
    assert "status=passed" in tts_p["note"] and "drop=0.37" in tts_p["note"]


def test_site_evidence_table_is_primary():
    # evidence-table values must win over transcripts-table fallbacks
    rows = [tx_row(100, 200, spanning="9", tss_evidence="stale",
                   tss_ratio="1.1", tss_rank="999")]
    tss_ev = {("chr1", "plus", 100): {
        "evidence": "enriched", "ratio": "5.3", "abundance_rel": "0.002",
        "rank": "42", "rpm_enriched": "38.5"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(), 10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert tss["name"] == "tss_100_enriched_ratio5.3_abund0.002_rank42"
    assert "abundance=0.002" in tss["note"] and "rpm=38.5" in tss["note"]


def test_site_tts_uses_evidence_table():
    rows = [tx_row(None, 400, linkage="tts_only", spanning="0")]
    tts_ev = {("chr1", "plus", 400): {
        "status": "passed", "drop": "0.25", "abundance_rel": "0.01",
        "rank": "5", "rpm_enriched": "170.0"}}
    preds = annotate.build_site_predictions(rows, {}, tts_ev, make_args(), 10_000)
    tts_p = [p for p in preds if p["kind"] == "tts_site"][0]
    assert tts_p["name"] == "tts_400_passed_drop0.25_abund0.01_rank5"


def test_site_missing_stats_render_na():
    rows = [tx_row(100, 200, spanning="9")]   # no evidence columns at all
    preds = annotate.build_site_predictions(rows, {}, {}, make_args(), 10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    tts_p = [p for p in preds if p["kind"] == "tts_site"][0]
    assert tss["name"] == "tss_100_NA_ratioNA_abundNA_rankNA"
    assert tts_p["name"] == "tts_200_NA_dropNA_abundNA_rankNA"


def test_site_only_observed_filter():
    rows = [tx_row(100, 200, linkage="observed", spanning="5"),
            tx_row(300, None, linkage="tss_only", spanning="0"),
            tx_row(None, 400, linkage="tts_only", spanning="0")]
    preds = annotate.build_site_predictions(
        rows, {}, {}, make_args(only_observed=True), 10_000)
    assert len(preds) == 2                     # TSS 100 + TTS 200 only
    kinds = sorted(p["kind"] for p in preds)
    assert kinds == ["tss_site", "tts_site"]


def test_site_window_custom():
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_site_predictions(
        rows, {}, {}, make_args(site_window=51), 10_000)
    for p in preds:
        assert p["end_0"] - p["start_0"] == 51
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert tss["start_0"] == 100 - 51 // 2     # centred on the decision point


# --- per-TSS measured confidence window -------------------------------------

def test_precision_grade_tiers():
    assert annotate._precision_grade(1) == "tight"
    assert annotate._precision_grade(2) == "tight"
    assert annotate._precision_grade(3) == "moderate"
    assert annotate._precision_grade(8) == "moderate"
    assert annotate._precision_grade(9) == "diffuse"
    assert annotate._precision_grade(25) == "diffuse"


def test_site_tss_uses_measured_confidence_window():
    # a tight (1 bp) measured window -> feature is that window, name carries
    # the precision grade + width
    rows = [tx_row(100, 200, spanning="9")]
    tss_ev = {("chr1", "plus", 100): {
        "evidence": "enriched", "ratio": "5.3", "abundance_rel": "0.5",
        "rank": "1", "rpm_enriched": "10",
        "win_start": "99", "win_end": "100"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(),
                                            10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert (tss["start_0"], tss["end_0"]) == (99, 100)
    assert tss["name"] == "tss_100_enriched_ratio5.3_abund0.5_rank1_tight_win1"
    assert "precision=tight" in tss["note"]
    assert "confidence_window=99-100" in tss["note"]


def test_site_tss_window_moderate_and_diffuse_names():
    rows = [tx_row(100, 200, spanning="9"),
            tx_row(300, 400, spanning="9")]
    tss_ev = {
        ("chr1", "plus", 100): {"win_start": "97", "win_end": "101",
                                "evidence": "NA", "ratio": "NA",
                                "abundance_rel": "NA", "rank": "NA",
                                "rpm_enriched": "NA"},   # width 4 -> moderate
        ("chr1", "plus", 300): {"win_start": "290", "win_end": "315",
                                "evidence": "NA", "ratio": "NA",
                                "abundance_rel": "NA", "rank": "NA",
                                "rpm_enriched": "NA"},   # width 25 -> diffuse
    }
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(),
                                            10_000)
    by_pos = {p["start_0"]: p for p in preds if p["kind"] == "tss_site"}
    assert by_pos[97]["name"].endswith("_moderate_win4")
    assert by_pos[290]["name"].endswith("_diffuse_win25")


def test_site_tss_window_minus_strand():
    # minus-strand window [win_start, win_end) ends at the TSS position
    rows = [tx_row(200, 100, strand="minus", spanning="9")]
    tss_ev = {("chr1", "minus", 200): {
        "win_start": "198", "win_end": "200",   # width 2 -> tight
        "evidence": "NA", "ratio": "NA", "abundance_rel": "NA",
        "rank": "NA", "rpm_enriched": "NA"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(),
                                            10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert (tss["start_0"], tss["end_0"]) == (198, 200)
    assert tss["loc"].strand == -1
    assert tss["name"].endswith("_tight_win2")


def test_site_tss_window_trimmed_to_site_window_ceiling():
    # measured window wider than --site-window is trimmed from the 5' end,
    # keeping the TSS position inside; the grade still reflects the measured
    # width (diffuse), not the trimmed display width
    rows = [tx_row(100, 200, spanning="9")]
    tss_ev = {("chr1", "plus", 100): {
        "win_start": "99", "win_end": "124",   # measured width 25
        "evidence": "NA", "ratio": "NA", "abundance_rel": "NA",
        "rank": "NA", "rpm_enriched": "NA"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {},
                                            make_args(site_window=5), 10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert (tss["start_0"], tss["end_0"]) == (99, 104)   # trimmed to 5 bp
    assert tss["name"].endswith("_diffuse_win25")        # grade from measured


def test_site_tss_window_clamped_to_genome():
    # a window running off the molecule end is clamped to it; the name still
    # reports the measured precision (win4 / moderate), not the clamped span
    rows = [tx_row(9, 200, spanning="9")]
    tss_ev = {("chr1", "plus", 9): {
        "win_start": "7", "win_end": "11",     # measured width 4, runs past len
        "evidence": "NA", "ratio": "NA", "abundance_rel": "NA",
        "rank": "NA", "rpm_enriched": "NA"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(),
                                            10)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert (tss["start_0"], tss["end_0"]) == (7, 10)   # clamped to genome_len
    assert tss["name"].endswith("_moderate_win4")


def test_site_tss_window_na_when_evidence_lacks_window():
    # evidence row present but without win_start/win_end -> legacy centred box,
    # no precision token in the name
    rows = [tx_row(100, 200, spanning="9")]
    tss_ev = {("chr1", "plus", 100): {"evidence": "enriched", "ratio": "2",
                                      "abundance_rel": "0.1", "rank": "3",
                                      "rpm_enriched": "5"}}
    preds = annotate.build_site_predictions(rows, tss_ev, {}, make_args(),
                                            10_000)
    tss = [p for p in preds if p["kind"] == "tss_site"][0]
    assert tss["name"] == "tss_100_enriched_ratio2_abund0.1_rank3"
    assert "_win" not in tss["name"] and "precision=" not in tss["note"]
    # centred fallback box (site_window 25): start = 100 - 12
    assert tss["start_0"] == 88


def test_classify_sites_get_site_key():
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    preds += annotate.build_site_predictions(rows, {}, {}, make_args(), 10_000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {1: [(150, 300)], -1: []},
                                  site_key="misc_feature")
    sites = [p for p in preds if p["kind"] in ("tss_site", "tts_site")]
    assert all(p["type"] == "misc_feature" and p["coding"] is None
               for p in sites)
    tx = [p for p in preds if p["kind"] == "tx"][0]
    assert tx["type"] == "mRNA"                # sites do not affect the split


def test_site_features_in_combined_gff():
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    preds += annotate.build_site_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})
    rec = make_record(1000)
    out = REPO / "tests" / "_tmp_sites.gff"
    try:
        annotate.write_combined_gff(None, preds, rec, out)
        lines = out.read_text().splitlines()
        site_lines = [l for l in lines if "misc_feature" in l]
        assert len(site_lines) == 2            # one TSS + one TTS site
        assert any("Name=tss_100" in l for l in site_lines)
        assert any("Name=tts_200" in l for l in site_lines)
    finally:
        out.unlink(missing_ok=True)


# --- feature ordering ------------------------------------------------------

def test_sort_features_by_position_interleaves():
    from Bio.SeqFeature import SeqFeature
    rec = make_record(1000)
    rec.features = [
        SeqFeature(FeatureLocation(0, 1000, strand=1), type="source"),
        SeqFeature(FeatureLocation(500, 600, strand=1), type="gene"),
        SeqFeature(FeatureLocation(900, 950, strand=1), type="gene"),
        SeqFeature(FeatureLocation(100, 200, strand=1), type="ncRNA"),  # new
        SeqFeature(FeatureLocation(700, 800, strand=1), type="mRNA"),   # new
    ]
    annotate.sort_features_by_position(rec)
    types = [f.type for f in rec.features]
    assert types[0] == "source"                       # source stays first
    # interleaved by genomic start: 100 ncRNA, 500 gene, 700 mRNA, 900 gene
    assert types[1:] == ["ncRNA", "gene", "mRNA", "gene"]


# --- GenBank attachment + round-trip --------------------------------------

def test_add_features_types_and_qualifiers():
    rows = [tx_row(100, 200, spanning="5"),
            tx_row(None, 400, linkage="tts_only", spanning="0")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 10_000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})          # no CDS -> all ncRNA
    rec = make_record(1000)
    annotate.add_features_to_record(rec, preds)
    tx = [f for f in rec.features if f.type == "ncRNA"]
    term = [f for f in rec.features if f.type == "regulatory"]
    assert len(tx) == 1 and len(term) == 1
    assert term[0].qualifiers["regulatory_class"] == ["terminator"]
    assert "locus_tag" in tx[0].qualifiers and "note" in tx[0].qualifiers


def test_gbk_roundtrip_coordinates():
    # plus transcript [100,200) must round-trip as 101..200 (1-based incl.)
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})          # no CDS -> all ncRNA
    rec = make_record(1000)
    annotate.add_features_to_record(rec, preds)
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    r2 = next(SeqIO.parse(io.StringIO(buf.getvalue()), "genbank"))
    tx = [f for f in r2.features if f.type == "ncRNA"][0]
    assert (tx.location.start, tx.location.end) == (100, 200)  # 0-based
    assert "101..200" in buf.getvalue()                        # 1-based incl.
    assert len(r2.features) == 1 and len(r2.seq) == 1000


def test_gbk_roundtrip_minus_complement():
    rows = [tx_row(200, 100, strand="minus", spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})          # no CDS -> all ncRNA
    rec = make_record(1000)
    annotate.add_features_to_record(rec, preds)
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    text = buf.getvalue()
    assert "complement(101..200)" in text
    r2 = next(SeqIO.parse(io.StringIO(text), "genbank"))
    tx = [f for f in r2.features if f.type == "ncRNA"][0]
    assert tx.location.strand == -1


# --- combined GFF ----------------------------------------------------------

def test_combined_gff_tracks():
    rows = [tx_row(100, 200, spanning="5")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})          # no CDS -> all ncRNA
    rec = make_record(1000)
    ref = REPO / "tests" / "_tmp_ref.gff"
    ref.write_text("##gff-version 3\n##sequence-region TEST.1 1 1000\n"
                   "TEST.1\tRefSeq\tgene\t1\t50\t.\t+\t.\tID=gene-1\n")
    out = REPO / "tests" / "_tmp_out.gff"
    try:
        have_ref = annotate.write_combined_gff(ref, preds, rec, out)
        assert have_ref is True
        lines = out.read_text().splitlines()
        assert any("RefSeq" in l and "gene" in l for l in lines)      # ref track
        pred = [l for l in lines if "cappable-seq" in l]
        assert len(pred) == 1
        f = pred[0].split("\t")
        assert f[0] == "TEST.1" and f[2] == "ncRNA"
        assert f[3] == "101" and f[4] == "200" and f[6] == "+"   # 1-based
        assert "ID=cap_S1_00001" in f[8] and "locus_tag=cap_S1_00001" in f[8]
    finally:
        ref.unlink(missing_ok=True)
        out.unlink(missing_ok=True)


def test_combined_gff_no_reference():
    rows = [tx_row(None, 400, linkage="tts_only", spanning="0")]
    preds = annotate.build_predictions(rows, {}, {}, make_args(), 1000)
    annotate.assign_locus_tags(preds, "cap", "S1")
    annotate.classify_transcripts(preds, {})
    rec = make_record(1000)
    out = REPO / "tests" / "_tmp_out2.gff"
    try:
        have_ref = annotate.write_combined_gff(None, preds, rec, out)
        assert have_ref is False
        lines = out.read_text().splitlines()
        assert lines[0] == "##gff-version 3"
        assert any("regulatory" in l and "regulatory_class=terminator" in l
                   for l in lines)
    finally:
        out.unlink(missing_ok=True)


# --- table2asn .tbl --------------------------------------------------------

def test_tbl_orientation_and_compound_skip():
    rec = make_record(1000)
    from Bio.SeqFeature import SeqFeature
    rec.features = [
        SeqFeature(FeatureLocation(99, 200, strand=1), type="ncRNA"),
        SeqFeature(FeatureLocation(299, 400, strand=-1), type="ncRNA"),
        SeqFeature(CompoundLocation(
            [FeatureLocation(0, 10), FeatureLocation(20, 30)], operator="join"),
            type="CDS"),
    ]
    rec.features[0].qualifiers["locus_tag"] = ["a"]
    out = REPO / "tests" / "_tmp.tbl"
    try:
        skipped = annotate.write_tbl(rec, out)
        text = out.read_text()
        lines = text.splitlines()
        assert lines[0] == ">Feature TEST.1"
        assert "100\t200\tncRNA" in lines            # plus: small->large
        assert "400\t300\tncRNA" in lines            # minus: large->small
        assert skipped == 1                          # join() feature skipped
    finally:
        out.unlink(missing_ok=True)


# --- FASTA -----------------------------------------------------------------

def test_write_fna():
    rec = make_record(150)
    out = REPO / "tests" / "_tmp.fna"
    try:
        annotate.write_fna(rec, out)
        lines = out.read_text().splitlines()
        assert lines[0] == ">TEST.1 test chromosome"
        assert "".join(lines[1:]) == "A" * 150
        assert len(lines[1:]) == 3                    # wrapped at 70
    finally:
        out.unlink(missing_ok=True)