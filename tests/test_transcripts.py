#!/usr/bin/env python3
"""Tests for transcripts.py: boundary/read pairing and the annotation table.

Covers the pairing rule (inclusive +/- tolerance windows, same-strand
orientation, multi-match combinations, discordant counting), the strand-end
mapping in pair_groups, and the annotation table assembly: observed pairs,
predicted (unlinked) boundary rows carrying their evidence, alternative
promoter/terminator partner counts, competition ranking, min-spanning
suppression and sort order.

Run with: pixi run test
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import transcripts  # noqa: E402


def tss_row(pos, strand="plus", chr_="chr1", evidence="enriched",
            ratio="5.0", rpm="100.0", rank="7"):
    """Minimal TSS-evidence row (fields assemble_tx_rows inherits)."""
    return {"position": str(pos), "id": f"TSS_{strand}_{chr_}_{pos}",
            "strand": strand, "chr": chr_,
            "evidence": evidence, "ratio": ratio, "rpm_enriched": rpm,
            "rank": rank}


def tts_row(pos, strand="plus", chr_="chr1", status="passed", drop="0.9",
            rpm="50.0", rank="3"):
    """Minimal TTS-evidence row (fields assemble_tx_rows inherits)."""
    return {"position": str(pos), "id": f"TTS_{strand}_{chr_}_{pos}",
            "strand": strand, "chr": chr_,
            "status": status, "drop": drop, "rpm_enriched": rpm,
            "rank": rank}


def as_dict(rows):
    return [dict(zip(transcripts.TX_COLS, r)) for r in rows]


def ids_of(rows):
    i = transcripts.TX_COLS.index("id")
    return [r[i] for r in rows]


def setup_borders():
    """TSS at 100/300, TTS at 200/400, all on chr1 plus strand."""
    tss_bk, _ = transcripts.index_boundaries(
        [tss_row(100, rpm="100.0", rank="1"),
         tss_row(300, rpm="50.0", rank="2")])
    tts_bk, _ = transcripts.index_boundaries(
        [tts_row(200, rpm="80.0", rank="1"),
         tts_row(400, rpm="20.0", rank="2")])
    return tss_bk, tts_bk


# ---- pair_all: the pairing rule -------------------------------------------

def test_pair_plus_concordant():
    ends = [(95, 205)]                       # 5' near TSS@100, 3' near TTS@200
    pc, t5, t3, disc = transcripts.pair_all(ends, [100], [200], 15, True)
    assert dict(pc) == {(100, 200): 1}
    assert dict(t5) == {100: 1}
    assert dict(t3) == {200: 1}
    assert disc == 0


def test_pair_minus_orientation():
    # minus-strand transcript runs right->left: TSS@200, TTS@100; the read's
    # 5' end (alignment end) is 205, its 3' end (alignment start) is 95
    ends = [(205, 95)]
    pc, t5, t3, disc = transcripts.pair_all(ends, [200], [100], 15, False)
    assert dict(pc) == {(200, 100): 1}
    assert dict(t5) == {200: 1}
    assert dict(t3) == {100: 1}
    assert disc == 0


def test_tolerance_window_inclusive():
    # exactly +/- tol matches; one bp beyond does not
    ends = [(85, 215), (84, 216)]
    pc, t5, t3, disc = transcripts.pair_all(ends, [100], [200], 15, True)
    assert dict(pc) == {(100, 200): 1}
    assert dict(t5) == {100: 1}              # second read matches nothing


def test_discordant_orientation_plus():
    # both ends match but the TSS sits downstream of the TTS on plus
    ends = [(195, 105)]
    pc, t5, t3, disc = transcripts.pair_all(ends, [200], [100], 15, True)
    assert dict(pc) == {}
    assert disc == 1
    # one-end support is still counted for both boundaries
    assert dict(t5) == {200: 1}
    assert dict(t3) == {100: 1}


def test_same_position_boundaries_are_discordant():
    # TSS == TTS has no valid orientation on either strand
    ends = [(95, 105)]
    pc, _, _, disc = transcripts.pair_all(ends, [100], [100], 15, True)
    assert dict(pc) == {} and disc == 1
    pc, _, _, disc = transcripts.pair_all(ends, [100], [100], 15, False)
    assert dict(pc) == {} and disc == 1


def test_one_end_only_read():
    # 5' matches TSS@100; the 3' end reaches no called TTS
    ends = [(95, 500)]
    pc, t5, t3, disc = transcripts.pair_all(ends, [100], [200], 15, True)
    assert dict(pc) == {}
    assert dict(t5) == {100: 1}
    assert dict(t3) == {}
    assert disc == 0


def test_multi_match_all_combinations():
    # 5' end within tol of two TSSs, 3' end within tol of one TTS
    ends = [(98, 202)]
    pc, t5, t3, disc = transcripts.pair_all(ends, [95, 100], [200], 15, True)
    assert dict(pc) == {(95, 200): 1, (100, 200): 1}
    assert dict(t5) == {95: 1, 100: 1}       # support counted per boundary
    assert dict(t3) == {200: 1}


# ---- index_boundaries / pair_groups ---------------------------------------

def test_index_boundaries_dedup_first_wins():
    rows = [tss_row(100, rpm="50.0"), tss_row(100, rpm="60.0"),
            tss_row(50, rpm="70.0")]
    by_key, pos = transcripts.index_boundaries(rows)
    assert pos == {("plus", "chr1"): [50, 100]}
    assert by_key[("plus", "chr1", 100)]["rpm_enriched"] == "50.0"


def test_pair_groups_maps_strand_ends_and_chroms():
    # the same alignment (95, 205) is a concordant pair on both strands when
    # the boundaries mirror: plus TSS@100/TTS@200, minus TSS@200/TTS@100
    bed = {"+": {"chr1": [(95, 205)]}, "-": {"chr1": [(95, 205)]}}
    tss_pos = {("plus", "chr1"): [100], ("minus", "chr1"): [200]}
    tts_pos = {("plus", "chr1"): [200], ("minus", "chr1"): [100]}
    pc, t5, t3, disc = transcripts.pair_groups(bed, tss_pos, tts_pos, 15)
    assert pc[("plus", "chr1", 100, 200)] == 1
    assert pc[("minus", "chr1", 200, 100)] == 1
    assert disc == 0


def test_pair_groups_skips_boundaryless_and_keeps_one_end_support():
    bed = {"+": {"chr1": [(95, 205)], "chrX": [(10, 20)],
                 "chrY": [(305, 310)]},
           "-": {}}
    tss_pos = {("plus", "chr1"): [100], ("plus", "chrY"): [300]}
    tts_pos = {("plus", "chr1"): [200]}
    pc, t5, t3, disc = transcripts.pair_groups(bed, tss_pos, tts_pos, 15)
    # chrX has no boundaries at all -> ignored; chrY has a TSS but no TTS:
    # its 5'-end reads still count as boundary support
    assert list(pc) == [("plus", "chr1", 100, 200)]
    assert dict(t5) == {("plus", "chr1", 100): 1, ("plus", "chrY", 300): 1}
    assert dict(t3) == {("plus", "chr1", 200): 1}


# ---- assemble_tx_rows: the annotation table -------------------------------

def test_observed_row_inherits_evidence():
    tss_bk, tts_bk = setup_borders()
    pc = {("plus", "chr1", 100, 200): 5}
    t5 = {("plus", "chr1", 100): 7}
    t3 = {("plus", "chr1", 200): 6}
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, t5, t3, 1))
    obs = [r for r in rows if r["linkage"] == "observed"]
    assert len(obs) == 1                  # (300/400 appear as predicted rows)
    r = obs[0]
    assert r["id"] == "TX_plus_chr1_100_200"
    assert r["linkage"] == "observed"
    assert r["spanning_reads"] == "5"
    assert r["length"] == "100"
    assert r["tss_5prime_reads"] == "7"      # boundary support, any read
    assert r["tts_3prime_reads"] == "6"
    assert r["tss_id"] == "TSS_plus_chr1_100"
    assert r["tts_id"] == "TTS_plus_chr1_200"
    assert r["tss_evidence"] == "enriched"
    assert r["tss_ratio"] == "5.0"
    assert r["tts_status"] == "passed"
    assert r["tts_drop"] == "0.9"
    assert r["n_tss_partners"] == "1"
    assert r["n_tts_partners"] == "1"


def test_unlinked_boundaries_become_predicted_rows():
    # only 100->200 is observed; TSS 300 and TTS 400 stay annotated as
    # predicted transcripts (no full-length evidence, but not discarded)
    tss_bk, tts_bk = setup_borders()
    pc = {("plus", "chr1", 100, 200): 3}
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, {}, {}, 1))
    by_link = {r["linkage"]: r for r in rows}
    assert set(by_link) == {"observed", "tss_only", "tts_only"}
    t = by_link["tss_only"]
    assert t["id"] == "TX_plus_chr1_300_NA"
    assert t["tss"] == "300"
    assert t["tts"] == "" and t["length"] == ""
    assert t["spanning_reads"] == "0"
    assert t["rank"] == ""                   # ranking is observed-only
    assert t["tss_evidence"] == "enriched"   # boundary evidence is kept
    assert t["tts_status"] == "" and t["tts_id"] == ""
    assert t["n_tss_partners"] == "0" and t["n_tts_partners"] == "0"
    d = by_link["tts_only"]
    assert d["id"] == "TX_plus_chr1_NA_400"
    assert d["tss"] == "" and d["tts"] == "400"
    assert d["tts_status"] == "passed" and d["tts_id"] == "TTS_plus_chr1_400"


def test_alternative_promoters_and_terminators():
    # TTS 200 shared by two TSSs (alternative promoters); TSS 100 shared by
    # two TTSs (alternative terminators) -- each stays a distinct row
    tss_bk, tts_bk = setup_borders()
    pc = {("plus", "chr1", 100, 200): 4,
          ("plus", "chr1", 300, 200): 2,
          ("plus", "chr1", 100, 400): 1}
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, {}, {}, 1))
    assert len(rows) == 3
    shared_tts = [r for r in rows if r["tts"] == "200"]
    assert len(shared_tts) == 2
    assert all(r["n_tts_partners"] == "2" for r in shared_tts)
    shared_tss = [r for r in rows if r["tss"] == "100"]
    assert len(shared_tss) == 2
    assert all(r["n_tss_partners"] == "2" for r in shared_tss)


def test_min_spanning_suppresses_weak_pairs():
    tss_bk, tts_bk = setup_borders()
    pc = {("plus", "chr1", 100, 200): 3, ("plus", "chr1", 300, 200): 2}
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, {}, {}, 3))
    obs = [r for r in rows if r["linkage"] == "observed"]
    assert [r["id"] for r in obs] == ["TX_plus_chr1_100_200"]  # n == min kept
    link = {r["id"]: r["linkage"] for r in rows}
    # the suppressed pair's TSS becomes predicted; TTS 200 still has its
    # observed partner, so it is not a predicted row
    assert link["TX_plus_chr1_300_NA"] == "tss_only"
    assert "TX_plus_chr1_NA_200" not in link


def test_rank_competition_ties_and_predicted_empty():
    tss_bk, tts_bk = setup_borders()
    pc = {("plus", "chr1", 100, 200): 7,
          ("plus", "chr1", 300, 200): 4,
          ("plus", "chr1", 100, 400): 4}
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, {}, {}, 1))
    ranks = {r["id"]: r["rank"] for r in rows if r["linkage"] == "observed"}
    assert ranks["TX_plus_chr1_100_200"] == "1"
    assert ranks["TX_plus_chr1_300_200"] == "2"
    assert ranks["TX_plus_chr1_100_400"] == "2"      # ties share a rank
    pred = [r for r in rows if r["linkage"] != "observed"]
    assert all(r["rank"] == "" for r in pred)


def test_sort_order_observed_first_then_predicted():
    tss_bk, _ = transcripts.index_boundaries(
        [tss_row(100), tss_row(300), tss_row(500)])
    tts_bk, _ = transcripts.index_boundaries([tts_row(200), tts_row(400)])
    pc = {("plus", "chr1", 300, 200): 1, ("plus", "chr1", 100, 200): 9}
    rows = transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, {}, {}, 1)
    # observed rows by spanning reads desc; then predicted rows (the
    # partner-less TTS sorts before the partner-less TSS within the strand)
    assert ids_of(rows) == ["TX_plus_chr1_100_200",
                            "TX_plus_chr1_300_200",
                            "TX_plus_chr1_NA_400",
                            "TX_plus_chr1_500_NA"]


def test_end_to_end_minus_strand():
    tss_bk, _ = transcripts.index_boundaries([tss_row(200, strand="minus")])
    tts_bk, _ = transcripts.index_boundaries([tts_row(100, strand="minus")])
    bed = {"-": {"chr1": [(95, 205)]}}      # 5' = 205, 3' = 95
    tss_pos = {("minus", "chr1"): [200]}
    tts_pos = {("minus", "chr1"): [100]}
    pc, t5, t3, disc = transcripts.pair_groups(bed, tss_pos, tts_pos, 15)
    rows = as_dict(transcripts.assemble_tx_rows(pc, tss_bk, tts_bk, t5, t3, 1))
    assert len(rows) == 1
    r = rows[0]
    assert r["id"] == "TX_minus_chr1_200_100"
    assert r["strand"] == "minus"
    assert r["length"] == "100"
    assert r["linkage"] == "observed"
    assert r["spanning_reads"] == "1"