#!/usr/bin/env python3
"""Tests for call_tts's all-peaks evidence table and the sweep refactor.

The evidence table scores every enriched 3'-end candidate peak (nothing
is filtered): gene-oriented window means ('upstream' = the transcript's
5' side for both strands), the upstream %.6g rounding chain for
ratio/drop, a status label (passed / dropped / gated_zero / gated_empty),
and abundance grading (abundance_rel = fraction of the sample's strongest
3'-end peak; global competition rank via call_tss.assign_global_ranks).

The threshold-filtered eff_ratios lines themselves are guarded by
tests/test_equivalence.py (brute-force awk references).

Run with: pixi run test
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import call_tss  # noqa: E402
import call_tts  # noqa: E402


def rec(dv, rpm, chr_="chr1"):
    """Minimal clustered-CSV record (fields the evidence table uses)."""
    return {"chr": chr_, "decision_v": str(dv), "RPM": str(rpm)}


def sweep_for(recs, reads, sign, chrom_len=None):
    """Dedup + sort recs the way main() does, then sweep; returns (sweep,
    recs) as parallel lists in upstream processing order."""
    chrom_len = chrom_len or {"chr1": 1000}
    pairs = sorted((((r["chr"], float(r["decision_v"]), r["decision_v"]), r)
                    for r in recs), key=lambda t: t[0][1])
    peaks = [p for p, _ in pairs]
    recs_s = [r for _, r in pairs]
    return call_tts.sweep_peaks(peaks, reads, chrom_len, sign), recs_s


def as_dict(rows):
    return [dict(zip(call_tts.TTS_EVIDENCE_COLS, r)) for r in rows]


def build(recs, reads, sign="plus", threshold=0.20, max_rpm=None,
          chrom_len=None):
    sweep, recs_s = sweep_for(recs, reads, sign, chrom_len)
    if max_rpm is None:
        max_rpm = max(float(r["RPM"]) for r in recs_s)
    rows = call_tts.build_tts_evidence_rows(sweep, recs_s, sign, threshold,
                                            max_rpm)
    call_tss.assign_global_ranks(rows, call_tts.TTS_EVIDENCE_COLS)
    return as_dict(rows)


# ---------------------------------------------------------------------------
# column layout
# ---------------------------------------------------------------------------

def test_tts_evidence_columns():
    assert call_tts.TTS_EVIDENCE_COLS == [
        "id", "chr", "strand", "position",
        "rpm_enriched", "abundance_rel", "rank",
        "mean_upstream", "mean_downstream", "ratio", "drop", "status",
    ]


def test_tts_evidence_id_and_basic_fields():
    out = build([rec(100, 12)], [(80, 90), (100, 110)])
    r = out[0]
    assert r["id"] == "TTS_plus_chr1_100"
    assert r["chr"] == "chr1"
    assert r["strand"] == "plus"
    assert r["position"] == "100"
    assert r["rpm_enriched"] == "12"


# ---------------------------------------------------------------------------
# gene orientation: 'upstream' is the transcript's 5' side for BOTH strands
# ---------------------------------------------------------------------------

def test_orientation_plus_uses_left_window():
    # plus strand, P=100: upstream window is wA=[79,99), downstream wB=[100,120).
    # read (80,110) (eligible: start 80 < P-10) covers 80..109:
    #   wA: 80..98 -> 19/20 = 0.95 ; wB: 100..109 -> 10/20 = 0.5
    out = build([rec(100, 10)], [(80, 110)])
    r = out[0]
    assert r["mean_upstream"] == "0.95"
    assert r["mean_downstream"] == "0.5"
    assert r["ratio"] == "0.526316"              # 0.5/0.95, %.6g
    assert r["drop"] == "0.473684"
    assert r["status"] == "passed"               # 0.473684 >= 0.20


def test_orientation_minus_uses_right_window():
    # minus strand, P=100: upstream window is wB=[100,120) (5' side),
    # downstream wA=[79,99). Same read (80,110) as above -> the means swap:
    #   wB: 100..109 -> 0.5 ; wA: 80..98 -> 0.95
    out = build([rec(100, 10)], [(80, 110)], sign="minus")
    r = out[0]
    assert r["mean_upstream"] == "0.5"
    assert r["mean_downstream"] == "0.95"
    assert r["ratio"] == "1.9"                   # 0.95/0.5
    assert r["drop"] == "-0.9"
    assert r["status"] == "dropped"              # -0.9 < 0.20


def test_orientation_minus_gate_window():
    # minus strand, P=100: read (100,110) feeds the gate window wB only
    out = build([rec(100, 10)], [(100, 110)], sign="minus")
    r = out[0]
    assert float(r["mean_upstream"]) == 0.5
    assert float(r["mean_downstream"]) == 0.0
    assert float(r["ratio"]) == 0.0
    assert float(r["drop"]) == 1.0
    assert r["status"] == "passed"               # 1.0 >= 0.20


def test_orientation_same_read_different_strand_status():
    # identical input, strand decides whether the peak is scored at all:
    # plus gate window (wA) has no reads -> gated_zero; minus gate window
    # (wB) has the read -> scored.
    reads = [(100, 110)]
    assert build([rec(100, 5)], reads, sign="plus")[0]["status"] == "gated_zero"
    assert build([rec(100, 5)], reads, sign="minus")[0]["status"] == "passed"


# ---------------------------------------------------------------------------
# gating statuses (upstream silently drops these; the table keeps them)
# ---------------------------------------------------------------------------

def test_gated_zero_no_coverage_in_gate_window():
    out = build([rec(100, 7)], [])               # no reads anywhere
    r = out[0]
    assert r["status"] == "gated_zero"
    assert r["mean_upstream"] == "0"             # means kept when they exist
    assert r["mean_downstream"] == "0"
    assert r["ratio"] == "NA"
    assert r["drop"] == "NA"


def test_gated_empty_plus_chromosome_end():
    # plus strand, P=L=100: downstream window [100,120) clipped to empty
    # -> awk nan -> dropped upstream. Upstream window still has coverage.
    out = build([rec(100, 3)], [(80, 90)], chrom_len={"chr1": 100})
    r = out[0]
    assert r["status"] == "gated_empty"
    assert r["mean_upstream"] == "0.5"
    assert r["mean_downstream"] == "NA"
    assert r["ratio"] == "NA"
    assert r["drop"] == "NA"


def test_gated_empty_minus_at_position_one():
    # minus strand, P=1: downstream window wA=[max(0,-20),0) is empty;
    # gate window wB=[1,21) has coverage -> gated on the empty window.
    out = build([rec(1, 4)], [(5, 10)], sign="minus")
    r = out[0]
    assert r["status"] == "gated_empty"
    assert r["mean_upstream"] == "0.25"          # 5 covered / 20 bp of wB
    assert r["mean_downstream"] == "NA"


# ---------------------------------------------------------------------------
# upstream rounding chain (ratio from the %.6g-formatted means)
# ---------------------------------------------------------------------------

def test_rounding_chain_from_formatted_means():
    # plus strand, P=100; eligible reads (start < 90):
    #   (80,81),(82,83),(84,85): 1 bp each in wA
    #   (85,103): wA 85..98 -> 14 bp, wB 100..102 -> 3 bp
    # -> mean_up = 17/20 = 0.85, mean_down = 3/20 = 0.15
    # ratio = 0.15/0.85 = 0.1764705882... -> %.6g "0.176471"
    # drop  = 1 - 0.1764705882... -> %.6g "0.823529"
    reads = [(80, 81), (82, 83), (84, 85), (85, 103)]
    out = build([rec(100, 9)], reads)
    r = out[0]
    assert r["mean_upstream"] == "0.85"
    assert r["mean_downstream"] == "0.15"
    assert r["ratio"] == "0.176471"
    assert r["drop"] == "0.823529"
    assert r["status"] == "passed"               # 0.823529 >= 0.20


def test_rounding_chain_self_consistent():
    # the emitted strings ARE the rounding chain: ratio == %.6g of
    # mean_down/mean_up (as floats parsed from the emitted means) and
    # drop == %.6g of 1 - ratio
    reads = [(80, 81), (82, 83), (84, 85), (85, 103)]
    out = build([rec(100, 1)], reads)
    r = out[0]
    ratio = float(r["mean_downstream"]) / float(r["mean_upstream"])
    assert r["ratio"] == f"{ratio:.6g}"
    assert r["drop"] == f"{1.0 - ratio:.6g}"


# ---------------------------------------------------------------------------
# status agrees with the threshold-filtered eff_ratios output
# ---------------------------------------------------------------------------

def test_status_labels_match_eff_ratios_lines():
    # peak 100: read (80,120) gives near-flat coverage -> drop ~ -0.05 -> dropped
    # peak 300: read (280,300) covers wA only -> drop 1.0 -> passed
    # peak 500: no eligible reads -> gated_zero
    recs = [rec(100, 10), rec(300, 20), rec(500, 30)]
    reads = [(80, 120), (280, 300)]
    chrom_len = {"chr1": 1000}
    sweep, recs_s = sweep_for(recs, reads, "plus", chrom_len)
    rows = as_dict(call_tts.build_tts_evidence_rows(
        sweep, recs_s, "plus", 0.20, max_rpm=30))
    lines = call_tts.sweep_lines(sweep, "plus", 0.20)

    passed = {r["position"] for r in rows if r["status"] == "passed"}
    line_pos = {l.split(" ")[1] for l in lines}
    assert passed == line_pos == {"300"}
    assert len(lines) == sum(1 for r in rows if r["status"] == "passed")
    assert [r["status"] for r in rows] == ["dropped", "passed",
                                           "gated_zero"]
    # every candidate peak has exactly one row, in position order
    assert [r["position"] for r in rows] == ["100", "300", "500"]


# ---------------------------------------------------------------------------
# abundance grading
# ---------------------------------------------------------------------------

def test_abundance_rel_fraction_of_sample_max():
    # sample-wide max (200) is larger than any peak here -> fractions
    out = build([rec(100, 100), rec(300, 50)], [(90, 110), (290, 310)],
                max_rpm=200)
    assert float(out[0]["abundance_rel"]) == 0.5
    assert float(out[1]["abundance_rel"]) == 0.25


def test_abundance_rel_strongest_peak_is_one():
    out = build([rec(100, 10), rec(300, 40)], [(90, 110), (290, 310)])
    by_pos = {r["position"]: r for r in out}
    assert float(by_pos["100"]["abundance_rel"]) == 0.25
    assert float(by_pos["300"]["abundance_rel"]) == 1.0


def test_rank_filled_by_assign_global_ranks_tts_layout():
    # assign_global_ranks with TTS_EVIDENCE_COLS fills the rank column;
    # ties share a rank (1224-style competition ranking)
    cols = call_tts.TTS_EVIDENCE_COLS
    rpm_i, rank_i = cols.index("rpm_enriched"), cols.index("rank")

    def mk(id_, rpm):
        r = [""] * len(cols)
        r[0], r[rpm_i] = id_, rpm
        return r

    rows = [mk("a", "30"), mk("b", "30"), mk("c", "10"), mk("d", "5")]
    call_tss.assign_global_ranks(rows, cols)
    assert [r[rank_i] for r in rows] == ["1", "1", "3", "4"]


def test_build_leaves_rank_empty_until_assign():
    # build_tts_evidence_rows leaves rank empty; assign_global_ranks fills it
    sweep, recs_s = sweep_for([rec(100, 10), rec(300, 30)],
                              [(90, 110), (290, 310)], "plus")
    rows = call_tts.build_tts_evidence_rows(sweep, recs_s, "plus", 0.20,
                                            max_rpm=30)
    rank_i = call_tts.TTS_EVIDENCE_COLS.index("rank")
    assert [r[rank_i] for r in rows] == ["", ""]
    call_tss.assign_global_ranks(rows, call_tts.TTS_EVIDENCE_COLS)
    assert [r[rank_i] for r in rows] == ["2", "1"]


def test_rank_via_build_helper():
    out = build([rec(100, 30), rec(300, 30), rec(500, 10)],
                [(90, 110), (290, 310), (490, 510)])
    by_pos = {r["position"]: r for r in out}
    assert by_pos["100"]["rank"] == "1"          # tie at the top
    assert by_pos["300"]["rank"] == "1"
    assert by_pos["500"]["rank"] == "3"          # next distinct value skips


# ---------------------------------------------------------------------------
# multi-chromosome sweep
# ---------------------------------------------------------------------------

def test_sweep_sign_multichrom_uses_per_chrom_lengths():
    # chr2 peak at P=250 with chrom_len chr2=300: windows [229,249)/[250,270)
    # exist -> gated_zero (no reads). If the wrong (chr1=200) length were
    # used, the windows would clip to empty -> gated_empty instead.
    chrom_len = {"chr1": 200, "chr2": 300}
    peaks = [("chr1", 100.0, "100"), ("chr2", 250.0, "250")]
    sweep = call_tts.sweep_sign(peaks, {"+": []}, chrom_len, "plus")
    by_pos = {d["P"]: d for d in sweep}
    assert by_pos[250]["status"] == "gated_zero"
    assert [d["P"] for d in sweep] == [100, 250]   # global position order