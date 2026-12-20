#!/usr/bin/env python3
"""Tests for call_tss.build_evidence_rows (all-peaks enrichment evidence).

The evidence table scores every enriched candidate TSS (nothing is filtered):
control match within the error window, both RPMs, raw ratio (NA when no
control peak), pseudocount log2 ratio, an evidence label, and abundance
grading (abundance_rel = fraction of the sample's strongest peak; global
competition rank).

Run with: pixi run test
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import call_tss  # noqa: E402


def row(dv, rpm, cov=6, chr_="chr1", win=None):
    """Synthetic clustered-CSV record (dict shape read_clustered returns).

    `win` is an optional (win_start, win_end) pair; when omitted the record
    carries no window columns, exercising build_evidence_rows' 'NA' default.
    """
    rec = {
        "chr": chr_,
        "start_peak": str(dv - 10),
        "end_peak": str(dv + 10),
        "qvalue": "0",
        "prominence": "5",
        "strand_peak": "+",
        "width": "20",
        "start_cov": str(dv - 5),
        "end_cov": str(dv),
        "cov": "3",
        "width_cov": "20",
        "mapped_reads": "1000",
        "full_cov_peak": "6",
        "decision_v": str(dv),
        "index": "0",
        "index1": "1",
        "full_cov_clust": str(cov),
        "RPM": str(rpm),
    }
    if win is not None:
        rec["win_start"], rec["win_end"] = str(win[0]), str(win[1])
    return rec


def as_dict(rows):
    return [dict(zip(call_tss.EVIDENCE_COLS, r)) for r in rows]


def build(enr, ctl, error=2, pc=1.0, sign="plus", max_rpm=None):
    if max_rpm is None:  # strongest peak in this strand == sample reference
        max_rpm = max(float(e["RPM"]) for e in enr)
    return as_dict(call_tss.build_evidence_rows(enr, ctl, sign, error, pc,
                                                max_rpm))


# ---------------------------------------------------------------------------
# column layout
# ---------------------------------------------------------------------------

def test_evidence_columns():
    assert call_tss.EVIDENCE_COLS == [
        "id", "chr", "strand", "position", "start_peak", "end_peak",
        "span_bp", "rpm_enriched", "abundance_rel", "rank", "cov_enriched",
        "control_match", "rpm_control", "cov_control", "ratio",
        "log2_ratio_pc", "evidence",
        "win_start", "win_end",
    ]


def test_evidence_window_carried_and_default():
    # win_start/win_end are carried from the enriched record when present...
    out = build([row(100, 10, win=(99, 101))], [])
    assert out[0]["win_start"] == "99"
    assert out[0]["win_end"] == "101"
    # ...and default to 'NA' when the record has no window columns
    out = build([row(100, 10)], [])
    assert out[0]["win_start"] == "NA"
    assert out[0]["win_end"] == "NA"


def test_evidence_id_and_geometry():
    out = build([row(100, 10)], [])
    r = out[0]
    assert r["id"] == "TSS_plus_chr1_100"
    assert r["strand"] == "plus"
    assert r["position"] == "100"
    assert r["span_bp"] == "21"          # end 110 - start 90 + 1
    assert r["rpm_enriched"] == "10"
    assert r["cov_enriched"] == "6"


# ---------------------------------------------------------------------------
# unmatched -> enriched_only, scored not discarded
# ---------------------------------------------------------------------------

def test_evidence_unmatched_enriched_only():
    out = build([row(100, 38.5)], [])
    r = out[0]
    assert r["control_match"] == "none"
    assert r["rpm_control"] == "0"
    assert r["cov_control"] == "0"
    assert r["ratio"] == "NA"
    assert r["evidence"] == "enriched_only"
    # log2 stays finite via the pseudocount: log2((38.5+1)/(0+1))
    assert float(r["log2_ratio_pc"]) == pytest.approx(math.log2(39.5))


def test_evidence_unmatched_beyond_error_window():
    # control at distance 3 with error=2 must NOT match
    out = build([row(100, 10)], [row(103, 5)])
    assert out[0]["control_match"] == "none"
    assert out[0]["evidence"] == "enriched_only"


# ---------------------------------------------------------------------------
# matched -> ratio + label
# ---------------------------------------------------------------------------

def test_evidence_exact_match_enriched():
    out = build([row(100, 20)], [row(100, 5)])
    r = out[0]
    assert r["control_match"] == "exact"
    assert r["ratio"] == "4"             # 20/5
    assert r["evidence"] == "enriched"   # ratio > 1
    assert r["rpm_control"] == "5"


def test_evidence_exact_match_not_enriched():
    out = build([row(100, 2)], [row(100, 8)])
    r = out[0]
    assert r["control_match"] == "exact"
    assert r["ratio"] == "0.25"
    assert r["evidence"] == "not_enriched"  # ratio <= 1


def test_evidence_error_margin_match():
    # distance 1 and 2 both within error=2
    out = build([row(100, 10)], [row(102, 5)])
    r = out[0]
    assert r["control_match"] == "\u00b12bp"
    assert r["ratio"] == "2"
    assert r["evidence"] == "enriched"


# ---------------------------------------------------------------------------
# best-match selection
# ---------------------------------------------------------------------------

def test_evidence_closest_match_wins():
    # control peaks at distance 1 and 2; closest (distance 1) must win
    out = build([row(100, 10)], [row(102, 100), row(101, 50)])
    r = out[0]
    assert r["control_match"] == "\u00b11bp"
    assert r["rpm_control"] == "50"


def test_evidence_tiebreak_higher_rpm():
    # two control peaks equidistant (100-1 and 100+1); higher RPM wins
    out = build([row(100, 10)], [row(99, 3), row(101, 7)])
    r = out[0]
    assert r["control_match"] == "\u00b11bp"
    assert r["rpm_control"] == "7"


# ---------------------------------------------------------------------------
# pseudocount behaviour
# ---------------------------------------------------------------------------

def test_evidence_pseudocount_equal_rpm_gives_zero():
    # rpm_enriched == rpm_control -> log2((r+pc)/(r+pc)) == 0 for any pc
    for pc in (0.5, 1.0, 2.0):
        out = build([row(100, 25)], [row(100, 25)], pc=pc)
        assert float(out[0]["log2_ratio_pc"]) == pytest.approx(0.0)


def test_evidence_pseudocount_monotone():
    # larger pseudocount compresses the log2 ratio toward 0
    enr, ctl = [row(100, 100)], [row(100, 1)]
    small = float(build(enr, ctl, pc=1.0)[0]["log2_ratio_pc"])
    large = float(build(enr, ctl, pc=10.0)[0]["log2_ratio_pc"])
    assert abs(large) < abs(small)


# ---------------------------------------------------------------------------
# multiple peaks + strand
# ---------------------------------------------------------------------------

def test_evidence_one_row_per_enriched_peak():
    enr = [row(50, 10), row(150, 20), row(250, 30)]
    ctl = [row(150, 5)]
    out = build(enr, ctl)
    assert len(out) == 3
    assert [r["position"] for r in out] == ["50", "150", "250"]
    assert [r["evidence"] for r in out] == ["enriched_only", "enriched",
                                            "enriched_only"]
    ids = [r["id"] for r in out]
    assert len(set(ids)) == len(ids)


def test_evidence_minus_strand_id():
    out = build([row(100, 10)], [], sign="minus")
    assert out[0]["id"] == "TSS_minus_chr1_100"
    assert out[0]["strand"] == "minus"


# ---------------------------------------------------------------------------
# abundance grading: abundance_rel + global rank
# ---------------------------------------------------------------------------

def test_evidence_abundance_rel_fraction_of_max():
    # sample-wide max (200) is larger than any peak here -> fractions
    enr = [row(100, 100), row(200, 50)]
    out = build(enr, [], max_rpm=200)
    assert float(out[0]["abundance_rel"]) == pytest.approx(0.5)
    assert float(out[1]["abundance_rel"]) == pytest.approx(0.25)


def test_evidence_abundance_rel_strongest_is_one():
    # default helper: strongest peak in the batch is the reference -> 1.0
    out = build([row(100, 10), row(200, 40)], [])
    assert float(out[0]["abundance_rel"]) == pytest.approx(0.25)
    assert float(out[1]["abundance_rel"]) == pytest.approx(1.0)


def test_evidence_rank_placeholder_filled_by_assign():
    # build_evidence_rows leaves rank empty; assign_global_ranks fills it
    enr = [row(100, 10), row(200, 30)]
    rows = call_tss.build_evidence_rows(enr, [], "plus", 2, 1.0, max_rpm=30)
    assert [r[call_tss.EVIDENCE_COLS.index("rank")] for r in rows] == ["", ""]
    call_tss.assign_global_ranks(rows)
    assert [r[call_tss.EVIDENCE_COLS.index("rank")] for r in rows] == ["2", "1"]


def test_assign_global_ranks_ties_share_rank():
    # 1224-style competition ranking: equal RPMs share a rank, next value skips
    cols = call_tss.EVIDENCE_COLS
    rpm_i, rank_i = cols.index("rpm_enriched"), cols.index("rank")

    def mk(id_, rpm):
        r = [""] * len(cols)
        r[0], r[rpm_i] = id_, rpm
        return r

    rows = [mk("a", "30"), mk("b", "30"), mk("c", "10"), mk("d", "5")]
    call_tss.assign_global_ranks(rows)
    assert [r[rank_i] for r in rows] == ["1", "1", "3", "4"]
