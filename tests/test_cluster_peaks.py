#!/usr/bin/env python3
"""Tests for scripts/cluster_peaks.py: the 5'-most anchor + confidence-window
logic added for inclusive, precise TSS annotation, plus the cluster-profile
and end-to-end CSV behaviour.

Run with: pixi run test
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import cluster_peaks  # noqa: E402


# ---------------------------------------------------------------------------
# cluster_profile: interval de-duplication across a cluster's peaks
# ---------------------------------------------------------------------------

def test_cluster_profile_dedupes_shared_interval():
    # Two peaks of one cluster both contain the interval [5,10); it must be
    # counted once (depth 3), not twice (depth 6).
    peak_iv = {
        ("c", 0, 10): {(0, 5): 3, (5, 10): 3},
        ("c", 5, 15): {(5, 10): 3, (10, 15): 3},
    }
    profile = cluster_peaks.cluster_profile(
        peak_iv, [("c", 0, 10), ("c", 5, 15)])
    assert profile[0] == 3          # [0,5) only in peak 1
    assert profile[5] == 3          # [5,10) shared -> counted once
    assert profile[10] == 3         # [10,15) only in peak 2
    assert profile[14] == 3
    assert len(profile) == 15       # positions 0..14, no doubling


def test_cluster_profile_missing_peak_is_empty():
    peak_iv = {("c", 0, 10): {(0, 10): 5}}
    assert cluster_peaks.cluster_profile(peak_iv, [("c", 99, 100)]) == {}


# ---------------------------------------------------------------------------
# anchor_and_window
# ---------------------------------------------------------------------------

def test_anchor_window_empty_profile():
    assert cluster_peaks.anchor_and_window({}, "+", 3, 25) is None


def test_anchor_window_plus_simple():
    # single max-depth base, no upstream support to walk into
    profile = {100: 5, 101: 3, 102: 1}
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "+", 3, 25)
    # anchor 100 (max depth); walk 5' stops at 99 (depth 0)
    # window: total 9, target 8.1 -> covers 100,101,102 (cum 9)
    assert (anchor_v, ws, we, width) == (101, 100, 103, 3)


def test_anchor_window_walks_upstream_while_supported():
    # max-depth base 100; bases 99,98 have depth 3 (>= K) so the anchor walks
    # 5' to 98.
    profile = {98: 3, 99: 3, 100: 5, 101: 2}
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "+", 3, 25)
    assert anchor_v == 99           # anchor base 98 + 1
    # window from 98: total 13, target 11.7 -> 98,99,100,101 (cum 13)
    assert (ws, we, width) == (98, 102, 4)


def test_anchor_window_walk_refuses_to_jump_gaps():
    # isolated upstream blips (90, 95) must NOT be picked up across the gap;
    # the contiguous walk stops at the max-depth base 100.
    profile = {90: 4, 95: 3, 100: 5, 101: 2}
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "+", 3, 25)
    assert anchor_v == 101          # anchor stayed at 100
    # window: total 14, target 12.6 -> 100,101 (cum 7), then 102 is zero -> break
    assert (ws, we, width) == (100, 102, 2)


def test_anchor_window_sub_k_base_stops_walk():
    # a base with depth < K blocks the walk even without a full gap
    profile = {98: 3, 99: 1, 100: 5}
    anchor_v, _, _, _ = cluster_peaks.anchor_and_window(profile, "+", 3, 25)
    assert anchor_v == 101          # walk stopped: 99 has depth 1 < 3


def test_anchor_window_max_depth_tie_plus_prefers_5prime():
    # tie at max depth -> most-5' (lowest coord) on + strand
    profile = {100: 5, 101: 3, 102: 5}
    anchor_v, _, _, _ = cluster_peaks.anchor_and_window(
        profile, "+", 0, 25)
    assert anchor_v == 101          # anchor base 100 + 1


def test_anchor_window_max_depth_tie_minus_prefers_5prime():
    # on - strand the most-5' tied base is the highest coord
    profile = {100: 5, 101: 3, 102: 5}
    anchor_v, _, _, _ = cluster_peaks.anchor_and_window(
        profile, "-", 0, 25)
    assert anchor_v == 103          # anchor base 102 + 1


def test_anchor_window_minus_strand_mirror():
    profile = {100: 5, 101: 3, 102: 1}
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "-", 3, 25)
    # anchor starts 100 (max depth), walks 5' (higher coords) to 101 (depth 3)
    assert anchor_v == 102          # anchor base 101 + 1
    # window downstream (lower coords) from 101: total 9, target 8.1
    # -> 101 (3), 100 (cum 8), then 99 is zero -> break; width 2
    assert (ws, we, width) == (100, 102, 2)


def test_anchor_window_stops_at_zero_depth_break():
    # signal break: window stops at a zero-depth base before the 90% target
    profile = {100: 5, 101: 5, 105: 5}
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "+", 0, 25)
    # total 15, target 13.5; cum after 100,101 = 10 < 13.5, 102 is zero -> break
    assert (anchor_v, ws, we, width) == (101, 100, 102, 2)


def test_anchor_window_capped_at_max_window():
    # uniform depth-1 tail never reaches the 90% target within the cap
    profile = {100 + i: 1 for i in range(31)}     # 31 bases, depth 1
    anchor_v, ws, we, width = cluster_peaks.anchor_and_window(
        profile, "+", 0, 25)
    # total 31, target 27.9 needs width 28, but capped at 25
    assert (anchor_v, ws, we, width) == (101, 100, 125, 25)


def test_anchor_window_fraction_boundary():
    # exactly 90% coverage: [100:10, 101:1, 102:1] total 12, target 10.8
    # cum after 100 = 10 < 10.8, after 101 = 11 >= 10.8 -> width 2
    profile = {100: 10, 101: 1, 102: 1}
    _, ws, we, width = cluster_peaks.anchor_and_window(profile, "+", 0, 25)
    assert (ws, we, width) == (100, 102, 2)


# ---------------------------------------------------------------------------
# apply_anchors
# ---------------------------------------------------------------------------

def _anchor_fixture():
    # one peak (chr1:100-110) with intervals [100,105) depth 5 and
    # [105,110) depth 3 -> profile 100..104:5, 105..109:3
    rows = [
        {"chrom": "c", "start_peak": 100, "end_peak": 110,
         "start_cov": 100, "end_cov": 105, "cov": 5},
        {"chrom": "c", "start_peak": 100, "end_peak": 110,
         "start_cov": 105, "end_cov": 110, "cov": 3},
    ]
    dec = [{"chrom": "c", "index1": 1, "start_peak": 100, "end_peak": 110}]
    kept = [{"chrom": "c", "index1": 1, "decision_v": 105,
             "win_start": None, "win_end": None}]
    return rows, dec, kept


def test_apply_anchors_moves_position_and_sets_window():
    rows, dec, kept = _anchor_fixture()
    cluster_peaks.apply_anchors(kept, dec, rows, "+", 3, 25)
    # anchor base 100 (max depth, no upstream support) -> decision_v 101
    assert kept[0]["decision_v"] == 101
    # total 40, target 36 -> cum reaches 37 at width 9 (100..108)
    assert kept[0]["win_start"] == 100
    assert kept[0]["win_end"] == 109


def test_apply_anchors_disabled_keeps_position_and_marks_na():
    rows, dec, kept = _anchor_fixture()
    cluster_peaks.apply_anchors(kept, dec, rows, "+", 0, 25)
    assert kept[0]["decision_v"] == 105        # untouched max-depth position
    assert kept[0]["win_start"] == "NA"
    assert kept[0]["win_end"] == "NA"


# ---------------------------------------------------------------------------
# end-to-end main(): CSV schema + anchored / disabled values
# ---------------------------------------------------------------------------

_COUNTS = (
    "chr1 100 120 . 10 + 100 120 -1 1 chr1 100 105 5 5 1000\n"
    "chr1 100 120 . 10 + 100 120 -1 1 chr1 105 110 3 5 1000\n"
    "chr1 100 120 . 10 + 100 120 -1 1 chr1 110 115 1 5 1000\n"
)


def _run_main(tmp_path, extra):
    counts = tmp_path / "counts.withTR"
    counts.write_text(_COUNTS)
    out = tmp_path / "out.csv"
    argv = ["cluster_peaks.py", str(counts), "+", "15", "5", str(out)] + extra
    rc = cluster_peaks.main(argv)
    assert rc == 0
    with open(out, newline="") as fh:
        return list(csv.reader(fh))


def test_main_end_to_end_anchored(tmp_path):
    table = _run_main(tmp_path, ["--min-5p-support", "3", "--max-window", "25"])
    header, data = table[0], table[1]
    # unnamed row name + 18 named cols + win_start/win_end
    # (csv.reader has already stripped the surrounding quotes)
    assert header[0] == ''
    assert header[-2:] == ['win_start', 'win_end']
    assert len(header) == 21
    assert len(table) == 2          # header + exactly one data row
    rec = dict(zip(header, data))
    # anchor base 100 (max depth) -> decision_v 101
    # window: total 45, target 40.5 -> cum 41 at width 11 (100..110)
    assert rec["decision_v"] == "101"
    assert rec["win_start"] == "100"
    assert rec["win_end"] == "111"


def test_main_end_to_end_anchor_disabled(tmp_path):
    table = _run_main(tmp_path, [])           # no flags -> anchor off
    header, data = table[0], table[1]
    assert len(header) == 21
    assert len(table) == 2
    rec = dict(zip(header, data))
    # decision_v stays at the max-depth decision position (105)
    assert rec["decision_v"] == "105"
    assert rec["win_start"] == "NA"
    assert rec["win_end"] == "NA"