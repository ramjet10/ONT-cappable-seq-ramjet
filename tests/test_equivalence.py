#!/usr/bin/env python3
"""Equivalence tests: optimized TSS/TTS annotation vs. naive brute-force
references that mirror the original upstream awk/bash semantics directly.

Run with: pixi run test
"""

from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import call_tss  # noqa: E402
import call_tts  # noqa: E402


def fmt(x: float) -> str:
    """awk CONVFMT (%.6g) numeric formatting."""
    return f"{x:.6g}"


# ---------------------------------------------------------------------------
# TTS: naive per-peak reference (mirrors upstream PosEffRatios/NegEffRatios)
# ---------------------------------------------------------------------------

def brute_tts(peaks, reads, L, sign, threshold):
    """For every peak: filter eligible reads, build a per-base depth array
    (1-based positions, as bedtools genomecov -d emits), compute the two
    window means, gate, ratio and drop -- the slow way, straight from the
    upstream awk conditions."""
    out = []
    for chrom, dv, _dv_raw in peaks:
        P = int(dv)
        thresh = P - 10 if sign == "plus" else P + 10
        depth = [0] * (L + 2)                  # 1-based indices 1..L
        for s, e in reads:
            if s >= thresh:                    # upstream: $2 < TTS-/+10
                continue
            for pos in range(max(s + 1, 1), min(e, L) + 1):
                depth[pos] += 1
        # upstream awk windows on 1-based positions:
        #   A: TTS-20 <= p < TTS   B: TTS < p <= TTS+20
        a_lo, a_hi = max(P - 20, 1), min(P - 1, L)
        b_lo, b_hi = P + 1, min(P + 20, L)
        nrA = max(0, a_hi - a_lo + 1)
        nrB = max(0, b_hi - b_lo + 1)
        meanA = fmt(sum(depth[a_lo:a_hi + 1]) / nrA) if nrA else None
        meanB = fmt(sum(depth[b_lo:b_hi + 1]) / nrB) if nrB else None

        if sign == "plus":
            if meanA is None or float(meanA) <= 0:
                continue
            if meanB is None:                  # nan >= t is false -> dropped
                continue
            ratio = float(meanB) / float(meanA)
        else:
            if meanB is None or float(meanB) <= 0:
                continue
            if meanA is None:
                continue
            ratio = float(meanA) / float(meanB)
        drop = fmt(1.0 - ratio)
        if float(drop) < threshold:
            continue
        if sign == "plus":
            out.append(f"{chrom} {P} {P - 20} {meanA} {P} {P + 20} "
                       f"{meanB} {fmt(ratio)} {drop}")
        else:
            out.append(f"{chrom} {P} {P + 20} {meanB} {P} {P - 20} "
                       f"{meanA} {fmt(ratio)} {drop}")
    return out


def make_tts_case(seed: int, n_reads: int, n_peaks: int, L: int):
    rng = random.Random(seed)
    reads = []
    for _ in range(n_reads):
        s = rng.randrange(0, L)
        e = s + rng.randrange(50, 500)
        reads.append((s, e))
    reads.sort()
    peaks = []
    for _ in range(n_peaks):
        # include edge positions: near 0, near L (empty-window cases)
        P = rng.choice([1, 2, 5, L - 25, L - 5, L, L - 1,
                        rng.randrange(1, L + 1)])
        peaks.append(("chr1", float(P), str(P)))
    # upstream: sorted numerically by decision_v, de-duplicated
    seen, uniq = set(), []
    for p in sorted(peaks, key=lambda t: t[1]):
        if p[1] not in seen:
            seen.add(p[1])
            uniq.append(p)
    return uniq, reads, L


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("sign", ["plus", "minus"])
def test_tts_equivalence(seed, sign):
    peaks, reads, L = make_tts_case(seed, n_reads=400, n_peaks=120, L=2000)
    threshold = 0.20
    got = call_tts.compute_ratios(peaks, reads, {"chr1": L}, sign,
                                      threshold)
    want = brute_tts(peaks, reads, L, sign, threshold)
    assert got == want


def test_tts_gate_and_threshold():
    """Hand-checked tiny case: peak kept (full coverage drop), peak dropped
    by threshold (symmetric coverage), peak dropped by gate (no upstream
    coverage)."""
    L = 200
    reads = [(0, 100)]          # covers 0-based [0, 100)
    peaks = [("chr1", 50.0, "50"),     # coverage both sides -> drop 0
             ("chr1", 100.0, "100"),   # only upstream coverage -> kept
             ("chr1", 150.0, "150")]   # no upstream coverage -> gate fails
    got = call_tts.compute_ratios(peaks, reads, {"chr1": L}, "plus", 0.20)
    assert len(got) == 1
    f = got[0].split()
    assert f[1] == "100"
    assert float(f[7]) == 0.0        # ratio
    assert float(f[8]) == 1.0        # drop


def test_rangebit_against_naive():
    rng = random.Random(42)
    n = 300
    bit = call_tts.RangeBIT(n)
    depth = [0] * n
    for _ in range(200):
        l = rng.randrange(0, n)
        r = min(n, l + rng.randrange(1, 50))
        bit.range_add(l, r, 1)
        for i in range(l, r):
            depth[i] += 1
    for _ in range(200):
        l = rng.randrange(0, n + 1)
        r = rng.randrange(l, n + 1)
        naive = sum(depth[l:r])
        assert bit.range_sum(l, r) == naive


# ---------------------------------------------------------------------------
# TSS: naive reference for overlap pairs + full ratio chain
# ---------------------------------------------------------------------------

def make_clustered_rows(prefix: str, positions, rpm: dict):
    """Synthetic clustered-CSV rows (one row per peak, unique decision_v)."""
    rows = []
    for i, dv in enumerate(positions):
        rows.append({
            "chr": "chr1",
            "start_peak": str(dv - 10),
            "end_peak": str(dv + 10),
            "qvalue": "0",
            "prominence": str(10 + i),
            "strand_peak": "+" if i % 2 == 0 else "-",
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
            "full_cov_clust": "6",
            "RPM": str(rpm[dv]),
        })
    return rows


def brute_tss(enr, ctl, max_error, threshold, legacy):
    """Naive reference: exact matches (control order), then error-margin
    matches (higher files first, then lower; control order within each),
    ratio = RPM_e/RPM_c, sort by (chr, start), keep ratio > threshold."""
    enr_keys = {(r["chr"], float(r["decision_v"])) for r in enr}
    ctl_keys = {(r["chr"], float(r["decision_v"])): r for r in ctl}

    exact = [r for r in ctl
             if (r["chr"], float(r["decision_v"])) in enr_keys]
    remaining = (ctl if legacy else
                 [r for r in ctl
                  if (r["chr"], float(r["decision_v"])) not in enr_keys])

    pairs = [(r["chr"], float(r["decision_v"]),
              r["chr"], float(r["decision_v"])) for r in exact]
    for direction in (1, -1):
        for error in range(1, max_error + 1):
            for r in remaining:
                dv = float(r["decision_v"]) + direction * error
                if dv > 0 and (r["chr"], dv) in enr_keys:
                    pairs.append((r["chr"], dv,
                                  r["chr"], float(r["decision_v"])))

    enr_by = {(r["chr"], float(r["decision_v"])): r for r in enr}
    rows = []
    for ce, dve, cc, dvc in pairs:
        e, c = enr_by[(ce, dve)], ctl_by_key(ctl, cc, dvc)
        ratio = float(e["RPM"]) / float(c["RPM"]) if float(c["RPM"]) else \
            float("inf")
        rows.append([e["chr"], e["start_peak"], e["end_peak"],
                     e["decision_v"], e["prominence"], e["full_cov_clust"],
                     e["RPM"],
                     c["chr"], c["start_peak"], c["end_peak"],
                     c["decision_v"], c["prominence"], c["full_cov_clust"],
                     c["RPM"], fmt(ratio)])
    rows.sort(key=lambda r: (r[0], int(float(r[1]))))
    return [r for r in rows if float(r[14]) > threshold]


def ctl_by_key(ctl, chrom, dv):
    for r in ctl:
        if r["chr"] == chrom and float(r["decision_v"]) == dv:
            return r
    raise KeyError((chrom, dv))


def test_tss_pair_order_and_matching():
    """build_overlap_pairs: exact first, then higher_1..N, then lower_1..N;
    both directions checked independent of strand (upstream expand over
    symb=[higher, lower])."""
    enr = make_clustered_rows("e", [100, 200, 302, 398], {100: 5, 200: 5,
                                                           302: 5, 398: 5})
    ctl = make_clustered_rows("c", [100, 250, 300, 400], {100: 1, 250: 1,
                                                           300: 2, 400: 1})
    pairs = call_tss.build_overlap_pairs(enr, ctl, max_error=2,
                                             legacy=False)
    # exact: (100,100); remaining = [250, 300, 400]
    # higher_1: 300+1=301 no; 400+1=401 no; 250+1 no
    # higher_2: 300+2=302 yes -> (302, 300); 400+2 no; 250+2 no
    # lower_1: 250-1 no; 300-1 no; 400-1 no
    # lower_2: 250-2 no; 300-2=298 no; 400-2=398 yes -> (398, 400)
    assert pairs == [
        ("chr1", 100.0, "chr1", 100.0),
        ("chr1", 302.0, "chr1", 300.0),
        ("chr1", 398.0, "chr1", 400.0),
    ]


def test_tss_legacy_keeps_exact_matches_in_error_search():
    enr = make_clustered_rows("e", [100, 102], {100: 5, 102: 5})
    ctl = make_clustered_rows("c", [100, 105], {100: 1, 105: 1})
    # fixed semantics: exact (100) excluded from error search; 105 matches
    # nothing within +-2 -> only the exact pair
    pairs_fixed = call_tss.build_overlap_pairs(enr, ctl, 2, legacy=False)
    assert pairs_fixed == [("chr1", 100.0, "chr1", 100.0)]
    # legacy (upstream bug): 100 also enters the error search -> 100+2=102
    # matches the enriched peak at 102
    pairs_legacy = call_tss.build_overlap_pairs(enr, ctl, 2, legacy=True)
    assert ("chr1", 102.0, "chr1", 100.0) in pairs_legacy


def test_tss_ratio_chain_end_to_end(tmp_path):
    """annotate_sign vs brute_tss on synthetic clustered CSVs."""
    enr_pos = [50, 150, 251, 350, 450]
    ctl_pos = [50, 152, 250, 355, 449]
    enr = make_clustered_rows("e", enr_pos,
                              {p: v for p, v in zip(enr_pos, [10, 2, 8, 1,
                                                              0.5])})
    ctl = make_clustered_rows("c", ctl_pos,
                              {p: v for p, v in zip(ctl_pos, [1, 1, 4, 5,
                                                              0.5])})

    for sign in ("plus", "minus"):
        paths = {
            "tss_dir": tmp_path,
            "sample": "S", "ident": "I",
        }
        call_tss.annotate_sign(sign, enr, ctl, paths, threshold=1,
                               max_error=2, legacy=False)
        got = [line.split(",") for line in
               (tmp_path / f"enr_ratios_S_I.{sign}.csv").read_text()
               .splitlines()]
        want = brute_tss(enr, ctl, 2, 1, legacy=False)
        assert got == want, f"{sign}: {got} != {want}"


def test_tss_reader_handles_both_layouts(tmp_path):
    base = make_clustered_rows("x", [10], {10: 1})[0]
    # read_clustered always yields the 18 named cols plus win_start/win_end
    # ('NA' when the file has no window columns).
    expected_no_win = {**base, "win_start": "NA", "win_end": "NA"}

    def write(path, header_extra, row_extra, rowname):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            head = ([""] if rowname else []) + call_tss.CLUSTERED_COLS \
                + header_extra
            w.writerow(head)
            w.writerow(([1] if rowname else [])
                       + [base[c] for c in call_tss.CLUSTERED_COLS]
                       + row_extra)

    # leading row-name column, no window columns
    with_rowname = tmp_path / "with.csv"
    write(with_rowname, [], [], rowname=True)
    # no row-name column, no window columns
    without = tmp_path / "without.csv"
    write(without, [], [], rowname=False)
    assert call_tss.read_clustered(with_rowname) == [expected_no_win]
    assert call_tss.read_clustered(without) == [expected_no_win]

    # leading row-name column + trailing window columns
    with_window = tmp_path / "window.csv"
    write(with_window, call_tss.WINDOW_COLS, ["9", "11"], rowname=True)
    assert call_tss.read_clustered(with_window) == \
        [{**base, "win_start": "9", "win_end": "11"}]


def test_awk_div_semantics():
    assert call_tss.awk_div("3", "2") == 1.5
    assert call_tss.awk_div("0", "0") != call_tss.awk_div("0", "0")
    import math
    assert math.isnan(call_tss.awk_div("0", "0"))
    assert call_tss.awk_div("5", "0") == float("inf")
    assert call_tss.awk_div("-5", "0") == float("-inf")