#!/usr/bin/env python3
"""Tests for scripts/detect_primers.py (primer auto-detection).

Covers revcomp, FASTA/FASTQ parsing, edlib hit-rate scoring (forward /
reverse-complement, mutation tolerance), known-kit matching, candidate
collection, and an end-to-end detect() on synthetic reads.

Run with: pixi run test
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

import detect_primers as dp  # noqa: E402

# Real (non-palindromic) kit primers, used as convenient test sequences.
RT = "CTTGCCTGTCGCTCTATCTTCAGAGGAG"
SSPII = "TTTCTGTTGGTGCTGATATTGC"


def _write_fasta(path: Path, seqs: dict[str, str]) -> None:
    path.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))


def _write_fastq(path: Path, reads: list[tuple[str, str]]) -> None:
    lines = []
    for name, seq in reads:
        lines += [f"@{name}", seq, "+", "I" * len(seq)]
    path.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# revcomp
# ---------------------------------------------------------------------------

def test_revcomp():
    assert dp.revcomp("ACGTN") == "NACGT"
    assert dp.revcomp("AAACCC") == "GGGTTT"
    assert dp.revcomp(dp.revcomp("ACGT")) == "ACGT"
    assert dp.revcomp(RT) != RT  # kit primers are not palindromes


# ---------------------------------------------------------------------------
# read_fasta / sample_reads
# ---------------------------------------------------------------------------

def test_read_fasta_uppercases(tmp_path):
    f = tmp_path / "p.fas"
    _write_fasta(f, {"RT": "acgtacgt", "SSPII": "tttggg"})
    assert dp.read_fasta(f) == {"RT": "ACGTACGT", "SSPII": "TTTGGG"}


def test_sample_reads_head_drops_quality(tmp_path):
    f = tmp_path / "r.fastq"
    _write_fastq(f, [(f"read{i}", "ACGT" * 5) for i in range(100)])
    sampled = dp.sample_reads(f, 10)
    assert sampled == ["ACGT" * 5] * 10          # quality lines dropped
    assert len(dp.sample_reads(f, 1000)) == 100  # fewer than n -> all


# ---------------------------------------------------------------------------
# scoring
# ---------------------------------------------------------------------------

def test_score_candidate_forward_and_revcomp():
    reads = [RT + "TTTT" + dp.revcomp(SSPII)] * 2
    rep = dp.score_candidate(reads, {"RT": RT, "SSPII": SSPII}, k=4)
    assert rep["per_primer_hit"] == {"RT": 1.0, "SSPII": 1.0}  # rc detected
    assert rep["full_set_rate"] == 1.0


def test_score_candidate_mutation_tolerance():
    mut_ok = "AA" + RT[2:]     # 2 mismatches  (<= k)
    mut_bad = "AAAAAA" + RT[6:]  # 6 mismatches (>  k)
    rep = dp.score_candidate([mut_ok, mut_bad], {"RT": RT}, k=4)
    assert rep["per_primer_hit"]["RT"] == 0.5


def test_score_candidate_no_primer():
    rep = dp.score_candidate(["G" * 60], {"RT": RT}, k=4)
    assert rep["per_primer_hit"]["RT"] == 0.0
    assert rep["full_set_rate"] == 0.0


# ---------------------------------------------------------------------------
# known-kit matching
# ---------------------------------------------------------------------------

def test_match_known_kits_bundled_is_perfect():
    bundled = dp.read_fasta(REPO / "input" / "PCB114_24_primers.fas")
    matches = dp.match_known_kits(bundled)
    assert matches and matches[0]["kit_id"] == "SQK-PCB111.24"
    assert matches[0]["similarity"] == 1.0
    assert set(matches[0]["found"]) == {"RT", "SSPII"}


def test_match_known_kits_none():
    assert dp.match_known_kits({"zzz": "ACGT" * 10}) == []


# ---------------------------------------------------------------------------
# collect_candidates
# ---------------------------------------------------------------------------

def test_collect_candidates(tmp_path):
    (tmp_path / "a.fas").write_text(">a\nACGT\n")
    (tmp_path / "b.fasta").write_text(">b\nACGT\n")
    (tmp_path / "skip.txt").write_text("x")
    assert sorted(p.name for p in dp.collect_candidates([str(tmp_path)])) \
        == ["a.fas", "b.fasta"]
    assert [p.name for p in dp.collect_candidates([str(tmp_path / "a.fas")])] \
        == ["a.fas"]
    assert [p.name for p in dp.collect_candidates([str(tmp_path / "*.fas")])] \
        == ["a.fas"]
    assert dp.collect_candidates([str(tmp_path / "nope.fas")]) == []


# ---------------------------------------------------------------------------
# end-to-end detect()
# ---------------------------------------------------------------------------

def test_detect_end_to_end(tmp_path):
    bundled = dp.read_fasta(REPO / "input" / "PCB114_24_primers.fas")
    good = tmp_path / "good.fas"
    _write_fasta(good, bundled)
    decoy = tmp_path / "decoy.fas"
    _write_fasta(decoy, {"d1": "ACGTACGTACGT", "d2": "TTTTGGCCCAAA"})

    reads = [(f"both{i}", RT + "ACGT" * 10 + SSPII) for i in range(8)]
    reads += [(f"none{i}", "G" * 60) for i in range(2)]
    fq = tmp_path / "enrich.fastq"
    _write_fastq(fq, reads)

    report = dp.detect(fq, [good, decoy], sample_n=100, max_edit=4)
    assert report["selected"] == str(good)
    assert report["full_set_rate"] == pytest.approx(0.8)
    assert report["known_kit"] and report["known_kit"]["kit_id"] == \
        "SQK-PCB111.24"
    text = dp.format_report(report)
    assert "SQK-PCB111.24" in text and "selected" in text


def test_detect_no_candidates_raises(tmp_path):
    fq = tmp_path / "x.fastq"
    _write_fastq(fq, [("r", "ACGT")])
    with pytest.raises(ValueError):
        dp.detect(fq, [], sample_n=10)