#!/usr/bin/env python3
"""Resume-mechanics tests: config parameters consumed at runtime by the
annotation scripts must be part of the step command hash, so editing e.g.
`TSS Threshold` in config.yaml invalidates only the `tss` step on the next
plain `run` (no upstream re-processing needed).

Run with: pixi run test
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import pipeline  # noqa: E402


@pytest.fixture(scope="module")
def cfg():
    return pipeline.load_config(REPO / "config.yaml")


def hashes(c: dict) -> dict[str, str]:
    steps = pipeline.build_steps(c, pipeline.REPO / "config.yaml")
    return {s.name: s.command_hash() for s in steps}


def changed(base: dict, cfg_mod: dict) -> set[str]:
    mod = hashes(cfg_mod)
    return {n for n in base if base[n] != mod[n]}


def test_tss_threshold_invalidates_only_tss(cfg):
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["TSS Threshold"] = float(cfg["TSS Threshold"]) + 1.5
    assert changed(base, c) == {"tss"}


def test_peak_alignment_error_invalidates_only_tss(cfg):
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["peak alignment error"] = int(cfg["peak alignment error"]) + 3
    assert changed(base, c) == {"tss"}


def test_tss_sequence_extraction_invalidates_only_tss(cfg):
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["TSS sequence extraction"] = {"upstream": 20, "downstream": 0}
    assert changed(base, c) == {"tss"}


def test_tts_threshold_invalidates_only_tts(cfg):
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["TTS threshold"] = float(cfg["TTS threshold"]) + 0.15
    assert changed(base, c) == {"tts"}


def test_tts_sequence_extraction_invalidates_only_tts(cfg):
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["TTS sequence extraction"] = {"upstream": 50, "downstream": 50}
    assert changed(base, c) == {"tts"}


def test_threads_change_leaves_annotation_steps_alone(cfg):
    # threads is interpolated into cutadapt/map commands, so those steps are
    # (correctly) invalidated; the annotation scripts do not use threads.
    base = hashes(cfg)
    c = copy.deepcopy(cfg)
    c["threads"] = 8
    diff = changed(base, c)
    assert diff <= {"cutadapt_control", "cutadapt_enriched",
                    "map_control", "map_enriched"}
    assert "tss" not in diff and "tts" not in diff


def test_unchanged_config_is_stable(cfg):
    # rebuilding steps from the same config must yield identical hashes
    assert hashes(cfg) == hashes(cfg)