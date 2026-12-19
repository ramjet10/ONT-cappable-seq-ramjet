#!/usr/bin/env python3
"""Resume-mechanics tests for the restructured tools.

readprepmap.py: the step command hash must (a) change when an interpolated
config value changes, (b) stay backward-compatible with state files written
before the param_hash mechanism existed (suffix only appended when
non-empty).

peaks.py: peak-calling parameters (cluster width, minimum coverage) are
interpolated into each chain's command, so editing them in config.yaml
invalidates exactly the affected chains -- and annotation-only keys must
not invalidate anything (TSS/TTS tuning now lives in call_tss.py/call_tts.py
CLI flags, outside the resume hash entirely).

Run with: pixi run test
"""

from __future__ import annotations

import copy
import hashlib
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import peaks  # noqa: E402
import readprepmap  # noqa: E402


@pytest.fixture(scope="module")
def cfg():
    return readprepmap.load_config(REPO / "config.yaml")


def rmap_hashes(c: dict) -> dict[str, str]:
    steps = readprepmap.build_steps(c, REPO / "config.yaml")
    return {s.name: s.command_hash() for s in steps}


def peaks_hashes(c: dict) -> dict[str, str]:
    return {s.name: s.command_hash() for s in peaks.build_chains(c)}


def changed(base: dict, mod: dict) -> set[str]:
    return {n for n in base if base[n] != mod[n]}


# ---------------------------------------------------------------------------
# readprepmap.py
# ---------------------------------------------------------------------------

def test_threads_change_affects_only_threaded_steps(cfg):
    # threads is interpolated into cutadapt/map commands, so those steps are
    # (correctly) invalidated; pychopper and fasta_index do not use threads.
    base = rmap_hashes(cfg)
    c = copy.deepcopy(cfg)
    c["threads"] = 8
    diff = changed(base, rmap_hashes(c))
    assert diff == {"cutadapt_control", "cutadapt_enriched",
                    "map_control", "map_enriched"}


def test_unchanged_config_is_stable(cfg):
    # rebuilding steps from the same config must yield identical hashes
    assert rmap_hashes(cfg) == rmap_hashes(cfg)


def test_param_hash_suffix_is_backward_compatible(cfg):
    # State files written before the param_hash mechanism existed must stay
    # valid: for steps without param_hash, command_hash() must equal the
    # legacy computation (command + paths + hash_extra digests only).
    for st in readprepmap.build_steps(cfg, REPO / "config.yaml"):
        assert st.param_hash == {}
        h = hashlib.sha256()
        h.update(st.command.encode())
        for p in sorted(st.inputs) + sorted(st.outputs):
            h.update(str(p).encode())
        for p in st.hash_extra:
            h.update(hashlib.sha256(p.read_bytes()).digest())
        assert st.command_hash() == h.hexdigest(), st.name


def test_nonempty_param_hash_changes_the_hash(cfg):
    steps = readprepmap.build_steps(cfg, REPO / "config.yaml")
    st = steps[0]
    before = st.command_hash()
    st.param_hash = {"x": 1}
    assert st.command_hash() != before


# ---------------------------------------------------------------------------
# peaks.py
# ---------------------------------------------------------------------------

def test_cluster_width_tss_invalidates_only_5end_chains(cfg):
    base = peaks_hashes(cfg)
    c = copy.deepcopy(cfg)
    c["cluster width"]["TSS"] = int(c["cluster width"]["TSS"]) + 5
    diff = changed(base, peaks_hashes(c))
    assert diff == {n for n in base if n.startswith("peaks_5end")}


def test_cluster_width_tts_invalidates_only_3end_chains(cfg):
    base = peaks_hashes(cfg)
    c = copy.deepcopy(cfg)
    c["cluster width"]["TTS"] = int(c["cluster width"]["TTS"]) + 5
    diff = changed(base, peaks_hashes(c))
    assert diff == {n for n in base if n.startswith("peaks_3end")}


def test_min_cov_enriched_tss_invalidates_only_enriched_5end(cfg):
    base = peaks_hashes(cfg)
    c = copy.deepcopy(cfg)
    c["minimum coverage"]["enriched"]["TSS"] = \
        int(c["minimum coverage"]["enriched"]["TSS"]) + 3
    diff = changed(base, peaks_hashes(c))
    assert diff == {"peaks_5end_enriched_plus", "peaks_5end_enriched_minus"}


def test_annotation_keys_do_not_affect_peaks(cfg):
    # TSS/TTS tuning lives in call_tss.py/call_tts.py flags now; editing
    # these config keys must not invalidate any peaks chain.
    base = peaks_hashes(cfg)
    c = copy.deepcopy(cfg)
    c["TSS Threshold"] = 99
    c["TTS threshold"] = 99
    c["peak alignment error"] = 99
    c["TSS sequence extraction"] = {"upstream": 1, "downstream": 1}
    c["TTS sequence extraction"] = {"upstream": 1, "downstream": 1}
    assert changed(base, peaks_hashes(c)) == set()


def test_peaks_state_directory_is_separate(cfg):
    # peaks chains must NOT share readprepmap's .pipeline_state directory
    # (readprepmap prunes unknown state files there).
    st = peaks.build_chains(cfg)[0]
    ps = peaks.PeaksStep(**st.__dict__)
    assert ps.state_file().parent.name == ".peaks_state"
    assert st.state_file().parent.name == ".pipeline_state"