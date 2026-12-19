#!/usr/bin/env python3
"""Resume-mechanics tests for the flag-driven tools.

readprepmap.py: the step command hash must (a) change when an interpolated
parameter changes (e.g. threads), (b) stay backward-compatible with state
files written before the param_hash mechanism existed (suffix only appended
when non-empty).

peaks.py: peak-calling parameters (cluster width, minimum coverage) are
interpolated into each chain's command, so changing a parameter invalidates
exactly the affected chains.

There is no config file: all parameters enter via CLI flags, which main()
turns into the plain cfg dicts reproduced below.

Run with: pixi run test
"""

from __future__ import annotations

import copy
import hashlib
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import peaks  # noqa: E402
import readprepmap  # noqa: E402


def rmap_cfg() -> dict:
    """Representative cfg dict, as readprepmap.main() builds it from flags."""
    return {
        "sample": "TEST",
        "id": "TEST",
        "fasta": REPO / "input" / "genome_data" / "TEST.fasta",
        "enriched": REPO / "input" / "fastq_data" / "TEST_enrich.fastq",
        "control": REPO / "input" / "fastq_data" / "TEST_control.fastq",
        "threads": 16,
        "primers": REPO / "input" / "PCB114_24_primers.fas",
        "primer_config": REPO / "input" / "primer_config.txt",
    }


def peaks_cfg() -> dict:
    """Representative cfg dict, as peaks.main() builds it from flags."""
    return {
        "sample": "TEST",
        "id": "TEST",
        "cluster_width": {"TSS": 15, "TTS": 30},
        "minimum_coverage": {
            "enriched": {"TSS": 25, "TTS": 25},
            "control": {"TSS": 2, "TTS": 5},
        },
    }


def rmap_hashes(c: dict) -> dict[str, str]:
    steps = readprepmap.build_steps(c)
    return {s.name: s.command_hash() for s in steps}


def peaks_hashes(c: dict) -> dict[str, str]:
    return {s.name: s.command_hash() for s in peaks.build_chains(c)}


def changed(base: dict, mod: dict) -> set[str]:
    return {n for n in base if base[n] != mod[n]}


# ---------------------------------------------------------------------------
# readprepmap.py
# ---------------------------------------------------------------------------

def test_threads_change_affects_only_threaded_steps():
    # threads is interpolated into cutadapt/map commands, so those steps are
    # (correctly) invalidated; pychopper and fasta_index do not use threads.
    base = rmap_hashes(rmap_cfg())
    c = rmap_cfg()
    c["threads"] = 8
    diff = changed(base, rmap_hashes(c))
    assert diff == {"cutadapt_control", "cutadapt_enriched",
                    "map_control", "map_enriched"}


def test_unchanged_params_are_stable():
    # rebuilding steps from the same params must yield identical hashes
    assert rmap_hashes(rmap_cfg()) == rmap_hashes(rmap_cfg())


def test_param_hash_suffix_is_backward_compatible():
    # State files written before the param_hash mechanism existed must stay
    # valid: for steps without param_hash, command_hash() must equal the
    # legacy computation (command + paths + hash_extra digests only).
    for st in readprepmap.build_steps(rmap_cfg()):
        assert st.param_hash == {}
        h = hashlib.sha256()
        h.update(st.command.encode())
        for p in sorted(st.inputs) + sorted(st.outputs):
            h.update(str(p).encode())
        for p in st.hash_extra:
            h.update(hashlib.sha256(p.read_bytes()).digest())
        assert st.command_hash() == h.hexdigest(), st.name


def test_nonempty_param_hash_changes_the_hash():
    steps = readprepmap.build_steps(rmap_cfg())
    st = steps[0]
    before = st.command_hash()
    st.param_hash = {"x": 1}
    assert st.command_hash() != before


# ---------------------------------------------------------------------------
# peaks.py
# ---------------------------------------------------------------------------

def test_cluster_width_tss_invalidates_only_5end_chains():
    base = peaks_hashes(peaks_cfg())
    c = peaks_cfg()
    c["cluster_width"]["TSS"] += 5
    diff = changed(base, peaks_hashes(c))
    assert diff == {n for n in base if n.startswith("peaks_5end")}


def test_cluster_width_tts_invalidates_only_3end_chains():
    base = peaks_hashes(peaks_cfg())
    c = peaks_cfg()
    c["cluster_width"]["TTS"] += 5
    diff = changed(base, peaks_hashes(c))
    assert diff == {n for n in base if n.startswith("peaks_3end")}


def test_min_cov_enriched_tss_invalidates_only_enriched_5end():
    base = peaks_hashes(peaks_cfg())
    c = peaks_cfg()
    c["minimum_coverage"]["enriched"]["TSS"] += 3
    diff = changed(base, peaks_hashes(c))
    assert diff == {"peaks_5end_enriched_plus", "peaks_5end_enriched_minus"}


def test_sample_change_invalidates_all_chains():
    # sample/id are embedded in every BAM input and CSV output path
    base = peaks_hashes(peaks_cfg())
    c = peaks_cfg()
    c["sample"] = "OTHER"
    c["id"] = "OTHER"
    assert changed(base, peaks_hashes(c)) == set(base)


def test_peaks_state_directory_is_separate():
    # peaks chains must NOT share readprepmap's .pipeline_state directory
    # (readprepmap prunes unknown state files there).
    st = peaks.build_chains(peaks_cfg())[0]
    ps = peaks.PeaksStep(**st.__dict__)
    assert ps.state_file().parent.name == ".peaks_state"
    assert st.state_file().parent.name == ".pipeline_state"