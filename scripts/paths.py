#!/usr/bin/env python3
"""Shared output-path conventions for the cappable-seq tools.

Single source of truth for the directory/file layout produced by
pipeline.py (read prep + mapping) and consumed by peaks.py, call_tss.py,
call_tts.py and transcripts.py. All helpers take a repo-root-anchored base
and return paths; nothing here touches the filesystem.
"""

from __future__ import annotations

from pathlib import Path


def sorted_bam(results_dir: Path, sample: str, ident: str, cond: str) -> Path:
    """Sorted, indexed BAM written by pipeline.py's map_<cond> step."""
    return (results_dir / "alignments" / f"BAM_files_{sample}" /
            f"{sample}_{cond}_{ident}.sorted.bam")


def clustered_csv(peaks_dir: Path, sample: str, ident: str, cond: str,
                  end: int, sign: str) -> Path:
    """Clustered-peak CSV written by peaks.py (standard location:
    <results>/peak_calling).

    end: 5 (TSS chain) or 3 (TTS chain); sign: 'plus' or 'minus'.
    """
    return (peaks_dir /
            f"{sample}_{cond}_{ident}.{end}end.{sign}"
            f".peaks.oracle.narrowPeak.counts.clustered.csv")


def fai_for(fasta: Path) -> Path:
    """Index file produced by `samtools faidx` (pipeline.py's fasta_index)."""
    return Path(str(fasta) + ".fai")


def read_fai(path: Path) -> dict[str, int]:
    """{chrom: length} parsed from a `samtools faidx` .fai index."""
    lengths: dict[str, int] = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        lengths[f[0]] = int(f[1])
    return lengths


def tss_dir(results_dir: Path, sample: str, ident: str) -> Path:
    return results_dir / "transcript_boundaries" / f"TSS_{sample}" / f"TSS_{sample}_{ident}"


def tts_dir(results_dir: Path, sample: str, ident: str) -> Path:
    return results_dir / "transcript_boundaries" / f"TTS_{sample}" / f"TTS_{sample}_{ident}"


def tx_dir(results_dir: Path, sample: str, ident: str) -> Path:
    return results_dir / "transcripts" / sample / ident


def annotation_dir(results_dir: Path, sample: str, ident: str) -> Path:
    return results_dir / "annotation" / sample / ident