# Attribution & licensing notice

This repository is a reimplementation of the ONT-cappable-seq analysis
workflow published by the Laboratory of Gene Technology (LoGT), KU Leuven:

- **Upstream code:** [LoGT-KULeuven/ONT-cappable-seq](https://github.com/LoGT-KULeuven/ONT-cappable-seq)
  (itself a fork of [leenaput/ONT-cappable-seq](https://github.com/leenaput/ONT-cappable-seq)).
- **Paper:** Putzeys L, Boon M, Lammens EM, Kuznedelov K, Severinov K,
  Lavigne R. *Development of ONT-cappable-seq to unravel the transcriptional
  landscape of Pseudomonas phages.* Computational and Structural Biotechnology
  Journal, 2022;20:2624–2638. doi:[10.1016/j.csbj.2022.05.034](https://doi.org/10.1016/j.csbj.2022.05.034)
  (PMID: 35685363, PMCID: PMC9163698).

## Files copied verbatim from upstream

The upstream repository does **not** ship a license file; all rights to its
contents remain with the original authors. The following three files are
included here **unmodified** from the upstream repository, solely for
scientific compatibility with the published pipeline. No license is granted
for them; copyright remains with the Laboratory of Gene Technology, KU Leuven
and its contributors:

| File | Role |
|---|---|
| `scripts/peak_calling.py` | peak calling on strand-specific coverage (based on the termseq-peaks algorithm, <https://github.com/NICHD-BSPC/termseq-peaks>) |
| `scripts/peak_clustering.r` | peak clustering (R/dplyr; approach follows microbepore's `end5_detection.R`, <https://github.com/felixgrunberger/microbepore>) |
| `scripts/remove_empty_seqs.py` | drops empty reads after cutadapt poly-A clipping |

Everything else in this repository (`pipeline.py`, `scripts/tss_annotate.py`,
`scripts/tts_annotate.py`, `tests/`, documentation, configuration) is
original work written for this reimplementation, including the single-pass
rewrites of upstream's per-peak annotation loops (semantics reproduced and
verified; see README, *Deviations from upstream*). No license is asserted for
these files at this time.

If you use this pipeline, please cite the paper above and refer users to the
original repository and publication for the underlying methods and protocol.
