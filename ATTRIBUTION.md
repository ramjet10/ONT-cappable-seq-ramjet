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

## No copied code

**No code from the upstream repository is included in this repository.**
Every script, tool and test here is an original implementation written for
this reimplementation, including original implementations of upstream's
peak-calling, peak-clustering and empty-read-filtering steps (the upstream
repository ships no license file, so no code was taken from it at any point).
The scientific *methods* those scripts implement — not the code — are
credited below and in the README, and were validated to reproduce upstream's
published outputs on real data (see README, *Deviations from upstream*, and
`tests/`).

Method-level credits (algorithms/approaches this reimplementation follows,
as documented by the upstream workflow):

- Peak calling on strand-specific per-base coverage follows the
  termseq-peaks approach (<https://github.com/NICHD-BSPC/termseq-peaks>).
- Peak clustering follows the approach of microbepore's `end5_detection.R`
  (<https://github.com/felixgrunberger/microbepore>).

No license is asserted for the original code in this repository at this
time; the upstream authors' rights in their own code and publications are
respected by not copying any of it.

If you use this pipeline, please cite the paper above and refer users to the
original repository and publication for the underlying methods and protocol.