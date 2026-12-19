# ONT cappable-seq pipeline (ramjet edition)

Transcription-boundary (TSS/TTS) calling for Oxford Nanopore cappable-seq
data, reimplemented from the Snakemake workflow
[LoGT-KULeuven/ONT-cappable-seq](https://github.com/LoGT-KULeuven/ONT-cappable-seq)
as a single-file Python scheduler with **step-level resume**, parallel step
execution and a **single pixi environment** (upstream needs three conda
envs). Intended for local execution (no Slurm/cluster), one sample per run.

Three helper scripts are copied verbatim from upstream (unlicensed); see
[ATTRIBUTION.md](ATTRIBUTION.md) for attribution and copyright details.

The scientific logic (peak calling, clustering, enrichment-ratio TSS calling,
coverage-drop TTS calling, sequence extraction) follows the upstream workflow;
the TSS/TTS annotation steps are single-pass Python rewrites of upstream's
per-peak bash loops (identical semantics, orders of magnitude faster at
bacterial depth). See *Deviations from upstream* below.

## Quick start

```bash
pixi install                      # one-time; builds the unified env
# edit config.yaml: sample name, fasta/reads paths, threads, thresholds
pixi run run                      # or: pixi run python pipeline.py run
```

Input data layout (large files are gitignored):

```
input/
  fastq_data/<sample>_enrich_*.fastq      # enriched condition
  fastq_data/<sample>_control_*.fastq     # input/control condition
  genome_data/<sample>.fasta              # reference genome (single FASTA)
  PCB114_24_primers.fas                   # kit primers (pychopper)
  primer_config.txt
```

Recommended naming (from upstream): `sampleID_enriched.fastq` /
`sampleID_control.fastq`, where sampleID is the name of your
phage/bacterium of interest for which you want to assess the transcriptome.

The reference FASTA is extracted from the GenBank record if needed:

```python
from Bio import SeqIO
SeqIO.write(next(SeqIO.parse("R7A.gbk", "genbank")), "R7A.fasta", "fasta")
```

## Configuration (`config.yaml`)

| key | meaning |
|---|---|
| `Sample name`, `ID` | sample / run label embedded in output paths |
| `fasta file`, `enriched fastq`, `control fastq` | input paths (repo-relative) |
| `threads` | tool-level threads (minimap2 `-t`, cutadapt `-j`, samtools `-@`) |
| `cluster width`, `minimum coverage` | peak clustering params per boundary type |
| `peak alignment error` | max enriched/control offset still counted as the same peak |
| `TSS Threshold` | keep TSS if enriched RPM / control RPM > threshold |
| `TTS threshold` | keep TTS if coverage drop (1 − down/up) ≥ threshold |
| `TSS/TTS sequence extraction` | getfasta windows around each boundary |

## Pipeline

15 steps in 4 stages (run up to a stage with `--stage`, a subset with
`--only`, `--list` for the full graph):

1. **readprep** – `pychopper_enriched/control` (orientation + full-length
   filtering), `cutadapt_enriched/control` (3′ adapter, poly-A tail, empty
   reads, `--max-aer`, 5′ SSPII/linker).
2. **mapping** – `fasta_index`, `map_enriched/control`
   (minimap2 → samclip → sorted BAM, all piped, no intermediate SAM on
   disk), `index_enriched/control`.
3. **peaks** – six chains (`peaks_5end_{enriched,control}_{plus,minus}`,
   `peaks_3end_enriched_{plus,minus}`): `genomecov -bga` → termseq-style
   `peak_calling.py` → coverage intersect → total-reads join →
   `peak_clustering.r`. (The control 3-end chain is skipped: upstream's TTS
   annotation consumes enriched 3-end peaks only.)
4. **annotation** – `tss` (enriched/control overlap matching + RPM-ratio
   filtering + boundary BEDs + FASTA), `tts` (per-peak upstream/downstream
   coverage ratios + drop filtering + BEDs + FASTA).

Outputs land in `results/` (mirroring upstream's layout); per-step logs in
`results/logs/`, resume state in `results/.pipeline_state/`.

## Resume & failure semantics

A step is skipped only if its state file says *ok*, the command hash
(command line, input/output paths, helper scripts, and the config parameters
the step consumes) is unchanged, all outputs exist, and no input is newer
than the oldest output. Interrupted runs leave no state file, so partial
outputs are always regenerated; failed steps have their partial outputs
deleted and are retried `--retries` times (default 1) before the run stops.
Kill the run at any time and re-run the same command to resume.

### Re-tuning TSS/TTS without re-processing

The annotation parameters (`TSS Threshold`, `peak alignment error`,
`TSS sequence extraction`, `TTS threshold`, `TTS sequence extraction`) are
part of the `tss`/`tts` step hashes. Edit them in `config.yaml` and run a
plain `pixi run python pipeline.py run`: only the affected annotation step
re-runs (seconds–minutes, from the existing clustered-peak CSVs); read
prep, mapping and peak calling stay up-to-date. `--dry-run` shows exactly
what would re-run. To force one step regardless, use
`--force --only tss` (or `tts`).

## CLI

```
python pipeline.py run                # everything not up-to-date
  --stage {readprep,mapping,peaks,annotation}
  --only STEP[,STEP...]               # run exactly these steps
  --force                             # ignore up-to-date state
  --dry-run / --list
  --jobs N                            # parallel steps (default 6)
  --threads N                         # override config 'threads'
  --retries N                         # default 1
  --keep-scratch                      # keep intermediates of successful steps
```

## Deviations from upstream (deliberate)

1. **TSS overlap-matching bug fixed.** Upstream removes exactly-matching
   control peaks with `grep -Fxv -f overlapping_peaks.csv controlPeaks.csv`,
   but the patterns have 4 fields while control lines have 2, so *nothing*
   is ever removed: every control peak (including exact matches) also enters
   the error-margin search and can be reported twice. This repo implements
   the rule's stated intent (exactly-matching control peaks are excluded).
   `scripts/tss_annotate.py --legacy-overlap` reproduces upstream behavior
   bit-for-bit.
2. **`paste` pairing edge case.** Upstream zips enriched/control lookup
   results line-by-line; duplicate `decision_v` ties misalign the streams
   and yield malformed rows. Incomplete pairs are skipped with a warning.
3. **Performance.** The TSS ratio step and both TTS ratio steps loop over
   peaks and re-scan files with awk/bash per peak (days at bacterial depth).
   Here: hash lookups (TSS) and one genome-wide per-base depth pass with a
   Fenwick-tree sweep (TTS). Window/gating/rounding semantics were
   reproduced exactly (see `scripts/tss_annotate.py`,
   `scripts/tts_annotate.py` docstrings and `tests/`).
4. **Robustness fixes.** `mkdir -p` everywhere upstream used bare `mkdir`
   (fails when the dir exists); `python`/`Rscript` invoked explicitly instead
   of `chmod +x ./script`; minimap2 threads from config instead of hardcoded
   `-t 8`; cutadapt `-j {threads}` instead of `-j 0` (resource cap on shared
   machines); SAM never written to disk (piped through samclip → BAM → sort);
   unused deps (idr, deeptools) dropped.
5. **Kit primers.** `PCB114_24_primers.fas` (RT + SSPII) covers the
   SQK-PCB111.24 kit used here; no "PCB119" primer file exists. With R9.4
   error tolerance edlib still finds the (often error-rich) SSPII/RT sites,
   so the upstream primer set works unchanged.
6. **pandas pinned to `<3`.** pychopper 2.7.10 (latest release) calls
   `float(Series)` in its report code; pandas 3 turns that into a hard
   `TypeError`, so pychopper always exits 1 *after* writing all outputs.
   The unified env pins pandas 2.3.x, where it is only a deprecation
   warning. (`peak_calling.py` uses plain pandas operations and is
   unaffected.)

## Testing

`tests/test_equivalence.py` checks the rewritten TSS/TTS annotation against
brute-force references implementing the original awk semantics on synthetic
data; `pixi run test` runs them.

## Attribution & citation

Three helper scripts (`scripts/peak_calling.py`, `scripts/peak_clustering.r`,
`scripts/remove_empty_seqs.py`) are included verbatim from the upstream
repository, which carries no license; see [ATTRIBUTION.md](ATTRIBUTION.md)
for details and copyright notices.

If you use this pipeline, cite the upstream work:

> Putzeys L, Boon M, Lammens EM, Kuznedelov K, Severinov K, Lavigne R.
> Development of ONT-cappable-seq to unravel the transcriptional landscape of
> *Pseudomonas* phages. *Comput Struct Biotechnol J.* 2022;20:2624–2638.
> doi:10.1016/j.csbj.2022.05.034

and refer to the
[original repository](https://github.com/LoGT-KULeuven/ONT-cappable-seq) for
the underlying methods (termseq-style peak calling, cappable-seq protocol).