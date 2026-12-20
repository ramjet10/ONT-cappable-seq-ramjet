# ONT cappable-seq pipeline (ramjet edition)

Transcription-boundary (TSS/TTS) calling for Oxford Nanopore cappable-seq
data, reimplemented from the Snakemake workflow
[LoGT-KULeuven/ONT-cappable-seq](https://github.com/LoGT-KULeuven/ONT-cappable-seq)
as **five standalone tools** with step-level resume, parallel execution and
a **single pixi environment** (upstream needs three conda envs). Intended
for local execution (no Slurm/cluster), one sample per run.

The split lets you re-tune any downstream stage without re-processing the
expensive upstream ones:

| tool | stage | inputs | parameters |
|---|---|---|---|
| `readprepmap.py` | 1. read prep + mapping | FASTQs + genome | CLI flags |
| `peaks.py` | 2. peak calling | sorted BAMs | CLI flags |
| `call_tss.py` | 3. TSS calling | 5′ peak CSVs | CLI flags |
| `call_tts.py` | 4. TTS calling | 3′ peak CSVs + BAM | CLI flags |
| `transcripts.py` | 5. transcript annotation | evidence tables + BAM | CLI flags |
| `annotate.py` | 6. genome annotation | GenBank + transcripts table | CLI flags |

All code in this repository is original (no code is copied from upstream);
the scientific methods are attributed in [ATTRIBUTION.md](ATTRIBUTION.md).

The scientific logic (peak calling, clustering, enrichment-ratio TSS calling,
coverage-drop TTS calling, sequence extraction) follows the upstream workflow;
the TSS/TTS annotation tools are single-pass Python rewrites of upstream's
per-peak bash loops (identical semantics, orders of magnitude faster at
bacterial depth). See *Deviations from upstream* below.

## Intended input data

This pipeline was built and validated for a specific library design that
**differs from the paper's in two important ways**:

| condition | this repo's design | paper's design |
|---|---|---|
| enriched | cappable-seq capture library, ONT direct-cDNA (SQK-PCB111.24/114.24 kit primers, auto-detected), **not** rRNA-depleted | same |
| control | same RNA, **rRNA-depleted**, no capture | total RNA, no depletion (>97.5% of reads are rRNA/tRNA) |
| spike-in | **none** | spike-in, used to calibrate the TSS ratio thresholds |

Consequences for interpretation:

- **The paper's calibrated TSS thresholds (16.7–40.9) do not transfer.**
  With no spike-in there is no external normalization, and the rRNA-depleted
  control carries a much higher mRNA fraction than the paper's total-RNA
  control, so `RPM_enriched / RPM_control` ratios are systematically
  *lower* than in the paper's design at identical positions. The repo
  default (`--threshold 1`) is a starting point, not a calibrated cut.
- **This is why `call_tss.py` also emits the unfiltered evidence table**
  (see *Enrichment evidence table*): every candidate TSS gets an enrichment
  score and an abundance grade, so you can weigh the evidence yourself
  instead of trusting a single threshold.
- **Residual rRNA/tRNA in the enriched library** (no depletion step)
  slightly deflates `RPM_enriched` — a compositional bias of
  total-mapped-reads normalization shared with the upstream method.

Validation data: *Mesorhizobium japonicum* R7A (single-chromosome genome
`NZ_CP051772.1`), run at two depths — 3.51M enriched vs 12.5M control reads
(`--id R7A`, ~26 min on 32 cores) and 3.01M enriched vs 9.42M control reads
(`--id R7A_all`, deeper 5′ coverage: 14,790 TSS candidates vs 9,482). The
pipeline is organism-agnostic, but the peak-calling defaults (cluster widths,
min-cov gates) reflect bacterial-scale depth and may need retuning for
eukaryotic or lower-depth data.

## Quick start

```bash
pixi install                      # one-time; builds the unified env
pixi run python readprepmap.py run --sample R7A \
    --fasta input/genome_data/R7A.fasta \
    --enriched input/fastq_data/R7A_enrich_notrim_sup.fastq \
    --control input/fastq_data/R7A_control_notrim_sup.fastq   # stage 1
pixi run python peaks.py --sample R7A                         # stage 2
pixi run python call_tss.py --sample R7A --id R7A             # stage 3: TSS
pixi run python call_tts.py --sample R7A --id R7A             # stage 4: TTS
pixi run python transcripts.py --sample R7A --id R7A          # stage 5: transcripts
pixi run python annotate.py --sample R7A --id R7A             # stage 6: genome annotation
```

Input data layout (large files are gitignored):

```
input/
  fastq_data/<sample>_enrich_*.fastq      # enriched condition
  fastq_data/<sample>_control_*.fastq     # input/control condition
  genome_data/<sample>.fasta              # reference genome (single FASTA)
  genome_data/*.gbff                      # reference GenBank (stage 6, optional
                                          #   --gbk override; auto-discovered)
  genome_data/ncbi_dataset/**/genomic.gff # RefSeq GFF (stage 6 reference track,
                                          #   optional; auto-discovered)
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

## Inputs & parameters (CLI flags)

There is no config file — every tool takes its inputs and parameters as
flags (`--help` on each tool for the full list).

`readprepmap.py` (stage 1):

| flag | meaning |
|---|---|
| `--sample`, `--id` | sample / run label embedded in output paths (`--id` defaults to `--sample`) |
| `--fasta`, `--enriched`, `--control` | input paths (required) |
| `--threads` | tool-level threads (minimap2 `-t`, cutadapt `-j`, samtools `-@`; default `min(16, cpu_count)`) |
| `--primers` | explicit pychopper primer FASTA; **skips auto-detection** (default: auto-detect — see below) |
| `--primers-dir` | directory of candidate primer FASTAs scanned by auto-detection (default `input/`) |
| `--primer-config` | pychopper orientation config (default `input/primer_config.txt`) |
| `--sample-reads`, `--max-edit` | auto-detection tuning (default 20000 reads, edlib edit distance 4) |

### Primer auto-detection

By default `readprepmap.py` does **not** hardcode the primers — it verifies
them against your reads before pychopper starts (via `scripts/detect_primers.py`):

1. **Scan** a sample of the enriched FASTQ (default 20 000 reads) with edlib
   against every candidate FASTA in `--primers-dir` (forward *and*
   reverse-complement, infix), and pick the set carried by the most reads.
2. **Confirm** the winner's per-primer hit rates.
3. **Cross-check** its sequences against a table of known ONT cDNA kits
   (`KNOWN_KITS` in `scripts/detect_primers.py`); a perfect match is reported
   as high confidence, and a mismatch between the matched kit's orientation and
   `--primer-config` is warned about.

The decision is echoed to stdout, appended to `results/logs/primer_detection.log`
and recorded in `results/.primer_selection.json`, so every run shows *why* a
primer set was chosen. Pass `--primers PATH` to bypass detection and use a file
verbatim. On the R7A data this reports `full pair 80.5% [RT 86.8%, SSPII 90.7%]`
and a perfect match to **SQK-PCB111.24 / SQK-PCB114.24**. You can also run the
check on its own:

```bash
pixi run python scripts/detect_primers.py --fastq input/fastq_data/R7A_enrich_notrim_sup.fastq
```

`peaks.py` (stage 2) — peak-calling parameters (defaults = upstream paper,
except the two enriched gates and the 5′ anchor, see notes below):

| flag | default |
|---|---|
| `--cluster-width-tss` / `--cluster-width-tts` | 15 / 30 |
| `--min-cov-enriched-tss` / `--min-cov-enriched-tts` | **5** / **10** |
| `--min-cov-control-tss` / `--min-cov-control-tts` | 2 / 5 |
| `--anchor-min-5p-support` / `--anchor-max-window` | 3 / 25 |

> **Why the 3′ gate is 10, not the upstream 25.** 3′-end coverage is intrinsically
> sparser than 5′ (ONT reads truncate before reaching a true terminator), so the
> symmetric 25/25 gate discards real low-coverage terminators and those
> transcripts can never be linked. On R7A, lowering the enriched 3′ gate
> 25 → 10 nearly doubles the read-confirmed transcripts (756 → 1,413 distinct
> TSSs); the recovered transcripts overlap RefSeq CDS at 83% (vs 55% for the
> cov ≥ 25 set) and carry higher TSS enrichment, so they are real, mostly-coding
> RNAs — not noise. Nothing is discarded: `call_tts.py` still labels every 3′ end
> `passed`/`dropped` by its coverage-drop signature, so the strict set stays
> selectable downstream.

> **Why the 5′ gate is 5, not the upstream 25.** The upstream control library is
> rRNA-depleted total RNA with no spike-in, so its absolute 5′ threshold is not
> transferable (this repo's philosophy is *score, don't cut*). On R7A, lowering
> the enriched 5′ gate 25 → 5 grows the candidate set 2,875 → 9,482 TSSs and
> lifts RefSeq gene association (within 200 bp upstream-of-or-in a CDS) from 81%
> to 88%; the TSSs newly recovered by lowering the gate are overwhelmingly
> gene-associated, i.e. the lowered gate recovers real, mostly-genic TSSs rather
> than noise. Nothing is dropped either way: `call_tss.py` scores every candidate
> (enrichment ratio + abundance grade), so the strict cov ≥ 25 set stays
> selectable downstream via `--threshold` / the evidence table.

> **5′-most anchor + per-TSS confidence window (5′ chains only).** 5′ coverage is
> asymmetric: downstream pile-ups are often degradation/processing products, so
> the max-depth base is not necessarily the true transcription start. For the four
> 5′ (TSS) chains, `scripts/cluster_peaks.py` moves each kept cluster's reported
> position off the max-depth base onto the **most-5′ supported start**: from the
> max-depth base (ties → most-5′) it walks 5′ while the per-base 5′-start depth is
> ≥ `--anchor-min-5p-support` (a *contiguous* walk, so it never jumps a gap to an
> isolated upstream noise blip), and records a **confidence window** — the
> downstream run of 5′ starts covering ≥ 90% of the cluster's total starts,
> stopping at a zero-depth break and capped at `--anchor-max-window` (default
> 25 bp; tight TSSs come out 1–2 bp). The coverage gate is untouched — only the
> reported position and the window move. The anchor replaces `decision_v` in the
> same bed_end frame, so every downstream consumer is unchanged, and the window
> is carried through `call_tss.py` (`win_start`/`win_end` in the evidence table)
> into `annotate.py`, where each TSS site feature spans its measured window and
> is named with a precision grade (see *Genome annotation*). 3′ (TTS) chains are
> never anchored (their 3′-end position keeps the max-depth convention), and
> `--anchor-min-5p-support 0` disables anchoring entirely.

TSS/TTS tuning lives in the CLI flags of `call_tss.py` / `call_tts.py`
(see *Re-tuning* below), so annotation can be iterated freely without
re-processing anything upstream.

## Workflow

1. **`readprepmap.py`** (9 steps, 2 stages): `pychopper_enriched/control`
   (orientation + full-length filtering), `cutadapt_enriched/control`
   (3′ adapter, poly-A tail, empty reads, `--max-aer`, 5′ SSPII/linker),
   `fasta_index`, `map_enriched/control`
   (minimap2 → samclip → sorted BAM, all piped, no intermediate SAM on
   disk), `index_enriched/control`.
2. **`peaks.py`** (6 chains): `peaks_5end_{enriched,control}_{plus,minus}`,
   `peaks_3end_enriched_{plus,minus}`: `genomecov -bga` →
   `scripts/call_peaks.py` → coverage intersect → total-reads join →
   `scripts/cluster_peaks.py`. (The control 3-end chain is skipped: upstream's
   TTS annotation consumes enriched 3-end peaks only.)
3. **`call_tss.py`**: enriched/control 5′-peak overlap matching + RPM-ratio
   filtering + boundary BEDs + FASTA, plus an all-peaks enrichment evidence
   table (see *Enrichment evidence table*).
4. **`call_tts.py`**: per-peak upstream/downstream coverage ratios + drop
   filtering + BEDs + FASTA, plus an all-peaks evidence table (see *TTS
   evidence table*).
5. **`transcripts.py`**: pairs the TSS/TTS boundaries with the full-length
   enriched reads that connect them and annotates the transcript repertoire
   (see *Transcript annotation*). Pure consumer — no resume state, re-run
   freely.
6. **`annotate.py`**: maps the transcripts table onto the reference GenBank
   record and emits the NCBI submission artifact set — annotated `.gb`
   (transcripts + statistics-named TSS/TTS site annotations), combined GFF3
   (RefSeq + predictions), genome FASTA, table2asn `.tbl` and submission
   notes (see *Genome annotation*). Pure consumer — re-run freely.

Outputs land in `results/` (mirroring upstream's layout); per-step logs in
`results/logs/`, resume state in `results/.pipeline_state/` (stages 1–2) and
`results/.peaks_state/` (stage 2).

## Resume & failure semantics

`readprepmap.py` and `peaks.py` skip a step/chain only if its state file
says *ok*, the command hash (command line, input/output paths and helper
script contents) is unchanged, all outputs exist, and no input is newer than
the oldest output. Interrupted runs leave no state file, so partial outputs
are always regenerated; failed steps have their partial outputs deleted and
are retried `--retries` times (default 1) before the run stops. Kill the
run at any time and re-run the same command to resume.

`call_tss.py` / `call_tts.py` / `transcripts.py` / `annotate.py` always run
(they take seconds–minutes) and write to a fresh `--outdir` if you want to
compare parameter choices side by side.

### Re-tuning TSS/TTS without re-processing

Every annotation parameter is a CLI flag, so you can iterate as often as
you like — nothing upstream is re-computed:

```bash
pixi run python call_tss.py --sample R7A --threshold 2        # stricter ratio
pixi run python call_tss.py --sample R7A --error 3            # wider overlap match
pixi run python call_tts.py --sample R7A --threshold 0.3      # stricter drop
pixi run python call_tts.py --sample R7A --upstream 50 --downstream 50
```

Outputs go to the standard `results/transcript_boundaries/...` directory by
default; pass `--outdir /some/where` to keep experiments separate. Defaults
match the upstream paper (TSS: threshold 1, error 2, windows 40/0; TTS:
threshold 0.20, windows 30/30). Re-calling peaks with different clustering
parameters is just flags on `peaks.py` (e.g. `--cluster-width-tss 20`) —
only the affected chains re-run.

## Enrichment evidence table

Every `call_tss.py` run also writes `tss_evidence_<sample>_<id>.csv`
(position-sorted, one row per enriched candidate TSS — **nothing is
filtered out**) so the weight of evidence is available for downstream
annotation instead of being hidden behind a threshold:

| column | meaning |
|---|---|
| `id` | stable peak ID `TSS_<strand>_<chr>_<position>` — join key for annotation |
| `chr`, `strand`, `position` | TSS position (`decision_v`) and strand |
| `start_peak`, `end_peak`, `span_bp` | peak geometry from the clustered CSV |
| `rpm_enriched` | enriched-library RPM (depth-normalized coverage) |
| `abundance_rel` | `rpm_enriched / max(rpm_enriched)` over the whole sample — the strongest candidate TSS gets 1.0; compare any two rows to read their relative expression (e.g. neighboring TSSs of different genes, or a strong TSS vs its weak neighbor) |
| `rank` | global competition rank by `rpm_enriched` (1 = strongest; equal peaks share a rank) |
| `cov_enriched` | raw reads in the enriched cluster |
| `control_match` | `none` / `exact` / `±1bp` / `±2bp` — best control peak within `--error` |
| `rpm_control`, `cov_control` | control values (0 when `control_match` is `none`) |
| `ratio` | `RPM_enriched / RPM_control` (`NA` when no control peak) |
| `log2_ratio_pc` | `log2((rpm_e + pc) / (rpm_c + pc))`, pc = `--pseudocount` (default 1) — finite even for enriched-only peaks |
| `evidence` | `enriched_only` (no control peak) / `enriched` (ratio > 1) / `not_enriched` (ratio ≤ 1) |
| `win_start`, `win_end` | 0-based half-open span of the TSS's 5′-most-anchor confidence window (from `scripts/cluster_peaks.py`; `NA` when anchoring was off) — the region the 5′ starts actually concentrate in, carried through so annotation can render each TSS at its measured precision |

Best-control-peak selection: closest position wins; ties broken by higher
control RPM, then lower position. The table is purely additive — the
threshold-filtered `enr_ratios_*.csv`, BED and FASTA outputs are unchanged.
Note that with an rRNA-depleted control and no spike-in, the paper's
spike-in-calibrated thresholds (16.7–40.9) do not transfer (the depleted
control carries more mRNA, so RPM ratios are systematically lower than in
the paper's design) — which is exactly why this table scores every
candidate instead of cutting at one. For annotating genomes with
full-length transcripts, join on `id` and rank by `ratio`,
`log2_ratio_pc`, `abundance_rel` or `cov_enriched` as suits your evidence
model.

## TTS evidence table

Every `call_tts.py` run also writes `tts_evidence_<sample>_<id>.csv`
(position-sorted, one row per enriched candidate 3′-end peak — **nothing
is filtered out**). TTS calling never uses the control, so the drop
threshold is the *only* place candidates can be lost — on the R7A
validation data, 289 of 758 candidate 3′-ends (38%) fall below
`--threshold 0.20` and would otherwise vanish without a trace:

| column | meaning |
|---|---|
| `id` | stable peak ID `TTS_<strand>_<chr>_<position>` — join key for annotation |
| `chr`, `strand`, `position` | 3′-end position (`decision_v`) and strand |
| `rpm_enriched` | enriched-library RPM of the 3′-end peak |
| `abundance_rel` | `rpm_enriched / max(rpm_enriched)` over all candidate 3′-ends — the strongest gets 1.0; same convention as the TSS table |
| `rank` | global competition rank by `rpm_enriched` (1 = strongest; equal peaks share a rank) |
| `mean_upstream`, `mean_downstream` | mean per-base depth in the 20-bp windows around the 3′-end, **gene-oriented**: `mean_upstream` is the window on the transcript's 5′ side for both strands |
| `ratio` | `mean_downstream / mean_upstream`, computed from the `%.6g`-formatted means exactly like the upstream awk chain |
| `drop` | `1 − ratio` — the statistic the threshold filters on |
| `status` | `passed` (drop ≥ threshold) / `dropped` (below) / `gated_zero` (no coverage in the gate window) / `gated_empty` (window clipped to empty at a chromosome end) — the two `gated` states are dropped silently by upstream |

The `passed` rows correspond 1:1 with the threshold-filtered
`eff_ratios_*.drop.coverage` outputs, which stay upstream-faithful; the
table is purely additive. For annotating genomes, join on `id` and weigh
`drop` together with `rpm_enriched`/`abundance_rel`: a 90% coverage drop
seen in a handful of reads is weaker evidence for a real 3′-end than a
30% drop backed by thousands.

## Transcript annotation

`transcripts.py` (stage 5) turns the boundary calls into a transcript
annotation: it pairs every called TSS with every called TTS that full-length
enriched reads physically connect, and keeps the weight of evidence of both
ends on each row.

```bash
pixi run python transcripts.py --sample R7A --id R7A
# flags: --tolerance 15 (bp end-matching window), --min-spanning 1
```

**Pairing rule.** Every mapped read contributes its 5′ and 3′ alignment
ends (orientation-resolved per strand). A read supports a transcript when
its 5′ end falls within ±`--tolerance` bp of a called TSS and its 3′ end
within the same window of a called TTS, same strand, in transcript
orientation (TSS upstream of TTS). The default tolerance of 15 bp reflects
the empirical end-offset distribution on the R7A validation data: both ends
peak sharply within ~5 bp of the called decision position, with a flat
alignment-noise tail beyond ~10 bp. Reads matching several boundaries within
the window contribute to every combination; both-ends-matched reads in the
wrong orientation are counted as discordant (0 on R7A) and never pair.

**Nothing is filtered; spanning reads only ever ADD evidence.** ONT reads
are frequently truncated, so most boundaries have no full-length read
linkage — a missing link is not evidence against a transcript. Every
boundary therefore ends up annotated:

| `linkage` | meaning |
|---|---|
| `observed` | ≥ `--min-spanning` concordant full-length reads connect TSS↔TTS |
| `tss_only` | TSS with no observed partner — predicted transcript, TSS evidence only |
| `tts_only` | TTS with no observed partner — predicted transcript, TTS evidence only |

Outputs (`results/transcripts/<sample>/<ident>/`):

- `transcripts_<sample>_<id>.csv` — one row per annotated transcript:
  coordinates + length, `spanning_reads`, a competition `rank` (observed
  rows only, by spanning reads), one-end support (`tss_5prime_reads`,
  `tts_3prime_reads` — reads whose 5′/3′ end matches the boundary, paired
  or not), join keys (`tss_id`, `tts_id`) into the two evidence tables, the
  boundaries' evidence columns inherited verbatim (`tss_evidence`,
  `tss_ratio`, `tss_rpm_enriched`, `tss_rank`, `tts_status`, `tts_drop`,
  `tts_rpm_enriched`, `tts_rank`), and `n_tss_partners` /
  `n_tts_partners` — how many distinct transcripts share each endpoint
  (≥ 2 flags an alternative promoter / terminator; shared endpoints stay
  distinct rows). Read names are not emitted (counts only).
- `transcripts_<sample>_<id>.bed` — observed transcripts only, for genome
  browsers (score = spanning-read count).

On the R7A validation data: 2,875 TSS + 758 TTS candidates → **3,700
annotated transcripts** (1,575 observed, 2,119 `tss_only`, 6 `tts_only`),
0 discordant. The strongest observed transcript is an 82-bp leader with
74,238 spanning reads; two identical 2,552-bp operons 7.5 kb apart each
carry 48,819 spanning reads (repeated family — reads spread across the
copies, both reported); one shared 3′-end peak anchors 33 well-supported
alternative promoters. Rows whose TSS is `not_enriched` or whose TTS is
`dropped` still appear (163 observed rows have a `not_enriched` TSS): the
evidence columns carry the weight, the table does not pre-judge.

## Genome annotation

`annotate.py` (stage 6) turns the transcript repertoire into an annotated
genome ready for NCBI submission. It is a pure consumer of the transcripts
table (the self-contained evidence join) and adds **no new calling logic**.

```bash
pixi run python annotate.py --sample R7A --id R7A
# optional: --gbk F --tx F --tss-evidence F --tts-evidence F --ref-gff F
#           --coding-key mRNA --noncoding-key ncRNA --locus-prefix cappable
#           --predicted-length 1000 --terminator-window 25 --only-observed
#           --tx-key KEY        (pin ALL transcripts to one key, disable the split)
#           --site-key KEY      (feature key for the TSS/TTS site annotations)
#           --site-window 25    (display window for the site features)
#           --keep-all-transcripts (disable transcript-noise reduction)
#           --min-tx-5p N       (drop predicted transcripts below N 5'-end reads)
```

**Inputs.** The reference GenBank flatfile (auto-discovered from
`input/genome_data/*.gbff|*.gb`, or `--gbk`) plus the transcripts CSV from
stage 5. The TSS/TTS evidence tables are loaded opportunistically to enrich
the `/note` fields (abundance grades); the official RefSeq GFF
(`input/genome_data/ncbi_dataset/**/genomic.gff`, auto-discovered or
`--ref-gff`) becomes the reference track of the combined GFF.

**Transcript representation** (one transcript per TSS):

- observed rows are grouped by their TSS; the terminator with the most
  spanning reads is the *top hit* and becomes the transcript's 3′ end
  (transcript feature, TSS→top-hit TTS);
- the remaining observed terminators for the same TSS are **alternative
  termination sites**: each becomes its own `regulatory` feature with
  `/regulatory_class="terminator"` (the NCBI-valid key since the standalone
  `terminator` key was retired in 2014), named with its evidence values
  (`term_<pos>_drop<drop>_span<span>`) so neighbouring and distant TSSs stay
  directly comparable in the browser;
- `tss_only` rows become **predicted-length transcripts**
  (`--predicted-length`, default 1000 bp) marked `predicted; 3′ end not
  observed` — a missing 3′ end is never treated as evidence against a
  transcript;
- `tts_only` rows become unlinked terminator annotations;
- `--only-observed` restricts the output to fully-linked transcripts.

**TSS / TTS site annotations.** Alongside the transcript spans, every unique
TSS and every unique TTS gets its own standalone site feature (default key
`misc_feature`, `--site-key`). A **TSS site spans its measured 5′ confidence
window** (the `win_start`/`win_end` span from clustering — tight 1–2 bp for a
sharply localized start, up to the `--site-window` cap, default 25 bp), so the
feature's width *is* the start's precision; a TTS site is a short window
centred on the decision point. Each site feature is **named with its evidence
statistics** so the most likely sites, their relative expression and their
start precision are readable straight from the browser without opening the
`/note`:

```
TSS: tss_<pos>_<evidence>_ratio<ratio>_abund<abundance>_rank<rank>[_<precision>_win<w>]
TTS: tts_<pos>_<status>_drop<drop>_abund<abundance>_rank<rank>
```

Likelihood = the TSS evidence label / enrichment ratio, or the TTS
`passed`/`dropped` status and coverage drop; relative expression = the
abundance grade plus the global rank (rank 1 = most abundant); **precision** =
`tight` (1–2 bp) / `moderate` (3–8 bp) / `diffuse` (9+ bp) confidence-window
width, appended to the TSS name only when a window was measured. The precision
grade and window make neighboring or distant TSSs directly comparable on both
expression *and* start confidence. Evidence tables are the primary source,
with the transcripts table as fallback; missing values render as `NA`. The
sites sit *alongside* the transcript/terminator features (which are kept), so
a browser can filter by feature type to compare all sites, all transcripts, or
all terminators.

**Coding vs non-coding.** A transcript that overlaps a protein-coding
sequence (CDS) on the **same strand** contains coding sequence and is
annotated as an **`mRNA`**; transcripts with no coding overlap are annotated
as **`ncRNA`** (opposite-strand overlap is antisense, not "containing" the
CDS, and stays `ncRNA`). No gene wrapper is added — many of these RNAs are
non-coding. The keys are configurable (`--coding-key` / `--noncoding-key`),
and `--tx-key KEY` pins every transcript to a single key if you prefer not to
split.

**Transcript-noise reduction (annotation layer only).** Overlapping
`mRNA`/`ncRNA` predictions pile up where several TSSs share one terminator or
several transcripts overlap the same CDS. Four non-arbitrary rules suppress
the redundancy *in the annotation only* — the evidence CSVs stay exhaustive,
terminator and site features are never dropped, and `--keep-all-transcripts`
restores the full view:

- **Rule A (re-key).** A transcript that overlaps a same-strand CDS but
  contains **none** of its start codons cannot be that CDS's mRNA (its TSS sits
  inside the CDS, past the ATG). It is re-keyed `mRNA` → `ncRNA` with an
  explanatory note — *not* deleted, so the strongest signal in a pile-up stays
  visible instead of being replaced by a weaker internal-start candidate.
- **Rule B (collapse).** Transcripts sharing a `(chromosome, strand, TTS)` or a
  fully-covered CDS are redundant. One representative is kept per cluster — a
  start-codon-containing transcript first (so a valid mRNA is never collapsed
  away by a stronger internal-start transcript), then the strongest TSS
  abundance (RPM), then the 5′-most TSS, then the most spanning reads — and the
  rest are dropped from the annotation.
- **Lever 1 (flag).** Survivors whose TSS is not enriched (ratio < 1) carry a
  `FLAG=not_enriched` note. They are *kept*, because the ratio depends on
  control-library normalization that may not transfer across libraries.
- **Lever 2 (drop, opt-in).** `--min-tx-5p N` drops predicted (`tss_only`)
  transcripts with fewer than *N* 5′-end reads. Default `0` (disabled), so weak
  regions keep all their predictions.

Every feature's `/note` (GenBank) / `note` + `Name` (GFF) carries the full
weight of evidence joined in by stage 5: TSS enrichment label, ratio,
abundance grade and rank; TTS drop, status, RPM and rank; spanning and
one-end read counts. Locus tags are `cappable_<sample>_<NNNNN>` in genomic
order (collision-free against RefSeq `RS#####` tags; `--locus-prefix`
overrides). New features are **interleaved by genomic position** (source
feature first), not appended at the end of the record.

**Coordinates.** Pipeline positions are 0-based BED decision points;
GenBank/GFF features are 1-based inclusive. A plus-strand transcript
`[tss, tts)` is written `(tss+1)..(tts)`; a minus-strand `[tts, tss)` is
written `complement(tts+1)..(tss)`. Terminator features are display windows
centred on the TTS decision point (`--terminator-window`, default 25 bp),
clamped to the molecule.

**Outputs** (`results/annotation/<sample>/<ident>/`):

| file | contents |
|---|---|
| `<sample>_annotated.gb` | reference GenBank + new `mRNA`/`ncRNA`/`regulatory`/`misc_feature` features (all pre-existing features kept, interleaved by position) — the authoritative artifact |
| `<sample>_annotation.gff` | combined GFF3: official RefSeq track (`source=RefSeq` / `Protein Homology`) + predictions (`source=cappable-seq`) — two toggleable IGV tracks (GFF3 has no native track directive; filter by `source`) |
| `<sample>_genome.fna` | genome FASTA for submission |
| `<sample>.tbl` | table2asn feature table (best effort; compound `join()` CDS are skipped with a warning — they are preserved in the `.gb`) |
| `<sample>_submission_notes.txt` | what was added, evidence summary, NCBI submission checklist |

On the R7A validation data (`--id R7A`): 12,678 reference features + **20,651
new features** = 33,329 — 1,359 observed transcripts (from 4,589 linked TSS–TTS
rows), 6,775 predicted `tss_only` transcripts, 1,042 alternative terminators
after de-duplication, 5 unlinked terminators, plus 9,461 TSS and 2,009 TTS site
annotations. Noise reduction re-keyed 1,411 transcripts `mRNA`→`ncRNA` (Rule A)
and collapsed 830 redundant clusters, dropping 1,327 of the 9,461 pre-collapse
transcripts (2,297 observed / 7,164 predicted; 6,737 `mRNA` / 2,724 `ncRNA`),
leaving **4,562 `mRNA`** (contain a CDS start codon) and **3,572 `ncRNA`**; 682
survivors carry a `FLAG=not_enriched` note (Lever 1). The 5′-most anchor gives
every TSS a measured confidence window: 81% come out **tight** (1–2 bp), 18%
moderate, <1% diffuse (at the 25 bp cap), and 91% of the 9,482 candidate TSSs
show enrichment (ratio > 1, or no control peak to compare against). The
annotated record round-trips through BioPython with all coordinates and
qualifiers intact.

The deeper `R7A_all` run (14,790 candidate TSSs, 19,102 transcript rows)
behaves the same way: 44,898 features after Rule A re-keyed 3,028 transcripts
and Rule B collapsed 1,516 clusters (2,708 dropped from 14,710), leaving 12,002
transcripts (**5,798 `mRNA`** / **6,204 `ncRNA`**) plus 14,710 TSS and 3,535 TTS
site annotations; 87.8% of candidate TSSs show enrichment.

## CLI

```
python readprepmap.py run --sample S --fasta F --enriched E --control C
  [--id I] [--threads N]
  [--primers F | --primers-dir D] [--primer-config F] [--sample-reads N] [--max-edit K]
  --only STEP[,STEP...]               # run exactly these steps
  --force                             # ignore up-to-date state
  --dry-run / --list
  --jobs N                            # parallel steps (default 6)
  --retries N                         # default 1
  --keep-scratch                      # keep intermediates of successful steps

python peaks.py --sample S [--id I]
  [--cluster-width-tss 15] [--cluster-width-tts 30]
  [--min-cov-enriched-tss 5] [--min-cov-enriched-tts 10]
  [--min-cov-control-tss 2] [--min-cov-control-tts 5]
  [--anchor-min-5p-support 3] [--anchor-max-window 25]
  --only CHAIN[,CHAIN...] / --force / --dry-run / --list
  --jobs N / --retries N / --keep-scratch

python call_tss.py --sample S [--id I] [--fasta F] [--results DIR]
  [--peaks-dir DIR] [--outdir DIR] [--enr-plus/--enr-minus/--ctl-plus/--ctl-minus F]
  [--threshold 1.0] [--error 2] [--upstream 40] [--downstream 0]
  [--legacy-overlap] [--pseudocount 1.0]

python call_tts.py --sample S [--id I] [--fasta F] [--results DIR]
  [--peaks-dir DIR] [--bam F] [--outdir DIR]
  [--threshold 0.20] [--upstream 30] [--downstream 30]

python transcripts.py --sample S [--id I] [--results DIR]
  [--bam F] [--tss-evidence F] [--tts-evidence F] [--outdir DIR]
  [--tolerance 15] [--min-spanning 1]

python annotate.py --sample S [--id I] [--results DIR]
  [--gbk F] [--tx F] [--tss-evidence F] [--tts-evidence F] [--ref-gff F]
  [--outdir DIR] [--coding-key mRNA] [--noncoding-key ncRNA] [--tx-key KEY]
  [--locus-prefix cappable] [--predicted-length 1000]
  [--terminator-window 25] [--site-key misc_feature] [--site-window 25]
  [--only-observed]
```

## Deviations from upstream (deliberate)

1. **TSS overlap-matching bug fixed.** Upstream removes exactly-matching
   control peaks with `grep -Fxv -f overlapping_peaks.csv controlPeaks.csv`,
   but the patterns have 4 fields while control lines have 2, so *nothing*
   is ever removed: every control peak (including exact matches) also enters
   the error-margin search and can be reported twice. This repo implements
   the rule's stated intent (exactly-matching control peaks are excluded).
   `call_tss.py --legacy-overlap` reproduces upstream behavior bit-for-bit.
2. **`paste` pairing edge case.** Upstream zips enriched/control lookup
   results line-by-line; duplicate `decision_v` ties misalign the streams
   and yield malformed rows. Incomplete pairs are skipped with a warning.
3. **Performance.** The TSS ratio step and both TTS ratio steps loop over
   peaks and re-scan files with awk/bash per peak (days at bacterial depth).
   Here: hash lookups (TSS) and one genome-wide per-base depth pass with a
   Fenwick-tree sweep (TTS). Window/gating/rounding semantics were
   reproduced exactly (see `call_tss.py`, `call_tts.py` docstrings and
   `tests/`).
4. **Robustness fixes.** `mkdir -p` everywhere upstream used bare `mkdir`
   (fails when the dir exists); `python` invoked explicitly instead
   of `chmod +x ./script`; minimap2 threads from a CLI flag instead of
   hardcoded `-t 8`; cutadapt `-j {threads}` instead of `-j 0` (resource
   cap on shared machines); SAM never written to disk (piped through
   samclip → BAM → sort); unused deps (idr, deeptools) dropped.
5. **Kit primers.** `PCB114_24_primers.fas` (RT + SSPII) covers the
   SQK-PCB111.24 kit used here; no "PCB119" primer file exists. With R9.4
   error tolerance edlib still finds the (often error-rich) SSPII/RT sites,
   so the upstream primer set works unchanged. Rather than trust this
   blindly, stage 1 now **auto-detects** the primer set against the reads and
   cross-checks it against known ONT kits (see *Primer auto-detection*).
6. **pandas pinned to `<3`.** pychopper 2.7.10 (latest release) calls
   `float(Series)` in its report code; pandas 3 turns that into a hard
   `TypeError`, so pychopper always exits 1 *after* writing all outputs.
   The unified env pins pandas 2.3.x, where it is only a deprecation
   warning. (None of this repo's own scripts use pandas; only pychopper
   does.)

## Testing

`tests/test_equivalence.py` checks the rewritten TSS/TTS annotation against
brute-force references implementing the original awk semantics on synthetic
data; `tests/test_tss_evidence.py` and `tests/test_tts_evidence.py` check
the all-peaks evidence tables; `tests/test_transcripts.py` checks the
read–boundary pairing rule and the transcript annotation table;
`tests/test_annotate.py` checks the coordinate conversion (0-based BED →
1-based GenBank/GFF, both strands), the transcript/terminator representation
rules, the statistics-named TSS/TTS site annotations, and the submission
writers;
`tests/test_detect_primers.py` checks primer auto-detection;
`tests/test_param_hash.py` checks the resume hashes of
`readprepmap.py`/`peaks.py`. `pixi run test` runs them all.

## Attribution & citation

No code is copied from the upstream repository; every script here is an
original implementation of the published methods (peak calling, peak
clustering, empty-read filtering, TSS/TTS annotation). See
[ATTRIBUTION.md](ATTRIBUTION.md) for details and method credits.

If you use this pipeline, cite the upstream work:

> Putzeys L, Boon M, Lammens EM, Kuznedelov K, Severinov K, Lavigne R.
> Development of ONT-cappable-seq to unravel the transcriptional landscape of
> *Pseudomonas* phages. *Comput Struct Biotechnol J.* 2022;20:2624–2638.
> doi:10.1016/j.csbj.2022.05.034

and refer to the
[original repository](https://github.com/LoGT-KULeuven/ONT-cappable-seq) for
the underlying methods (termseq-style peak calling, cappable-seq protocol).