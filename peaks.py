#!/usr/bin/env python3
"""
ONT cappable-seq: peak calling (stage 2 of 4) -- standalone.

Turns the sorted BAMs produced by readprepmap.py into the clustered
TSS/TTS peak CSVs consumed by call_tss.py / call_tts.py. Peak-calling
parameters (cluster width, minimum coverage) are CLI flags with defaults
matching the upstream paper (width 15/30, min coverage 25/25/2/5), so
re-tuning is just a flag + re-run.

One deliberate deviation: the enriched 3' (TTS) minimum-coverage default is
10, not the upstream 25. 3'-end coverage is intrinsically sparser than 5'
(ONT reads truncate before reaching a true terminator), so the symmetric 25/25
gate discards real low-coverage terminators and their transcripts can never be
linked. On R7A, lowering the 3' gate 25 -> 10 nearly doubles the read-confirmed
transcripts (756 -> 1,413 distinct TSSs); the recovered transcripts overlap
RefSeq CDS at 83% (vs 55% for the cov>=25 set) and carry higher TSS
enrichment, so they are real, mostly-coding RNAs -- not noise. Candidates are
never dropped: call_tts.py still labels every 3' end passed/dropped by its
coverage-drop signature, so the strict set stays selectable downstream.

Per (end, condition, strand) chain the work is:

  bedtools genomecov -ibam BAM -bga -{5,3} -strand +/-
    -> scripts/call_peaks.py     (peak calling on the bedgraph)
    -> bedtools intersect -wao   (per-base coverage of each peak)
    -> append total mapped reads (samtools view -c -F4)
    -> scripts/cluster_peaks.py  (cluster + RPM; cluster width + min coverage)

3' end chains are only called for the enriched sample (upstream annotateTTS
consumes enriched 3end peaks only), saving a full pass over the larger
control BAM -- hence 6 chains, not 8.

Chains run in parallel (--jobs) and are resume-safe: a chain is skipped iff
its state file in results/.peaks_state/ records success with an unchanged
command (parameters + helper-script contents are part of the hash) and its
clustered CSV is newer than the BAM. Use --force to re-call everything.

Usage
-----
  python peaks.py --sample R7A               # all 6 chains not up-to-date
  python peaks.py --sample R7A --cluster-width-tss 20   # re-tune + re-run
  python peaks.py --sample R7A --dry-run     # show what would run
  python peaks.py --sample R7A --list        # list chains, inputs, outputs
  python peaks.py --sample R7A --only peaks_5end_enriched_plus
  python peaks.py --sample R7A --force       # ignore up-to-date state
"""

from __future__ import annotations

import argparse
import concurrent.futures
import sys
import time
from pathlib import Path

import readprepmap as rm
from readprepmap import Step, log


# ---------------------------------------------------------------------------
# Step construction
# ---------------------------------------------------------------------------

def build_chains(cfg: dict) -> list[Step]:
    """Build the six peak-calling chains from cfg (built by main() from CLI
    flags): sample, id, cluster_width {"TSS", "TTS"} and minimum_coverage
    {condition: {"TSS", "TTS"}}."""
    sample = cfg["sample"]
    ident = cfg["id"]
    scripts = rm.REPO / "scripts"
    res = rm.REPO / "results"
    bam_dir = res / "alignments" / f"BAM_files_{sample}"
    peaks_dir = res / "peak_calling"
    scratch = res / "scratch"

    steps: list[Step] = []
    for end in (5, 3):
        txs = "TSS" if end == 5 else "TTS"
        cluster_width = cfg["cluster_width"][txs]
        conds = ("enriched", "control") if end == 5 else ("enriched",)
        for cond in conds:
            bam = bam_dir / f"{sample}_{cond}_{ident}.sorted.bam"
            for sign, sym in (("plus", "+"), ("minus", "-")):
                min_cov = cfg["minimum_coverage"][cond][txs]
                clustered = (
                    peaks_dir /
                    f"{sample}_{cond}_{ident}.{end}end.{sign}"
                    f".peaks.oracle.narrowPeak.counts.clustered.csv"
                )
                s = scratch / f"peaks_{end}end_{cond}_{sign}"
                steps.append(Step(
                    name=f"peaks_{end}end_{cond}_{sign}",
                    stage="peaks",
                    inputs=[bam],
                    outputs=[clustered],
                    scratch=s,
                    hash_extra=[scripts / "call_peaks.py",
                                scripts / "cluster_peaks.py"],
                    command=(
                        f"mkdir -p {peaks_dir} {s}\n"
                        f"bedtools genomecov -ibam {bam} -bga -{end} "
                        f"-strand {sym} > {s}/bg.bedgraph\n"
                        f"python {scripts/'call_peaks.py'} {s}/bg.bedgraph "
                        f"{s}/peaks.narrowPeak {sym}\n"
                        f"bedtools intersect -wao -a {s}/peaks.narrowPeak "
                        f"-b {s}/bg.bedgraph > {s}/counts\n"
                        f"total_mapped=$(samtools view -c -F4 {bam})\n"
                        f"awk -v total_mapped=$total_mapped '{{print $0, "
                        f"total_mapped}}' {s}/counts > {s}/counts.withTR\n"
                        f"python {scripts/'cluster_peaks.py'} "
                        f"{s}/counts.withTR {sym} {cluster_width} {min_cov} "
                        f"{clustered}"
                    ),
                ))
    return steps


# ---------------------------------------------------------------------------
# State handling: own directory so readprepmap.py's legacy-state pruning
# (results/.pipeline_state) never touches peaks chains and vice versa.
# ---------------------------------------------------------------------------

class PeaksStep(Step):
    """Step whose state lives in results/.peaks_state/ instead of
    results/.pipeline_state/."""

    def state_file(self) -> Path:
        return rm.REPO / "results" / ".peaks_state" / f"{self.name}.json"


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True,
                    help="sample name (BAMs and outputs are keyed on it)")
    ap.add_argument("--id", default=None, metavar="LABEL",
                    help="run/replicate label (default: --sample)")
    ap.add_argument("--cluster-width-tss", type=int, default=15,
                    help="5' end peak cluster width (default: 15)")
    ap.add_argument("--cluster-width-tts", type=int, default=30,
                    help="3' end peak cluster width (default: 30)")
    ap.add_argument("--min-cov-enriched-tss", type=int, default=25,
                    help="min coverage, enriched 5' peaks (default: 25)")
    ap.add_argument("--min-cov-enriched-tts", type=int, default=10,
                    help="min coverage, enriched 3' peaks (default: 10; see "
                         "module docstring for why this is below the "
                         "upstream 25)")
    ap.add_argument("--min-cov-control-tss", type=int, default=2,
                    help="min coverage, control 5' peaks (default: 2)")
    ap.add_argument("--min-cov-control-tts", type=int, default=5,
                    help="min coverage, control 3' peaks (default: 5; no "
                         "control 3' chains are called)")
    ap.add_argument("--force", action="store_true",
                    help="re-run chains even if up-to-date")
    ap.add_argument("--dry-run", action="store_true",
                    help="show what would run, run nothing")
    ap.add_argument("--list", action="store_true",
                    help="list chains with inputs and outputs")
    ap.add_argument("--only", metavar="CHAINS",
                    help="comma-separated chain names; run exactly these "
                         "(BAMs must already exist)")
    ap.add_argument("--jobs", type=int, default=6,
                    help="parallel chains (default: 6)")
    ap.add_argument("--retries", type=int, default=1,
                    help="attempts per chain (default: 1)")
    ap.add_argument("--keep-scratch", action="store_true",
                    help="keep intermediate files on success")
    args = ap.parse_args()

    cfg = {
        "sample": args.sample,
        "id": args.id if args.id is not None else args.sample,
        "cluster_width": {"TSS": args.cluster_width_tss,
                          "TTS": args.cluster_width_tts},
        "minimum_coverage": {
            "enriched": {"TSS": args.min_cov_enriched_tss,
                         "TTS": args.min_cov_enriched_tts},
            "control": {"TSS": args.min_cov_control_tss,
                        "TTS": args.min_cov_control_tts},
        },
    }

    chains = [PeaksStep(**s.__dict__) for s in build_chains(cfg)]

    if args.list:
        for st in chains:
            print(f"\n{st.name}")
            for i in st.inputs:
                print(f"  in : {i}")
            for o in st.outputs:
                print(f"  out: {o}")
        return 0

    if args.only:
        wanted = {x.strip() for x in args.only.split(",") if x.strip()}
        known = {st.name for st in chains}
        unknown = wanted - known
        if unknown:
            sys.exit(f"unknown chain(s): {', '.join(sorted(unknown))}\n"
                     f"available: {', '.join(sorted(known))}")
        selected = [st for st in chains if st.name in wanted]
    else:
        selected = chains

    if args.dry_run:
        for st in selected:
            ok, why = rm.up_to_date(st, force=args.force)
            mark = "up-to-date" if ok else "WOULD RUN"
            print(f"  {st.name:<32} {mark} ({why})")
        return 0

    miss = rm.missing_external_inputs(selected)
    if miss:
        for name, files in miss.items():
            for f in files:
                print(f"ERROR: [{name}] missing input: {f}", file=sys.stderr)
        print("hint: run readprepmap.py first (it produces the sorted BAMs)",
              file=sys.stderr)
        return 1

    layers = rm.topo_order(selected)
    t_start = time.time()
    n_fail = 0
    for layer in layers:
        if len(layer) == 1:
            if not rm.run_step(layer[0], args.retries,
                               args.keep_scratch, args.force):
                n_fail += 1
        else:
            with concurrent.futures.ThreadPoolExecutor(
                    max_workers=min(args.jobs, len(layer))) as ex:
                futs = {ex.submit(rm.run_step, st, args.retries,
                                  args.keep_scratch, args.force): st
                        for st in layer}
                for fut in concurrent.futures.as_completed(futs):
                    if not fut.result():
                        n_fail += 1
        if n_fail:
            log(f"\nstopped: {n_fail} chain(s) failed; fix the issue and "
                f"re-run to resume")
            return 1
    log(f"\nall selected chains completed in {time.time() - t_start:.0f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())