#!/usr/bin/env python3
"""
ONT cappable-seq pipeline -- single-file scheduler with step-level resume.

Port of the LoGT-KULeuven/ONT-cappable-seq Snakemake workflow
(https://github.com/LoGT-KULeuven/ONT-cappable-seq) to a dependency-light
Python runner for local execution. Scientific logic is preserved; see
README.md for the list of deliberate deviations/bug fixes.

Design
------
* Declarative step graph: every step declares its input and output files.
  The execution order is derived automatically from the file DAG.
* Resume: a step is skipped ("up-to-date") iff
    1. its state file (results/.pipeline_state/<step>.json) records a
       successful run,
    2. the recorded command hash matches the current command (config,
       threads, and helper-script contents are part of the hash),
    3. every declared output exists, and
    4. the oldest output is not older than the newest input.
  Interrupted/killed runs leave no state file, so partial outputs are
  always regenerated. Failed steps have their (partial) outputs deleted.
* Parallelism: independent steps run concurrently in a thread pool
  (ThreadPoolExecutor); each step additionally uses tool-level threads
  (minimap2 -t, cutadapt -j, samtools sort -@) via config `threads`.
* Intermediate files of multi-command steps live in results/scratch/<step>/
  and are removed on success (kept on failure for debugging; --keep-scratch
  keeps them on success too).

Usage
-----
  python pipeline.py run                 # run everything that is not up-to-date
  python pipeline.py run --stage mapping # run up to and including 'mapping'
  python pipeline.py run --only map_enriched
  python pipeline.py run --force         # ignore up-to-date state
  python pipeline.py --dry-run           # show what would run
  python pipeline.py --list              # list steps, stages, deps, outputs
"""

from __future__ import annotations

import argparse
import concurrent.futures
import dataclasses
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent

# Pipeline stages, in execution order. Used by --stage.
STAGES = ["readprep", "mapping", "peaks", "annotation"]

PRINT_LOCK = threading.Lock()


def log(msg: str) -> None:
    with PRINT_LOCK:
        print(msg, flush=True)


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def load_config(path: Path) -> dict:
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    required = [
        "Sample name", "fasta file", "enriched fastq", "control fastq", "ID",
        "cluster width", "minimum coverage", "peak alignment error",
        "TSS Threshold", "TTS threshold",
        "TSS sequence extraction", "TTS sequence extraction",
    ]
    missing = [k for k in required if k not in cfg]
    if missing:
        sys.exit(f"config.yaml is missing keys: {', '.join(missing)}")
    cfg.setdefault("threads", min(8, os.cpu_count() or 4))
    return cfg


# ---------------------------------------------------------------------------
# Step model
# ---------------------------------------------------------------------------

@dataclasses.dataclass
class Step:
    name: str
    stage: str
    inputs: list[Path]          # files that must exist before the step runs
    outputs: list[Path]         # files the step produces
    command: str                # bash snippet (run with pipefail)
    scratch: Path | None = None  # intermediates dir (removed on success)
    hash_extra: list[Path] = dataclasses.field(default_factory=list)  # e.g. scripts
    # Config parameters consumed at runtime by the step's scripts (not
    # interpolated into `command`); hashing them means editing e.g. the TSS
    # threshold in config.yaml automatically invalidates just this step.
    param_hash: dict = dataclasses.field(default_factory=dict)

    def command_hash(self) -> str:
        h = hashlib.sha256()
        h.update(self.command.encode())
        for p in sorted(self.inputs) + sorted(self.outputs):
            h.update(str(p).encode())
        for p in self.hash_extra:
            h.update(hashlib.sha256(p.read_bytes()).digest())
        h.update(json.dumps(self.param_hash, sort_keys=True,
                            default=str).encode())
        return h.hexdigest()

    def state_file(self) -> Path:
        return REPO / "results" / ".pipeline_state" / f"{self.name}.json"

    def log_file(self) -> Path:
        return REPO / "results" / "logs" / f"{self.name}.log"


# ---------------------------------------------------------------------------
# Step construction
# ---------------------------------------------------------------------------

def build_steps(cfg: dict, config_path: Path) -> list[Step]:
    sample = cfg["Sample name"]
    ident = cfg["ID"]
    fasta = REPO / cfg["fasta file"]
    enr_fq = REPO / cfg["enriched fastq"]
    ctl_fq = REPO / cfg["control fastq"]
    threads = int(cfg["threads"])
    fai = Path(str(fasta) + ".fai")

    primers = REPO / "input" / "PCB114_24_primers.fas"
    primer_cfg = REPO / "input" / "primer_config.txt"
    scripts = REPO / "scripts"
    cutadapt_adapter = "CTTGCGGGCGGCGGACTCTCCTCTGAAGATAGAGCGACAGGCAAG"
    sspi_g = "TTTCTGTTGGTGCTGATATTGCTTTVVVVTTVVVVTTVVVVTTVVVVTTTGGG"

    res = REPO / "results"
    pych_dir = res / "processed_fastq" / "pychopper" / f"pychopper_{sample}_{ident}"
    cutadapt_dir = res / "processed_fastq" / "cutadapt"
    bam_dir = res / "alignments" / f"BAM_files_{sample}"
    peaks_dir = res / "peak_calling"
    scratch = res / "scratch"

    steps: list[Step] = []

    def add(step: Step) -> None:
        steps.append(step)

    # ---- stage: readprep ---------------------------------------------------
    for cond, fq in (("enriched", enr_fq), ("control", ctl_fq)):
        out_fq = pych_dir / f"{sample}_{cond}_{ident}_full_length_output.fq"
        add(Step(
            name=f"pychopper_{cond}",
            stage="readprep",
            inputs=[fq, primers, primer_cfg],
            outputs=[
                out_fq,
                pych_dir / f"report_{cond}.pdf",
                pych_dir / f"statistics_{cond}.tsv",
            ],
            command=(
                f"mkdir -p {pych_dir}\n"
                f"pychopper -m edlib -b {primers} -c {primer_cfg} "
                f"-r {pych_dir}/report_{cond}.pdf "
                f"-S {pych_dir}/statistics_{cond}.tsv "
                f"{fq} {out_fq}"
            ),
        ))

        cut_out = cutadapt_dir / f"{sample}_{cond}_{ident}_cutadapt.fq"
        s = scratch / f"cutadapt_{cond}"
        add(Step(
            name=f"cutadapt_{cond}",
            stage="readprep",
            inputs=[out_fq],
            outputs=[cut_out],
            scratch=s,
            hash_extra=[scripts / "remove_empty_seqs.py"],
            command=(
                f"mkdir -p {cutadapt_dir} {s}\n"
                # 1) trim 3' adapter (upstream rule 'cutadapt')
                f"cutadapt -a {cutadapt_adapter} -e 0.1 -j {threads} "
                f"-o {s}/tmp1.fq {out_fq}\n"
                # 2) poly-A tail removal, drop empty reads, --max-aer
                #    (upstream rules 'cutadapt2' + remove_empty_seqs.py)
                f"cutadapt --poly-a -j {threads} -o {s}/tmp2.fq {s}/tmp1.fq\n"
                f"python {scripts/'remove_empty_seqs.py'} {s}/tmp2.fq {s}/tmp3.fq\n"
                f"cutadapt -j {threads} -o {s}/tmp4.fq {s}/tmp3.fq --max-aer 0.1\n"
                # 3) trim 5' SSPII+linker (upstream rule 'cutadapt3')
                f"cutadapt -g {sspi_g} -e 0.1 -j {threads} -o {cut_out} {s}/tmp4.fq"
            ),
        ))

    # ---- stage: mapping ----------------------------------------------------
    add(Step(
        name="fasta_index",
        stage="mapping",
        inputs=[fasta],
        outputs=[fai],
        command=f"LC_ALL=C samtools faidx {fasta}",
    ))

    for cond in ("enriched", "control"):
        cut_out = cutadapt_dir / f"{sample}_{cond}_{ident}_cutadapt.fq"
        bam = bam_dir / f"{sample}_{cond}_{ident}.sorted.bam"
        # SAM is piped through samclip -> BAM -> sort; nothing hits disk
        # except the final sorted BAM (upstream wrote intermediate SAMs).
        add(Step(
            name=f"map_{cond}",
            stage="mapping",
            inputs=[cut_out, fasta, fai],
            outputs=[bam],
            command=(
                f"mkdir -p {bam_dir}\n"
                f"minimap2 -ax map-ont -k14 -t {threads} -p 0.99 {fasta} {cut_out} "
                f"| LC_ALL=C samclip --max 10 --ref {fasta} "
                f"| LC_ALL=C samtools view -b - "
                f"| LC_ALL=C samtools sort -@ {threads} -o {bam} -"
            ),
        ))
        add(Step(
            name=f"index_{cond}",
            stage="mapping",
            inputs=[bam],
            outputs=[Path(str(bam) + ".bai")],
            command=f"LC_ALL=C samtools index {bam}",
        ))

    # ---- stage: peaks ------------------------------------------------------
    # One step per (end, condition, strand) chain:
    # genomecov -> peak_calling -> intersect -> +total reads -> clustering.
    # 3' end peak calling is only needed for the enriched sample (upstream
    # annotateTTS.smk consumes enriched 3end peaks only), so the control
    # 3end chain is skipped -- that saves a full pass over the (much larger)
    # control BAM.
    for end in (5, 3):
        txs = "TSS" if end == 5 else "TTS"
        cluster_width = cfg["cluster width"][txs]
        conds = ("enriched", "control") if end == 5 else ("enriched",)
        for cond in conds:
            bam = bam_dir / f"{sample}_{cond}_{ident}.sorted.bam"
            for sign, sym in (("plus", "+"), ("minus", "-")):
                min_cov = cfg["minimum coverage"][cond][txs]
                clustered = (
                    peaks_dir /
                    f"{sample}_{cond}_{ident}.{end}end.{sign}"
                    f".peaks.oracle.narrowPeak.counts.clustered.csv"
                )
                s = scratch / f"peaks_{end}end_{cond}_{sign}"
                add(Step(
                    name=f"peaks_{end}end_{cond}_{sign}",
                    stage="peaks",
                    inputs=[bam],
                    outputs=[clustered],
                    scratch=s,
                    hash_extra=[scripts / "peak_calling.py",
                                scripts / "peak_clustering.r"],
                    command=(
                        f"mkdir -p {peaks_dir} {s}\n"
                        f"bedtools genomecov -ibam {bam} -bga -{end} -strand {sym} "
                        f"> {s}/bg.bedgraph\n"
                        f"python {scripts/'peak_calling.py'} {s}/bg.bedgraph "
                        f"{s}/peaks.narrowPeak {sym}\n"
                        f"bedtools intersect -wao -a {s}/peaks.narrowPeak "
                        f"-b {s}/bg.bedgraph > {s}/counts\n"
                        f"total_mapped=$(samtools view -c -F4 {bam})\n"
                        f"awk -v total_mapped=$total_mapped '{{print $0, total_mapped}}' "
                        f"{s}/counts > {s}/counts.withTR\n"
                        f"Rscript {scripts/'peak_clustering.r'} {s}/counts.withTR "
                        f"{sym} {cluster_width} {min_cov} {clustered}"
                    ),
                ))

    # ---- stage: annotation -------------------------------------------------
    tss_dir = res / "transcript_boundaries" / f"TSS_{sample}" / f"TSS_{sample}_{ident}"
    clustered5 = {
        (c, s): peaks_dir /
        f"{sample}_{c}_{ident}.5end.{s}.peaks.oracle.narrowPeak.counts.clustered.csv"
        for c in ("enriched", "control") for s in ("plus", "minus")
    }
    tss_outputs = []
    for sign in ("plus", "minus"):
        tss_outputs += [
            tss_dir / f"enr_ratios_{sample}_{ident}.{sign}.csv",
            tss_dir / f"{sample}_enriched_{ident}_peaks.{sign}.bed",
            tss_dir / f"{sample}_control_{ident}_peaks.{sign}.bed",
        ]
    tss_outputs += [
        tss_dir / f"TSS_seq_{sample}_enriched_{ident}.fa.out",
        tss_dir / f"TSS_seq_{sample}_control_{ident}.fa.out",
    ]
    add(Step(
        name="tss",
        stage="annotation",
        inputs=list(clustered5.values()) + [fasta, fai],
        outputs=tss_outputs,
        hash_extra=[scripts / "tss_annotate.py"],
        param_hash={
            "peak alignment error": cfg["peak alignment error"],
            "TSS Threshold": cfg["TSS Threshold"],
            "TSS sequence extraction": cfg["TSS sequence extraction"],
        },
        command=(
            f"mkdir -p {tss_dir}\n"
            f"python {scripts/'tss_annotate.py'} --config {config_path}"
        ),
    ))

    tts_dir = res / "transcript_boundaries" / f"TTS_{sample}" / f"TTS_{sample}_{ident}"
    bam_enr = bam_dir / f"{sample}_enriched_{ident}.sorted.bam"
    tts_outputs = []
    for sign in ("plus", "minus"):
        tts_outputs.append(
            tts_dir / f"eff_ratios_{sample}_{ident}.{sign}.drop.coverage")
    tts_outputs += [
        tts_dir / f"TTS_{sample}_{ident}.bed",
        tts_dir / f"TTS_{sample}_{ident}_corrected.bed",
        tts_dir / f"TTS_seq_{sample}_{ident}.fa.out",
    ]
    add(Step(
        name="tts",
        stage="annotation",
        inputs=[
            peaks_dir / f"{sample}_enriched_{ident}.3end.plus.peaks.oracle.narrowPeak.counts.clustered.csv",
            peaks_dir / f"{sample}_enriched_{ident}.3end.minus.peaks.oracle.narrowPeak.counts.clustered.csv",
            bam_enr, fasta,
        ],
        outputs=tts_outputs,
        hash_extra=[scripts / "tts_annotate.py"],
        param_hash={
            "TTS threshold": cfg["TTS threshold"],
            "TTS sequence extraction": cfg["TTS sequence extraction"],
        },
        command=(
            f"mkdir -p {tts_dir}\n"
            f"python {scripts/'tts_annotate.py'} --config {config_path}"
        ),
    ))

    return steps


# ---------------------------------------------------------------------------
# DAG / scheduling
# ---------------------------------------------------------------------------

def topo_order(steps: list[Step]) -> list[list[Step]]:
    """Return layers of steps; every step in layer N only needs outputs of
    layers < N (or pre-existing external inputs)."""
    by_output: dict[Path, Step] = {}
    for st in steps:
        for o in st.outputs:
            if o in by_output:
                sys.exit(f"ERROR: output {o} produced by both "
                         f"'{by_output[o].name}' and '{st.name}'")
            by_output[o] = st

    remaining = list(steps)
    done: set[str] = set()
    layers: list[list[Step]] = []
    while remaining:
        layer = [st for st in remaining
                 if all(by_output.get(i) is None or by_output[i].name in done
                        for i in st.inputs)]
        if not layer:
            names = ", ".join(st.name for st in remaining)
            sys.exit(f"ERROR: circular dependency among: {names}")
        layers.append(layer)
        done.update(st.name for st in layer)
        remaining = [st for st in remaining if st.name not in done]
    return layers


def missing_external_inputs(steps: list[Step]) -> dict[str, list[Path]]:
    produced = {o for st in steps for o in st.outputs}
    missing: dict[str, list[Path]] = {}
    for st in steps:
        miss = [i for i in st.inputs if i not in produced and not i.exists()]
        if miss:
            missing[st.name] = miss
    return missing


# ---------------------------------------------------------------------------
# Resume / execution
# ---------------------------------------------------------------------------

def up_to_date(step: Step, force: bool) -> tuple[bool, str]:
    if force:
        return False, "forced"
    sf = step.state_file()
    if not sf.exists():
        return False, "no state file"
    try:
        meta = json.loads(sf.read_text())
    except (json.JSONDecodeError, OSError):
        return False, "unreadable state file"
    if meta.get("status") != "ok":
        return False, f"last run {meta.get('status')}"
    if meta.get("command_hash") != step.command_hash():
        return False, "command/config changed"
    outs = [Path(p) for p in meta.get("outputs", [])]
    if sorted(map(str, outs)) != sorted(map(str, step.outputs)):
        return False, "output list changed"
    for o in step.outputs:
        if not o.exists():
            return False, f"missing output {o}"
    oldest_out = min(o.stat().st_mtime for o in step.outputs)
    inputs = [i for i in step.inputs]
    newest_in = max((i.stat().st_mtime for i in inputs if i.exists()),
                    default=0)
    if oldest_out < newest_in:
        return False, "outputs older than inputs"
    return True, "up-to-date"


def run_step(step: Step, cfg: dict, retries: int, keep_scratch: bool,
             force: bool = False) -> bool:
    ok, why = up_to_date(step, force=force)
    if ok:
        log(f"[{step.name}] SKIP ({why})")
        return True

    lf = step.log_file()
    lf.parent.mkdir(parents=True, exist_ok=True)
    attempt = 0
    while True:
        attempt += 1
        log(f"[{step.name}] RUN (attempt {attempt}/{retries + 1})")
        with open(lf, "a") as logfh:
            logfh.write(
                f"\n===== {datetime.now(timezone.utc).isoformat()} "
                f"attempt {attempt} =====\n$ {step.command}\n")
            logfh.flush()
            t0 = time.time()
            proc = subprocess.run(
                ["bash", "-c", f"set -o pipefail\n{step.command}"],
                stdout=logfh, stderr=subprocess.STDOUT, cwd=REPO)
            dt = time.time() - t0

        if proc.returncode == 0:
            missing = [o for o in step.outputs if not o.exists()]
            if missing:
                log(f"[{step.name}] FAIL: command succeeded but outputs "
                    f"missing: {', '.join(map(str, missing))}")
                proc.returncode = 1
            else:
                break

        log(f"[{step.name}] FAIL after {dt:.0f}s "
            f"(exit {proc.returncode}); see {lf.relative_to(REPO)}")
        if attempt > retries:
            # remove partial outputs so resume never trusts them
            for o in step.outputs:
                try:
                    o.unlink(missing_ok=True)
                except OSError:
                    pass
            write_state(step, "failed", dt)
            return False
        # retry: drop partial outputs, keep scratch for debugging
        for o in step.outputs:
            try:
                o.unlink(missing_ok=True)
            except OSError:
                pass
        log(f"[{step.name}] retrying...")

    write_state(step, "ok", dt)
    if step.scratch and not keep_scratch:
        import shutil
        shutil.rmtree(step.scratch, ignore_errors=True)
    log(f"[{step.name}] OK in {dt:.0f}s")
    return True


def write_state(step: Step, status: str, duration: float) -> None:
    sf = step.state_file()
    sf.parent.mkdir(parents=True, exist_ok=True)
    meta = {
        "status": status,
        "command_hash": step.command_hash(),
        "command": step.command,
        "outputs": [str(o) for o in step.outputs],
        "inputs": [str(i) for i in step.inputs],
        "finished": datetime.now(timezone.utc).isoformat(),
        "duration_s": round(duration, 1),
    }
    tmp = sf.with_suffix(".tmp")
    tmp.write_text(json.dumps(meta, indent=2))
    tmp.replace(sf)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="run",
                    choices=["run"])
    ap.add_argument("--config", default="config.yaml",
                    help="config file (default: config.yaml)")
    ap.add_argument("--only", metavar="STEPS",
                    help="comma-separated step names; run exactly these "
                         "(inputs must already exist)")
    ap.add_argument("--stage", metavar="STAGE", choices=STAGES,
                    help="run all steps up to and including this stage")
    ap.add_argument("--force", action="store_true",
                    help="re-run selected steps even if up-to-date")
    ap.add_argument("--dry-run", action="store_true",
                    help="show what would run without executing")
    ap.add_argument("--list", action="store_true",
                    help="list all steps with stage, inputs and outputs")
    ap.add_argument("--jobs", type=int, default=6,
                    help="max pipeline steps running in parallel (default 6)")
    ap.add_argument("--threads", type=int, default=None,
                    help="override config 'threads' (tool-level threads)")
    ap.add_argument("--retries", type=int, default=1,
                    help="retries per failed step (default 1)")
    ap.add_argument("--keep-scratch", action="store_true",
                    help="keep intermediate files of successful steps")
    args = ap.parse_args()

    cfg = load_config(REPO / args.config)
    if args.threads is not None:
        cfg["threads"] = args.threads
    config_path = (REPO / args.config).resolve()

    steps = build_steps(cfg, config_path)

    if args.list:
        for st in steps:
            print(f"\n{st.name}  [stage: {st.stage}]")
            print(f"  inputs : {', '.join(str(i.relative_to(REPO)) for i in st.inputs)}")
            print(f"  outputs: {', '.join(str(o.relative_to(REPO)) for o in st.outputs)}")
        return 0

    selected = steps
    if args.only:
        wanted = {s.strip() for s in args.only.split(",") if s.strip()}
        known = {st.name for st in steps}
        unknown = wanted - known
        if unknown:
            sys.exit(f"unknown step(s): {', '.join(sorted(unknown))}\n"
                     f"available: {', '.join(sorted(known))}")
        selected = [st for st in steps if st.name in wanted]
    if args.stage:
        upto = STAGES.index(args.stage)
        selected = [st for st in steps if STAGES.index(st.stage) <= upto]
        if args.only:
            sys.exit("--only and --stage are mutually exclusive")

    if args.dry_run:
        for st in selected:
            ok, why = up_to_date(st, force=args.force)
            mark = "up-to-date" if ok else "WOULD RUN"
            print(f"  {st.name:<34} {mark} ({why})")
        return 0

    # sanity: external inputs must exist before we start
    miss = missing_external_inputs(selected)
    if miss:
        for name, files in miss.items():
            for f in files:
                print(f"ERROR: [{name}] missing input: {f}", file=sys.stderr)
        return 1

    layers = topo_order(selected)
    t_start = time.time()
    n_fail = 0
    for layer in layers:
        if len(layer) == 1:
            if not run_step(layer[0], cfg, args.retries, args.keep_scratch,
                            args.force):
                n_fail += 1
        else:
            with concurrent.futures.ThreadPoolExecutor(
                    max_workers=min(args.jobs, len(layer))) as ex:
                futs = {ex.submit(run_step, st, cfg, args.retries,
                                  args.keep_scratch, args.force): st
                        for st in layer}
                for fut in concurrent.futures.as_completed(futs):
                    if not fut.result():
                        n_fail += 1
        if n_fail:
            log(f"\nstopped: {n_fail} step(s) failed; fix the issue and "
                f"re-run to resume")
            return 1
    log(f"\nall selected steps completed in {time.time() - t_start:.0f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())