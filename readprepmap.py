#!/usr/bin/env python3
"""
ONT cappable-seq: read preparation + mapping (stage 1 of 4).

Port of the read-prep and mapping rules of the LoGT-KULeuven/ONT-cappable-
seq Snakemake workflow (https://github.com/LoGT-KULeuven/ONT-cappable-seq)
to a dependency-light Python runner for local execution. Scientific logic
is preserved; see README.md for the list of deliberate deviations/bug fixes.

This script covers pychopper -> cutadapt -> minimap2 mapping + indexing
ONLY. Peak calling and TSS/TTS annotation are separate tools, so mapping
outputs can be reused while tuning the annotation:

  readprepmap.py  reads -> full-length/trimmed FASTQs -> sorted BAMs
  peaks.py        BAMs -> clustered TSS/TTS peak CSVs (CLI flags)
  call_tss.py     TSS calling, CLI flags
  call_tts.py     TTS calling, CLI flags

All four tools are flag-driven; there is no config file.

Pychopper primers are auto-detected by default: a sample of the enriched
FASTQ is scanned (edlib) against every candidate in --primers-dir, the best
set is confirmed against the reads and cross-checked against known ONT kits,
and the decision is echoed + logged (scripts/detect_primers.py). Pass
--primers PATH to bypass detection and use a file verbatim.

Design
------
* Declarative step graph: every step declares its input and output files.
  The execution order is derived automatically from the file DAG.
* Resume: a step is skipped ("up-to-date") iff
    1. its state file (results/.pipeline_state/<step>.json) records a
       successful run,
    2. the recorded command hash matches the current command (command line,
       input/output paths and helper-script contents are part of the hash),
    3. every declared output exists, and
    4. the oldest output is not older than the newest input.
  Interrupted/killed runs leave no state file, so partial outputs are
  always regenerated. Failed steps have their (partial) outputs deleted.
* Parallelism: independent steps run concurrently in a thread pool
  (ThreadPoolExecutor); each step additionally uses tool-level threads
  (minimap2 -t, cutadapt -j, samtools sort -@) via --threads.
* Intermediate files of multi-command steps live in results/scratch/<step>/
  and are removed on success (kept on failure for debugging; --keep-scratch
  keeps them on success too).

Usage
-----
  # inputs: reference FASTA + enriched/control FASTQs; --id defaults to
  # --sample (run/replicate label embedded in every output filename)
  python readprepmap.py run --sample R7A \
      --fasta input/genome_data/R7A.fasta \
      --enriched input/fastq_data/R7A_enrich_notrim_sup.fastq \
      --control input/fastq_data/R7A_control_notrim_sup.fastq
  python readprepmap.py run --sample R7A ... --only map_enriched
  python readprepmap.py run --sample R7A ... --force   # ignore up-to-date state
  python readprepmap.py --list --sample R7A ...        # steps, deps, outputs
  python readprepmap.py --dry-run --sample R7A ...    # what would run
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

REPO = Path(__file__).resolve().parent

PRINT_LOCK = threading.Lock()


def log(msg: str) -> None:
    with PRINT_LOCK:
        print(msg, flush=True)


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
    # interpolated into `command`); they are part of the resume hash, so
    # editing them invalidates the step. No current step needs this (all
    # parameters are interpolated into commands) -- kept so any future step
    # whose helper script reads config values at runtime stays resume-correct.
    param_hash: dict = dataclasses.field(default_factory=dict)

    def command_hash(self) -> str:
        h = hashlib.sha256()
        h.update(self.command.encode())
        for p in sorted(self.inputs) + sorted(self.outputs):
            h.update(str(p).encode())
        for p in self.hash_extra:
            h.update(hashlib.sha256(p.read_bytes()).digest())
        if self.param_hash:
            # Only hashed when non-empty, so steps recorded by older versions
            # (which predate param_hash) stay valid.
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

def build_steps(cfg: dict) -> list[Step]:
    """Build the read-prep/mapping step graph from cfg (built by main() from
    CLI flags): sample, id, fasta/enriched/control (Path), threads, primers,
    primer_config (Path)."""
    sample = cfg["sample"]
    ident = cfg["id"]
    fasta = cfg["fasta"]
    enr_fq = cfg["enriched"]
    ctl_fq = cfg["control"]
    threads = int(cfg["threads"])
    primers = cfg["primers"]
    primer_cfg = cfg["primer_config"]
    fai = Path(str(fasta) + ".fai")

    scripts = REPO / "scripts"
    cutadapt_adapter = "CTTGCGGGCGGCGGACTCTCCTCTGAAGATAGAGCGACAGGCAAG"
    sspi_g = "TTTCTGTTGGTGCTGATATTGCTTTVVVVTTVVVVTTVVVVTTVVVVTTTGGG"

    res = REPO / "results"
    pych_dir = res / "processed_fastq" / "pychopper" / f"pychopper_{sample}_{ident}"
    cutadapt_dir = res / "processed_fastq" / "cutadapt"
    bam_dir = res / "alignments" / f"BAM_files_{sample}"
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
            hash_extra=[scripts / "drop_empty_reads.py"],
            command=(
                f"mkdir -p {cutadapt_dir} {s}\n"
                # 1) trim 3' adapter (upstream rule 'cutadapt')
                f"cutadapt -a {cutadapt_adapter} -e 0.1 -j {threads} "
                f"-o {s}/tmp1.fq {out_fq}\n"
                # 2) poly-A tail removal, drop empty reads, --max-aer
                #    (upstream rules 'cutadapt2' + empty-read filter)
                f"cutadapt --poly-a -j {threads} -o {s}/tmp2.fq {s}/tmp1.fq\n"
                f"python {scripts/'drop_empty_reads.py'} {s}/tmp2.fq {s}/tmp3.fq\n"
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
        return False, "command/parameters changed"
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


def run_step(step: Step, retries: int, keep_scratch: bool,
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

def resolve_path(p: str) -> Path:
    """Expand ~ and anchor relative paths at the current working directory."""
    p = Path(p).expanduser()
    if not p.is_absolute():
        p = Path.cwd() / p
    return Path(os.path.normpath(p))


def resolve_primers(args) -> tuple[Path, Path, dict | None]:
    """Decide the pychopper primer set for this run.

    - ``--primers PATH`` given -> use it verbatim (no detection).
    - ``--list``               -> show the bundled default; no read scanning.
    - otherwise                -> auto-detect: scan a sample of the enriched
      FASTQ against every candidate in --primers-dir, pick the primer set with
      the highest read hit rate, confirm per-primer rates, cross-check against
      known ONT kits, echo + log the decision, and record it in
      results/.primer_selection.json.

    Returns (primers_path, primer_config_path, report_or_None).
    """
    primer_cfg_path = resolve_path(args.primer_config)
    if args.primers:
        return resolve_path(args.primers), primer_cfg_path, None
    if args.list:
        # listing only: show the bundled default without scanning reads
        return REPO / "input" / "PCB114_24_primers.fas", primer_cfg_path, None

    if str(REPO / "scripts") not in sys.path:
        sys.path.insert(0, str(REPO / "scripts"))
    import detect_primers as dp

    candidates = [Path(c).resolve()
                  for c in dp.collect_candidates([args.primers_dir])]
    if not candidates:
        sys.exit(f"no candidate primer FASTAs in {args.primers_dir} "
                 f"(pass --primers to set them explicitly)")
    report = dp.detect(resolve_path(args.enriched), candidates,
                       args.sample_reads, args.max_edit)

    text = dp.format_report(report)
    for line in text.splitlines():
        log(line)
    logdir = REPO / "results" / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    with open(logdir / "primer_detection.log", "a") as fh:
        fh.write(f"\n===== {datetime.now(timezone.utc).isoformat()} "
                 f"sample={args.sample} =====\n{text}\n")

    sel = REPO / "results" / ".primer_selection.json"
    sel.parent.mkdir(parents=True, exist_ok=True)
    sel.write_text(json.dumps({
        "sample": args.sample,
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "selected": report["selected"],
        "selected_primers": report["selected_primers"],
        "full_set_rate": report["full_set_rate"],
        "per_primer_hit": report["per_primer_hit"],
        "known_kit": (report["known_kit"] or {}).get("kit_id"),
        "candidates": {p: r["full_set_rate"]
                       for p, r in report["candidates"].items()},
    }, indent=2))

    kit = report.get("known_kit")
    if kit and kit.get("orientation") and primer_cfg_path.exists():
        given = primer_cfg_path.read_text().strip()
        if given and given != kit["orientation"]:
            log(f"  WARNING: --primer-config '{given}' differs from the "
                f"orientation of matched kit '{kit['kit_id']}' "
                f"('{kit['orientation']}')")
    return Path(report["selected"]), primer_cfg_path, report


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="run",
                    choices=["run"])
    ap.add_argument("--sample", required=True,
                    help="sample name (embedded in output paths)")
    ap.add_argument("--fasta", required=True, metavar="PATH",
                    help="reference genome FASTA")
    ap.add_argument("--enriched", required=True, metavar="PATH",
                    help="enriched-condition FASTQ")
    ap.add_argument("--control", required=True, metavar="PATH",
                    help="control/input FASTQ")
    ap.add_argument("--id", default=None, metavar="LABEL",
                    help="run/replicate label embedded in output filenames "
                         "(default: --sample)")
    ap.add_argument("--threads", type=int,
                    default=min(16, os.cpu_count() or 4),
                    help="tool-level threads (minimap2 -t, cutadapt -j, "
                         "samtools sort -@; default: min(16, cpu_count))")
    ap.add_argument("--primers", metavar="PATH", default=None,
                    help="explicit kit primers FASTA for pychopper; skips "
                         "auto-detection (default: auto-detect from "
                         "--primers-dir)")
    ap.add_argument("--primers-dir", metavar="DIR",
                    default=str(REPO / "input"),
                    help="directory of candidate primer FASTAs scanned by "
                         "auto-detection (default: input/)")
    ap.add_argument("--primer-config", metavar="PATH",
                    default=str(REPO / "input" / "primer_config.txt"),
                    help="pychopper primer config (default: "
                         "input/primer_config.txt)")
    ap.add_argument("--sample-reads", type=int, default=20000,
                    help="reads sampled from the enriched FASTQ for primer "
                         "auto-detection (default: 20000)")
    ap.add_argument("--max-edit", type=int, default=4,
                    help="edlib max edit distance per primer (forward or "
                         "reverse-complement) for auto-detection (default: 4)")
    ap.add_argument("--only", metavar="STEPS",
                    help="comma-separated step names; run exactly these "
                         "(inputs must already exist)")
    ap.add_argument("--force", action="store_true",
                    help="re-run selected steps even if up-to-date")
    ap.add_argument("--dry-run", action="store_true",
                    help="show what would run without executing")
    ap.add_argument("--list", action="store_true",
                    help="list all steps with stage, inputs and outputs")
    ap.add_argument("--jobs", type=int, default=6,
                    help="max pipeline steps running in parallel (default 6)")
    ap.add_argument("--retries", type=int, default=1,
                    help="retries per failed step (default 1)")
    ap.add_argument("--keep-scratch", action="store_true",
                    help="keep intermediate files of successful steps")
    args = ap.parse_args()

    cfg = {
        "sample": args.sample,
        "id": args.id if args.id is not None else args.sample,
        "fasta": resolve_path(args.fasta),
        "enriched": resolve_path(args.enriched),
        "control": resolve_path(args.control),
        "threads": args.threads,
    }
    cfg["primers"], cfg["primer_config"], _primer_report = resolve_primers(args)

    steps = build_steps(cfg)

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

    if args.dry_run:
        for st in selected:
            ok, why = up_to_date(st, force=args.force)
            mark = "up-to-date" if ok else "WOULD RUN"
            print(f"  {st.name:<34} {mark} ({why})")
        return 0

    # Prune state files of steps this script no longer has (e.g. after the
    # peaks/annotation split into peaks.py + call_tss.py + call_tts.py) so
    # they do not linger as misleading "ok" records.
    state_dir = REPO / "results" / ".pipeline_state"
    if state_dir.is_dir():
        known = {st.name for st in steps}
        stale = sorted(p for p in state_dir.glob("*.json")
                       if p.stem not in known)
        for p in stale:
            p.unlink(missing_ok=True)
        if stale:
            log(f"[state] removed {len(stale)} stale state file(s) "
                f"(steps moved out of this script): "
                f"{', '.join(p.stem for p in stale)}")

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
            if not run_step(layer[0], args.retries, args.keep_scratch,
                            args.force):
                n_fail += 1
        else:
            with concurrent.futures.ThreadPoolExecutor(
                    max_workers=min(args.jobs, len(layer))) as ex:
                futs = {ex.submit(run_step, st, args.retries,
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