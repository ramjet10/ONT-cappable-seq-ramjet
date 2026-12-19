#!/usr/bin/env python3
"""
Drop zero-length records from a FASTQ file.

Original implementation of the empty-read filtering step used by the upstream
ONT-cappable-seq workflow (see ATTRIBUTION.md / README.md for the scientific
credit); no code is taken from upstream. After poly-A tail trimming, cutadapt
can emit reads whose sequence has been trimmed away entirely; these carry no
information and would confuse downstream alignment, so they are removed here
before the final 5'-primer trimming pass.

Usage: python drop_empty_reads.py <in.fq> <out.fq>
"""

from __future__ import annotations

import sys

from Bio import SeqIO


def main(argv: list[str]) -> int:
    if len(argv) != 3:
        sys.exit(f"usage: {argv[0]} <in.fq> <out.fq>")
    in_path, out_path = argv[1], argv[2]

    n_in = n_kept = 0
    with open(in_path) as fin, open(out_path, "w") as fout:
        for record in SeqIO.parse(fin, "fastq"):
            n_in += 1
            if len(record.seq) > 0:
                SeqIO.write(record, fout, "fastq")
                n_kept += 1

    print(f"[drop_empty_reads] {n_in} reads in, {n_kept} kept, "
          f"{n_in - n_kept} empty dropped")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))