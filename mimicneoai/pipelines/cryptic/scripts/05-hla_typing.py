#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Example (sanitized):
python 05-hla_typing.py \
  -s SAMPLE_ID \
  --r1 /path/to/clean_reads/SAMPLE_ID.R1.QC.fq.gz \
  --r2 /path/to/clean_reads/SAMPLE_ID.R2.QC.fq.gz \
  --output-dir /path/to/project/results \
  --step-name-hla 05-hla_typing_test \
  -t 20 \
  --freq-data-dir /path/to/hlahd/freq_data/ \
  --HLA-gene      /path/to/hlahd/HLA_gene.split.txt \
  --dictionary    /path/to/hlahd/dictionary/ \
  --hla-gen       /path/to/hla_gen/hla_gen
"""

import argparse
import sys
from pathlib import Path

if __name__ == "__main__" and not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))

from mimicneoai.hla.typing import resolve_hlahd_script, run_hlahd


def build_argparser():
    ap = argparse.ArgumentParser(
        description="HLA typing pipeline using bowtie2/samtools/awk/HLA-HD."
    )
    ap.add_argument("-s", "--sample", required=True, help="Sample ID")
    ap.add_argument("--r1", required=True, help="R1 FASTQ(.gz)")
    ap.add_argument("--r2", required=True, help="R2 FASTQ(.gz)")
    ap.add_argument("--output-dir", required=True, help="Output root directory")
    ap.add_argument("--step-name-hla", default="05-hla_typing", help="Step folder name (default: 05-hla_typing)")
    ap.add_argument("-t", "--thread", type=int, default=16, help="Number of threads")

    # HLA-HD resources
    ap.add_argument("--freq-data-dir", required=True, help="HLA-HD frequency data directory")
    ap.add_argument("--HLA-gene",      required=True, help="HLA-HD HLA_gene file")
    ap.add_argument("--dictionary",    required=True, help="HLA-HD dictionary directory")
    ap.add_argument("--hla-gen",       required=True, help="Bowtie2 index prefix (-x)")
    ap.add_argument("--hlahd-bin", default="", help="Path to HLA-HD hlahd.sh")
    return ap


def main():
    args = build_argparser().parse_args()
    hla = {
        "HLAHD_SCRIPT": args.hlahd_bin,
        "FREQ_DATA_DIR": args.freq_data_dir,
        "HLA_GENE": args.HLA_gene,
        "DICTIONARY": args.dictionary,
        "BOWTIE2_INDEX": args.hla_gen,
    }
    run_hlahd(args.sample, args.r1, args.r2, Path(args.output_dir) / args.step_name_hla,
              args.thread, hla)


if __name__ == "__main__":
    main()
