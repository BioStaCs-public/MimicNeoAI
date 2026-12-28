"""Arguments shared by the three discovery pipelines."""

import argparse

from mimicneoai.config import template_path


def positive_int(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def pipeline_parser(command):
    parser = argparse.ArgumentParser(
        prog=f"mimicneoai {command}", allow_abbrev=False,
        description="Supply FASTQ pairs, a tab-separated sample sheet or a workflow YAML.",
    )
    inputs = parser.add_argument_group("samples and reads")
    samples = inputs.add_mutually_exclusive_group()
    samples.add_argument("-s", "--sample", help="Sample ID (tumour ID for a pair)")
    samples.add_argument("--sample-sheet", metavar="TSV",
                         help="Columns: sample, r1, r2 and optionally normal, normal_r1, normal_r2")
    inputs.add_argument("-1", "--r1", help="Sample read 1 FASTQ (.gz)")
    inputs.add_argument("-2", "--r2", help="Sample read 2 FASTQ (.gz)")
    inputs.add_argument("--normal", help="Matched normal sample ID")
    inputs.add_argument("--normal-r1", help="Matched normal read 1 FASTQ (.gz)")
    inputs.add_argument("--normal-r2", help="Matched normal read 2 FASTQ (.gz)")
    inputs.add_argument("-i", "--input-dir", help="Existing <ID>/<ID>.R{1,2}.fq.gz layout")
    inputs.add_argument("--hla-file", help="Reuse HLA-HD results; include {sample} for a batch")
    if command == "mutation-derived":
        inputs.add_argument("--bed", help="Target regions BED for variant calling")

    run = parser.add_argument_group("output and resources")
    run.add_argument("-o", "--outdir", help="Parent directory for pipeline results")
    run.add_argument("--tmp-dir", help="Temporary directory (default: tmp under the pipeline output)")
    run.add_argument("--workdir", help="Log directory root (default: pipeline output directory)")
    run.add_argument("-t", "--threads", type=positive_int, help="Threads per sample")
    run.add_argument("-j", "--jobs", type=positive_int, help="Samples or pairs processed concurrently")

    cfg = parser.add_argument_group("configuration")
    cfg.add_argument("-c", "--configure", type=template_path, help="Workflow YAML (CLI options take precedence)")
    cfg.add_argument("-p", "--paths", type=template_path, help="Tool and reference paths YAML")
    return parser
