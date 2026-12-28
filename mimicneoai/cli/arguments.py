"""Arguments shared by the three discovery pipelines."""

import argparse
import math
import re

from mimicneoai.config import template_path


DESCRIPTIONS = {
    "microbial": "Discover microbial epitopes from sequencing reads. A matched normal is optional.",
    "cryptic": "Discover cryptic epitopes from RNA sequencing. A matched normal is required for each tumour.",
    "mutation-derived": "Discover mutation-derived epitopes from paired tumour and normal exomes. "
                        "Variant calling requires a target BED.",
}


def positive_int(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def nonnegative_int(value):
    n = int(value)
    if n < 0:
        raise argparse.ArgumentTypeError("expected a non-negative integer")
    return n


def number(low=None, high=None):
    def parse(value):
        n = float(value)
        if not math.isfinite(n):
            raise argparse.ArgumentTypeError("expected a finite number")
        if low is not None and n < low:
            raise argparse.ArgumentTypeError(f"expected a value >= {low}")
        if high is not None and n > high:
            raise argparse.ArgumentTypeError(f"expected a value <= {high}")
        return n
    return parse


def device(value):
    if not re.fullmatch(r"auto|cpu|cuda(?::[0-9]+)?", value):
        raise argparse.ArgumentTypeError("use auto, cpu, cuda or cuda:N")
    return value


def memory(value):
    if not re.fullmatch(r"[1-9][0-9]*[MG]", value.upper()):
        raise argparse.ArgumentTypeError("use a positive memory limit such as 100G or 512M")
    return value.upper()


def _discovery_options(parser, command):
    if command == "microbial":
        group = parser.add_argument_group("microbial antigen discovery")
        group.add_argument("--search-engine", choices=["blastx", "diamond"],
                           help="Protein search engine (default: blastx)")
        group.add_argument("--remove-mouse-host", action=argparse.BooleanOptionalAction,
                           help="Also filter mouse reads using the MM10 reference (default: off)")
        group.add_argument("--min-identity", type=number(0, 100), metavar="PCT",
                           help="Minimum alignment identity in percent (default: 100)")
        group.add_argument("--min-query-coverage", type=number(0, 100), metavar="PCT",
                           help="Minimum query coverage in percent (default: 90)")
        group.add_argument("--max-evalue", type=number(0), metavar="E",
                           help="Maximum protein hit E-value (default: 1e-5)")
    elif command == "cryptic":
        group = parser.add_argument_group("cryptic antigen discovery")
        group.add_argument("--strandedness", choices=["reverse", "forward", "none"],
                           help="Library strandedness for StringTie (default: reverse)")
        group.add_argument("--min-tumor-tpm", type=number(0), metavar="TPM",
                           help="Minimum tumour expression (default: 5)")
        group.add_argument("--max-normal-tpm", type=number(0), metavar="TPM",
                           help="Maximum matched normal expression (default: 0.5)")
        group.add_argument("--min-log2fc", type=number(), metavar="LOG2FC",
                           help="Minimum log2 fold change, tumour versus normal (default: 4)")
        group.add_argument("--trinity-mem", type=memory, metavar="SIZE",
                           help="Trinity memory limit (default: 100G)")
    else:
        group = parser.add_argument_group("mutation-derived antigen discovery")
        group.add_argument("--bed", help="Target regions for variant calling (required unless set in YAML)")
        group.add_argument("--interval-padding", type=nonnegative_int, metavar="BP",
                           help="Extend each end of the target intervals (default: 100 bp)")
        group.add_argument("--min-allele-fraction", type=number(0, 1), metavar="AF",
                           help="Minimum tumour allele fraction for Mutect2 filtering and VarDict (default: 0.02)")
        group.add_argument("--min-base-quality", type=nonnegative_int, metavar="PHRED",
                           help="Minimum base quality for Mutect2 (default: 20)")


def _examples(command):
    example = f"mimicneoai {command} -s T1 -1 T1_R1.fq.gz -2 T1_R2.fq.gz"
    if command != "microbial":
        example += " \\\n      --normal N1 --normal-r1 N1_R1.fq.gz --normal-r2 N1_R2.fq.gz"
    bed = " --bed targets.bed" if command == "mutation-derived" else ""
    return (
        f"Examples:\n  {example}{bed} -o results\n"
        f"  mimicneoai {command} --sample-sheet samples.tsv{bed} -o results -j 2\n"
        f"  mimicneoai {command} -c run.yaml --immunogenicity --device cpu"
    )


def pipeline_parser(command):
    paired = command != "microbial"
    parser = argparse.ArgumentParser(
        prog=f"mimicneoai {command}", allow_abbrev=False,
        usage="%(prog)s [-c YAML] [-s SAMPLE | --sample-sheet TSV] [options]",
        description=DESCRIPTIONS[command] + " Defaults below are for new runs. CLI options override YAML.",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=_examples(command),
    )
    inputs = parser.add_argument_group("samples and reads")
    samples = inputs.add_mutually_exclusive_group()
    samples.add_argument("-s", "--sample", help="Sample ID (tumour ID for a pair)")
    samples.add_argument("--sample-sheet", metavar="TSV",
                         help=("Columns: sample, r1, r2, normal, normal_r1, normal_r2" if paired else
                               "Columns: sample, r1, r2 and optionally normal, normal_r1, normal_r2"))
    inputs.add_argument("-1", "--r1", help="Sample read 1 FASTQ (.gz)")
    inputs.add_argument("-2", "--r2", help="Sample read 2 FASTQ (.gz)")
    inputs.add_argument("--normal", help="Matched normal sample ID" + (" (required for -s)" if paired else ""))
    inputs.add_argument("--normal-r1", help="Matched normal read 1 FASTQ (.gz)")
    inputs.add_argument("--normal-r2", help="Matched normal read 2 FASTQ (.gz)")
    inputs.add_argument("-i", "--input-dir", help="Existing <ID>/<ID>.R{1,2}.fq.gz layout")
    inputs.add_argument("--hla-file", help="Reuse HLA-HD results; include {sample} for a batch")

    output = parser.add_argument_group("output")
    output.add_argument("-o", "--outdir", help="Parent directory for pipeline results")
    output.add_argument("--tmp-dir", help="Temporary directory (default: tmp under the pipeline output)")
    output.add_argument("--workdir", help="Log directory root (default: pipeline output directory)")

    _discovery_options(parser, command)

    prediction = parser.add_argument_group("prediction")
    prediction.add_argument("--binding-preset", choices=["fast", "full"],
                            help="Screen pairs first (fast, default) or run the full panel directly (full)")
    prediction.add_argument("--immunogenicity", action=argparse.BooleanOptionalAction,
                            help="Score predicted immunogenicity (default: off)")
    prediction.add_argument("--device", type=device, metavar="DEVICE",
                            help="Immunogenicity device: auto (default), cpu, cuda or cuda:N")
    prediction.add_argument("--model-dir", metavar="DIR",
                            help="Immunogenicity model root (default: configured model directory)")
    run = parser.add_argument_group("computational resources")
    run.add_argument("--binding-workers", type=positive_int, metavar="N",
                     help="MimicNeoAI binding workers per sample (default: 8)")
    run.add_argument("--batch-size", type=positive_int, metavar="N",
                     help="Immunogenicity batch size (default: 512)")
    run.add_argument("-t", "--threads", type=positive_int, help=f"Threads per sample (default: {20 if command == 'microbial' else 30})")
    run.add_argument("-j", "--jobs", type=positive_int,
                     help=f"Concurrent samples or pairs (default: {1 if paired else 2})")

    cfg = parser.add_argument_group("configuration")
    cfg.add_argument("-c", "--configure", type=template_path, help="Workflow YAML (CLI options take precedence)")
    cfg.add_argument("-p", "--paths", type=template_path, help="Tool and reference paths YAML")
    return parser
