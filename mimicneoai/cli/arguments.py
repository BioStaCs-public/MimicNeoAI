"""Arguments shared by the three discovery pipelines."""

import argparse
import math
import re

from mimicneoai.config import template_path


DESCRIPTIONS = {
    "microbial": (
        "Find microbial peptide candidates in tumour RNA-seq or whole-genome reads.\n"
        "A matched normal is optional. If supplied, peptides found in both samples\n"
        "are excluded."
    ),
    "cryptic": (
        "Find peptides encoded by short open reading frames in tumour transcripts.\n"
        "Each tumour requires matched normal RNA-seq data to compare expression."
    ),
    "mutation-derived": (
        "Find peptides spanning somatic variants in matched tumour and normal exomes.\n"
        "Variant calling requires a BED file for the capture regions."
    ),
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
                           help="Use the engine matching your protein database (default: blastx)")
        group.add_argument("--remove-mouse-host", action=argparse.BooleanOptionalAction,
                           help="Also remove reads matching the mouse reference MM10 (default: off)")
        group.add_argument("--min-identity", type=number(0, 100), metavar="PCT",
                           help="Minimum amino acid identity in percent (default: 100)")
        group.add_argument("--min-query-coverage", type=number(0, 100), metavar="PCT",
                           help="Minimum query coverage in percent (default: 90)")
        group.add_argument("--max-evalue", type=number(0), metavar="E",
                           help="Exclude protein matches above this E-value (default: 1e-5)")
    elif command == "cryptic":
        group = parser.add_argument_group(
            "cryptic antigen discovery", "A transcript must pass all three expression thresholds."
        )
        group.add_argument("--strandedness", choices=["reverse", "forward", "none"],
                           help="Library orientation for StringTie. Use none for unstranded reads (default: reverse)")
        group.add_argument("--min-tumor-tpm", type=number(0), metavar="TPM",
                           help="Minimum transcript expression in the tumour (default: 5 TPM)")
        group.add_argument("--max-normal-tpm", type=number(0), metavar="TPM",
                           help="Maximum expression in the matched normal (default: 0.5 TPM)")
        group.add_argument("--min-log2fc", type=number(), metavar="LOG2FC",
                           help="Minimum log2 fold change from normal to tumour (default: 4)")
        group.add_argument("--trinity-mem", type=memory, metavar="SIZE",
                           help="Memory per Trinity run, in M or G (default: 100G)")
    else:
        group = parser.add_argument_group("mutation-derived antigen discovery")
        group.add_argument("--bed", help="Capture BED file (required unless others.bed_file is set in YAML)")
        group.add_argument("--interval-padding", type=nonnegative_int, metavar="BP",
                           help="Bases added to each end of a capture interval (default: 100)")
        group.add_argument("--min-allele-fraction", type=number(0, 1), metavar="AF",
                           help="Minimum tumour allele fraction for Mutect2 filtering and VarDict (default: 0.02, or 2%%)")
        group.add_argument("--min-base-quality", type=nonnegative_int, metavar="PHRED",
                           help="Minimum Phred base quality for Mutect2 (default: 20)")


def _examples(command):
    example = f"mimicneoai {command} -s T1 -1 T1_R1.fq.gz -2 T1_R2.fq.gz"
    if command != "microbial":
        example += " \\\n      --normal N1 --normal-r1 N1_R1.fq.gz --normal-r2 N1_R2.fq.gz"
    bed = " \\\n      --bed targets.bed" if command == "mutation-derived" else ""
    label = "Tumour only" if command == "microbial" else "One tumour–normal pair"
    return (
        f"Examples:\n  # {label}\n  {example}{bed} -o results\n\n"
        "  # Run up to two jobs at once\n"
        f"  mimicneoai {command} --sample-sheet samples.tsv{bed} -o results -j 2\n\n"
        "  # Keep the samples in the YAML and score immunogenicity on the CPU\n"
        f"  mimicneoai {command} -c run.yaml --immunogenicity --device cpu"
    )


def pipeline_parser(command):
    paired = command != "microbial"
    parser = argparse.ArgumentParser(
        prog=f"mimicneoai {command}", allow_abbrev=False,
        usage="%(prog)s [options]",
        description=DESCRIPTIONS[command],
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=_examples(command),
    )
    inputs = parser.add_argument_group(
        "samples and reads",
        "Use -s with FASTQ paths or -i, --sample-sheet for a batch, or -c for YAML.",
    )
    samples = inputs.add_mutually_exclusive_group()
    samples.add_argument("-s", "--sample", help="Tumour sample ID")
    samples.add_argument("--sample-sheet", metavar="TSV",
                         help=("One pair per row: sample, r1, r2, normal, normal_r1, normal_r2" if paired else
                               "Columns: sample, r1, r2. For paired runs add normal, normal_r1, normal_r2"))
    inputs.add_argument("-1", "--r1", help="Tumour read 1 FASTQ (.gz)")
    inputs.add_argument("-2", "--r2", help="Tumour read 2 FASTQ (.gz)")
    inputs.add_argument("--normal", help="Matched normal sample ID" + (" (required for -s)" if paired else ""))
    inputs.add_argument("--normal-r1", help="Matched normal read 1 FASTQ (.gz)")
    inputs.add_argument("--normal-r2", help="Matched normal read 2 FASTQ (.gz)")
    inputs.add_argument("-i", "--input-dir", help="Read <ID>/<ID>.R{1,2}.fq.gz from this directory instead of supplying FASTQ paths")
    inputs.add_argument("--hla-file", help="Reuse an HLA-HD file. For a batch, {sample} expands to the tumour ID")

    output = parser.add_argument_group("output")
    output.add_argument("-o", "--outdir", metavar="DIR",
                        help=f"Write results under DIR/{command.capitalize()}/ (required unless set in YAML)")
    output.add_argument("--tmp-dir", help="Temporary directory (default: tmp under the pipeline output)")
    output.add_argument("--workdir", help="Write logs here instead of under the workflow output directory")

    _discovery_options(parser, command)

    prediction = parser.add_argument_group(
        "prediction",
        "Device, model and batch settings require immunogenicity scoring.",
    )
    prediction.add_argument("--binding-preset", choices=["fast", "full"],
                            help="Screen pairs first to reduce computation (fast, default) "
                                 "or run the full panel without screening (full)")
    prediction.add_argument("--immunogenicity", action=argparse.BooleanOptionalAction,
                            help="Score eligible pairs with the model for this antigen source (default: off)")
    prediction.add_argument("--device", type=device, metavar="DEVICE",
                            help="Device for immunogenicity scoring: auto (default), cpu, cuda or cuda:N")
    prediction.add_argument("--model-dir", metavar="DIR",
                            help="Directory containing model folders, not a checkpoint file")
    run = parser.add_argument_group("computational resources")
    run.add_argument("--binding-workers", type=positive_int, metavar="N",
                     help="MimicNeoAI binding workers per sample (default: 8)")
    run.add_argument("--batch-size", type=positive_int, metavar="N",
                     help="Peptide–HLA pairs per immunogenicity batch (default: 512)")
    run.add_argument("-t", "--threads", type=positive_int,
                     help=f"Threads per job, not across all jobs (default: {20 if command == 'microbial' else 30})")
    run.add_argument("-j", "--jobs", type=positive_int,
                     help=f"Maximum concurrent samples or pairs (default: {1 if paired else 2})")

    cfg = parser.add_argument_group(
        "configuration",
        "Defaults above apply to new runs. CLI values override YAML for this run only.",
    )
    cfg.add_argument("-c", "--configure", type=template_path, help="Workflow YAML. Use -s or --sample-sheet to replace its sample list")
    cfg.add_argument("-p", "--paths", type=template_path, help="Tool and reference paths (default: packaged paths.yaml)")
    return parser
