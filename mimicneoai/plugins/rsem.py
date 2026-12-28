# coding=utf-8
"""Quantify gene expression from one pair of tumour RNA-seq FASTQ files."""

import argparse
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path


def fastp(args, work, output):
    r1 = work / "QC.R1.fq.gz"
    r2 = work / "QC.R2.fq.gz"
    subprocess.run([
        "fastp", "-w", str(args.threads), "-i", args.r1, "-I", args.r2,
        "-o", r1, "-O", r2, "-j", output / f"{args.sample}.fastp.json",
        "-h", output / f"{args.sample}.fastp.html",
    ], check=True)
    return r1, r2


def star(args, r1, r2, work):
    cmd = [
        "STAR", "--genomeDir", args.genome_dir, "--runThreadN", str(args.threads),
        "--outSAMunmapped", "Within", "--outFilterType", "BySJout",
        "--outSAMattributes", "NH", "HI", "AS", "nM",
        "--outFilterMultimapNmax", "20", "--outFilterMismatchNmax", "999",
        "--outFilterMismatchNoverLmax", "0.04",
        "--alignIntronMin", "20", "--alignIntronMax", "1000000",
        "--alignMatesGapMax", "1000000", "--alignSJoverhangMin", "8",
        "--alignSJDBoverhangMin", "1", "--sjdbScore", "1",
        "--outSAMtype", "BAM", "Unsorted", "--quantMode", "TranscriptomeSAM",
        "--outSAMheaderHD", "@HD", "VN:1.4", "SO:unsorted",
        "--outFileNamePrefix", str(work) + "/",
        "--readFilesCommand", "zcat", "--readFilesIn", r1, r2,
    ]
    subprocess.run(cmd, check=True)
    return work / "Aligned.toTranscriptome.out.bam"


def calculate_expression(args, bam, output):
    prefix = output / args.sample
    subprocess.run([
        "rsem-calculate-expression", "--paired-end", "--alignments", "--no-bam-output",
        "-p", str(args.threads), "--strandedness", args.strandedness,
        bam, args.reference, prefix,
    ], check=True)
    genes = output / f"{args.sample}.genes.results"
    with genes.open() as handle:
        columns = handle.readline().rstrip().split("\t")
        if not {"gene_id", "TPM"}.issubset(columns) or not handle.readline().strip():
            raise ValueError(f"Missing gene expression values in {genes.name}")


def run(args):
    target = args.outdir / args.sample
    if target.exists():
        raise FileExistsError(f"Output already exists: {target}")
    # The RSEM Perl wrapper passes reference and output paths through a shell.
    for path in (args.reference, args.outdir.resolve()):
        if shlex.quote(str(path)) != str(path):
            raise ValueError(f"Use a path without spaces or shell metacharacters: {path}")
    for path in (args.r1, args.r2, args.genome_dir / "Genome", Path(f"{args.reference}.grp")):
        if not path.is_file():
            raise FileNotFoundError(f"Missing input or reference file: {path}")
    if args.r1.samefile(args.r2):
        raise ValueError("R1 and R2 must be different files")
    for name in ("fastp", "STAR", "zcat", "rsem-calculate-expression"):
        if not shutil.which(name):
            raise FileNotFoundError(f"{name} not found on PATH")

    # Keep intermediate reads and BAMs out of the final sample directory.
    args.outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.outdir) as tmp:
        work = Path(tmp).resolve()
        output = work / "results"
        output.mkdir()
        r1, r2 = fastp(args, work, output)
        bam = star(args, r1, r2, work)
        calculate_expression(args, bam, output)
        (work / "Log.final.out").rename(output / f"{args.sample}.STAR.log")
        output.rename(target)
    return target / f"{args.sample}.genes.results"


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mimicneoai rsem", description=__doc__)
    parser.add_argument("-s", "--sample", required=True, help="Sample ID")
    parser.add_argument("-1", "--r1", required=True, type=Path, help="Read 1 FASTQ")
    parser.add_argument("-2", "--r2", required=True, type=Path, help="Read 2 FASTQ")
    parser.add_argument("--reference", required=True, type=Path, help="RSEM reference prefix")
    parser.add_argument("--genome-dir", type=Path, help="STAR index directory (default: reference directory)")
    parser.add_argument("--strandedness", choices=("reverse", "forward", "none"), default="reverse",
                        help="RNA library strandedness (default: reverse)")
    parser.add_argument("-p", "--threads", type=int, default=4, help="Threads per tool (default: 4)")
    parser.add_argument("-o", "--outdir", required=True, type=Path, help="Parent directory for sample results")
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", args.sample):
        parser.error("Expected a sample ID, not a path")
    if args.threads < 1:
        parser.error("--threads must be positive")
    args.reference = args.reference.absolute()
    if args.genome_dir is None:
        args.genome_dir = args.reference.parent
    try:
        print(run(args))
    except subprocess.CalledProcessError as exc:
        parser.exit(1, f"{exc.cmd[0]} failed with exit code {exc.returncode}\n")
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
