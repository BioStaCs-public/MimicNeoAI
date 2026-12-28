"""Translate CLI samples to the existing pipeline IDs and FASTQ layout."""

import csv
from pathlib import Path
import re


def _sheet_rows(filename):
    path = Path(filename).expanduser().absolute()
    columns = ["sample", "r1", "r2"]
    paired = columns + ["normal", "normal_r1", "normal_r2"]
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if sorted(reader.fieldnames or []) not in (sorted(columns), sorted(paired)):
            raise ValueError(f"{path}: expected tab-separated columns sample, r1, r2 "
                             "and optionally normal, normal_r1, normal_r2")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of columns")
            yield {k: v.strip() for k, v in row.items()}, path.parent


def _sample_rows(args):
    has_reads = any(x is not None for x in (args.r1, args.r2, args.normal_r1, args.normal_r2))
    if args.sample_sheet is not None:
        if has_reads or args.normal is not None or args.input_dir is not None:
            raise ValueError("--sample-sheet cannot be combined with individual reads, --normal or --input-dir")
        yield from _sheet_rows(args.sample_sheet)
        return
    if not args.sample:
        raise ValueError("Provide --sample with individual reads or --normal")
    if has_reads and args.input_dir is not None:
        raise ValueError("Use either --input-dir or individual FASTQ paths")
    yield vars(args), Path.cwd() if has_reads else None


def _read_pair(sample, r1, r2, base, seen):
    if not r1 or not r2:
        raise ValueError(f"[{sample}] Both R1 and R2 are required")
    files = []
    for value in (r1, r2):
        path = (base / Path(value).expanduser()).resolve()
        if not path.is_file():
            raise ValueError(f"[{sample}] Missing or empty FASTQ: {path}")
        stat = path.stat()
        if not stat.st_size:
            raise ValueError(f"[{sample}] Empty FASTQ: {path}")
        key = stat.st_dev, stat.st_ino
        if key in seen:
            raise ValueError(f"[{sample}] FASTQ already used by {seen[key]}: {path}")
        seen[key] = sample
        files.append(path)
    return files


def _check_pairs(samples, command):
    if command == "microbial":
        return
    for label in samples:
        pair = [value.strip() for value in str(label).split(",")]
        if len(pair) != 2 or not all(pair) or pair[0] == pair[1]:
            raise ValueError(f"[{label}] {command} requires a matched normal sample. "
                             "Use --normal, a six-column sample sheet or Tumor,Normal in YAML.")


def select_samples(args, config, command):
    """Replace the YAML sample list only when a new one is supplied."""
    if all(value is None for value in (args.sample, args.sample_sheet, args.r1, args.r2,
                                       args.normal, args.normal_r1, args.normal_r2)):
        if isinstance(config.get("samples"), list):
            _check_pairs(config["samples"], command)
        return {}

    samples = []
    ids = set()
    seen = {}
    reads = {}
    for row, base in _sample_rows(args):
        tumor, normal = row["sample"], row.get("normal")
        if not normal and (row.get("normal_r1") or row.get("normal_r2")):
            raise ValueError(f"[{tumor}] Supply the matched normal ID with its FASTQ files")
        label = f"{tumor},{normal}" if normal else tumor
        _check_pairs([label], command)
        for sample, prefix in [(tumor, ""), (normal, "normal_")]:
            if prefix and not normal:
                continue
            if not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", sample):
                raise ValueError(f"Invalid sample ID: {sample!r}")
            if sample in ids:
                raise ValueError(f"Duplicate sample ID: {sample}")
            ids.add(sample)
            if base is not None:
                reads[sample] = _read_pair(sample, row[prefix + "r1"], row[prefix + "r2"], base, seen)
        samples.append(label)

    if not samples:
        raise ValueError("The sample sheet has no samples")
    # A YAML file written for a different tumour may point at its individual HLA result.
    hla = config["path"].get("hla_file")
    if hla and "{sample}" not in hla and args.hla_file is None and config.get("samples"):
        previous = [str(label).split(",", 1)[0].strip() for label in config["samples"]]
        if previous != [label.split(",", 1)[0] for label in samples]:
            raise ValueError("Tumour ID changed. Specify --hla-file for the new sample or use {sample} in path.hla_file")

    if command != "cryptic":
        paired = {"," in label for label in samples}
        if len(paired) != 1:
            raise ValueError("Run paired and unpaired microbial samples separately")
        config["others"]["tumor_with_matched_normal"] = paired.pop()
    if reads and config["others"].get("pair") is False:
        raise ValueError("Direct FASTQ input requires paired-end reads (others.pair: true)")
    config["samples"] = samples
    return reads


def check_input_dir(config):
    """Validate the existing layout only when explicitly selected on the CLI."""
    root = config["path"].get("input_dir")
    if not root or not Path(root).is_dir():
        raise ValueError("Provide -1 and -2, or an existing --input-dir")
    paired = config["others"].get("pair", True)
    seen = {}
    for label in config["samples"]:
        for sample in str(label).split(","):
            sample = sample.strip()
            base = Path(root) / sample
            if paired:
                _read_pair(sample, f"{sample}.R1.fq.gz", f"{sample}.R2.fq.gz", base, seen)
            elif not (base / f"{sample}.fq.gz").is_file():
                raise ValueError(f"[{sample}] Missing FASTQ in {base}")


def link_reads(reads, root):
    """Keep the original FASTQs in place. Never replace a link from an earlier run."""
    links = {}
    if root.is_symlink():
        raise ValueError(f"Input staging directory is a symbolic link: {root}")
    for sample, pair in reads.items():
        folder = root / sample
        if folder.is_symlink():
            raise ValueError(f"Sample staging directory is a symbolic link: {folder}")
        for i, source in enumerate(pair, 1):
            target = folder / f"{sample}.R{i}.fq.gz"
            if target.is_symlink() and target.resolve() == source:
                continue
            if target.is_symlink() or target.exists():
                raise FileExistsError(f"Existing input conflicts with {source}: {target}. Choose a new --outdir.")
            links[target] = source

    for target, source in links.items():
        target.parent.mkdir(parents=True, exist_ok=True)
        target.symlink_to(source)
