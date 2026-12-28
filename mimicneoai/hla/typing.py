# coding=utf-8
import os
import shlex
import shutil
import subprocess
from pathlib import Path


def resolve_hlahd_script(configured_path, freq_data_dir):
    candidates = []
    if configured_path:
        candidates.append(configured_path)
    which_path = shutil.which("hlahd.sh")
    if which_path:
        candidates.append(which_path)

    hla_root = os.path.dirname(os.path.abspath(str(freq_data_dir).rstrip("/")))
    candidates.extend([
        os.path.join(hla_root, "bin", "hlahd.sh"),
        os.path.join(hla_root, "hlahd.sh"),
    ])

    checked = []
    for candidate in candidates:
        if not candidate:
            continue
        candidate = os.path.abspath(os.path.expanduser(candidate))
        checked.append(candidate)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate

    raise FileNotFoundError(
        "HLA-HD executable hlahd.sh was not found or is not executable. "
        "Configure database.common.HLA.HLAHD_SCRIPT. "
        f"Checked: {', '.join(checked)}"
    )


def result_path(output_hla, sample):
    return Path(output_hla) / sample / "result" / f"{sample}_final.result.txt"


def import_hla_results(pattern, samples, output_dir, step, tool):
    """Check the whole batch before copying any supplied HLA-HD results."""
    from mimicneoai.pipelines.mutation.scripts.mutation_epitope_prediction.hla_parser import (
        parse_hlahd_result,
    )

    if len(samples) > 1 and "{sample}" not in pattern:
        raise ValueError("For multiple samples, hla_file must contain {sample}")

    files = {}
    seen = set()
    for sample in samples:
        if not sample or sample in {".", ".."} or Path(sample).name != sample:
            raise ValueError(f"Invalid HLA sample ID: {sample!r}")
        source = Path(pattern.replace("{sample}", sample))
        if not source.is_file():
            raise FileNotFoundError(f"[{sample}] HLA-HD result not found: {source}")
        stat = source.stat()
        identity = (stat.st_dev, stat.st_ino)
        if sample in files or identity in seen:
            raise ValueError(f"[{sample}] Duplicate sample or reused HLA file: {source}")
        seen.add(identity)
        alleles = parse_hlahd_result(source)
        if not (alleles.mhc_i or alleles.mhc_ii):
            raise ValueError(f"[{sample}] No usable HLA alleles in {source}")

        target = result_path(Path(output_dir) / sample / step, sample)
        exists = target.exists()
        if exists and target.read_bytes() != source.read_bytes():
            raise FileExistsError(f"[{sample}] Existing HLA result differs from {source}: {target}")
        files[sample] = source, target, exists

    for sample, (source, target, exists) in files.items():
        if not exists:
            target.parent.mkdir(parents=True, exist_ok=True)
            with source.open("rb") as src, target.open("xb") as dst:
                shutil.copyfileobj(src, dst)
        tool.write_log(f"[{sample}] Using supplied HLA-HD result: {source}", "info")


def hlahd(run_sample_id, sample, configure, paths, tool):
    """Run HLA-HD from the microbial or mutation-derived workflow."""
    output = Path(configure["path"]["output_dir"]) / sample
    if configure["others"]["QC"]:
        reads = output / "00.QC" / sample
        prefix = reads / f"{sample}.QC"
    else:
        prefix = Path(configure["path"]["input_dir"]) / sample / sample

    return run_hlahd(
        sample, f"{prefix}.R1.fq.gz", f"{prefix}.R2.fq.gz",
        output / configure["step_name"]["hla"], configure["args"]["thread"],
        paths["database"]["common"]["HLA"], tool=tool, run_sample_id=run_sample_id,
    )


def run_hlahd(sample, r1, r2, output_hla, thread, hla_config, *, tool=None, run_sample_id=None):
    """Use the same HLA-HD commands for all sources, keeping their own FASTQ layouts."""
    output_hla = Path(output_hla)
    sample_dir = output_hla / sample
    result = result_path(output_hla, sample)
    if result.is_file() and result.stat().st_size:
        message = f"[{sample}] Reuse HLA-HD result: {result}"
        if tool is None:
            print(message, flush=True)
        else:
            tool.write_log(message, "info")
        return result

    freq_data = hla_config["FREQ_DATA_DIR"]
    script = resolve_hlahd_script(hla_config.get("HLAHD_SCRIPT"), freq_data)
    reads = sample_dir / "fastq"
    reads.mkdir(parents=True, exist_ok=True)
    sam = reads / f"{sample}.hlamap.sam"
    mapped = reads / f"{sample}.mapped.sam"
    temp = [reads / f"{sample}.hlatmp.{i}.fastq" for i in (1, 2)]
    fastq = [reads / f"{sample}.hla.{i}.fastq" for i in (1, 2)]

    def execute(command, label):
        if tool is not None:
            tool.exec_cmd(command, run_sample_id, display_name=label)
        else:
            print("[CMD]", command, flush=True)
            subprocess.run(command, shell=True, check=True)

    def command(*args):
        return shlex.join(map(str, args))

    prepare_reads = not all(path.is_file() and path.stat().st_size for path in fastq)
    if prepare_reads:
        execute(command("bowtie2", "-p", thread, "-x", hla_config["BOWTIE2_INDEX"],
                        "-1", r1, "-2", r2, "-S", sam), "HLA read alignment")
        execute(command("samtools", "view", "-@", thread, "-h", "-F", 4, sam)
                + " > " + shlex.quote(str(mapped)), "Extract mapped HLA reads")
        execute(command("samtools", "fastq", "-@", thread, "-1", temp[0], "-2", temp[1],
                        "-0", "/dev/null", "-s", "/dev/null", "-n", mapped),
                "Convert HLA reads to FASTQ")
        for i, (src, dest) in enumerate(zip(temp, fastq), 1):
            awk = f'NR%4 == 1 {{gsub("/{i}", " {i}")}} {{print}}'
            execute(command("awk", awk, src) + " > " + shlex.quote(str(dest)),
                    f"Format HLA read {i} FASTQ")

    # HLA-HD calls its companion scripts by name.
    bin_dir = shlex.quote(os.path.dirname(script))
    cmd = command(script, "-t", thread, "-f", freq_data, *fastq, hla_config["HLA_GENE"],
                  hla_config["DICTIONARY"], sample, f"{output_hla}/")
    folders = [sample_dir / name for name in ("mapfile", "intron", "exon")]
    existing = {p for folder in folders for p in folder.glob("*")}
    execute(f"PATH={bin_dir}:$PATH {cmd}", "HLA-HD typing")
    if not result.is_file() or not result.stat().st_size:
        raise RuntimeError(f"HLA-HD did not produce a non-empty result: {result}")

    if prepare_reads:
        for path in [sam, mapped, *temp, *fastq]:
            path.unlink(missing_ok=True)
    for folder in folders:
        if not folder.is_symlink():
            for path in folder.glob("*"):
                if path not in existing and path.is_file():
                    path.unlink()
    return result
