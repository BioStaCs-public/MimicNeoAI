# coding=utf-8
"""
Launcher for the mutation-derived (neoantigen) pipeline:
- QC (fastp)
- Variant calling (WES/WGS/RNA where supported)
- Annotation (VEP)
- HLA typing
- Neoantigen identification & binding prediction
"""

from __future__ import annotations

import shlex
import sys
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional

from mimicneoai.binding import configured_predictor_cli_args
from mimicneoai.preprocessing.fastp import fastp
from mimicneoai.hla.typing import hlahd
from mimicneoai.immunogenicity.runner import (
    resolve_immunogenicity_model_root,
    resolve_immunogenicity_python_bin,
)
from mimicneoai.core.pipeline_tools import tools
from mimicneoai.core.runtime import _prepare_runtime_directories, run_pipeline
from mimicneoai.pipelines.mutation.scripts.annotation import annotation_vcf
from mimicneoai.pipelines.mutation.scripts.hla_binding_pred import Pvacseq
from mimicneoai.pipelines.mutation.scripts.variants_calling import (
    variants_calling_start,
)


MIMICNEOAI_BINDING_SCRIPT = (
    Path(__file__).resolve().parent
    / "scripts"
    / "mutation_epitope_prediction"
    / "run_mimicneoai_binding_prediction.py"
)

# -------- Constants --------
FLAG = "Neoantigen"
STEP_NAME = {
    "QC": "00.QC",
    "alignment": "01.alignment",
    "markdup": "02.markdup",
    "bqsr": "03.bqsr",
    "variants_calling": "04.variants_calling",
    "annotation": "05.annotation",
    "hla": "06.hlatyping",
    "pvacseq": "07.binding_prediction",
    "mimicneoai_binding": "07.binding_prediction_mimicneoai",
    "immunogenicity": "08.immunogenicity_prediction_mimicneoai",
}


def _common_tool_path(paths: Dict[str, Any], key: str, default: str) -> str:
    """Return a common runtime tool path from paths.yaml with a command-name fallback."""

    common = (paths.get("path", {}) or {}).get("common", {}) or {}
    return str(common.get(key, default))


# -------- Worker helpers --------
def _variants_calling_and_annotation(
    sample: str,
    configure: Dict[str, Any],
    paths: Dict[str, Any],
    tool: tools,
) -> None:
    """Run variant calling and optional annotation for a single sample."""
    host_variants_calling = configure["others"]["host_variants_calling"]
    do_annotation = configure["others"]["annotation"]
    species = configure["others"]["species"]  # e.g., "human"
    seq_type = configure["others"]["seq_type"]  # e.g., "wes"
    tumor_with_matched_normal = configure["others"]["tumor_with_matched_normal"]

    # Dispatch to the appropriate variant-calling entry point
    if host_variants_calling:
        funcs = {
            "wes_human": variants_calling_start,
            # Extend here as more modalities/species are supported:
            # "wgs_human": wgs_human_mutation_calling_start,
            # "rna_human": rna_mutation_calling_start,
        }
        key = f"{seq_type}_{species}"
        func = funcs.get(key)
        if func is None:
            raise ValueError(f"No variant-calling function for key='{key}'")
        func(sample, tool, configure, paths)

    # VEP-based annotation
    if do_annotation:
        if tumor_with_matched_normal:
            tumor_sample = sample.split(",")[0]
            _ = annotation_vcf(sample, tumor_sample, tool, paths, configure)
        else:
            tool.write_log(
                f"tumor_with_matched_normal must be True. Got False for sample='{sample}'. "
                f"Skip annotation.",
                "error",
            )


def _run_mutation_immunogenicity(
    sample: str,
    configure: Dict[str, Any],
    paths: Dict[str, Any],
    tool: tools,
    binding_outdir: str,
) -> None:
    """Run source-specific immunogenicity scoring from a completed binding directory."""
    others = configure.get("others", {})
    output_dir = configure["path"]["output_dir"]
    tumor_sample = sample.split(",")[0]
    immunogenicity_step = str(
        others.get(
            "immunogenicity_step_name",
            configure.get("step_name", {}).get("immunogenicity", STEP_NAME["immunogenicity"]),
        )
    ).strip()
    if not immunogenicity_step or Path(immunogenicity_step).name != immunogenicity_step:
        raise ValueError("immunogenicity_step_name must be a single directory name")
    immunogenicity_outdir = f"{output_dir}/{tumor_sample}/{immunogenicity_step}"
    model_root = resolve_immunogenicity_model_root(configure, paths)
    cmd = [
        resolve_immunogenicity_python_bin(configure, paths),
        "-m",
        "mimicneoai.immunogenicity.workflow",
        "-s",
        tumor_sample,
        "--antigen-class",
        "mutation_derived",
        "--binding-dir",
        binding_outdir,
        "-o",
        immunogenicity_outdir,
        "--device",
        str(others.get("immunogenicity_device", "auto")),
        "--batch-size",
        str(int(others.get("immunogenicity_batch_size", 512))),
        "--workers",
        str(int(others.get(
            "immunogenicity_workers",
            configure.get("args", {}).get("threads", configure.get("args", {}).get("thread", 1)),
        ))),
    ]
    if model_root:
        cmd.extend(["--model-root", model_root])
    tool.exec_cmd(
        " ".join(shlex.quote(item) for item in cmd),
        sample,
        pipline="mutation",
        display_name="MimicNeoAI mutation immunogenicity prediction",
    )


def _start_one_sample(
    sample: str,
    configure: Dict[str, Any],
    paths: Dict[str, Any],
    tool: tools,
) -> None:
    """End-to-end per-sample workflow: QC → variants/annotation → HLA → peptide identification & binding prediction."""
    try:
        sample = str(sample)

        # Runtime toggles
        do_qc = configure["others"]["QC"]
        do_hlatyping = configure["others"]["hlatyping"]
        do_binding_pred = configure["others"]["peptides_identification_and_binding_prediction"]
        tumor_with_matched_normal = configure["others"]["tumor_with_matched_normal"]

        # HARD REQUIREMENT
        if not tumor_with_matched_normal:
            tool.write_log(
                f"tumor_with_matched_normal must be True (tumor,normal paired). "
                f"Got False for sample='{sample}'. Worker will exit.",
                "error",
            )
            raise ValueError(
                f"tumor_with_matched_normal must be True for sample '{sample}'"
            )

        # 1) Read QC
        if do_qc:
            tumor_sample, normal_sample = sample.split(",")[0], sample.split(",")[1]
            fastp(sample, tumor_sample, configure, paths, tool)
            fastp(sample, normal_sample, configure, paths, tool)

        # 2) Variant calling + annotation
        _variants_calling_and_annotation(sample, configure, paths, tool)

        # 3) HLA typing
        if do_hlatyping:
            tumor_sample = sample.split(",")[0]
            hlahd(sample, tumor_sample, configure, paths, tool)

        # 4) Peptide identification & binding prediction
        binding_outdir = ""
        if do_binding_pred:
            output_dir = configure["path"]["output_dir"]
            step_name_vep = configure["step_name"]["annotation"]
            step_name_hla = configure["step_name"]["hla"]

            tumor_sample = sample.split(",")[0]
            output_vep = f"{output_dir}/{tumor_sample}/{step_name_vep}/"
            output_hla = f"{output_dir}/{tumor_sample}/{step_name_hla}/"
            backend = str(configure.get("others", {}).get("binding_prediction_backend", "mimicneoai")).strip().lower()
            binding_outdir = ""
            if backend == "pvactools":
                pvacseq_step = configure.get("step_name", {}).get(
                    "pvacseq",
                    STEP_NAME["pvacseq"],
                )
                binding_outdir = f"{output_dir}/{tumor_sample}/{pvacseq_step}"
                binding_pred_runner = Pvacseq(tool)
                binding_pred_runner.run_pvacseq_parallel(
                    sample, tumor_sample, output_vep, output_hla, configure, paths
                )
            elif backend == "mimicneoai":
                others = configure.get("others", {})
                input_vcf = f"{output_vep}/{tumor_sample}.shared.VEP.rm_mismatch.vcf"
                hla_file = f"{output_hla}/{tumor_sample}/result/{tumor_sample}_final.result.txt"
                apptainer_bin = str(
                    others.get("apptainer", _common_tool_path(paths, "APPTAINER_BIN", "apptainer"))
                )
                bcftools_bin = str(
                    others.get("bcftools", _common_tool_path(paths, "BCFTOOLS_BIN", "bcftools"))
                )
                tabix_bin = str(
                    others.get("tabix", _common_tool_path(paths, "TABIX_BIN", "tabix"))
                )
                binding_step_value = others.get("binding_prediction_step_name")
                if binding_step_value is None:
                    binding_step_value = configure.get("step_name", {}).get(
                        "mimicneoai_binding",
                        STEP_NAME["mimicneoai_binding"],
                    )
                binding_step = str(binding_step_value).strip()
                if not binding_step or Path(binding_step).name != binding_step:
                    raise ValueError(
                        "binding_prediction_step_name must be a single directory name"
                    )
                outdir = f"{output_dir}/{tumor_sample}/{binding_step}"
                binding_outdir = outdir
                cmd = [
                    sys.executable,
                    str(MIMICNEOAI_BINDING_SCRIPT),
                    "-s",
                    tumor_sample,
                    "--input-vcf",
                    input_vcf,
                    "--hla-file",
                    hla_file,
                    "--pvactools-sif",
                    str(paths["path"]["common"]["PVACTOOLS"]),
                    "-o",
                    outdir,
                    "--apptainer",
                    apptainer_bin,
                    "--bcftools",
                    bcftools_bin,
                    "--tabix",
                    tabix_bin,
                    "--mhc-i-lengths",
                    str(others.get("mhc_i_epitope_lengths", "8,9,10,11")),
                    "--mhc-ii-lengths",
                    str(others.get("mhc_ii_epitope_lengths", "13,14,15,16,17")),
                    "--algorithms",
                    str(others.get(
                        "binding_prediction_algorithms",
                        "MHCflurry MHCflurryEL MHCnuggetsI MHCnuggetsII "
                        "NetMHCpan NetMHCpanEL NetMHCIIpan NetMHCIIpanEL",
                    )),
                    "--workers",
                    str(int(others.get("binding_prediction_workers", configure.get("args", {}).get("hla_binding_threads", 5)))),
                ]
                cmd.extend(configured_predictor_cli_args(paths))
                preset = str(others.get("binding_prediction_preset", "fast")).strip()
                if preset:
                    cmd.extend(["--preset", preset])
                start_from = str(others.get("binding_prediction_start_from", "")).strip()
                if start_from:
                    cmd.extend(["--start-from", start_from])
                tool.exec_cmd(
                    " ".join(shlex.quote(item) for item in cmd),
                    sample,
                    pipline="mutation",
                    display_name="MimicNeoAI mutation binding prediction",
                )
            else:
                raise ValueError(f"Unsupported binding_prediction_backend: {backend}")

            if bool(configure.get("others", {}).get("run_immunogenicity_prediction", False)):
                _run_mutation_immunogenicity(sample, configure, paths, tool, binding_outdir)
        elif bool(configure.get("others", {}).get("run_immunogenicity_prediction", False)):
            output_dir = configure["path"]["output_dir"]
            tumor_sample = sample.split(",")[0]
            binding_step = str(
                configure.get("others", {}).get(
                    "binding_prediction_step_name",
                    configure.get("step_name", {}).get("mimicneoai_binding", STEP_NAME["mimicneoai_binding"]),
                )
            ).strip()
            if not binding_step or Path(binding_step).name != binding_step:
                raise ValueError("binding_prediction_step_name must be a single directory name")
            binding_outdir = f"{output_dir}/{tumor_sample}/{binding_step}"
            _run_mutation_immunogenicity(sample, configure, paths, tool, binding_outdir)

    except Exception:
        tool.write_log(f"Worker crashed:\n{traceback.format_exc()}", "error")
        raise


def _jobs(configure):
    for sample in configure["samples"]:
        yield str(sample), _start_one_sample, str(sample)


def main(argv: Optional[List[str]] = None) -> int:
    return run_pipeline(
        argv, directory="Mutation-derived", flag=FLAG, steps=STEP_NAME, build_jobs=_jobs,
    )


if __name__ == "__main__":
    raise SystemExit(main())
