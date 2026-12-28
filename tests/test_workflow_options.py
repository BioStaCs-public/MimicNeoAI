from unittest.mock import patch

import pytest
import yaml

from mimicneoai.cli.arguments import pipeline_parser
from mimicneoai.cli.main import main
from mimicneoai.config.loader import workflow_config


@pytest.mark.parametrize("kind", ["reads", "directory", "sheet", "yaml", "same_id", "incomplete"])
def test_cryptic_requires_a_matched_normal(tmp_path, capsys, kind):
    args = ["cryptic", "-o", str(tmp_path / "out")]
    if kind == "sheet":
        sheet = tmp_path / "samples.tsv"
        sheet.write_text("sample\tr1\tr2\nT\tr1\tr2\n")
        args += ["--sample-sheet", str(sheet)]
    elif kind == "reads":
        args += ["-s", "T", "-1", "r1", "-2", "r2"]
    elif kind == "directory":
        args += ["-s", "T", "-i", str(tmp_path)]
    else:
        config = tmp_path / "run.yaml"
        label = {"yaml": "T", "same_id": "T,T", "incomplete": "T,"}[kind]
        config.write_text(yaml.safe_dump({"samples": ["A,B", label]}))
        args += ["-c", str(config)]
    with patch("mimicneoai.core.runtime.Manager") as manager, pytest.raises(SystemExit, match="2"):
        main(args)
    manager.assert_not_called()
    assert "requires a matched normal" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("command, flags, expected", [
    ("microbial", ["--search-engine", "diamond", "--remove-mouse-host",
                   "--min-identity", "97", "--min-query-coverage", "95", "--max-evalue", "1e-8"],
     {"microbial_peptide_search_engine": "diamond", "remove_mouse_host": True,
      "blastx_min_percent_identity": 97, "blastx_min_query_coverage": 95, "blastx_max_evalue": 1e-8}),
    ("cryptic", ["--min-tumor-tpm", "6", "--max-normal-tpm", "0", "--min-log2fc", "3",
                 "--strandedness", "forward", "--trinity-mem", "64G"],
     {"min_tpm_tumor": 6, "max_tpm_ctrl": 0, "min_log2fc": 3, "strandedness": "forward"}),
    ("mutation-derived", ["--interval-padding", "0", "--min-base-quality", "15",
                          "--min-allele-fraction", "0.01"],
     {"pad_bp": 0, "min_base_quality": 15, "min_allele_fraction": 0.01}),
])
def test_cli_overrides_reach_jobs_and_log(tmp_path, command, flags, expected):
    for sample in ["T", "N"]:
        (tmp_path / sample).mkdir()
        for mate in [1, 2]:
            (tmp_path / sample / f"{sample}.R{mate}.fq.gz").write_bytes(b"fixture")
    if command == "mutation-derived":
        bed = tmp_path / "targets.bed"
        bed.write_text("test\t0\t10\n")
        flags = flags + ["--bed", str(bed)]
    args = [command, "-s", "T", "--normal", "N", "-i", str(tmp_path), "-o", str(tmp_path),
            *flags, "--immunogenicity", "--device", "cuda:1", "--batch-size", "16",
            "--model-dir", str(tmp_path), "--binding-preset", "full", "--binding-workers", "3"]
    with patch("mimicneoai.core.runtime._run_jobs") as dispatch:
        assert main(args) == 0
    config = dispatch.call_args.args[2]
    saved = yaml.safe_load(next(tmp_path.rglob("*_configure_*.yaml")).read_text())
    assert config["others"] == saved["others"]
    assert config["args"] == saved["args"]
    if command == "cryptic":
        assert config["args"]["trinity_mem"] == "64G"
    assert (expected | {
        "binding_prediction_preset": "full", "binding_prediction_workers": 3,
        "run_immunogenicity_prediction": True, "immunogenicity_device": "cuda:1",
        "immunogenicity_batch_size": 16, "immunogenicity_model_root": str(tmp_path),
    }).items() <= config["others"].items()


def test_flags_only_override_explicit_settings(tmp_path):
    profile = tmp_path / "workflow.yaml"
    settings = {"remove_mouse_host": True, "run_immunogenicity_prediction": True,
                "binding_prediction_preset": "full", "blastx_min_query_coverage": 95}
    profile.write_text(yaml.safe_dump({"others": settings}))
    parser = pipeline_parser("microbial")
    base = ["-c", str(profile)]
    assert workflow_config(parser.parse_args(base), "microbial")["others"] == settings
    args = parser.parse_args(base + ["--no-remove-mouse-host", "--no-immunogenicity"])
    config = workflow_config(args, "microbial")
    assert config["others"] == dict(settings, remove_mouse_host=False, run_immunogenicity_prediction=False)


@pytest.mark.parametrize("command, flags", [
    ("microbial", ["--min-identity", "101"]),
    ("microbial", ["--min-query-coverage", "-1"]),
    ("microbial", ["--max-evalue", "nan"]),
    ("microbial", ["--search-engine", "other"]),
    ("microbial", ["--device", "cuda:-1"]),
    ("microbial", ["--device", "cpu"]),
    ("cryptic", ["--min-tumor-tpm", "-2"]),
    ("cryptic", ["--trinity-mem", "100"]),
    ("cryptic", ["--search-engine", "blastx"]),
    ("mutation-derived", ["--min-allele-fraction", "2"]),
    ("mutation-derived", ["--interval-padding", "-1"]),
    ("mutation-derived", ["--binding-workers", "0"]),
    ("mutation-derived", ["--batch-size", "0"]),
])
def test_bad_options_rejected(tmp_path, command, flags, capsys):
    with pytest.raises(SystemExit, match="2"):
        main([command, *flags])
    assert flags[0] in capsys.readouterr().err


@pytest.mark.parametrize("command, option", [
    ("microbial", "--search-engine"), ("cryptic", "--min-tumor-tpm"),
    ("mutation-derived", "--interval-padding"),
])
def test_workflow_help(command, option, capsys):
    with pytest.raises(SystemExit, match="0"):
        main([command, "--help"])
    help_text = capsys.readouterr().out
    assert option in help_text and "--binding-preset" in help_text and "Examples:" in help_text
    assert ("matched normal is optional" in help_text) == (command == "microbial")
