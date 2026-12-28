from pathlib import Path
from unittest.mock import patch

import pytest
import yaml

from mimicneoai.cli.main import main


def reads(directory, sample):
    directory.mkdir(exist_ok=True, parents=True)
    pair = [directory / f"{sample} lane {i}.fastq.gz" for i in [1, 2]]
    for path in pair:
        path.write_bytes(b"fixture")
    return [str(path) for path in pair]


def run_cli(tmp_path, argv):
    """Stop just before dispatching external programs. Read the actual saved config."""
    logs = tmp_path / "logs"
    with patch("mimicneoai.core.runtime._run_jobs") as run:
        assert main([*argv, "--workdir", str(logs)]) == 0
        run.assert_called_once()
        jobs, pool_size, config, _, tool = run.call_args.args
    snapshot = next(logs.glob(f"log/{tool.start_date}/*_configure_*.yaml"))
    assert pool_size == config["args"]["pool_size"]
    assert [job[0] for job in jobs] == config["samples"]
    return config, yaml.safe_load(snapshot.read_text())


@pytest.mark.parametrize("command, directory, threads", [
    ("microbial", "Microbial", "thread"),
    ("mutation-derived", "Mutation-derived", "thread"),
    ("cryptic", "Cryptic", "threads"),
])
def test_direct_fastqs_without_yaml(tmp_path, command, directory, threads):
    data = tmp_path / "input files"
    r1, r2 = reads(data, "T")
    n1, n2 = reads(data, "N")
    out = tmp_path / "out"
    argv = [command, "-s", "T", "-1", r1, "-2", r2, "--normal", "N",
            "--normal-r1", n1, "--normal-r2", n2, "-t", "4", "-j", "2", "-o", str(out)]
    if command == "mutation-derived":
        bed = tmp_path / "capture.bed"
        bed.write_text("test\t0\t10\n")
        argv.extend(["--bed", str(bed)])
    config, saved = run_cli(tmp_path, argv)
    assert saved["samples"] == ["T,N"]
    assert saved["args"][threads] == 4 and saved["args"]["pool_size"] == 2
    assert saved["path"]["output_dir"] == str(out)
    assert config["path"]["output_dir"] == str(out / directory)
    if command == "mutation-derived":
        assert config["others"]["bed_file"] == str(bed)
    if command != "cryptic":
        assert config["others"]["tumor_with_matched_normal"] is True
    assert saved["others"]["run_immunogenicity_prediction"] is False
    root = Path(config["path"]["input_dir"])
    for sample, pair in [("T", [r1, r2]), ("N", [n1, n2])]:
        for i, original in enumerate(pair, 1):
            link = root / sample / f"{sample}.R{i}.fq.gz"
            assert link.is_symlink() and link.samefile(original)
            assert Path(original).read_bytes() == b"fixture"


def test_sheet_paths_and_repeated_runs(tmp_path, monkeypatch):
    sheet = tmp_path / "cohort" / "samples.tsv"
    rows = ["sample\tr1\tr2"]
    for sample in ["T1", "T2"]:
        r1, r2 = reads(sheet.parent, sample)
        rows.append(f"{sample}\t{Path(r1).name}\t{Path(r2).name}")
    sheet.write_text("\n".join(rows))
    monkeypatch.chdir(tmp_path)
    argv = ["microbial", "--sample-sheet", "cohort/samples.tsv", "-o", "results"]
    config, _ = run_cli(tmp_path, argv)
    assert config["samples"] == ["T1", "T2"]
    assert config["others"]["tumor_with_matched_normal"] is False
    root = Path(config["path"]["input_dir"])
    target = root / "T2/T2.R2.fq.gz"
    assert target.samefile(r2)
    run_cli(tmp_path, argv)
    replacement, _ = reads(sheet.parent, "replacement")
    sheet.write_text(sheet.read_text().replace(Path(r2).name, Path(replacement).name))
    with pytest.raises(SystemExit, match="2"):
        main(argv)
    assert target.samefile(r2)


def test_workflow_overrides_and_saved_yaml(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    r1, r2 = reads(tmp_path, "original")
    profile = Path("profile.yaml")
    original = {
        "path": {"input_dir": "old-input", "output_dir": "old-output"},
        "samples": ["Old"],
        "args": {"thread": 32, "pool_size": 5},
        "others": {"QC": False, "run_binding_prediction": False},
    }
    profile.write_text(yaml.safe_dump(original))
    config, saved = run_cli(tmp_path, ["microbial", "-c", str(profile), "-s", "New",
                                      "-1", r1, "-2", r2, "-t", "8", "-o", "new-output"])
    assert yaml.safe_load(profile.read_text()) == original
    assert saved["args"]["thread"] == 8
    assert saved["args"]["pool_size"] == 5
    assert saved["others"]["QC"] is False
    assert saved["others"]["run_binding_prediction"] is False
    assert saved["samples"] == ["New"]
    assert not Path("old-output").exists()
    Path("saved.yaml").write_text(yaml.safe_dump(saved))
    replay, _ = run_cli(tmp_path / "rerun", ["microbial", "-c", "saved.yaml"])
    assert config == replay


def test_prearranged_folder_and_cli_overrides(tmp_path):
    inputs = tmp_path / "reads"
    for sample in ["T", "N"]:
        (inputs / sample).mkdir(parents=True)
        for i in [1, 2]:
            (inputs / sample / f"{sample}.R{i}.fq.gz").write_bytes(b"fixture")
    out = tmp_path / "output"
    config, saved = run_cli(tmp_path, ["microbial", "-s", "T", "--normal", "N",
                                       "-i", str(inputs), "-o", str(out)])
    assert saved["path"]["input_dir"] == str(inputs)
    assert not (out / "Microbial/.inputs").exists()
    workflow = tmp_path / "workflow.yaml"
    workflow.write_text(yaml.safe_dump(saved))
    new, _ = run_cli(tmp_path / "again", ["microbial", "-c", str(workflow), "-t", "6", "-j", "3"])
    config["args"].update(thread=6, pool_size=3)
    assert new == config


def test_changed_tumour_does_not_inherit_hla_file(tmp_path, capsys):
    profile = tmp_path / "workflow.yaml"
    profile.write_text("samples: [Old]\npath:\n  hla_file: Old.txt\n")
    r1, r2 = reads(tmp_path, "New")
    argv = ["microbial", "-c", str(profile), "-s", "New", "-1", r1, "-2", r2, "-o", str(tmp_path)]
    with pytest.raises(SystemExit, match="2"):
        main(argv)
    assert "Tumour ID changed" in capsys.readouterr().err
    result = tmp_path / "New.txt"
    result.write_text("A\tA*02:01\n")
    config, _ = run_cli(tmp_path, argv + ["--hla-file", str(result)])
    assert config["path"]["hla_file"] == str(result)
    assert not config["others"]["run_hla_typing"]


def test_paired_sheet(tmp_path):
    r1, r2 = reads(tmp_path, "tumor")
    n1, n2 = reads(tmp_path, "normal")
    sheet = tmp_path / "paired.tsv"
    sheet.write_text("sample\tr1\tr2\tnormal\tnormal_r1\tnormal_r2\n"
                     f"T\t{r1}\t{r2}\tN\t{n1}\t{n2}\n")
    config, _ = run_cli(tmp_path, ["cryptic", "--sample-sheet", str(sheet), "-o", str(tmp_path)])
    assert config["samples"] == ["T,N"]
    assert (Path(config["path"]["input_dir"]) / "N/N.R2.fq.gz").samefile(n2)


@pytest.mark.parametrize("arguments", [
    ["-s", "T", "-1", "r1"],
    ["-s", "T", "-1", "r1", "-2", "r1"],
    ["-s", "../T", "-1", "r1", "-2", "r2"],
    ["-s", "T", "-1", "r1", "-2", "r2", "--normal", "N"],
    ["-s", "T", "-1", "r1", "-2", "r2", "-i", "."],
    ["-s", "T", "--sample-sheet", "list.tsv"],
    ["-s", "T", "-i", ".", "-j", "0"],
    ["-s", "T", "-i", ".", "-t", "-2"],
    ["--sample-sheet", "list.tsv"],
    [],
])
def test_bad_inputs_do_not_start_workers(tmp_path, monkeypatch, arguments):
    monkeypatch.chdir(tmp_path)
    for name in ["r1", "r2"]:
        Path(name).write_bytes(b"fixture")
    Path("list.tsv").write_text("sample\tr1\tr2\nA\tr1\tr2\nB\tr1\tmissing\n")
    with patch("mimicneoai.core.runtime.Manager") as manager, pytest.raises(SystemExit, match="2"):
        main(["microbial", "-o", "out", *arguments])
    manager.assert_not_called()
    assert not Path("out").exists()
