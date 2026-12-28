from pathlib import Path
from unittest.mock import Mock, patch

import pytest
import yaml

from mimicneoai.cli.main import main
from mimicneoai.hla.typing import import_hla_results, result_path, run_hlahd


CONFIG = Path(__file__).resolve().parents[1] / "mimicneoai" / "config"


def setup_run(tmp_path, command):
    template = CONFIG / (command.replace("-", "_") + "_configure.yaml")
    config = yaml.safe_load(template.read_text())
    config["samples"] = ["T1,N1", "T2,N2"]
    config["path"] = {
        "tmp_dir": str(tmp_path / "tmp"),
        "input_dir": str(tmp_path / "input"),
        "output_dir": str(tmp_path / "out"),
        "hla_file": "typing/{sample}_final.result.txt",
    }
    config["args"]["pool_size"] = 2
    for key, value in config["others"].items():
        if isinstance(value, bool):
            config["others"][key] = key in {"tumor_with_matched_normal", "hlatyping", "run_hla_typing"}
    paths = yaml.safe_load((CONFIG / "paths.yaml").read_text())
    del paths["database"]["common"]["HLA"]
    (tmp_path / "paths.yaml").write_text(yaml.safe_dump(paths))
    (tmp_path / "typing").mkdir()
    return config


@pytest.mark.parametrize("command, folder, step", [
    ("microbial", "Microbial", "07.HlaTyping"),
    ("mutation-derived", "Mutation-derived", "06.hlatyping"),
    ("cryptic", "Cryptic", "05-hla_typing"),
])
def test_paired_import_without_hlahd(tmp_path, command, folder, step):
    config = setup_run(tmp_path, command)
    for i in [1, 2]:
        (tmp_path / "typing" / f"T{i}_final.result.txt").write_text(f"A\tHLA-A*0{i}:01\n")
    config_path = tmp_path / "run.yaml"
    config_path.write_text(yaml.safe_dump(config))
    args = [command, "-c", str(config_path), "-p", str(tmp_path / "paths.yaml")]
    assert main(args) == 0
    root = tmp_path / "out" / folder
    for i in [1, 2]:
        target = result_path(root / f"T{i}" / step, f"T{i}")
        assert target.read_bytes() == (tmp_path / "typing" / target.name).read_bytes()
    assert len(list(root.rglob("*_final.result.txt"))) == 2
    assert list((root / "log").glob("*/*_start_*.log"))


def test_cli_overrides_yaml_and_logs_effective_config(tmp_path, monkeypatch):
    config = setup_run(tmp_path, "microbial")
    config["samples"] = ["Tumour"]
    config["others"]["tumor_with_matched_normal"] = False
    (tmp_path / "run.yaml").write_text(yaml.safe_dump(config))
    monkeypatch.chdir(tmp_path)
    source = Path("typing/external file.txt")
    source.write_text("DRB1\tDRB1*11:01\n")
    args = ["microbial", "-c", "run.yaml", "-p", "paths.yaml", "--workdir", "logs",
            "--hla-file", str(source)]
    assert main(args) == 0
    target = result_path(Path("out/Microbial/Tumour/07.HlaTyping"), "Tumour")
    assert target.read_bytes() == source.read_bytes()
    snapshot = next(Path("logs/log").glob("*/*_configure_*.yaml"))
    saved = yaml.safe_load(snapshot.read_text())
    assert saved["path"]["output_dir"] == config["path"]["output_dir"]
    assert saved["path"]["hla_file"] == str(source.absolute())
    assert not saved["others"]["run_hla_typing"]


def test_import_checks_whole_batch_before_copying(tmp_path):
    source = tmp_path / "T.txt"
    source.write_text("A\tA*02:01\n")
    args = (["T", "U"], tmp_path / "out", "step", Mock())
    with pytest.raises(ValueError, match="sample"):
        import_hla_results(str(source), *args)
    pattern = str(tmp_path / "{sample}.txt")
    with pytest.raises(FileNotFoundError, match="U.txt"):
        import_hla_results(pattern, *args)
    second = tmp_path / "U.txt"
    for content in ["", "not a result\n", "A\tNot typed\n"]:
        second.write_text(content)
        with pytest.raises(ValueError, match="No usable HLA"):
            import_hla_results(pattern, *args)
    second.unlink()
    second.symlink_to(source)
    with pytest.raises(ValueError, match="reused"):
        import_hla_results(pattern, *args)
    assert not (tmp_path / "out").exists()


def test_import_is_repeatable_and_never_overwrites(tmp_path):
    source = tmp_path / "T.txt"
    source.write_text("A\tA*02:01\n")
    args = (str(source), ["T"], tmp_path, "step", Mock())
    import_hla_results(*args)
    target = result_path(tmp_path / "T/step", "T")
    import_hla_results(*args)
    source.write_text("B\tB*27:02\n")
    with pytest.raises(FileExistsError, match="differs"):
        import_hla_results(*args)
    assert target.read_text() == "A\tA*02:01\n"


def test_worker_failure_is_reported(tmp_path):
    config = setup_run(tmp_path, "mutation-derived")
    del config["path"]["hla_file"]
    config["others"]["tumor_with_matched_normal"] = False
    (tmp_path / "run.yaml").write_text(yaml.safe_dump(config))
    assert main(["mutation-derived", "-c", str(tmp_path / "run.yaml"),
                 "-p", str(tmp_path / "paths.yaml")]) == 1
    log = next((tmp_path / "out").rglob("*_start_*.log")).read_text()
    assert "T1,N1" in log and "T2,N2" in log
    assert "Pipeline completed with failed sample(s)" in log


def test_shared_runner_uses_configured_script_and_reuses_result(tmp_path):
    output = tmp_path / "output dir"
    result = result_path(output, "T")
    config = dict(FREQ_DATA_DIR="freq", BOWTIE2_INDEX="idx", HLA_GENE="genes", DICTIONARY="dict")
    tool = Mock()
    args = ("T", "read 1", "read 2", output, 3, config)

    def fake_run(cmd, label, display_name):
        if display_name == "HLA-HD typing":
            result.parent.mkdir()
            result.write_text("A\tA*02:01\n")

    tool.exec_cmd.side_effect = fake_run
    with patch("mimicneoai.hla.typing.resolve_hlahd_script", return_value="/tools/hlahd.sh"):
        assert run_hlahd(*args, tool=tool, run_sample_id="T,N") == result
    calls = tool.exec_cmd.call_args_list
    assert len(calls) == 6
    assert all(call.args[1] == "T,N" for call in calls)
    assert "-1 'read 1' -2 'read 2'" in calls[0].args[0]
    assert "/tools/hlahd.sh -t 3 -f freq" in calls[-1].args[0]
    assert run_hlahd(*args, tool=tool, run_sample_id="T,N") == result
    assert tool.exec_cmd.call_count == 6
