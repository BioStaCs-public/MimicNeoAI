"""Check the public command line without running external programs."""

import sys
from unittest.mock import patch

import pytest
from packaging.version import Version

from mimicneoai import __version__, __version_label__
from mimicneoai.cli.main import main


@pytest.mark.parametrize("flag", ["--version", "-V"])
def test_version(flag, capsys):
    with pytest.raises(SystemExit) as stop:
        main([flag])
    assert stop.value.code == 0
    assert capsys.readouterr().out.strip() == f"mimicneoai {__version_label__}"
    assert Version(__version_label__) == Version(__version__)


@pytest.mark.parametrize("command, option", [
    ("download_database", "--target-dir"),
    ("immunogenicity-prediction", "--configure"),
    ("mimicry", "--configure"),
    ("cryptic", "--sample-sheet"),
    ("microbial", "--sample-sheet"),
    ("mutation-derived", "--sample-sheet"),
    ("tiering", "--candidate-peptides"),
    ("rsem", "--reference"),
])
def test_command_help(command, option, capsys):
    with pytest.raises(SystemExit) as stop:
        main([command, "--help"])
    assert stop.value.code == 0
    help_text = capsys.readouterr().out
    assert f"mimicneoai {command}" in help_text
    assert option in help_text


def test_internal_type_error_does_not_retry():
    original = sys.argv
    with patch("mimicneoai.resources.download.main", side_effect=TypeError("inside command")) as run:
        with pytest.raises(TypeError, match="inside command"):
            main(["download_database", "--", "--target-dir", "test path"])
    run.assert_called_once_with(["--target-dir", "test path"])
    assert sys.argv is original


def test_missing_prediction_dependency(capsys):
    error = ModuleNotFoundError(name="torch")
    with patch("mimicneoai.immunogenicity.cli.run_from_config", side_effect=error):
        with pytest.raises(SystemExit) as stop:
            main(["immunogenicity-prediction", "-c", "test.yaml"])
    assert stop.value.code == 2
    message = capsys.readouterr().err
    assert "torch" in message and ".[immunogenicity]" in message


def test_unrelated_import_error_is_not_hidden():
    error = ModuleNotFoundError(name="unrelated")
    with patch("mimicneoai.immunogenicity.cli.run_from_config", side_effect=error):
        with pytest.raises(ModuleNotFoundError):
            main(["immunogenicity-prediction", "-c", "test.yaml"])
