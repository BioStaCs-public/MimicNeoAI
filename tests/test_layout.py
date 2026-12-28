"""Check entry points and resources after moving the v0.1.0 modules."""

from importlib import import_module
from importlib.resources import files
from pathlib import Path

import pytest

from mimicneoai.config import template_path
from mimicneoai.resources.download import DEFAULT_DIR

PACKAGE = Path(files("mimicneoai"))


@pytest.mark.parametrize("old, new", [
    ("microbial_pipeline.microbial", "pipelines.microbial.pipeline"),
    ("cryptic_pipeline.cryptic", "pipelines.cryptic.pipeline"),
    ("mutation_derived_pipeline.mutation_derived", "pipelines.mutation.pipeline"),
    ("immunogenicity_prediction.immunogenicity_prediction", "immunogenicity.cli"),
    ("functions.epitope_tiering", "prioritization.tiering"),
    ("download_database", "resources.download"),
])
def test_legacy_entry_point(old, new):
    assert import_module(f"mimicneoai.{old}").main is import_module(f"mimicneoai.{new}").main


def test_packaged_paths():
    assert DEFAULT_DIR == PACKAGE / "database"
    for filename in ("paths.yaml", "cryptic_configure.yaml", "epitope_tiering.tsv"):
        old = PACKAGE / "configures" / filename
        expected = old if old.exists() else PACKAGE / "config" / filename
        assert Path(template_path(str(old))) == expected
        assert expected.is_file()


def test_leave_user_paths_unchanged(tmp_path):
    custom = tmp_path / "configures" / "paths.yaml"
    assert template_path(str(custom)) == str(custom)
    unknown = PACKAGE / "configures" / "custom.yaml"
    assert template_path(str(unknown)) == str(unknown)
