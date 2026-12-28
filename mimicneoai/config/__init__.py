"""Default configuration templates and tier thresholds."""

from pathlib import Path


def load_configure(path):
    """Read the pipeline configuration before choosing its log directory."""
    import yaml

    with open(path, encoding="utf-8") as file:
        return yaml.safe_load(file) or {}


def template_path(value: str) -> str:
    """Resolve missing v0.1.0 template paths without redirecting user files."""
    path = Path(value)
    if path.parent.name != "configures" or path.exists():
        return value

    directory = Path(__file__).resolve().parent
    if path.parent.resolve() != directory.with_name("configures"):
        return value
    template = directory / path.name
    if template.suffix in {".yaml", ".tsv"} and template.is_file():
        return str(template)
    return value
