"""Build the public documentation without installing the analysis dependencies."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from mimicneoai.cli.arguments import pipeline_parser

REPO = os.environ.get("GITHUB_REPOSITORY", "TaoChen-Code/MimicNeoAI")
URL = f"https://github.com/{REPO}"
OWNER, NAME = REPO.split("/")
SITE = f"https://{OWNER.lower()}.github.io/{NAME}/"


def readme_pages():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")

    def section(start, end):
        first = readme.index("\n" + start) + 1
        last = readme.index("\n" + end, first)
        return readme[first:last].strip()

    install = section("## Installation", "## Quick Start")
    install = (
        "# Installation\n\nUse Linux with Python 3.10 or later. "
        f"[Download the source code (ZIP)]({URL}/archive/refs/heads/main.zip), "
        "extract it and open the directory containing `pyproject.toml`. "
        "Alternatively, clone the repository with Git:\n\n"
        f"```bash\ngit clone {URL}.git\ncd {NAME}\n```\n\n"
        "Create a virtual environment and check that the command is available:\n\n"
        + install[install.index("```bash"):]
    )
    quick = section("## Quick Start", "## Epitope prioritisation").replace("## Quick Start", "# Quick start", 1)
    quick = quick.replace("### ", "## ")
    tiers = section("## Epitope prioritisation", "## Advanced configuration")[1:]
    rsem = section("### RNA expression quantification", "## Repository Layout")[2:]
    return {"installation": install, "quick-start": quick, "tiering": tiers, "rsem": rsem}


def command_reference():
    lines = [
        "# Command reference",
        "Use `mimicneoai COMMAND --help` to check the options in your installation. "
        "These examples and options come from the discovery commands in this checkout.",
        "For sample sheets, path resolution and YAML overrides, see [Samples and configuration](cli.md).",
    ]
    for name in ("microbial", "cryptic", "mutation-derived"):
        parser = pipeline_parser(name)
        help_text = parser.format_help()
        lines.extend([f"## {name}", f"[Open the workflow guide]({name}.md)",
                      "```text\n" + help_text.split("Examples:")[0].strip() + "\n```",
                      "```bash\n" + textwrap.dedent(parser.epilog.split("\n", 1)[1]) + "\n```"])
    return "\n\n".join(lines)


def website_links(text):
    text = text.replace("__REPO__", URL)
    # A GitHub README anchor may point to a dedicated page on the website.
    for anchor, page in {
        "installation": "installation.md",
        "reuse-existing-hla-typing": "quick-start.md#reuse-existing-hla-typing",
        "epitope-prioritisation": "tiering.md",
        "rna-expression-quantification": "rsem.md",
    }.items():
        text = text.replace(f"](../README.md#{anchor})", f"]({page})")
        text = text.replace(f"](#{anchor})", f"]({page})")
    text = text.replace("](docs/", "](")
    text = re.sub(r"\]\((?:\.\./)?mimicneoai/", f"]({URL}/blob/main/mimicneoai/", text)
    return text.replace("](../)", f"]({URL})").replace("](../LICENSE)", f"]({URL}/blob/main/LICENSE)")


def main():
    os.environ["COLUMNS"] = "80"
    config = (ROOT / "zensical.toml").read_text(encoding="utf-8")
    config = config.replace("__SITE__", SITE).replace("__REPO__", URL)
    pages = readme_pages()
    pages["commands"] = command_reference()
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        docs = root / "docs"
        (root / "zensical.toml").write_text(config, encoding="utf-8")
        shutil.copytree(ROOT / "docs/assets", docs / "assets")
        for filename in re.findall(r'= "([a-z-]+\.md)"', config):
            source = ROOT / "docs" / filename
            page = pages.get(source.stem)
            if page is None:
                page = source.read_text(encoding="utf-8")
            (docs / filename).write_text(website_links(page), encoding="utf-8")
        subprocess.run([sys.executable, "-m", "zensical", "build", "--strict"], cwd=root, check=True)
        shutil.copytree(root / "site", ROOT / "build" / NAME, dirs_exist_ok=True)


if __name__ == "__main__":
    main()
