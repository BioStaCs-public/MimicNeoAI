"""Build the portable runtime from pinned inputs, without changing the source wheels."""
import base64
import csv
import hashlib
import io
from pathlib import Path
import shutil
import sys
from zipfile import ZipFile


def record(name, data):
    digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=")
    return name, "sha256=" + digest.decode(), len(data)


def reporter(source, dest):
    """Local, reporter-only build of VAtools. Never publish this wheel separately."""
    version = "6.1.0+mimicneoai.1"
    old = "vatools-6.1.0.dist-info"
    info = f"vatools-{version}.dist-info"
    module = "vatools/ref_transcript_mismatch_reporter.py"
    with ZipFile(source) as wheel:
        files = {
            "vatools/__init__.py": wheel.read("vatools/__init__.py"),
            module: wheel.read(module),
            f"{info}/licenses/LICENSE": wheel.read(f"{old}/licenses/LICENSE"),
            f"{info}/WHEEL": wheel.read(f"{old}/WHEEL"),
            f"{info}/METADATA": (
                f"Metadata-Version: 2.4\nName: vatools\nVersion: {version}\n"
                "Summary: VAtools transcript mismatch reporter only (MimicNeoAI bundle)\n"
                "Home-page: https://github.com/griffithlab/vatools\n"
                "License-Expression: MIT\nLicense-File: LICENSE\n"
                "Requires-Python: >=3.10\nRequires-Dist: vcfpy==0.14.2\n\n"
            ).encode(),
            f"{info}/entry_points.txt": (
                "[console_scripts]\nref-transcript-mismatch-reporter = vatools.ref_transcript_mismatch_reporter:main\n"
            ).encode(),
        }
    manifest = io.StringIO()
    rows = csv.writer(manifest)
    with ZipFile(dest / f"vatools-{version}-py3-none-any.whl", "x") as wheel:
        for name, data in files.items():
            wheel.writestr(name, data)
            rows.writerow(record(name, data))
        rows.writerow((f"{info}/RECORD", "", ""))
        wheel.writestr(f"{info}/RECORD", manifest.getvalue())


def assemble(source, dest):
    """Only omit development files of the listed dependencies. Keep application files."""
    def exclude(folder, names):
        path = Path(folder).relative_to(source)
        if not path.parts:
            return set()
        if path.parts[0] in {"numpy", "pandas", "sklearn", "scipy", "sympy", "networkx"}:
            return {"tests"}
        if path == Path("torch"):
            return {"test", "include"}
        if path == Path("torch/share"):
            return {"cmake"}
        if path == Path("torch/bin"):
            return {n for n in names if n.startswith("test_") or n.endswith("StoreTest")}
        return set()

    shutil.copytree(source, dest, dirs_exist_ok=True, symlinks=True, ignore=exclude)
    # Keep the installed file lists accurate after filtering and relocating scripts.
    for original in source.glob("*.dist-info/RECORD"):
        with original.open(newline="") as src, (dest / original.relative_to(source)).open("w", newline="") as out:
            writer = csv.writer(out)
            for name, digest, size in csv.reader(src):
                installed = dest / name
                if name.startswith("../../../bin/"):
                    writer.writerow(record(name, installed.read_bytes()))
                elif installed.is_file():
                    writer.writerow((name, digest, size))


if __name__ == "__main__":
    action, source, dest = sys.argv[1:]
    {"reporter": reporter, "assemble": assemble}[action](Path(source), Path(dest))
