"""MimicNeoAI."""

from pathlib import Path as _Path

__version__ = "0.2.0b0"

# Use the GitHub release label in the CLI and the portable archive name.
__version_label__ = __version__[:-2] + "-beta" if __version__.endswith("b0") else __version__

# Search the v0.1.0 entry points only after the current packages.
__path__.append(str(_Path(__file__).parent / "_compat"))
