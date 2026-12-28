"""MimicNeoAI."""

from pathlib import Path as _Path

# Search the v0.1.0 entry points only after the current packages.
__path__.append(str(_Path(__file__).parent / "_compat"))
