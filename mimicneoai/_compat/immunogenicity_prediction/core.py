"""Legacy imports of the inference implementation."""

from mimicneoai.immunogenicity import core


def __getattr__(name):
    return getattr(core, name)
