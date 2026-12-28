MimicNeoAI | Linux x86_64 | CPU

Extract the entire archive and keep the directory structure intact.
No Python installation or environment activation is needed.

  ./bin/mimicneoai --version
  ./bin/mimicneoai --help
  ./bin/mimicneoai-train-immunogenicity --help

To run from another directory, add the absolute path to this bin directory
to PATH. Do not add runtime/python/bin to your global PATH.

This bundle provides the Python runtime and CPU dependencies, not external
programs, trained models or reference databases. Copy config/paths.yaml
to your project, adjust the settings for your machine and pass -p paths.yaml.
Relative entries in the file are resolved from its own directory.

User guide: https://biostacs-public.github.io/MimicNeoAI/
Configuration: https://biostacs-public.github.io/MimicNeoAI/database-and-paths/

MimicNeoAI is licensed under Apache-2.0 (see LICENSE).
CPython: runtime/python/lib/python3.13/LICENSE.txt
Bundled Python packages retain their own licences in site-packages.
