# MimicNeoAI

MimicNeoAI identifies cryptic, microbial and mutation-derived epitopes from tumour sequencing data. It combines predicted HLA binding, predicted immunogenicity and evidence specific to each antigen source to prioritise candidates for experimental testing. You can also compare peptide sequences across sources within a patient to identify potential molecular mimics.

## Install

On Linux with Python 3.10 or later, run the following in a virtual environment:

```bash
python -m pip install mimicneoai==0.2.0b0
mimicneoai --version
mimicneoai --help
```

The command reports `0.2.0-beta`, the GitHub release name for version `0.2.0b0` on PyPI.

## Choose a starting point

- **Sequencing reads:** Follow the [quick start](https://biostacs-public.github.io/MimicNeoAI/quick-start/) and configure the [external tools and reference files](https://biostacs-public.github.io/MimicNeoAI/database-and-paths/) for your workflow. For cryptic peptide discovery, add `pysam` with `python -m pip install 'mimicneoai[cryptic]==0.2.0b0'`.
- **Peptide–HLA pairs:** To score an existing table, run `python -m pip install 'mimicneoai[immunogenicity]==0.2.0b0'` and [configure the trained models and HLA sequences](https://biostacs-public.github.io/MimicNeoAI/immunogenicity/#runtime-assets). Computing peptide features also requires `Rscript` and the R package `Peptides`.

The Python package does not include third-party executables, databases or trained models. See the [command reference](https://biostacs-public.github.io/MimicNeoAI/commands/) for inputs and examples.

For the software and analysis scripts used in the paper, see the [v0.1.0 archive on Zenodo](https://doi.org/10.5281/zenodo.25601656).
