# Downloads and citation

For a new analysis, start with the [installation guide](../README.md#installation). To reproduce the analyses in the study, use the archived software and data on Zenodo.

| Resource | What it contains |
|---|---|
| [Python package on PyPI](https://pypi.org/project/mimicneoai/) | Install the command-line tools with `pip install mimicneoai` in a Python 3.10+ environment on Linux. |
| [Conda package on Bioconda](https://anaconda.org/bioconda/mimicneoai) | [Create a Conda environment](installation.md#install-with-conda) with MimicNeoAI and `pysam`. |
| [Linux x86_64 bundle · v0.2.0-beta](https://github.com/BioStaCs-public/MimicNeoAI/releases/tag/v0.2.0-beta) | Look for the `.tar.xz` archive and `SHA256SUMS` under **Assets**. Includes Python and CPU dependencies. |
| [Development version](../) | Source code, configuration templates, tests and examples. Choose this for development or a custom Python environment. |
| [Study software · v0.1.0](https://doi.org/10.5281/zenodo.25601656) | Archived software and the additional scripts used to reproduce the study analyses. |
| [Study data · v1.1](https://doi.org/10.5281/zenodo.22652666) | Model development datasets, trained models, microbial reference database, predicted peptide tables and molecular dynamics files. |

To run a prediction, start with the [model and HLA requirements](immunogenicity.md#runtime-assets). Third-party reference files and binding predictors may require separate downloads. See [tools and databases](database-and-paths.md).

## Citing MimicNeoAI

Cite the version of MimicNeoAI you used. Run `mimicneoai --version` to check the version number. If you worked from a development checkout, also record the Git commit from the repository root:

```bash
git rev-parse HEAD
```

If you used the software and analysis scripts archived for the study (v0.1.0), cite the Zenodo record:

> Chen, T. MimicNeoAI is an integrated framework for multi-source epitope discovery and molecular mimicry analysis. Version 0.1.0. Zenodo. [doi:10.5281/zenodo.25601656](https://doi.org/10.5281/zenodo.25601656).

Cite the [data record](https://doi.org/10.5281/zenodo.22652666) separately if you used its datasets or models.

## Licence

The source code is available under the [Apache License 2.0](../LICENSE). External tools, models and datasets retain their respective access and licensing terms.
