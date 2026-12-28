# Downloads and citation

Choose the version that matches your analysis. The GitHub project contains the development CLI documented on this site. The Zenodo software archive preserves the version used in the study.

| Resource | What it contains |
|---|---|
| [Development version](../) | Source code, current CLI, configuration templates, tests and examples. See [installation](../README.md#installation). |
| [Study software · v0.1.0](https://doi.org/10.5281/zenodo.25601656) | Archived software and the additional scripts used to reproduce the study analyses. |
| [Study data · v1.1](https://doi.org/10.5281/zenodo.22652666) | Model development datasets, trained models, microbial reference database, predicted peptide tables and molecular dynamics files. |

To run a prediction, start with the [model and HLA requirements](immunogenicity.md#runtime-assets). Third-party reference files and binding predictors may require separate downloads. See [tools and databases](database-and-paths.md).

## Citing MimicNeoAI

If you used the study software, cite its versioned record:

> Chen, T. MimicNeoAI is an integrated framework for multi-source epitope discovery and molecular mimicry analysis. Version 0.1.0. Zenodo. [doi:10.5281/zenodo.25601656](https://doi.org/10.5281/zenodo.25601656).

If you used a development checkout, record the Git commit as well. Run this from the repository root:

```bash
git rev-parse HEAD
```

Cite the [data record](https://doi.org/10.5281/zenodo.22652666) separately if you used its datasets or models.

## Licence

The source code is available under the [Apache License 2.0](../LICENSE). External tools, models and datasets retain their respective access and licensing terms.
