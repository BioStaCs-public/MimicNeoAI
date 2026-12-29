# <img src="docs/assets/mark.svg" width="36" height="36" align="top" alt=""> MimicNeoAI

[![PyPI version](https://img.shields.io/pypi/v/mimicneoai?label=PyPI&color=0061c8)](https://pypi.org/project/mimicneoai/) [![Bioconda version](https://img.shields.io/conda/v/bioconda/mimicneoai?label=Bioconda&color=0061c8)](https://anaconda.org/bioconda/mimicneoai) [![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE) [![Python](https://img.shields.io/badge/Python-%3E%3D3.10-3776AB.svg)](pyproject.toml) [![Development status](https://img.shields.io/badge/status-research%20beta-orange.svg)](#project-status) [![User guide](https://img.shields.io/badge/docs-user%20guide-0061c8.svg)](https://biostacs-public.github.io/MimicNeoAI/) [![GitHub stars for BioStaCs-public/MimicNeoAI](https://img.shields.io/github/stars/BioStaCs-public/MimicNeoAI?style=flat&logo=github&label=stars)](https://github.com/BioStaCs-public/MimicNeoAI/stargazers) [![Software DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25601656-1682b6.svg)](https://doi.org/10.5281/zenodo.25601656)

MimicNeoAI identifies candidate epitopes from tumour sequencing data. It searches for peptides derived from short open reading frames in non-coding or newly assembled transcripts, microbial proteins and somatic mutations. You can predict HLA binding, score immunogenicity with a model trained for each source and prioritise candidates for further study.

To look for potential molecular mimicry, MimicNeoAI compares peptide sequences across antigen sources within the same patient.

## Project Status

This beta is intended for research and evaluation. Please [report any problems](https://github.com/BioStaCs-public/MimicNeoAI/issues) with installation, compatibility or workflow execution.

Install with [pip](#install-with-pip) or [Conda](#install-with-conda), download the [Linux bundle](https://github.com/BioStaCs-public/MimicNeoAI/releases/tag/v0.2.0-beta) or [install from source](#install-from-source). The [user guide](https://biostacs-public.github.io/MimicNeoAI/) covers each workflow and its command-line options.

This guide describes the current GitHub version. For the software used in the study (v0.1.0) and the accompanying analysis scripts, see the [Zenodo software archive](https://doi.org/10.5281/zenodo.25601656). The [study data and trained models](https://doi.org/10.5281/zenodo.22652666) are available separately.

## Workflows

Choose a discovery workflow based on the samples you have. You can run each workflow independently.

| Command | What you need | What you get |
|---|---|---|
| [`cryptic`](docs/cryptic.md) | Tumour and matched normal RNA-seq | Candidate peptides from short open reading frames in transcripts with higher expression in the tumour. |
| [`microbial`](docs/microbial.md) | Tumour RNA-seq or whole-genome sequencing, optionally with a matched normal | Candidate peptides from microbial protein matches. With a matched normal, the workflow excludes peptides found in both samples. |
| [`mutation-derived`](docs/mutation-derived.md) | Tumour and matched normal whole-exome sequencing plus a capture BED file | Peptides spanning somatic mutations, linked to the variant and a wild-type control where available. |

The default workflows assess HLA binding for peptides of 8–11 amino acids (HLA-I) and 13–17 amino acids (HLA-II). What you do next depends on your question:

- **Which candidates are predicted to elicit a T-cell response?** Add `--immunogenicity` to a discovery run. If you already have a peptide–HLA table, use [`immunogenicity-prediction`](docs/immunogenicity.md#command-line-use) without reprocessing sequencing reads.
- **Which candidates should I test first?** [`tiering`](#epitope-prioritisation) combines binding and immunogenicity predictions with evidence specific to the antigen source. Check the additional inputs before starting a discovery run.
- **Do peptides from different sources resemble one another?** [`mimicry`](docs/mimicry.md) compares HLA-I candidates of 8–11 amino acids across two or more sources. A sequence-similar pair qualifies as a predicted mimicry candidate only if both peptides are predicted to bind the same HLA-I allele carried by the patient.

## Installation

### Install with pip

On Linux with Python 3.10 or later, activate a virtual environment and install MimicNeoAI from [PyPI](https://pypi.org/project/mimicneoai/):

```bash
pip install mimicneoai
mimicneoai --version
```

For GitHub release `v0.2.0-beta`, use `pip install mimicneoai==0.2.0b0`.

The `cryptic` extra installs pysam for [genomic coordinate checks](docs/cryptic.md#requirements). The `immunogenicity` extra installs PyTorch and scikit-learn for [immunogenicity prediction](docs/immunogenicity.md#runtime-environment). To install both:

```bash
pip install 'mimicneoai[cryptic,immunogenicity]'
```

To predict immunogenicity, you also need R, the R package `Peptides`, trained models and HLA sequences.

### Install with Conda

Create a new environment with MimicNeoAI from [Bioconda](https://anaconda.org/bioconda/mimicneoai), then activate it and check the installed version:

```bash
conda create -n mimicneoai \
  -c conda-forge -c bioconda \
  --strict-channel-priority \
  --override-channels \
  python=3.11 mimicneoai
conda activate mimicneoai
mimicneoai --version
```

For GitHub release `v0.2.0-beta`, use `python=3.11 mimicneoai=0.2.0b0` on the last line of `conda create`.

Bioconda includes `pysam`. For [immunogenicity prediction](docs/immunogenicity.md#runtime-environment), you also need PyTorch, scikit-learn, R, the R package `Peptides`, trained models and HLA sequences.

### Linux x86_64 · CPU

The portable bundle includes Python, CPU-only PyTorch and the Python dependencies for all three workflows. You do not need Conda, a separate Python installation or administrator privileges.

Under **Assets** on the [v0.2.0-beta release page](https://github.com/BioStaCs-public/MimicNeoAI/releases/tag/v0.2.0-beta), download `mimicneoai-0.2.0-beta-linux-x86_64.tar.xz` (157 MiB) and `SHA256SUMS` to the same directory.

From the download directory, check the archive, extract it and add the commands to your current shell:

```bash
sha256sum --ignore-missing -c SHA256SUMS
tar -xJf mimicneoai-0.2.0-beta-linux-x86_64.tar.xz
export PATH="$PWD/mimicneoai-0.2.0-beta-linux-x86_64/bin:$PATH"
mimicneoai --version
mimicneoai cryptic --help
```

The checksum should report `OK` and the version should read `mimicneoai 0.2.0-beta`. Keep the extracted directory intact. To use the commands in future sessions, add its absolute `bin` path to your shell profile.

The CPU bundle was tested on Ubuntu 22.04 and 24.04, Debian 12 and Rocky Linux 8 and 9.

### Install from source

Choose this option to work with the latest code or use your own Python environment. On Linux with Python 3.10 or later, [download the source ZIP](https://github.com/BioStaCs-public/MimicNeoAI/archive/refs/heads/main.zip) and extract it, or clone the repository:

```bash
git clone https://github.com/BioStaCs-public/MimicNeoAI.git
cd MimicNeoAI
```

In the directory containing `pyproject.toml`, run:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .

mimicneoai --version
mimicneoai --help
```

For cryptic coordinate checks and immunogenicity prediction, install the corresponding Python extras:

```bash
python -m pip install -e '.[cryptic,immunogenicity]'
```

The base installation includes help for all commands. To train models, install the training dependencies with `python -m pip install -e '.[train]'`.

PyTorch must match the host CPU or CUDA runtime. For isolated CPU and CUDA 11.8 environments, see the [immunogenicity runtime guide](docs/immunogenicity.md#runtime-environment).

### Before your first analysis

Each installation method provides the command-line tools. External programs, reference databases and trained models are separate downloads.

- **Starting from sequencing reads?** Check the requirements for [cryptic](docs/cryptic.md#requirements), [microbial](docs/microbial.md#requirements) or [mutation-derived](docs/mutation-derived.md#requirements) discovery. [Copy the `paths.yaml` template and set the paths](docs/database-and-paths.md) for your tools and references, then follow the [quick start](#quick-start).
- **Starting from a peptide–HLA table?** You can skip read processing. Set up the [trained models and HLA pseudosequences](docs/immunogenicity.md#runtime-assets) and run [immunogenicity prediction](docs/immunogenicity.md#command-line-use).

## Quick Start

These examples assume that MimicNeoAI is [installed](#installation) and that you have [configured your tools and references](docs/database-and-paths.md) in `paths.yaml` in the current directory. If you saved it elsewhere, change the path after `-p`.

### Run from FASTQ files

Choose **one** of the examples below and replace the example paths with your files. `-1` and `-2` are the paired-end reads from the same sample. A matched normal is a separate sample with its own two files. When you supply paths directly, the filenames do not need to match the sample ID.

**Cryptic discovery from matched RNA-seq samples.** The workflow compares expression in tumour `T1` and normal `N1`.

```bash
mimicneoai cryptic \
  -s T1 -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz \
  --normal N1 --normal-r1 N1_R1.fastq.gz --normal-r2 N1_R2.fastq.gz \
  -p paths.yaml -o results -t 16
```

**Microbial discovery from tumour RNA alone.** No matched normal is available in this example, so the results have not been filtered against normal tissue from this patient.

```bash
mimicneoai microbial -s T1 -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz -p paths.yaml -o results -t 16
```

**Mutation-derived discovery from matched exomes.** Supply the BED file for the regions targeted by the capture assay.

```bash
mimicneoai mutation-derived \
  -s T1 -1 T1_WES_R1.fastq.gz -2 T1_WES_R2.fastq.gz \
  --normal N1 --normal-r1 N1_WES_R1.fastq.gz --normal-r2 N1_WES_R2.fastq.gz \
  --bed targets.bed -p paths.yaml -o results -t 16
```

For these examples, look under [`results/Cryptic/T1/`](docs/cryptic.md#outputs), [`results/Microbial/T1/`](docs/microbial.md#outputs) or [`results/Mutation-derived/T1/`](docs/mutation-derived.md#outputs). The linked guides identify the candidate tables and prediction files. To see the options for any workflow, append `--help` to the command name, for example `mimicneoai cryptic --help`.

If you already group reads in [directories named after sample IDs](docs/cli.md#one-sample-or-pair), use `-i reads` instead of individual FASTQ paths. For several patients, create a [sample sheet](docs/cli.md#multiple-samples). The following example runs up to three tumour–normal pairs at once, with 16 threads per job:

```bash
mimicneoai cryptic --sample-sheet samples.tsv -p paths.yaml -o results -t 16 -j 3
```

### Reuse existing HLA typing

If you have an HLA-HD final result file for the patient, supply it with `--hla-file`. The workflow checks the file, copies it into the usual result directory and skips HLA-HD. For multiple patients, use `{sample}` in the path. For example, the pair `T1,N1` uses `typing/T1_final.result.txt`.

```bash
mimicneoai cryptic --sample-sheet samples.tsv -p paths.yaml -o results \
  --hla-file 'typing/{sample}_final.result.txt'
```

An existing result with different contents stops the run. Without a supplied file, the workflow uses its HLA typing settings.

## Binding and Immunogenicity

The default `fast` preset uses NetMHCpanEL 4.2 (HLA-I) or NetMHCIIpanEL 4.3 (HLA-II) to screen peptide–HLA pairs. Only pairs with an eluted-ligand percentile rank below 10 proceed to the panel of predictors. This reduces the number of predictions required. Choose `--binding-preset full` to run the full panel without the initial screen. See the [binding guide](docs/binding.md) for the predictors in each panel.

Add `--immunogenicity` to score eligible pairs after binding prediction. Scoring is off by default. Compare scores within each antigen source because the models were trained independently. The cryptic score is the mean predicted probability across ten models. See [prediction options](docs/cli.md#prediction-options) for model, device and worker settings.

## Epitope prioritisation

`mimicneoai tiering` is a separate command. Run it for one tumour and one antigen source at a time. It uses the merged binding table in its original row order, the matching annotated immunogenicity table and the source-specific evidence below.

| Source | Additional evidence needed before you run `tiering` |
|---|---|
| [Cryptic](docs/cryptic.md#external-normal-tissue-checks) | Step 08c writes `cryptic_final_peptide_parent_sidecar.tsv`, which links peptides to their source transcripts and expression measurements. This step is off by default. Supply the table with `--sidecar`. |
| [Microbial](docs/microbial.md#paired-filtering-and-candidate-selection) | Paired analysis with `candidate_selection.mode: ranked_cap` writes `microbial_ranked_source.tsv` and `microbial_peptide_selection_evidence.tsv` in step 06b. Supply these with `--ranked` and `--selection`, plus the PathSeq scores file with `--pathseq`. |
| [Mutation-derived](docs/mutation-derived.md#outputs) | Use `--candidate-peptides` for `02_epitope_tasks/prediction_peptides.tsv` and `--expression` for the tumour RSEM `genes.results` file. If you have tumour RNA-seq reads but no expression table, see [RNA expression quantification](#rna-expression-quantification). |

For example, after a cryptic run with external normal tissue checks and immunogenicity prediction enabled, run the following from the tumour's result directory:

```bash
mimicneoai tiering -s T1 --antigen-class cryptic \
  --binding 09-hla_binding_pred_mimicneoai/combined/T1.merged.all_epitopes.tsv \
  --annotated 10-immunogenicity_prediction_mimicneoai/T1.immunogenicity_annotated.tsv \
  --sidecar 08c-external_normal_qc/cryptic_final_peptide_parent_sidecar.tsv -o tiers
```

Open `tiers/T1.cryptic.peptides.tsv` for the highest tier assigned to each peptide within each HLA class. To examine the evidence for individual peptide–HLA pairs, use `tiers/T1.cryptic.peptide_hla.tsv`. The [thresholds](mimicneoai/config/epitope_tiering.tsv) define High, Moderate and Weak tiers. Subthreshold includes candidates that did not meet the criteria and those screened out before scoring.

For the microbial cohort analysis in the study, abundance came from PathSeq. To reproduce the separate TCR repertoire analysis (Fig. 6), replace `--pathseq FILE` with `--fragment-support` and add `--classical-hla-i-only`. This uses tumour fragment counts per million and restricts class I predictions to HLA-A, -B and -C.

## Advanced configuration

### Run from a workflow YAML

Use `-c` for samples and analysis settings and `-p` for shared tool and reference paths. Copy the template for your workflow, then replace the example sample IDs and paths. For example:

```bash
cp mimicneoai/config/cryptic_configure.yaml cryptic.run.yaml
```

After editing the copy, run:

```bash
mimicneoai cryptic -c cryptic.run.yaml -p mimicneoai/config/paths.yaml -t 16 -j 2
```

This keeps the samples in the YAML and overrides the thread and job counts for this run only. Supplying `-s` or `--sample-sheet` replaces the sample list. For HLA-HD results, `--hla-file` overrides `path.hla_file` in the workflow YAML. See [configuration and path resolution](docs/cli.md#configuration).

Other templates: [microbial](mimicneoai/config/microbial_configure.yaml), [mutation-derived](mimicneoai/config/mutation_derived_configure.yaml) and [molecular mimicry](mimicneoai/config/mimicry_configure.yaml).

### HLA sequences for model training

The study models use NetMHC pseudosequences (`--hla-source netmhc-pseudoseq`). If you are training a model with full-length HLA sequences instead, obtain `hla_prot.fasta` from [IPD-IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/download/) and pass `--hla-source fasta --hla-fasta /path/to/hla_prot.fasta` to the training command.

## Optional modules

### RNA expression quantification

`mimicneoai rsem` runs independently of the antigen workflows. It processes paired-end tumour RNA-seq reads with fastp, aligns them with STAR and uses the transcriptome alignments to quantify expression with RSEM.

Use matching STAR and RSEM indices built from the same genome and annotation. Supply the RSEM reference prefix without a file extension. If the STAR index is in the same directory, omit `--genome-dir`.

```bash
mimicneoai rsem -s SAMPLE -1 SAMPLE.R1.fq.gz -2 SAMPLE.R2.fq.gz \
  --genome-dir ref/star --reference ref/rsem/human \
  --strandedness reverse -p 4 -o expression
```

The command requires `fastp`, `STAR`, `zcat` and `rsem-calculate-expression` on `PATH`. Use reference and output paths without spaces. Set `--strandedness` to `reverse` (default), `forward` or `none` (unstranded). Pass the gene-level results to mutation-derived tiering with `--expression expression/SAMPLE/SAMPLE.genes.results`. The command will not overwrite an existing sample directory.

## Repository Layout

```text
MimicNeoAI/
├── docs/                 # Workflow and reference guides
├── examples/             # Sample inputs and configurations
├── tests/                # Tests and fixtures
├── scripts/              # Environment setup
└── mimicneoai/
    ├── cli/              # Command dispatch
    ├── config/           # YAML templates and priority thresholds
    ├── core/             # Execution, logging and parallel processing
    ├── pipelines/        # Cryptic, microbial and mutation-derived workflows
    ├── preprocessing/    # Read preprocessing
    ├── hla/              # HLA typing
    ├── binding/          # HLA-binding prediction
    ├── immunogenicity/   # Inference, training and benchmarks
    ├── prioritization/   # Candidate tier assignment
    ├── mimicry/          # Cross-source sequence matching
    ├── resources/        # Reference data utilities
    └── plugins/          # Optional tools, including RSEM
```

### Updating an existing checkout

Existing command names and YAML fields are unchanged. The cryptic workflow now requires a matched normal for every tumour, including runs from older YAML files. Templates now live in `mimicneoai/config/` and the prediction examples in `examples/immunogenicity/`. If you already have model weights or HLA resources under `mimicneoai/immunogenicity_prediction/`, link or copy `models/default/` and `resources/hla_pseudoseq/local/` to the same locations under `mimicneoai/immunogenicity/`. Keep the original files if your own YAML files still refer to them.

## Testing

Run the test suite from the repository root with pytest and the `cryptic` and `immunogenicity` extras:

```bash
python -m pytest tests
```

Several end-to-end stages require licensed predictors and large reference bundles, so unit tests do not replace deployment-specific smoke testing.

### Preview documentation locally

From the repository root, use a separate Python environment for the documentation. Building the site does not require the analysis software or reference datasets.

```bash
python -m pip install zensical==0.1.8
python scripts/build_docs.py
python -m http.server 8000 --bind 127.0.0.1 --directory build
```

Open [the local preview](http://127.0.0.1:8000/MimicNeoAI/). Edit the Markdown files in `docs/` or the corresponding README sections, then rebuild to see changes. The command reference is generated from the discovery CLI.

## Citation

If you use MimicNeoAI v0.1.0, please cite the [software on Zenodo](https://doi.org/10.5281/zenodo.25601656). See [CITATION.cff](CITATION.cff) for citation details.

## License

MimicNeoAI source code is released under the [Apache License 2.0](LICENSE). External tools, databases, pretrained models, and derived resources remain subject to their respective licences and terms of use.
