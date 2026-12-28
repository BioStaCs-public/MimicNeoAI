# MimicNeoAI

[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE) [![Python](https://img.shields.io/badge/Python-%3E%3D3.10-3776AB.svg)](pyproject.toml) [![Development status](https://img.shields.io/badge/status-research%20beta-orange.svg)](#project-status)

MimicNeoAI is a unified computational framework for multi-source epitope discovery and molecular mimicry analysis. It integrates the discovery of mutation-derived, microbial and cryptic epitopes from whole-exome and whole-transcriptome sequencing with source-specific immunogenicity modelling and prioritisation.

By integrating complementary antigen sources, MimicNeoAI broadens the repertoire of potential immunotherapy targets beyond tumour mutations. It also enables systematic comparison of peptide sequences across antigen sources to identify potential molecular mimics within individual patients.

## Project Status

This repository contains the latest MimicNeoAI source code, configuration templates, examples and tests.

For the version used in the study (v0.1.0) and the accompanying analysis scripts, see the [Zenodo software archive](https://doi.org/10.5281/zenodo.25601656). The [study data and trained models](https://doi.org/10.5281/zenodo.22652666) are distributed separately.

## Workflows

| Workflow | Primary input | Main output | Documentation |
|---|---|---|---|
| Microbial antigen | Tumour RNA/WGS FASTQ, optionally paired with matched normal | Matched-normal-depleted microbial peptide Core | [Microbial pipeline](docs/microbial.md) |
| Cryptic antigen | Matched tumour and normal RNA FASTQs | Expression-, ORF-, mapping-, and junction-supported cryptic peptide Core | [Cryptic pipeline](docs/cryptic.md) |
| Mutation-derived antigen | Matched tumour–normal WES FASTQ | Event-level mutant peptides with matched-WT controls | [Mutation-derived pipeline](docs/mutation-derived.md) |
| Immunogenicity prediction | Peptide-HLA table | Source-specific immunogenicity scores and input QC | [Immunogenicity prediction](docs/immunogenicity.md) |
| Epitope prioritisation | Binding and immunogenicity predictions with source-specific evidence | Priority tier per peptide-HLA pair and per peptide | [Tiering](#epitope-prioritisation) |
| Molecular mimicry | Quality-controlled HLA-I candidate tables from two or more antigen sources, with optional binding results | Within-patient sequence-similar pairs and predicted mimicry candidates | [Molecular mimicry](docs/mimicry.md) |

The antigen workflows use HLA-I peptides of 8–11 amino acids and HLA-II peptides of 13–17 amino acids in the packaged configuration. The native binding backend is documented separately in the [binding prediction guide](docs/binding.md).

Molecular mimicry analysis is restricted to HLA-I candidates of 8–11 amino acids. A sequence-similar pair is classified as a predicted mimicry candidate only when both peptides are predicted to bind the same HLA-I allele carried by the patient.

## Installation

MimicNeoAI requires Linux and Python 3.10 or later. The sequencing workflows also require command-line tools and reference databases not installed by `pip`.

For the archived version, extract the source archive and open the directory containing `pyproject.toml`. To work with the development version instead, clone the [GitHub repository](https://github.com/BioStaCs-public/MimicNeoAI).

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .

mimicneoai --help
```

Install the extras needed for cryptic coordinate checks and immunogenicity prediction:

```bash
python -m pip install -e '.[cryptic,immunogenicity]'
```

PyTorch must match the host CPU or CUDA runtime. For isolated CPU and CUDA 11.8 environments, see the [immunogenicity runtime guide](docs/immunogenicity.md#runtime-environment).

## References and External Software

Each workflow calls established third-party tools such as `fastp`, `samtools`, HLA-HD, GATK, VEP, STAR, Salmon, NetMHCpan, NetMHCIIpan, MHCflurry, and MHCnuggets. The [workflow guides](#workflows) list the tools required for each analysis.

The optional database helper downloads the MimicNeoAI reference bundle:

```bash
mimicneoai download_database --target-dir /path/to/MimicNeoAI_database
```

Review the [database and path guide](docs/database-and-paths.md) before running an analysis. Some external predictors, HLA pseudosequence files, reference datasets, and model payloads have their own licences or access terms and are therefore not distributed in this Git repository.

For the study models, use `--hla-source netmhc-pseudoseq` and the [HLA pseudosequence setup instructions](mimicneoai/immunogenicity/resources/hla_pseudoseq/README.md). For full-length HLA sequences, download `hla_prot.fasta` from [IPD-IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/download/) and pass `--hla-source fasta --hla-fasta /path/to/hla_prot.fasta` when training.

## Quick Start

Check `mimicneoai/config/paths.yaml` before running a workflow. Relative paths start at the directory containing the YAML file. By default, the binding predictor directories sit alongside the MimicNeoAI repository. Executable names without a directory, such as `bcftools`, are looked up on `PATH`.

### Run from FASTQ files

Once the tools and references are configured, the three discovery workflows can take paired-end FASTQ files directly. The original filenames do not need to match the sample ID.

The `cryptic` and `mutation-derived` commands require a matched normal for each tumour. Only `microbial` accepts a tumour without a matched normal. Run `mimicneoai <command> --help` for workflow-specific options and examples.

```bash
mimicneoai microbial -s T1 -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz -o results -t 16

mimicneoai mutation-derived \
  -s T1 -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz \
  --normal N1 --normal-r1 N1_R1.fastq.gz --normal-r2 N1_R2.fastq.gz \
  --bed targets.bed -o results -t 16

mimicneoai cryptic --sample-sheet pairs.tsv -o results -t 16 -j 3
```

Use `-t` for threads per sample and `-j` for concurrent samples or pairs. To reuse an existing directory layout, replace the FASTQ arguments with `-i reads`, keeping the sample IDs. See [Sample input and configuration](docs/cli.md) for the TSV format and how to override a workflow YAML.

### Run from a workflow YAML

To customise individual stages or reuse an existing workflow, copy a configuration and replace the example paths and sample names:

```bash
cp mimicneoai/config/microbial_configure.yaml microbial.run.yaml
cp mimicneoai/config/cryptic_configure.yaml cryptic.run.yaml
cp mimicneoai/config/mutation_derived_configure.yaml mutation.run.yaml
cp mimicneoai/config/mimicry_configure.yaml mimicry.run.yaml
```

Run a workflow with its analysis configuration and the shared tool/reference configuration:

```bash
mimicneoai microbial \
  -c microbial.run.yaml \
  -p mimicneoai/config/paths.yaml

mimicneoai cryptic \
  -c cryptic.run.yaml \
  -p mimicneoai/config/paths.yaml

mimicneoai mutation-derived \
  -c mutation.run.yaml \
  -p mimicneoai/config/paths.yaml

mimicneoai mimicry \
  -c mimicry.run.yaml
```

Command-line options override the corresponding YAML settings for that run only. For example, `mimicneoai microbial -c microbial.run.yaml -t 16 -j 2` keeps the samples in the YAML and changes the thread and job counts.

### Reuse existing HLA typing

The microbial, cryptic and mutation-derived workflows accept the same HLA-HD final result file. For a single sample or tumour–normal pair, pass the file directly. For multiple samples, use `{sample}` in the path. For example, the pair `T1,N1` uses `typing/T1_final.result.txt`.

```bash
mimicneoai microbial -c microbial.run.yaml --hla-file typing/T1_final.result.txt
mimicneoai cryptic -c cryptic.run.yaml --hla-file 'typing/{sample}_final.result.txt'
```

Alternatively, set `path.hla_file` in the workflow YAML, relative to that file. The command-line option takes precedence and resolves relative paths from the current directory. Each workflow checks the supplied files, copies them into its usual output layout and skips HLA-HD. An existing result with different contents stops the run. Without either option, the original typing switch applies.

## Binding and Immunogenicity

The default `fast` preset screens peptide–HLA pairs with NetMHCpanEL 4.2 (HLA-I) or NetMHCIIpanEL 4.3 (HLA-II). Pairs with an eluted-ligand percentile rank below 10 proceed to multi-algorithm prediction. The `full` preset omits the initial screen. See the [binding prediction guide](docs/binding.md) for the predictors and output fields.

Add `--immunogenicity` to score candidates after binding prediction. This step is off by default. The models were trained independently, so scores are interpreted within each antigen source. The cryptic score is the mean positive-class probability across ten models. See [prediction options](docs/cli.md#prediction-options) for model, device and worker settings.

## Epitope prioritisation

Run `mimicneoai tiering` on one sample and antigen source at a time. Use the merged binding table in its original row order and the matching annotated immunogenicity output. For example:

```bash
mimicneoai tiering -s SAMPLE --antigen-class cryptic \
  --binding SAMPLE.merged.all_epitopes.tsv \
  --annotated SAMPLE.immunogenicity_annotated.tsv \
  --sidecar cryptic_final_peptide_parent_sidecar.tsv -o tiers
```

For `microbial`, replace `--sidecar` with `--ranked microbial_ranked_source.tsv`, `--selection microbial_peptide_selection_evidence.tsv` and `--pathseq` followed by the PathSeq scores file. The cohort analysis used PathSeq abundance. For the separate TCR repertoire analysis (Fig. 6), use `--fragment-support` instead of `--pathseq FILE` and add `--classical-hla-i-only`. This uses tumour fragment counts per million and restricts class I predictions to HLA-A, -B and -C.

For `mutation-derived`, use `--candidate-peptides prediction_peptides.tsv` and `--expression SAMPLE.genes.results` (tumour RSEM output). If you do not have this file, see [RNA expression quantification](#rna-expression-quantification). Only mutant peptides are prioritised.

The [thresholds](mimicneoai/config/epitope_tiering.tsv) define High, Moderate and Weak tiers. The `.peptide_hla.tsv` file retains the scoring status for each pair. The `.peptides.tsv` file reports the highest tier per peptide within each HLA class. Candidates that do not qualify for any tier, including those screened out before scoring, are reported as Subthreshold.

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
    ├── pipelines/        # Microbial, cryptic and mutation-derived workflows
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

The command names and YAML fields are unchanged. Templates now live in `mimicneoai/config/` and the prediction examples in `examples/immunogenicity/`. If you already have model weights or HLA resources under `mimicneoai/immunogenicity_prediction/`, link or copy `models/default/` and `resources/hla_pseudoseq/local/` to the same locations under `mimicneoai/immunogenicity/`. Keep the original files if your own YAML files still refer to them.

## Testing

Run the test suite from the repository root with pytest and the `cryptic` and `immunogenicity` extras:

```bash
python -m pytest tests
```

Several end-to-end stages require licensed predictors and large reference bundles, so unit tests do not replace deployment-specific smoke testing.

## Citation

If you use MimicNeoAI v0.1.0, please cite the [software on Zenodo](https://doi.org/10.5281/zenodo.25601656). See [CITATION.cff](CITATION.cff) for citation details.

## License

MimicNeoAI source code is released under the [Apache License 2.0](LICENSE). External tools, databases, pretrained models, and derived resources remain subject to their respective licences and terms of use.
