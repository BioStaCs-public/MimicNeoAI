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
| Microbial antigen | Tumour RNA/WGS FASTQ, optionally paired with matched normal | Matched-normal-depleted microbial peptide Core | [Microbial pipeline](mimicneoai/microbial_pipeline/README.md) |
| Cryptic antigen | Tumour RNA FASTQ, preferably with matched-normal RNA | Expression-, ORF-, mapping-, and junction-supported cryptic peptide Core | [Cryptic pipeline](mimicneoai/cryptic_pipeline/README.md) |
| Mutation-derived antigen | Matched tumour–normal WES FASTQ | Event-level mutant peptides with matched-WT controls | [Mutation-derived pipeline](mimicneoai/mutation_derived_pipeline/README.md) |
| Immunogenicity prediction | Peptide-HLA table | Source-specific immunogenicity scores and input QC | [Immunogenicity prediction](mimicneoai/immunogenicity_prediction/README.md) |
| Epitope prioritisation | Binding and immunogenicity predictions with source-specific evidence | Priority tier per peptide-HLA pair and per peptide | [Tiering](#epitope-prioritisation) |
| Molecular mimicry | Quality-controlled HLA-I candidate tables from two or more antigen sources, with optional binding results | Within-patient sequence-similar pairs and predicted mimicry candidates | [Molecular mimicry](mimicneoai/mimicry/README.md) |

The antigen workflows use HLA-I peptides of 8–11 amino acids and HLA-II peptides of 13–17 amino acids in the packaged configuration. The native binding backend is documented separately in the [binding prediction guide](mimicneoai/functions/binding_prediction/README.md).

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

PyTorch must match the host CPU or CUDA runtime. For isolated CPU and CUDA 11.8 environments, see the [immunogenicity runtime guide](mimicneoai/immunogenicity_prediction/README.md#runtime-environment).

## References and External Software

Each workflow calls established third-party tools such as `fastp`, `samtools`, HLA-HD, GATK, VEP, STAR, Salmon, NetMHCpan, NetMHCIIpan, MHCflurry, and MHCnuggets. The exact requirements differ by workflow and are listed in the corresponding pipeline README.

The optional database helper downloads the MimicNeoAI reference bundle:

```bash
mimicneoai download_database --target-dir /path/to/MimicNeoAI_database
```

Review the [database and path guide](mimicneoai/configures/Database_and_Paths.md) before running an analysis. Some external predictors, HLA pseudosequence files, reference datasets, and model payloads have their own licences or access terms and are therefore not distributed in this Git repository.

For the study models, use `--hla-source netmhc-pseudoseq` and the [HLA pseudosequence setup instructions](mimicneoai/immunogenicity_prediction/resources/hla_pseudoseq/README.md). For full-length HLA sequences, download `hla_prot.fasta` from [IPD-IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/download/) and pass `--hla-source fasta --hla-fasta /path/to/hla_prot.fasta` when training.

## Quick Start

Check `mimicneoai/configures/paths.yaml` before running a workflow. Relative paths start at the directory containing the YAML file. By default, the binding predictor directories sit alongside the MimicNeoAI repository. Executable names without a directory, such as `bcftools`, are looked up on `PATH`.

Copy a workflow configuration and replace the example paths and sample names:

```bash
cp mimicneoai/configures/microbial_configure.yaml microbial.run.yaml
cp mimicneoai/configures/cryptic_configure.yaml cryptic.run.yaml
cp mimicneoai/configures/mutation_derived_configure.yaml mutation.run.yaml
cp mimicneoai/configures/mimicry_configure.yaml mimicry.run.yaml
```

Run a workflow with its analysis configuration and the shared tool/reference configuration:

```bash
mimicneoai microbial \
  -c microbial.run.yaml \
  -p mimicneoai/configures/paths.yaml

mimicneoai cryptic \
  -c cryptic.run.yaml \
  -p mimicneoai/configures/paths.yaml

mimicneoai mutation-derived \
  -c mutation.run.yaml \
  -p mimicneoai/configures/paths.yaml

mimicneoai mimicry \
  -c mimicry.run.yaml
```

Adjust reference paths, sample pairing and resource limits for each run.

## Binding and Immunogenicity

The default `fast` preset screens peptide–HLA pairs with NetMHCpanEL 4.2 (HLA-I) or NetMHCIIpanEL 4.3 (HLA-II). Pairs with an eluted-ligand percentile rank below 10 proceed to multi-algorithm prediction. The `full` preset omits the initial screen. See the [binding prediction guide](mimicneoai/functions/binding_prediction/README.md) for the predictors and output fields.

Immunogenicity prediction is optional and disabled by default. The models were trained independently, so scores are interpreted within each antigen source. The cryptic score is the mean positive-class probability across ten models.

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

The [thresholds](mimicneoai/configures/epitope_tiering.tsv) define High, Moderate and Weak tiers. The `.peptide_hla.tsv` file retains the scoring status for each pair. The `.peptides.tsv` file reports the highest tier per peptide within each HLA class. Candidates that do not qualify for any tier, including those screened out before scoring, are reported as Subthreshold.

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
mimicneoai/
├── configures/                    # Workflow and shared path templates
├── cryptic_pipeline/              # sORF-encoded cryptic antigens
├── microbial_pipeline/            # Microbial antigens
├── mutation_derived_pipeline/     # Somatic mutation-derived antigens
├── mimicry/                        # Cross-source peptide sequence matching
├── functions/binding_prediction/  # Shared native binding backend
├── plugins/                       # Optional RNA expression quantification
├── immunogenicity_prediction/     # Runtime API, models, and benchmarks
└── example/                       # Small module-level examples
```

## Testing

Install the `cryptic` extra for tests that read indexed FASTA and BAM files. Run the following suites from the source directory:

```bash
python -m unittest discover -v mimicneoai/cryptic_pipeline/tests
python -m unittest discover -v mimicneoai/microbial_pipeline/tests
python -m unittest discover -v mimicneoai/functions/binding_prediction/tests
python -m unittest discover -v mimicneoai/functions/tests
python -m unittest discover -v mimicneoai/plugins/tests
python -m unittest discover -v mimicneoai/mimicry/tests
```

Several end-to-end stages require licensed predictors and large reference bundles, so unit tests do not replace deployment-specific smoke testing.

## Citation

If you use MimicNeoAI v0.1.0, please cite the [software on Zenodo](https://doi.org/10.5281/zenodo.25601656). See [CITATION.cff](CITATION.cff) for citation details.

## License

MimicNeoAI source code is released under the [Apache License 2.0](LICENSE). External tools, databases, pretrained models, and derived resources remain subject to their respective licences and terms of use.
