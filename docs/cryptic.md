# Cryptic antigen discovery

## Overview

The `cryptic` workflow looks for short open reading frames (sORFs) in annotated non-coding transcripts and newly assembled tumour transcripts. To select transcripts with higher expression in the tumour, it compares RNA-seq data from the tumour and a matched normal sample. **Both samples are required.**

The workflow derives candidate peptides from the retained sORFs and checks their sequences against the canonical human proteome. Each peptide can be traced back to the sORF or sORFs that encode it.

## Requirements

The [Linux bundle](../README.md#installation) and the [Bioconda package](https://anaconda.org/bioconda/mimicneoai) include `pysam` for genomic coordinate checks. If you installed from PyPI, run `pip install 'mimicneoai[cryptic]'` in the same environment. For a source installation, run this from the repository root:

```bash
python -m pip install -e '.[cryptic]'
```

Configure executables, containers and references in [`paths.yaml`](../mimicneoai/config/paths.yaml). Check the GRCh38 reference, GENCODE annotation and reviewed canonical human proteome. The default workflow looks for the proteome FASTA at `database.common.HUMAN_PROTEOME.CANONICAL_FASTA`. See the [database guide](database-and-paths.md).

| Tool | Validated version | Role |
|---|---:|---|
| `fastp` | 0.22.0 | FASTQ quality control |
| STAR | 2.5.3a | Tumour RNA alignment and optional alignment of matched normal RNA |
| `samtools` | 1.5 | Alignment processing |
| StringTie | 3.0.1 | Novel transcript assembly |
| GffCompare | 0.12.10 | Transcript classification |
| GffRead | 0.12.7 | Transcript sequence extraction |
| Minimap2 | 2.30-r1287 | ORF/contig genomic alignment |
| BCFtools | 1.11 | RNA variant processing for annotated transcripts |
| TransDecoder | 5.5.0 | ORF discovery |
| Salmon | 1.10.0 | Transcript quantification in both samples |
| `bowtie2` | 2.4.1 | HLA-HD preprocessing |
| HLA-HD | 1.7.0 | HLA typing |
| Apptainer | 1.4.2 | Container execution |
| Trinity | 2.15.2 container or compatible native install | Novel transcript assembly |
| Native binding predictors | see `paths.yaml` | Peptide–HLA binding prediction |
| pVACtools | 4.2.1 container | Legacy pVACbind backend only |

## Input

Supply paired-end tumour and matched normal RNA-seq reads from the same patient. The workflow uses Salmon to quantify transcript expression in both samples. A separate STAR alignment of the normal reads is optional: it provides splice junction evidence and is not needed for the expression comparison.

For `-i reads`, the folder and file names must match the sample IDs:

```text
reads/
├── Tumor_1/
│   ├── Tumor_1.R1.fq.gz
│   └── Tumor_1.R2.fq.gz
└── Normal_1/
    ├── Normal_1.R1.fq.gz
    └── Normal_1.R2.fq.gz
```

## Quick start

```bash
mimicneoai cryptic -s Tumor_1 --normal Normal_1 -i reads -o results
```

If the files have different names, [supply their paths directly](cli.md#one-sample-or-pair). For multiple patients, use a [sample sheet](cli.md#multiple-samples) with one row per tumour. If you already have [HLA-HD results](../README.md#reuse-existing-hla-typing), pass them with `--hla-file` to skip HLA typing.

## Discovery options

Set `--strandedness` to match how the RNA-seq library was prepared. The three expression filters apply together: a transcript must meet the tumour minimum, the normal maximum and the minimum increase from normal to tumour. TPM means transcripts per million.

| Option | Default | What it controls |
|---|---|---|
| `--strandedness` | `reverse` | Library orientation for StringTie. Use `forward` for a forward-stranded library or `none` for an unstranded library. |
| `--trinity-mem` | `100G` | Memory available to each Trinity run. Account for concurrent runs when setting `-j`. |
| `--min-tumor-tpm` | 5 | Minimum tumour transcript expression in TPM. |
| `--max-normal-tpm` | 0.5 | Maximum expression of the same transcript in the matched normal, in TPM. |
| `--min-log2fc` | 4 | Minimum log₂ fold change in transcript expression from normal to tumour. |

HLA binding prediction is enabled by default. Add `--immunogenicity` to calculate the mean predicted probability across ten cryptic models. This requires binding prediction and the [trained models and HLA sequences](immunogenicity.md). See [prediction options](cli.md#prediction-options) for binding presets, immunogenicity models and device selection.

## Outputs

For the example above, start with `results/Cryptic/Tumor_1/08b-cryptic_core_qc/cryptic_peptide_core.tsv`. This table lists the distinct peptides retained after quality control (the **peptide Core**). If you enabled [external normal tissue checks](#external-normal-tissue-checks), use `cryptic_tumor_restricted_primary_core.tsv` in step 08c for the final list instead.

```text
results/Cryptic/Tumor_1/
├── 00-clean
├── 01-star
├── 02-known
├── 03-novel
├── 023-shared
├── 04-salmon_quant
├── 05-hla_typing
├── 06-aeSEPs
├── 07-orf_genome_annotation
├── 08-orf_filter
├── 08b-cryptic_core_qc
├── 08c-external_normal_qc  # optional
├── 09-hla_binding_pred_mimicneoai
└── 10-immunogenicity_prediction_mimicneoai  # optional
```

| Question | Where to look |
|---|---|
| Which sORFs passed the expression and genome checks? | Step 06 lists sORFs from aberrantly expressed transcripts. Step 07 records their genomic alignments and step 08 lists those retained after filtering. |
| Which sORFs encode a particular peptide? | In 08b, `cryptic_peptide_parent_map.tsv` links peptides to their source sORFs (parents). Check `cryptic_parent_core.tsv` for the retained parents. |
| What remained after external filtering? | In 08c, `cryptic_final_peptide_parent_sidecar.tsv` links final peptides to their parents. The corresponding FASTA supplies the binding step. |
| Which HLA alleles were evaluated? | Step 09, `combined/Tumor_1.merged.all_epitopes.tsv`. Each row refers to a peptide–HLA pair. |
| Where are the optional immunogenicity scores? | Step 10, `Tumor_1.immunogenicity_annotated.tsv`. |

## Advanced configuration

Copy the workflow template if you want to reuse settings or change which steps run.

```bash
cp mimicneoai/config/cryptic_configure.yaml cryptic.run.yaml
```

Edit the copy, keeping the other template fields. In this example, `human_reference_proteome_fasta` overrides the shared proteome path for this workflow.

```yaml
path:
  tmp_dir: /project/tmp
  input_dir: /project/reads
  output_dir: /project/results

args:
  threads: 30
  pool_size: 1

others:
  alignment_control: false
  cryptic_core_qc: true
  cryptic_external_normal_qc: false
  min_tpm_tumor: 5.0
  max_tpm_ctrl: 0.5
  min_log2fc: 4.0
  human_reference_proteome_fasta: /path/to/canonical_human_proteome.fasta
  allow_missing_human_reference: false
  binding_prediction_backend: mimicneoai
  binding_prediction_preset: fast
  run_immunogenicity_prediction: false

candidate_selection:
  mode: all

samples:
  - Tumor_1,Normal_1
```

Run the edited configuration:

```bash
mimicneoai cryptic \
  -c cryptic.run.yaml \
  -p mimicneoai/config/paths.yaml
```

The equivalent Python module command is:

```bash
python -m mimicneoai.pipelines.cryptic.pipeline \
  -c cryptic.run.yaml \
  -p mimicneoai/config/paths.yaml
```

### Genomic coordinates and splice junctions

The default `cryptic_core_qc_v1.0` checks transcript source and expression. Version 1.1 also checks genomic coordinates and reference translation. Splice junction checks need these coordinates, so enable version 1.1 when you turn them on.

To use STAR alignments generated in the same run, add the following settings to the corresponding sections of the YAML:

```yaml
others:
  cryptic_core_qc_policy_version: cryptic_core_qc_v1.1
  alignment_control: true

junction_qc:
  enabled: true
  auto_freeze_star_provenance: true
```

Alternatively, set `junction_qc.star_pair_inputs` to an existing table of paired STAR results. By default, each required junction needs at least two unique tumour split reads. The workflow records normal sample support separately. This check does not apply to intronless ORFs.

### External normal tissue checks

The matched normal sample provides an expression comparison for one patient. Step 08c adds a separate comparison against external reference datasets. It is off by default. To use it, enable `others.cryptic_external_normal_qc` and configure `external_normal_resources`.

Version 1.0 checks for exact peptide matches in normal smORF and HLA ligand datasets. Version 1.1 also considers strand, genomic coordinates and reading frame for well-supported alignments. Resource files must match the checksums in the configured manifest.

For binding prediction, the workflow uses the individual peptides from 08b or, if enabled, 08c (`input_mode=peptide-core`). It does not split them into shorter peptides again. With 08c enabled, the workflow verifies the final FASTA size and checksum and requires `binding_eligible=true` in the completed manifest. It will not substitute the earlier FASTA if this check fails.

Use `allow_missing_human_reference: true` only for exploratory runs without binding prediction. The native binding backend accepts the filtered peptides directly. The legacy pVACbind route expects protein sequences instead. A result marked `skipped_due_to_scale` means the workload exceeded the configured limit, not that binding was ruled out.

### Candidate selection

The default `candidate_selection.mode: all` keeps all distinct peptides that pass quality control. With `ranked_cap`, the workflow ranks the eligible source sORFs and limits the number of distinct peptides separately for HLA-I and HLA-II. Set both `max_hla_i_peptides` and `max_hla_ii_peptides` to positive integers in `candidate_selection`. When external filtering removes a peptide, the workflow considers the next ranked candidates using the same checks. A status of `deferred` or `not_selected_due_to_analysis_cap` indicates a computational limit, not a failed quality check.

### RNA variants

The optional RNA variant analysis (`rna_variant_editing_qc.enabled`) is off by default. It uses a normalised VCF and read evidence to examine sequence differences. The default workflow does not require REDIportal. When reference translation checks are active, the workflow reports RNA-dependent sequences and translation mismatches separately from the retained candidates. RNA evidence alone cannot distinguish somatic mutations from other causes of sequence differences.

## Resuming an analysis

Before reusing results, the workflow checks the recorded inputs and outputs. A complete STAR run includes the BAM file, `SJ.out.tab`, `Log.final.out` and `Log.out`. If a directory is incomplete or does not match the reads, index, sample role or alignment settings, the workflow stops rather than overwriting it. Choose a new output directory when changing references or filters.
