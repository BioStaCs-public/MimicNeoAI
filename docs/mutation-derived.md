# Mutation-derived antigen discovery

## Overview

The `mutation-derived` workflow compares whole-exome sequencing (WES) data from a tumour and a matched normal sample to identify somatic variants that alter protein sequences. It generates peptides spanning each alteration and predicts which of the patient's HLA alleles may bind them.

The output links each mutant peptide to its variant and transcript. Where possible, the workflow evaluates the corresponding wild-type peptide as a control. Only mutant peptides are candidates for prioritisation.

## Requirements

[Install MimicNeoAI](../README.md#installation) and configure the tools in [`paths.yaml`](../mimicneoai/config/paths.yaml). The native binding workflow still uses pVACtools to reconstruct protein sequences from annotated variants. Selecting the native binding predictors does not remove this dependency.

| Tool | Validated version | Role |
|---|---:|---|
| `fastp` | 0.22.0 | FASTQ quality control |
| `bwa` | 0.7.17 | WES alignment |
| `samtools` | 1.5 | Alignment processing and indexing |
| Java | 17 | GATK execution |
| GATK | 4.6.0.0 | MarkDuplicates, BQSR, and Mutect2 |
| BCFtools / HTSlib | 1.11+ | VCF normalisation, compression, and indexing |
| Manta / Strelka2 | deployment-specific | Somatic calling workflow |
| VarDict Java and R helpers | deployment-specific | Somatic calling workflow |
| VEP and plugins | release 110 deployment | Variant consequence annotation |
| Apptainer | See `paths.yaml` | Run the pVACtools container |
| pVACtools | 4.2.1 container | Protein source reconstruction and legacy backend |
| `bowtie2` | 2.4.1 | HLA-HD preprocessing |
| HLA-HD | 1.7.0 | HLA typing |
| Native binding predictors | see `paths.yaml` | Peptide–HLA binding prediction |

Check the [reference data](database-and-paths.md): the GRCh38 genome, known variant sites, a germline population resource, a panel of normals and the VEP cache and plugins.

## Input

Supply paired-end WES reads from both samples and a BED file listing the regions targeted by the exome capture assay. The matched normal provides a comparison for the patient's tumour. The BED file tells the variant callers which regions to examine.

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
mimicneoai mutation-derived -s Tumor_1 --normal Normal_1 -i reads \
  --bed targets.bed -o results
```

If the files have different names, [supply their paths directly](cli.md#one-sample-or-pair). For multiple patients, use a [sample sheet](cli.md#multiple-samples) with one row per tumour. If you already have [HLA-HD results](../README.md#reuse-existing-hla-typing), pass them with `--hla-file` to skip HLA typing.

## Discovery options

| Option | Default | What it controls |
|---|---|---|
| `--bed` | Required for variant calling unless `others.bed_file` is set | Path to the capture intervals for this assay. |
| `--interval-padding` | 100 | Extend each end of a capture interval by this many bases. Use `0` to keep the original boundaries. |
| `--min-allele-fraction` | 0.02 | Minimum tumour allele fraction (0.02 means 2%) for Mutect2 filtering and VarDict. This does not set a threshold for the matched normal or for Strelka2. |
| `--min-base-quality` | 20 | Minimum base quality for Mutect2, on the Phred scale. |

In the default `fast` mode, the workflow screens the mutant peptide first. If it passes, the workflow also evaluates its matched wild-type peptide against the same HLA allele, when such a control exists. Use `--binding-preset full` to omit the initial screen. The full HLA-II panel also includes NNalign. See [prediction options](cli.md#prediction-options) for binding presets, immunogenicity models and device selection.

Add `--immunogenicity` to score mutant and available wild-type peptide–HLA pairs. This requires the [trained model and HLA sequences](immunogenicity.md). The separate [priority tier assignment](../README.md#epitope-prioritisation) also needs tumour RNA expression data, which the WES workflow does not produce.

## Outputs

For the example above, start in `results/Mutation-derived/Tumor_1/07.binding_prediction_mimicneoai/`. Open `04_merged_epitopes/Tumor_1.merged.all_epitopes.tsv` to see binding predictions alongside the variant and transcript for each peptide. If you enabled immunogenicity prediction, step 08 writes `Tumor_1.immunogenicity_annotated.tsv`.

```text
results/Mutation-derived/Tumor_1/
├── 00.QC
├── 01.alignment
├── 02.markdup
├── 03.bqsr
├── 04.variants_calling
├── 05.annotation
├── 06.hlatyping
├── 07.binding_prediction_mimicneoai
└── 08.immunogenicity_prediction_mimicneoai  # optional
```

Steps 00–03 check the reads, align them, mark duplicates and recalibrate base qualities. Step 04 reconciles calls from Mutect2, Strelka2 and VarDict. Step 05 annotates variants with VEP and filters transcript mismatches. Step 06 provides the HLA types used for prediction.

### Trace a peptide back to its variant

Within step 07, use these files to follow a variant from protein reconstruction to binding prediction:

| Directory | What to look for |
|---|---|
| `01_pvactools_sources/` | `*.protein.flank25.wt_mt.fasta` contains mutant (MT) and wild-type (WT) protein sequences around the variant. `*.source_inputs.manifest.json` records the inputs. |
| `02_epitope_tasks/` | `epitope_windows.tsv` lists peptides spanning each mutation and the availability of WT controls. Use `prediction_peptides.tsv` from this directory for priority tier assignment. Check `event_qc.tsv` and `excluded_or_failed_events.tsv` if an expected variant is missing. |
| `03_binding_predictions/` | Results from the individual binding predictors. |
| `04_merged_epitopes/` | The merged peptide–HLA table used for immunogenicity prediction. |

A `no_window` entry means that the variant could not produce a mutation-spanning peptide of an eligible length (8–11 amino acids for HLA-I or 13–17 for HLA-II). It is not a negative binding prediction.

A frameshift changes the reading frame, so a WT peptide at the same position is not a suitable matched control. For these events, the workflow records the original protein sequence in `02_epitope_tasks/wt_context_controls.tsv` instead of scheduling a matched WT binding prediction.

## Advanced configuration

Copy the workflow template if you want to reuse settings or change which steps run.

```bash
cp mimicneoai/config/mutation_derived_configure.yaml mutation.run.yaml
```

Edit the copy, keeping the other template fields. Set `others.bed_file` to the BED for your assay so you can omit `--bed` on subsequent runs.

```yaml
path:
  tmp_dir: /project/tmp
  input_dir: /project/reads
  output_dir: /project/results

args:
  thread: 30
  pool_size: 1
  mem: 128G

others:
  tumor_with_matched_normal: true
  bed_file: /path/to/exome_targets.bed
  binding_prediction_backend: mimicneoai
  binding_prediction_preset: fast
  binding_prediction_start_from: source_prep
  run_immunogenicity_prediction: false

samples:
  - Tumor_1,Normal_1
```

Run the edited configuration:

```bash
mimicneoai mutation-derived \
  -c mutation.run.yaml \
  -p mimicneoai/config/paths.yaml
```

The equivalent Python module command is:

```bash
python -m mimicneoai.pipelines.mutation.pipeline \
  -c mutation.run.yaml \
  -p mimicneoai/config/paths.yaml
```

`args.thread` and `args.mem` apply to each pair. With `args.pool_size` greater than one, allow enough CPU and memory for the pairs that run concurrently. To reproduce an older analysis that used the pVACtools binding backend, explicitly select `others.binding_prediction_backend: pvactools`.

## Resuming an analysis

The workflow checks recorded inputs, settings and outputs before reusing them. Use a new output directory if the VCF, transcript annotation, reference data or binding settings have changed.

If step 07 has already reconstructed the proteins and generated the peptide windows, you can reuse those tasks for binding prediction. First check that `02_epitope_tasks/` and its manifest correspond to the intended VCF and the same variant records. Then set:

```yaml
others:
  binding_prediction_start_from: epitope_tasks
```

This changes where the binding step starts. It does not rebuild missing variant records or disable earlier steps in the workflow.
