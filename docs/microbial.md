# Microbial antigen discovery

## Overview

The `microbial` workflow searches tumour sequencing reads for matches to microbial proteins and derives candidate peptides for HLA binding prediction. You can analyse a tumour alone or with a matched normal sample.

**What changes when you provide a matched normal?** The workflow removes a tumour peptide if the same sequence is found in the normal sample, even if the two matches have different protein accessions or taxonomic assignments. A tumour-only run cannot make this comparison.

## Requirements

[Install MimicNeoAI](../README.md#installation) and configure the tools you will use in [`paths.yaml`](../mimicneoai/config/paths.yaml). Choose one protein search engine, BLASTX or DIAMOND, and configure its database. The default workflow uses BLASTX.

| Tool | Validated version | Role |
|---|---:|---|
| `fastp` | 0.22.0 | FASTQ quality control |
| `bwa` | 0.7.17 | Host and vector alignment |
| `samtools` | 1.5 | Alignment processing |
| Java | 17 | GATK execution |
| GATK | 4.6.0.0 | PathSeq profiling |
| BLASTX | 2.15.0+ | Protein-fragment search option |
| DIAMOND | deployment-specific | Alternative to BLASTX for protein searches |
| `bowtie2` | 2.4.1 | HLA-HD preprocessing |
| HLA-HD | 1.7.0 | HLA typing |
| Native binding predictors | see `paths.yaml` | Peptide–HLA binding prediction |
| Apptainer and pVACtools | 1.4.2 / 4.2.1 | Legacy pVACbind backend only |

Check the [microbial reference files](database-and-paths.md), including the PathSeq resources and the catalogue linking proteins to taxa. Paired analysis also uses a list of contaminant taxa to filter protein matches.

## Input

Supply paired-end FASTQ files from tumour RNA-seq or whole-genome sequencing. For a paired analysis, supply the corresponding normal reads from the same patient. The examples below use `Tumor_1` and `Normal_1` as sample IDs.

If you use `-i reads`, organise the files as follows. For tumour-only analysis, only the `Tumor_1` folder is needed.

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

With a matched normal, run:

```bash
mimicneoai microbial -s Tumor_1 --normal Normal_1 -i reads -o results
```

If you have only tumour reads, you can pass the two FASTQ files directly:

```bash
mimicneoai microbial -s Tumor_1 -1 tumour_R1.fastq.gz -2 tumour_R2.fastq.gz -o tumour_only
```

For multiple patients, use a [sample sheet](cli.md#multiple-samples) with one row per tumour. If you already have [HLA-HD results](../README.md#reuse-existing-hla-typing), pass them with `--hla-file` to skip HLA typing. Run paired and tumour-only analyses separately.

## Discovery options

By default, a protein match must meet all three alignment thresholds below. The workflow also excludes matches with missing coverage or non-standard amino acids.

| Option | Default | What it controls |
|---|---|---|
| `--search-engine` | `blastx` | Use `diamond` if you have configured DIAMOND and its database instead. |
| `--remove-mouse-host` | Off | Filter reads against the mouse reference (MM10) in addition to the human references. Use `--no-remove-mouse-host` to override a YAML setting. |
| `--min-identity` | 100 | Minimum percentage of identical amino acids in the alignment. |
| `--min-query-coverage` | 90 | Minimum percentage of the query covered by the alignment. |
| `--max-evalue` | 1e-5 | Exclude matches with an E-value above this threshold. |

To use DIAMOND and score immunogenicity, add `--search-engine diamond --immunogenicity`. Scoring requires binding results, the microbial model and HLA pseudosequences. See [prediction options](cli.md#prediction-options) for binding presets, immunogenicity models and device selection.

## Outputs

For the paired example, start with `results/Microbial/Tumor_1/06b.MicrobialProteinCoreQC_v1.0/microbial_peptide_core.tsv`. This lists the distinct tumour peptides retained after filtering. The workflow calls this set the **peptide Core**.

For the tumour-only example, start with `tumour_only/Microbial/Tumor_1/06.MicrobialPeptidesIdentification/Tumor_1.protein_hits.filtered.tsv` to inspect protein matches, or the merged binding table in step 08 for peptide–HLA predictions. There is no paired step 06b.

```text
results/Microbial/Tumor_1/
├── 00.QC
├── 01.HostSequencesRemovingStep1
├── 02.HostSequencesRemovingStep2
├── 02b.HostSequencesRemovingStep3     # optional mouse reference
├── 03.VectorContaminationRemoving
├── 04.MicrobialTaxaQuantificationStep1
├── 05.MicrobialTaxaQuantificationStep2
├── 06.MicrobialPeptidesIdentification
├── 06b.MicrobialProteinCoreQC_v1.0   # paired runs only
├── 07.HlaTyping
├── 08.MicrobialPeptidesBindingPrediction_mimicneoai
└── 09.ImmunogenicityPrediction_mimicneoai  # optional
```

### Trace a candidate back to a protein match

Step 06 writes `<sample>.protein_hits.filtered.tsv`, `<sample>.protein_hits.excluded.tsv` and `<sample>.protein_hits.qc_summary.tsv` for each sample. Use these to check which matches passed, why others were excluded and how many remained. The file `<sample>.peptide.fasta` contains protein fragments, not the filtered peptides used in paired analysis.

For paired runs, step 06b provides:

| File | What to look for |
|---|---|
| `microbial_peptide_parent_map.tsv` | Which protein fragments (parents) gave rise to a peptide |
| `microbial_parent_core.tsv` and `microbial_parent_excluded.tsv` | Which parent fragments passed or failed the filters |
| `matched_normal_peptide.tsv` | Peptides found in the matched normal |
| `microbial_peptide_core_hla_i.fasta` and `microbial_peptide_core_hla_ii.fasta` | HLA-I candidates of 8–11 amino acids and HLA-II candidates of 13–17 amino acids |
| `microbial_peptide_core.fasta` | Combined input for binding prediction. It contains individual peptides, so the workflow does not split them again. |
| `stagewise_qc.tsv` and `run_manifest.json` | Counts after each filter and a record of the run |

### Binding and immunogenicity

Step 08 writes `combined/Tumor_1.merged.all_epitopes.tsv`. If you enabled `--immunogenicity`, step 09 also writes `Tumor_1.immunogenicity_annotated.tsv`. For [priority tier assignment](../README.md#epitope-prioritisation), you also need the evidence tables from a paired run in `ranked_cap` mode.

## Advanced configuration

Copy the workflow template if you want to reuse settings or change which steps run.

```bash
cp mimicneoai/config/microbial_configure.yaml microbial.run.yaml
```

Edit the copy, keeping the other template fields. This excerpt shows a paired run using DIAMOND:

```yaml
path:
  tmp_dir: /project/tmp
  input_dir: /project/reads
  output_dir: /project/results

args:
  thread: 20
  pool_size: 2

others:
  microbial_peptide_search_engine: diamond  # blastx | diamond
  tumor_with_matched_normal: true
  run_paired_core_qc: true
  run_binding_prediction: true
  binding_prediction_backend: mimicneoai
  binding_prediction_preset: fast
  run_immunogenicity_prediction: false

samples:
  - Tumor_1,Normal_1
```

Run the edited configuration:

```bash
mimicneoai microbial \
  -c microbial.run.yaml \
  -p mimicneoai/config/paths.yaml
```

The equivalent Python module command is:

```bash
python -m mimicneoai.pipelines.microbial.pipeline \
  -c microbial.run.yaml \
  -p mimicneoai/config/paths.yaml
```

For tumour-only runs from YAML, set `others.tumor_with_matched_normal: false` and list one ID per entry in `samples`. For paired runs, set this field to `true` and list distinct `Tumor,Normal` pairs. Direct CLI input and sample sheets determine the mode from the samples you supply.

### Paired filtering and candidate selection

Paired binding prediction uses the native MimicNeoAI backend and automatically runs step 06b. To produce the peptide table without binding prediction, set `others.run_paired_core_qc: true` and `others.run_binding_prediction: false`, leaving immunogenicity prediction off. The legacy pVACbind backend is for unpaired runs only.

Configure the contaminant list at `database.microbial.BLACKLISTS.CONTAMINANT_TAXIDS` in `paths.yaml`. If this list is missing, `allow_missing_blacklist: true` permits an exploratory run. The workflow records this in the manifest.

- If the estimated number of peptide windows exceeds `paired_core_max_estimated_peptide_windows`, the workflow reports `scale_gate_skipped`. This means the calculation was skipped. A limit of `0` disables this check.
- With `candidate_selection.mode: all` (default), the workflow retains all distinct peptides that pass quality control. The `ranked_cap` setting ranks microbial source groups and limits the number of peptides for HLA-I and HLA-II separately. Peptides outside the limit are deferred, not classified as non-binders.

If you plan to run `tiering`, set `candidate_selection.mode` to `ranked_cap` and give both `max_hla_i_peptides` and `max_hla_ii_peptides` positive integer values in the same section. This mode writes `microbial_ranked_source.tsv` and `microbial_peptide_selection_evidence.tsv` in step 06b. The default `all` mode does not produce those tables.

## Resuming an analysis

Check the log for the last completed step. Before reusing paired results, the workflow checks inputs, settings, the contaminant catalogue, code and outputs against `run_manifest.json`. Choose a new output directory if any of these have changed.
