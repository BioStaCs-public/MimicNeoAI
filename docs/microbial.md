# Microbial Antigen Pipeline

The microbial pipeline identifies RNA- or DNA-supported microbial protein fragments, constructs HLA-I and HLA-II peptide candidates, and optionally runs binding and source-specific immunogenicity prediction. It supports both single-sample discovery and matched tumor-normal analysis.

## Workflow

```text
FASTQ
  -> read QC
  -> host depletion (GRCh38 and T2T)
  -> vector decontamination
  -> PathSeq taxonomic profiling
  -> BLASTX or DIAMOND protein-hit identification
  -> protein-hit QC
  -> matched-normal peptide subtraction (paired mode)
  -> contaminant blacklist QC
  -> HLA-I 8-11mer and HLA-II 13-17mer peptide Core
  -> HLA typing
  -> optional binding prediction
  -> optional immunogenicity prediction
```

In paired analyses, tumour peptides are excluded if their exact sequence also occurs in the matched normal sample, irrespective of protein accession or taxon assignment.

## Requirements

Install MimicNeoAI from the repository root:

```bash
python -m pip install -e .
```

The following tools and resources must also be available. Paths to executables, containers, and reference data are configured in [`config/paths.yaml`](../mimicneoai/config/paths.yaml).

| Tool | Validated version | Role |
|---|---:|---|
| `fastp` | 0.22.0 | FASTQ quality control |
| `bwa` | 0.7.17 | Host and vector alignment |
| `samtools` | 1.5 | Alignment processing |
| Java | 17 | GATK execution |
| GATK | 4.6.0.0 | PathSeq profiling |
| BLASTX | 2.15.0+ | Protein-fragment search option |
| DIAMOND | deployment-specific | Faster protein-fragment search option |
| `bowtie2` | 2.4.1 | HLA-HD preprocessing |
| HLA-HD | 1.7.0 | HLA typing |
| Native binding predictors | see `paths.yaml` | Peptide-HLA binding prediction |
| Apptainer and pVACtools | 1.4.2 / 4.2.1 | Legacy pVACbind backend |

The microbial reference bundle, PathSeq resources, protein-search database, protein-to-taxon catalog, and formal contaminant blacklist are required for a production paired run. See the [database guide](database-and-paths.md).

## Input Layout

Each sample is a directory containing paired FASTQ files:

```text
<input_dir>/
├── Tumor_1/
│   ├── Tumor_1.R1.fq.gz
│   └── Tumor_1.R2.fq.gz
└── Normal_1/
    ├── Normal_1.R1.fq.gz
    └── Normal_1.R2.fq.gz
```

Single-sample mode lists one sample per entry. Matched-normal mode uses exactly one `Tumor,Normal` pair per entry:

```yaml
others:
  tumor_with_matched_normal: true
  run_paired_core_qc: true
  run_binding_prediction: false

samples:
  - Tumor_1,Normal_1
```

Pair parsing is strict. A pair must contain two different, non-empty sample identifiers, and a sample cannot have conflicting roles across pairs.

## Configuration

Start from the canonical template:

```bash
cp mimicneoai/config/microbial_configure.yaml microbial.run.yaml
```

At minimum, review:

```yaml
path:
  tmp_dir: /path/to/tmp
  input_dir: /path/to/fastq
  output_dir: /path/to/results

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

`args.thread` is the thread budget per concurrently processed task, while `args.pool_size` controls task-level concurrency. Their product should not exceed the CPUs and memory available to the deployment.

### Protein-hit QC

Retained alignments require 100% amino acid identity, at least 90% query coverage and an E value no greater than 1 × 10⁻⁵. Hits with missing coverage or non-standard residues are excluded. Both BLASTX and DIAMOND results are written to `protein_hits.filtered.tsv`.

### Paired Core

`others.run_paired_core_qc: true` builds the peptide Core independently of binding. Formal paired runs require the contaminant taxon blacklist configured at `database.microbial.BLACKLISTS.CONTAMINANT_TAXIDS`. Setting `allow_missing_blacklist: true` is exploratory and is recorded as such in the manifest.

Samples exceeding `paired_core_max_estimated_peptide_windows` are marked `scale_gate_skipped`. Set the limit to `0` to disable this check.

### Candidate Selection

`candidate_selection.mode: all` retains the complete QC-passed peptide Core and is the generic default. `ranked_cap` ranks microbial source groups and limits unique peptide sequences independently for HLA-I and HLA-II. Candidates outside the cap are deferred for computation; they are not failed QC records or non-binders.

## Discovery options

The microbial workflow accepts a tumour alone or a tumour–normal pair. For example, to search with DIAMOND and then score candidate immunogenicity:

```bash
mimicneoai microbial -s T1 -1 T1_R1.fastq.gz -2 T1_R2.fastq.gz \
  --search-engine diamond --immunogenicity -o results
```

| Option | Default | Purpose |
|---|---|---|
| `--search-engine` | `blastx` | Choose `blastx` or `diamond`. Configure the matching database in `paths.yaml`. |
| `--remove-mouse-host` | Off | Also filter against MM10. Use `--no-remove-mouse-host` to override the YAML. |
| `--min-identity` | 100 | Minimum alignment identity (%). |
| `--min-query-coverage` | 90 | Minimum query coverage (%). |
| `--max-evalue` | 1e-5 | Maximum E-value for retained protein hits. |

For shared settings, see [prediction options](cli.md#prediction-options).

## Run

```bash
mimicneoai microbial \
  -c microbial.run.yaml \
  -p mimicneoai/config/paths.yaml
```

The equivalent module entry point is:

```bash
python -m mimicneoai.pipelines.microbial.pipeline \
  -c microbial.run.yaml \
  -p mimicneoai/config/paths.yaml
```

## Outputs

Results are sample-centered:

```text
<output_dir>/Microbial/<tumor_sample>/
├── 00.QC
├── 01.HostSequencesRemovingStep1
├── 02.HostSequencesRemovingStep2
├── 03.VectorContaminationRemoving
├── 04.MicrobialTaxaQuantificationStep1
├── 05.MicrobialTaxaQuantificationStep2
├── 06.MicrobialPeptidesIdentification
├── 06b.MicrobialProteinCoreQC_v1.0
├── 07.HlaTyping
├── 08.MicrobialPeptidesBindingPrediction_mimicneoai
└── 09.ImmunogenicityPrediction_mimicneoai
```

### Protein-hit products

`06.MicrobialPeptidesIdentification` retains legacy search outputs and writes a normalized interface:

- `<sample>.protein_hits.filtered.tsv`: protein hits eligible for downstream QC;
- `<sample>.protein_hits.excluded.tsv`: excluded records with explicit reasons;
- `<sample>.protein_hits.qc_summary.tsv`: stagewise counts;
- `<sample>.peptide.fasta`: legacy parent-fragment FASTA.

The legacy FASTA is not a valid paired-mode binding input.

### Paired peptide Core

`06b.MicrobialProteinCoreQC_v1.0` contains:

- `microbial_parent_core.tsv`: retained parent-level evidence;
- `microbial_parent_excluded.tsv`: parent-level exclusions;
- `microbial_peptide_core.tsv`: final unique tumor peptide Core;
- `microbial_peptide_core_hla_i.fasta`: HLA-I 8-11mer candidates;
- `microbial_peptide_core_hla_ii.fasta`: HLA-II 13-17mer candidates;
- `microbial_peptide_core.fasta`: combined peptide-Core binding input;
- `microbial_peptide_parent_map.tsv`: peptide-to-parent provenance;
- `matched_normal_peptide.tsv`: exact matched-normal exclusions;
- `stagewise_qc.tsv` and `run_manifest.json`: counts and run identity.

The FASTA files already contain tiled peptides. Native binding uses `input_mode=peptide-core` and must not tile them a second time.

## Binding and Immunogenicity

The default native backend uses `binding_prediction_preset: fast`. Stage 1 routes candidate peptide-HLA pairs by EL rank, and Stage 2 applies the configured multi-algorithm predictor set. Use `full` to bypass Stage 1 routing. The legacy pVACbind backend must be selected explicitly.

To enable immunogenicity prediction, set `run_immunogenicity_prediction` to `true` and provide the microbial model and HLA pseudosequences. This step requires peptide–HLA binding predictions.

## Resuming an analysis

Check the stage logs before resuming a partial run. The paired workflow checks the inputs, settings, contaminant catalogue, code and outputs against `run_manifest.json`. Use a new output directory if these have changed.
