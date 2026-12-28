# Mutation-Derived Antigen Pipeline

The mutation-derived pipeline identifies somatic protein-altering events from matched tumor-normal WES, reconstructs event-level mutant and wild-type protein contexts, and predicts HLA binding for mutation-covering peptides.

## Workflow

```text
Matched tumor-normal WES FASTQ
  -> read QC
  -> BWA alignment, duplicate marking, and BQSR
  -> Mutect2, Strelka2, and VarDict somatic calling
  -> caller reconciliation and PASS filtering
  -> VEP annotation and transcript mismatch filtering
  -> HLA typing
  -> event-level MT/WT protein reconstruction
  -> mutation-covering HLA-I 8-11mer and HLA-II 13-17mer tasks
  -> native binding prediction
  -> optional source-specific immunogenicity prediction
```

The workflow preserves each variant event, transcript consequence, mutant (MT) context, and its matched wild-type (WT) control. Frameshift events retain an explicit WT context control rather than being assigned an artificial position-matched WT epitope.

## Requirements

Install MimicNeoAI from the repository root:

```bash
python -m pip install -e .
```

Configure tool and reference paths in [`config/paths.yaml`](../mimicneoai/config/paths.yaml).

| Tool | Validated version | Role |
|---|---:|---|
| `fastp` | 0.22.0 | FASTQ quality control |
| `bwa` | 0.7.17 | WES alignment |
| `samtools` | 1.5 | Alignment processing and indexing |
| Java | 17 | GATK execution |
| GATK | 4.6.0.0 | MarkDuplicates, BQSR, and Mutect2 |
| BCFtools / HTSlib | 1.11+ | VCF normalization, compression, and indexing |
| Manta / Strelka2 | deployment-specific | Somatic calling workflow |
| VarDict Java and R helpers | deployment-specific | Somatic calling workflow |
| VEP and plugins | release 110 deployment | Variant consequence annotation |
| pVACtools | 4.2.1 container | Protein source reconstruction and legacy backend |
| `bowtie2` | 2.4.1 | HLA-HD preprocessing |
| HLA-HD | 1.7.0 | HLA typing |
| Native binding predictors | see `paths.yaml` | Peptide-HLA binding prediction |

Production use also requires a GRCh38 reference, exome target intervals, known-sites resources, germline population resource, panel of normals, and VEP cache/plugins. See the [database guide](database-and-paths.md).

## Input Layout

Each tumor and normal sample has its own FASTQ directory:

```text
<input_dir>/
├── Tumor_1/
│   ├── Tumor_1.R1.fq.gz
│   └── Tumor_1.R2.fq.gz
└── Normal_1/
    ├── Normal_1.R1.fq.gz
    └── Normal_1.R2.fq.gz
```

The current pipeline requires matched pairs:

```yaml
others:
  tumor_with_matched_normal: true

samples:
  - Tumor_1,Normal_1
```

## Configuration

Start from the canonical template:

```bash
cp mimicneoai/config/mutation_derived_configure.yaml mutation.run.yaml
```

Review the project paths, resources, target BED, concurrency, and prediction policy:

```yaml
path:
  tmp_dir: /path/to/tmp
  input_dir: /path/to/fastq
  output_dir: /path/to/results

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

`args.thread` is allocated per sample pair. `args.pool_size` pairs can run concurrently, so memory and CPU limits must be evaluated as a product of both settings.

### Resume from Epitope Tasks

When validated event reconstruction and epitope tasks already exist, the workflow can resume directly at binding:

```yaml
others:
  binding_prediction_start_from: epitope_tasks
```

This mode consumes the existing `02_epitope_tasks` contract. It does not infer or repair missing event provenance. Use it only when the task manifest and event-level outputs correspond to the VCF intended for the run.

## Discovery options

For a single tumour–normal pair in the directory layout above:

```bash
mimicneoai mutation-derived -s Tumor_1 --normal Normal_1 -i reads \
  --bed targets.bed --interval-padding 100 -o results
```

| Option | Default | Purpose |
|---|---|---|
| `--bed` | Required for variant calling unless set in YAML | Capture target intervals. |
| `--interval-padding` | 100 | Bases added at each end of a target interval. |
| `--min-allele-fraction` | 0.02 | Tumour allele fraction for Mutect2 filtering and VarDict. This is not a matched-normal or Strelka2 cutoff. |
| `--min-base-quality` | 20 | Minimum base quality for Mutect2. |

For shared settings, see [prediction options](cli.md#prediction-options).

## Run

```bash
mimicneoai mutation-derived \
  -c mutation.run.yaml \
  -p mimicneoai/config/paths.yaml
```

The equivalent module entry point is:

```bash
python -m mimicneoai.pipelines.mutation.pipeline \
  -c mutation.run.yaml \
  -p mimicneoai/config/paths.yaml
```

## Outputs

```text
<output_dir>/Mutation-derived/<tumor_sample>/
├── 00.QC
├── 01.alignment
├── 02.markdup
├── 03.bqsr
├── 04.variants_calling
├── 05.annotation
├── 06.hlatyping
├── 07.binding_prediction_mimicneoai
└── 08.immunogenicity_prediction_mimicneoai
```

The binding stage is divided into explicit evidence layers:

```text
07.binding_prediction_mimicneoai/
├── 01_pvactools_sources
├── 02_epitope_tasks
├── 03_binding_predictions
└── 04_merged_epitopes
```

Important products include:

- `01_pvactools_sources/*.protein.flank25.wt_mt.fasta`: source MT/WT protein contexts;
- `01_pvactools_sources/*.source_inputs.manifest.json`: source identities;
- `02_epitope_tasks/epitope_windows.tsv`: mutation-covering MT windows, matched-WT sequences, and control-evaluation status without counting WT as a mutation candidate;
- `02_epitope_tasks/event_qc.tsv`: the disposition of each annotated event;
- `02_epitope_tasks/excluded_or_failed_events.tsv`: explicit no-window and conversion failures;
- `02_epitope_tasks/wt_context_controls.tsv`: frameshift WT context controls;
- `04_merged_epitopes/*.merged.all_epitopes.tsv`: peptide-HLA binding results with event metadata.

Events that cannot form a valid mutation-covering 8-11mer or 13-17mer are reported as `no_window`.

## Binding Policy

In the default `fast` workflow, initial screening is based on the mutant (MT) peptide. When an MT peptide passes the screen, its matched wild-type (WT) peptide is evaluated against the same HLA allele.

The default Stage 2 algorithm set comprises MHCflurry, MHCflurryEL, MHCnuggetsI/II, NetMHCpan/NetMHCpanEL, and NetMHCIIpan/NetMHCIIpanEL. NNalign is not part of the packaged `fast` preset. Select `full` for one-stage multi-algorithm prediction, or explicitly select the legacy `pvactools` backend when required for comparison with an older run.

## Immunogenicity

Set `run_immunogenicity_prediction: true` to score MT and matched WT peptide–HLA pairs. Only MT peptides are prioritised. The matched WT peptides serve as controls.

See the [immunogenicity guide](immunogenicity.md) for model and HLA pseudosequence requirements.

## Resuming an analysis

The workflow checks the recorded inputs, settings and outputs before reusing results. Use a new output directory if the VCF, transcript annotation, reference or binding settings have changed.
