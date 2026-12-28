# Sample input and configuration

Choose a workflow for your sequencing data, then decide how to supply the files. All three commands accept paired-end reads. **R1 and R2 are two reads from the same sample.** A matched normal is a second sample from the same patient, with its own R1 and R2 files.

| Command | Input | Why supply a matched normal? |
|---|---|---|
| [`microbial`](microbial.md) | RNA-seq or whole-genome sequencing | Optional. With a normal sample, the workflow excludes peptides found in both samples. |
| [`cryptic`](cryptic.md) | RNA-seq | Required to compare transcript expression |
| [`mutation-derived`](mutation-derived.md) | Whole-exome sequencing and a capture BED file | Required to identify somatic variants |

Before running a command, configure the [tools and reference files](database-and-paths.md) for your workflow. In the examples below, `T1` and `N1` are the tumour and normal samples from one patient.

## One sample or pair

To keep your existing filenames, pass the FASTQ paths directly. For example, to analyse one RNA-seq pair:

```bash
mimicneoai cryptic -s T1 -1 raw/T1_R1.fastq.gz -2 raw/T1_R2.fastq.gz \
  --normal N1 --normal-r1 raw/N1_R1.fastq.gz --normal-r2 raw/N1_R2.fastq.gz \
  -o results -t 16
```

For a tumour-only microbial run, use `microbial` and omit all three `--normal` options. For mutation-derived analysis, supply the exome files for both samples and add `--bed targets.bed` unless the workflow YAML already specifies `others.bed_file`.

If the files are organised by sample ID, point `-i` to the directory containing the sample folders. For example, the command below reads two FASTQs for each ID:

```bash
mimicneoai cryptic -s T1 --normal N1 -i reads -o results -t 16
```

```text
reads/
├── T1/
│   ├── T1.R1.fq.gz
│   └── T1.R2.fq.gz
└── N1/
    ├── N1.R1.fq.gz
    └── N1.R2.fq.gz
```

Use either `-i` or individual FASTQ paths in a run. With `-i`, the folder and file names must match the sample IDs.

## Multiple samples

Save the following tab-separated table as `samples.tsv`. Use one row per tumour. Relative FASTQ paths start at the directory containing the sheet, so you can run the command from another directory.

```tsv
sample	r1	r2	normal	normal_r1	normal_r2
T1	raw/T1_R1.fq.gz	raw/T1_R2.fq.gz	N1	raw/N1_R1.fq.gz	raw/N1_R2.fq.gz
T2	raw/T2_R1.fq.gz	raw/T2_R2.fq.gz	N2	raw/N2_R1.fq.gz	raw/N2_R2.fq.gz
```

```bash
mimicneoai microbial --sample-sheet samples.tsv -o results -t 16 -j 2 \
  --hla-file 'typing/{sample}_final.result.txt'
```

This runs two pairs concurrently. The workflow replaces `{sample}` with the tumour ID, so the first pair uses `typing/T1_final.result.txt` and the second uses `typing/T2_final.result.txt`. If you do not have HLA-HD results, omit `--hla-file` to use the workflow's HLA typing settings.

For tumour-only microbial runs, keep just the `sample`, `r1` and `r2` columns. Run paired and unpaired samples separately. A sample sheet replaces the entire sample list, so do not combine it with `-s`, `--normal`, `-i` or individual FASTQ paths.

### Sample IDs and files

Use each ID and each FASTQ only once in a run. IDs must start with a letter, digit or underscore. Subsequent characters may also include dots and hyphens.

With direct paths or a sample sheet, MimicNeoAI creates symbolic links under `<outdir>/<workflow>/.inputs/`. The original FASTQs stay in place. Keep them there for reruns and choose a new output directory if the reads for an ID change.

## Configuration

Use `-p` for **where tools and references are installed**. Use `-c` for **which samples and analysis settings to use**. Neither file needs editing for a one-off command-line override.

| File or option | How relative paths are resolved |
|---|---|
| Tool and reference paths inside `-p paths.yaml` | From the YAML directory. The default file is [`mimicneoai/config/paths.yaml`](../mimicneoai/config/paths.yaml). |
| FASTQ paths inside a sample sheet | From the sheet directory |
| `path.hla_file` inside a workflow YAML | From the workflow YAML directory |
| Paths supplied on the command line, including `--hla-file` | From the current working directory |

### Reuse a workflow YAML

```bash
mimicneoai cryptic -c cryptic.run.yaml -t 16 -j 2
```

This keeps the samples in `cryptic.run.yaml` and changes only the thread and job counts for this run. To use the same analysis settings with new samples, add `--sample-sheet samples.tsv` or supply `-s` and the corresponding inputs. The new samples **replace** the YAML list. If the YAML names a single HLA-HD file for a previous tumour, supply the new file or use a path containing `{sample}`.

Explicit CLI options override the corresponding YAML fields. When you supply new inputs, the workflow template provides any remaining defaults. A run based on an existing YAML alone keeps its original handling of omitted settings. For `cryptic` and `mutation-derived`, every entry in `samples` must identify a tumour and its matched normal, for example `T1,N1`.

### Resources and results

- `-j 2` runs up to two samples or pairs at once. With `-t 16`, each job can request 16 threads for a threaded step. This is not a 16-thread limit for the entire run. Binding and immunogenicity prediction have separate worker settings.
- `-o results` places outputs under `results/Microbial/`, `results/Cryptic/` or `results/Mutation-derived/`. Use `--workdir` to redirect logs and `--tmp-dir` to choose a temporary directory. Avoid spaces and shell metacharacters in these paths and in BED paths.
- The log directory contains the workflow settings used for the run and the resolved tool paths. Use a new output directory when changing analytical settings to avoid reusing earlier results.

## Prediction options

The three discovery workflows predict HLA binding by default. Add `--immunogenicity` if you also want a score for each eligible peptide–HLA pair. This requires the [trained models and HLA sequences](immunogenicity.md). To assign priority tiers, run [`mimicneoai tiering`](../README.md#epitope-prioritisation) separately.

```bash
mimicneoai microbial -c microbial.run.yaml --binding-preset fast --binding-workers 4 \
  --immunogenicity --device cpu --batch-size 256
```

This example uses four binding workers per sample and scores immunogenicity on the CPU in batches of 256. The device and batch size apply to immunogenicity prediction, not to the binding predictors.

| Option | Default | When to use it |
|---|---|---|
| `--binding-preset` | `fast` | Keep `fast` to screen pairs before running several predictors. Choose `full` to run the full panel without the initial screen. See [predictors by preset](binding.md). |
| `--binding-workers` | 8 | Limit the number of binding workers per sample when jobs share a machine. |
| `--immunogenicity` | Off | Enable scoring, or use `--no-immunogenicity` to disable it for a run that would otherwise use it. |
| `--device` | `auto` | Select `cpu`, `cuda` or a specific GPU such as `cuda:1`. |
| `--model-dir` | Configured model directory | Point to the directory containing the model folders, not an individual checkpoint. |
| `--batch-size` | 512 | Reduce the number of peptide–HLA pairs scored together if memory is limited. |

The binding options require the native MimicNeoAI backend. To set the device, model directory or batch size, enable immunogenicity prediction in the YAML or on the command line.

For workflow-specific options, see [microbial](microbial.md#discovery-options), [cryptic](cryptic.md#discovery-options) or [mutation-derived](mutation-derived.md#discovery-options).
