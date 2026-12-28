# Sample input and configuration

The `microbial`, `cryptic` and `mutation-derived` commands accept the same input options. Use one of the following formats per run. See the [database guide](database-and-paths.md) for software and reference paths.

## One sample or pair

Supply the tumour ID and both gzip-compressed FASTQ files. For `cryptic` and `mutation-derived`, also provide the matched normal ID and both normal files. Only `microbial` supports tumour-only analysis. Mutation-derived analysis requires a capture BED for variant calling (`--bed` or `others.bed_file`).

```bash
mimicneoai cryptic -s T1 -1 raw/T1_R1.fastq.gz -2 raw/T1_R2.fastq.gz \
  --normal N1 --normal-r1 raw/N1_R1.fastq.gz --normal-r2 raw/N1_R2.fastq.gz \
  -o results -t 16
```

If your FASTQs already follow the directory layout `reads/<ID>/<ID>.R1.fq.gz` and `reads/<ID>/<ID>.R2.fq.gz`, the equivalent command is:

```bash
mimicneoai cryptic -s T1 --normal N1 -i reads -o results -t 16
```

## Multiple samples

Use a tab-separated file with one row per tumour. Paths can be absolute or relative to the sheet. All six columns are required for matched pairs. Only unpaired `microbial` runs can use the first three columns alone.

```tsv
sample	r1	r2	normal	normal_r1	normal_r2
T1	raw/T1_R1.fq.gz	raw/T1_R2.fq.gz	N1	raw/N1_R1.fq.gz	raw/N1_R2.fq.gz
T2	raw/T2_R1.fq.gz	raw/T2_R2.fq.gz	N2	raw/N2_R1.fq.gz	raw/N2_R2.fq.gz
```

```bash
mimicneoai microbial --sample-sheet samples.tsv -o results -t 16 -j 2 \
  --hla-file 'typing/{sample}_final.result.txt'
```

Here, the two tumour–normal pairs run concurrently and use the HLA-HD files for T1 and T2. Omit `--hla-file` to use the workflow's typing settings. Run paired and unpaired microbial samples separately.

If you change the tumour ID in a workflow that specifies a single HLA-HD file, supply the new file with `--hla-file` or change the YAML path to use `{sample}`. The workflow will not silently reuse the previous tumour's typing result.

Choose unique IDs beginning with a letter, digit or underscore. Subsequent characters can also include dots and hyphens. Each FASTQ should appear only once. MimicNeoAI creates symbolic links under `<outdir>/<workflow>/.inputs/` for direct FASTQ and sample-sheet input. It never replaces a conflicting link. Use a new output directory when changing the reads for an existing sample ID.

## Configuration

- `-c` selects a workflow YAML. With `-s` or `--sample-sheet`, the new sample list replaces the YAML list. Explicit command-line options take precedence over YAML settings, followed by workflow defaults. For `cryptic` and `mutation-derived`, each YAML sample entry must be a pair, for example `T1,N1`.
- `-p` selects the tool and reference paths YAML. The default is `mimicneoai/config/paths.yaml`. Paths in this file are relative to its directory. CLI paths are relative to the working directory.
- `-o` sets the parent of `Microbial/`, `Cryptic/` or `Mutation-derived/`. Use `--workdir` to redirect logs and `--tmp-dir` to set the temporary directory. Avoid spaces and shell metacharacters in these working paths and BED paths.
- `-t` sets per-sample threads, not a global CPU limit. `-j` sets simultaneous sample jobs. Binding and immunogenicity use separate worker settings.

The log directory contains the effective workflow YAML and resolved tool paths. To rerun with the saved workflow YAML, retain the input links and original FASTQs.

## Prediction options

These settings are shared by all three discovery commands. Defaults refer to the packaged workflow templates.

| Option | Default | Purpose |
|---|---|---|
| `--binding-preset` | `fast` | Screen pairs before running the predictor panel (`fast`) or run the full panel directly (`full`). |
| `--binding-workers` | 8 | Workers per sample for the native binding backend. |
| `--immunogenicity` | Off | Score candidate immunogenicity. Use `--no-immunogenicity` to override a YAML setting. |
| `--device` | `auto` | Use `cpu`, `cuda` or an indexed GPU such as `cuda:1`. |
| `--model-dir` | Configured path | Root directory of the [immunogenicity models](immunogenicity.md), not a single checkpoint. |
| `--batch-size` | 512 | Number of peptide–HLA pairs per immunogenicity batch. |

Use the two binding options with the native MimicNeoAI backend. A [binding preset](binding.md) selects both the predictors and the peptide lengths. Device, model and batch settings require immunogenicity prediction to be enabled on the command line or in the YAML.

```bash
mimicneoai microbial -c microbial.run.yaml --binding-preset fast --binding-workers 4 \
  --immunogenicity --device cpu --batch-size 256
```

For discovery settings, see [microbial](microbial.md#discovery-options), [cryptic](cryptic.md#discovery-options) and [mutation-derived](mutation-derived.md#discovery-options). Use a new output directory when changing analytical settings to avoid reusing intermediate results from a previous run.
