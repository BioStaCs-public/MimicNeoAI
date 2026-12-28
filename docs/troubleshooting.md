# Troubleshooting

## The command asks for a matched normal even though I supplied R1 and R2

R1 and R2 belong to the same sample. For cryptic and mutation-derived discovery you also need a normal sample from the same patient. Supply its ID and both FASTQ files, or use a [six-column sample sheet](cli.md#multiple-samples). Only the microbial workflow can run on a tumour alone.

## A file exists but the workflow cannot find it

Check what the path is relative to. Paths inside a sample sheet start at the sheet's directory. Tool paths in `paths.yaml` start at the directory containing that YAML file. Command-line paths start at your current directory. With `-i`, [folder and file names](cli.md#one-sample-or-pair) must match the sample IDs.

## I have binding results but no immunogenicity scores

Scoring is optional. Enable `--immunogenicity` and configure the [model files and HLA pseudosequences](immunogenicity.md#runtime-assets). For an individual pair, check `immunogenicity_status` in the annotated table. A missing score is not a prediction of zero.

## I cannot find the extra tables required for tiering

These tables depend on how the discovery workflow was run. Check [the inputs for your antigen source](tiering.md) before repeating an analysis. A microbial tumour-only run does not produce paired selection evidence, and a default cryptic run stops short of the optional external normal tissue checks.

## Can I reuse an output directory?

For an interrupted run, keep the same files and settings and check the log for the last completed step. If reads, references or analysis settings have changed, use a new output directory. See the resume rules for [cryptic](cryptic.md#resuming-an-analysis), [microbial](microbial.md#resuming-an-analysis) and [mutation-derived](mutation-derived.md#resuming-an-analysis) analyses.
