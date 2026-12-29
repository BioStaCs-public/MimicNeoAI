# Tools and databases

All three discovery workflows read tool and reference locations from `paths.yaml`. Copy the template into your project before editing it. From the directory where you extracted the Linux bundle, run:

```bash
cp -i mimicneoai-0.2.0-beta-linux-x86_64/config/paths.yaml ./paths.yaml
```

If you installed with pip or Conda, activate the environment containing MimicNeoAI and copy the template from the installed package:

```bash
cp -i "$(python -c 'from importlib.resources import files; print(files("mimicneoai.config") / "paths.yaml")')" ./paths.yaml
```

For a source installation, copy `mimicneoai/config/paths.yaml` from the checkout instead.

Set the paths for [cryptic](cryptic.md#requirements), [microbial](microbial.md#requirements) or [mutation-derived](mutation-derived.md#requirements) discovery. Pass the edited file with `-p paths.yaml`. Without `-p`, MimicNeoAI reads its packaged defaults, not your local copy.

## Reference files

The [study data on Zenodo](https://doi.org/10.5281/zenodo.22652666) include the custom microbial reference database and trained models. Obtain the other references and licensed tools from their providers. For immunogenicity prediction, see [models and HLA sequences](immunogenicity.md#runtime-assets).

If you have access to the database bundle server, you can use the optional helper:

```bash
mimicneoai download_database --target-dir /path/to/MimicNeoAI_database
```

Without `--target-dir`, the helper uses `mimicneoai/database` inside the source tree. With a custom target, it creates a link at the expected package location. Do not replace a non-empty existing database directory without first auditing its contents.

The bundle does not override the licenses or access conditions of external software and data. NetMHCpan, NetMHCIIpan, some IEDB components, model payloads, HLA pseudosequences, and project-specific normal-reference resources may need to be obtained or configured separately.

## Path Resolution

Pass a paths file explicitly for a reproducible deployment:

```bash
mimicneoai <pipeline> \
  -c /path/to/analysis.yaml \
  -p /path/to/paths.yaml
```

Relative values inside an explicitly supplied `paths.yaml` are resolved against the directory containing that YAML file. Absolute paths are accepted and are preferable for shared or containerized deployments.

If you move the YAML file, check its relative paths again. Executable names without a directory, such as `bcftools`, are looked up on `PATH`.

## Configuration Sections

The shared file contains two main groups:

- `path.common`: executables, containers, binding predictors, and optional immunogenicity runtime settings;
- `database`: references and policy resources for HLA typing, cryptic, microbial and mutation-derived workflows.

Keep deployment paths in `paths.yaml` and analysis choices in the workflow configuration. Do not copy host-specific `/workspace`, home-directory, or temporary paths into the public template.

## Preflight Checklist

Before a production run, verify:

1. every enabled executable is present and runnable;
2. reference FASTA files and indices correspond to the same genome build;
3. HLA-HD script, dictionary, frequency data, and Bowtie2 index belong to one installation;
4. binding-predictor executables and model directories are compatible;
5. enabled formal blacklists or external-normal resources match their recorded manifests and hashes;
6. the output and temporary filesystems have enough space for the selected concurrency;
7. the resolved `paths.yaml` and Git commit are archived with the run.

Pipeline-specific requirements are documented in the [cryptic](cryptic.md), [microbial](microbial.md), and [mutation-derived](mutation-derived.md) guides.
