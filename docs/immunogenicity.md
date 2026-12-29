# Immunogenicity Prediction

MimicNeoAI predicts the immunogenicity of peptide–HLA pairs using independently trained models for cryptic, microbial and mutation-derived peptides. Scores are interpreted within each antigen source. They estimate the potential to elicit a T-cell response.

## Model Scope

| Antigen class | Runtime model | Aggregation |
|---|---|---|
| `cryptic` | Ten independently trained checkpoints | Mean of ten member scores |
| `microbial` | One source-specific checkpoint | Single-model score |
| `mutation_derived` | One source-specific checkpoint | Single-model score |

The models use 34-residue HLA pseudosequences and 25 peptide physicochemical features. Each checkpoint stores the feature means and standard deviations estimated from the corresponding training set.

## Runtime Environment

The [Linux bundle](../README.md#installation) includes CPU-only PyTorch and scikit-learn. For other installations:

- **Bioconda:** Install PyTorch 2.0 or later and scikit-learn 1.3 or later in the Conda environment containing MimicNeoAI.
- **PyPI:** Run `pip install 'mimicneoai[immunogenicity]'` in the same Python environment.
- **Source:** Run the following command from the repository root:

```bash
python -m pip install -e '.[immunogenicity]'
```

All installations require R. Make sure `Rscript` is on your `PATH` and install the R package used to calculate peptide features:

```bash
Rscript -e 'install.packages("Peptides", repos="https://cloud.r-project.org")'
```

Next, [configure the models and HLA sequences](#runtime-assets).

PyTorch must be compatible with the deployment's CPU or CUDA runtime. For a source installation, the helper script can create a dedicated interpreter:

```bash
# CUDA 11.8 runtime
scripts/install_immunogenicity_runtime.sh \
  gpu-cu118 /path/to/MimicNeoAI_immunogenicity_gpu

# CPU-only runtime
scripts/install_immunogenicity_runtime.sh \
  cpu /path/to/MimicNeoAI_immunogenicity_cpu
```

Pipeline entry points resolve the interpreter in this order:

1. `others.immunogenicity_python_bin` in the workflow YAML;
2. `MIMICNEOAI_IMMUNOGENICITY_PYTHON_BIN` in the environment;
3. `path.common.IMMUNOGENICITY.PYTHON_BIN` in `paths.yaml`;
4. the Python interpreter running the pipeline.

Model-root resolution follows the same pattern through `others.immunogenicity_model_root`, `MIMICNEOAI_IMMUNOGENICITY_MODEL_ROOT`, and `path.common.IMMUNOGENICITY.MODEL_ROOT`.

## Runtime Assets

Model checkpoints are recovered separately and are not committed to Git:

```text
mimicneoai/immunogenicity/models/default/
├── cryptic/
│   ├── member_01.pth
│   ├── ...
│   └── member_10.pth
├── microbial/model.pth
└── mutation_derived/model.pth
```

The expected checkpoint hashes are recorded in the [model payload README](../mimicneoai/immunogenicity/models/README.md).

NetMHC-derived pseudosequence resources are stored under the ignored `local/` directory described in the [HLA resource README](../mimicneoai/immunogenicity/resources/hla_pseudoseq/README.md). They are not redistributed because the source NetMHCpan and NetMHCIIpan files are governed by their original download terms.

## Input Contract

The minimal input table contains one peptide-HLA pair per row:

```csv
peptide,hla
ILDAIELAV,HLA-A*02:01
MLAAKTTVPV,HLA-A*02:01
```

Required columns:

- `peptide`: amino-acid sequence;
- `hla`: normalized HLA allele or HLA-II heterodimer.

HLA-II DP and DQ inputs must be represented as the actual alpha-beta heterodimer used by the binding prediction, not as independent alpha and beta chains. Additional provenance columns are preserved in the returned table.

With input QC enabled, the runtime appends:

- `input_qc_peptide_length`;
- `input_qc_normalized_hla`;
- `input_qc_flags`;
- `input_qc_status`;
- `input_qc_hla_reference_status`;
- `immunogenicity_score`;
- `immunogenicity_status`.

Pairs without a matching HLA pseudosequence are not scored. Check `immunogenicity_status` and the input QC fields for missing scores.

## Command-Line Use

With the Linux bundle, copy `config/immunogenicity_prediction_configure.yaml` into your project. If you installed with pip or Conda, copy the same template from your active environment:

```bash
cp -i "$(python -c 'from importlib.resources import files; print(files("mimicneoai.config") / "immunogenicity_prediction_configure.yaml")')" .
```

Set the input, output and model paths, then run:

```bash
mimicneoai immunogenicity-prediction -c immunogenicity_prediction_configure.yaml
```

In a source checkout, you can also use the example configuration:

```bash
mimicneoai immunogenicity-prediction \
  -c examples/immunogenicity/config/microbial.yaml
```

The equivalent module entry point is:

```bash
python -m mimicneoai.immunogenicity.cli \
  -c examples/immunogenicity/config/microbial.yaml
```

The [configuration template](../mimicneoai/config/immunogenicity_prediction_configure.yaml) uses the microbial checkpoint from the [model bundle](../mimicneoai/immunogenicity/models/README.md) and [HLA pseudosequences](../mimicneoai/immunogenicity/resources/hla_pseudoseq/README.md):

```yaml
path:
  input_csv: /path/to/peptide_hla.csv
  output_csv: /path/to/predictions.csv
  model_path: mimicneoai/immunogenicity/models/default/microbial/model.pth
  hla_source: netmhc-pseudoseq

args:
  batch_size: 512
  num_processes: 8
  device: auto  # auto | cpu | cuda | cuda:<index>

io:
  peptide_col: peptide
  hla_col: hla
  score_col: immunogenicity_score
```

For a custom checkpoint trained on full-length HLA sequences, set `path.hla_source` to `fasta` and specify `path.hla_fasta`.

For the three source-specific models, use the example configurations under `examples/immunogenicity/config/`. The cryptic example uses the bundled ensemble runner:

```bash
python examples/immunogenicity/run_cryptic_ensemble.py \
  -c examples/immunogenicity/config/cryptic.yaml
```

## Python API

New pipeline code should use the stable source-aware helpers:

```python
import pandas as pd

from mimicneoai.immunogenicity.runner import (
    predict_default_immunogenicity_df,
)

candidates = pd.DataFrame(
    {
        "peptide": ["ILDAIELAV"],
        "hla": ["HLA-A*02:01"],
    }
)

predictions = predict_default_immunogenicity_df(
    candidates,
    antigen_class="microbial",
    device="auto",
    include_input_qc=True,
)
```

Available source-aware entry points are:

- `predict_default_immunogenicity_df`;
- `predict_default_immunogenicity_csv`.

Use `mimicneoai.immunogenicity.api` for inference with explicit model paths.

## Pipeline Integration

All three antigen workflows keep immunogenicity disabled by default. Enable it only after a valid binding stage:

```yaml
others:
  run_immunogenicity_prediction: true
  immunogenicity_device: auto
  immunogenicity_batch_size: 512
  immunogenicity_workers: 8
```

The pipeline selects the model by antigen source. For mutation-derived peptides, it scores both mutant and matched wild-type peptides. Only mutant peptides are prioritised.

## Reproduction Check

Recovered model payloads can be compared with a locked prediction table:

```bash
python -m mimicneoai.immunogenicity.benchmark.verify_locked_prediction_reproduction \
  --reference-tsv /path/to/locked_predictions.tsv \
  --antigen-class microbial \
  --device cuda
```

The verifier uses an absolute score tolerance of `1e-3` by default to accommodate the small floating-point and feature-recalculation differences observed across supported runtime environments.

## Training and Benchmark Code

Use `train_immunogenicity.py` for model training. For benchmark commands, see [the benchmark guide](../mimicneoai/immunogenicity/benchmark/README.md).
