"""Resolve workflow options without changing the dictionaries expected by workers."""

from pathlib import Path
import shlex

from mimicneoai.config import load_configure


# Command-line names differ from the original YAML fields in the three workflows.
DISCOVERY_OPTIONS = {
    "microbial": {
        "search_engine": "microbial_peptide_search_engine",
        "remove_mouse_host": "remove_mouse_host",
        "min_identity": "blastx_min_percent_identity",
        "min_query_coverage": "blastx_min_query_coverage",
        "max_evalue": "blastx_max_evalue",
    },
    "cryptic": {
        "strandedness": "strandedness",
        "min_tumor_tpm": "min_tpm_tumor",
        "max_normal_tpm": "max_tpm_ctrl",
        "min_log2fc": "min_log2fc",
    },
    "mutation-derived": {
        "interval_padding": "pad_bp",
        "min_allele_fraction": "min_allele_fraction",
        "min_base_quality": "min_base_quality",
    },
}
BINDING_SWITCH = {
    "microbial": "run_binding_prediction",
    "cryptic": "hla_binding_pred",
    "mutation-derived": "peptides_identification_and_binding_prediction",
}


def _prediction_options(args, command, others):
    binding = others.get(BINDING_SWITCH[command], True)
    if args.binding_preset is not None or args.binding_workers is not None:
        default_backend = "pvactools" if command == "cryptic" else "mimicneoai"
        backend = str(others.get("binding_prediction_backend", default_backend)).strip().lower()
        if not binding or backend != "mimicneoai":
            raise ValueError("--binding-preset and --binding-workers require MimicNeoAI binding prediction")
    if args.binding_preset is not None:
        others["binding_prediction_preset"] = args.binding_preset
    if args.binding_workers is not None:
        others["binding_prediction_workers"] = args.binding_workers

    if args.immunogenicity is not None:
        others["run_immunogenicity_prediction"] = args.immunogenicity
    tuning = any(v is not None for v in (args.device, args.batch_size, args.model_dir))
    if tuning and not others.get("run_immunogenicity_prediction"):
        raise ValueError("Enable --immunogenicity before using --device, --batch-size or --model-dir")
    if command == "cryptic" and not binding and (args.immunogenicity or tuning):
        raise ValueError("Cryptic immunogenicity prediction requires others.hla_binding_pred: true")
    if args.device is not None:
        others["immunogenicity_device"] = args.device
    if args.batch_size is not None:
        others["immunogenicity_batch_size"] = args.batch_size
    if args.model_dir is not None:
        root = Path(args.model_dir).expanduser().resolve()
        if not args.model_dir.strip() or not root.is_dir():
            raise ValueError(f"--model-dir must be an existing directory: {args.model_dir}")
        others["immunogenicity_model_root"] = str(root)


def _defaults(command):
    template = command.replace("-", "_") + "_configure.yaml"
    config = load_configure(Path(__file__).with_name(template))
    # The templates also serve as examples. Their paths and sample IDs are not defaults.
    config["path"] = {}
    config.pop("samples")
    config["others"].pop("bed_file", None)
    return config


def _path(value):
    path = str(Path(value).expanduser().absolute())
    # Several legacy tool commands interpolate these paths directly in the shell.
    if not value.strip() or shlex.quote(path) != path:
        raise ValueError(f"Use a path without spaces or shell metacharacters: {value!r}")
    return path


def workflow_config(args, command):
    custom = load_configure(args.configure) if args.configure else {}
    if not isinstance(custom, dict):
        raise ValueError("Expected a mapping in the workflow YAML")

    new_inputs = any(v is not None for v in (args.sample, args.sample_sheet, args.input_dir))
    if args.configure and not new_inputs:
        # Legacy runs keep the workers' original fallbacks for omitted stage switches.
        config = custom
    else:
        config = _defaults(command)
        for key, value in custom.items():
            if isinstance(value, dict) and isinstance(config.get(key), dict):
                config[key].update(value)
            else:
                config[key] = value

    for section in ("path", "args", "others"):
        if not isinstance(config.setdefault(section, {}), dict):
            raise ValueError(f"Expected a mapping for configure.{section}")
    paths = config["path"]
    for field, value in (("output_dir", args.outdir), ("input_dir", args.input_dir),
                         ("tmp_dir", args.tmp_dir)):
        if value is not None:
            paths[field] = _path(value)
    if args.hla_file is not None:
        if not args.hla_file.strip():
            raise ValueError("--hla-file must be a non-empty path")
        paths["hla_file"] = str(Path(args.hla_file).expanduser().absolute())
    elif paths.get("hla_file") is not None:
        value = paths["hla_file"]
        if not isinstance(value, str) or not value.strip():
            raise ValueError("hla_file must be a non-empty path")
        paths["hla_file"] = str(Path(args.configure).resolve().parent / Path(value).expanduser())

    if args.threads is not None:
        key = "threads" if command == "cryptic" else "thread"
        config["args"][key] = args.threads
        # Some earlier configurations contain both spellings.
        other = "thread" if key == "threads" else "threads"
        if other in config["args"]:
            config["args"][other] = args.threads
    if args.jobs is not None:
        config["args"]["pool_size"] = args.jobs
    for name, key in DISCOVERY_OPTIONS[command].items():
        value = getattr(args, name)
        if value is not None:
            config["others"][key] = value
    if command == "cryptic" and args.trinity_mem is not None:
        config["args"]["trinity_mem"] = args.trinity_mem
    _prediction_options(args, command, config["others"])
    if command == "mutation-derived":
        if args.bed is not None:
            config["others"]["bed_file"] = _path(args.bed)
        if args.bed is not None or (new_inputs and config["others"].get("host_variants_calling")):
            bed = config["others"].get("bed_file")
            if not bed or not Path(bed).is_file():
                raise ValueError("Provide an existing target regions file with --bed or others.bed_file")
    return config
