"""Configuration, logging and sample scheduling shared by the three pipelines."""

from __future__ import annotations

import argparse
import os
import traceback
from contextlib import closing
from multiprocessing import Manager
from pathlib import Path

from mimicneoai.config import load_configure, template_path
from mimicneoai.core.parallel import NoDaemonPool
from mimicneoai.core.pipeline_tools import raise_for_failed_samples, tools
from mimicneoai.hla.typing import import_hla_results


def _prepare_runtime_directories(configure: dict) -> None:
    """Create and validate writable runtime directories from the user config."""

    tmp_value = str(configure.get("path", {}).get("tmp_dir", "")).strip()
    if not tmp_value:
        raise ValueError("configure.path.tmp_dir must be set")

    tmp_dir = Path(tmp_value).expanduser().resolve()
    tmp_dir.mkdir(parents=True, exist_ok=True)
    if not tmp_dir.is_dir():
        raise NotADirectoryError(f"Configured tmp_dir is not a directory: {tmp_dir}")
    if not os.access(tmp_dir, os.R_OK | os.W_OK | os.X_OK):
        raise PermissionError(f"Configured tmp_dir is not readable and writable: {tmp_dir}")
    configure["path"]["tmp_dir"] = str(tmp_dir)


def _run_jobs(jobs, pool_size, configure, paths, tool):
    results = []
    with NoDaemonPool(processes=pool_size) as pool:
        for label, worker, sample in jobs:
            result = pool.apply_async(
                worker, (sample, configure, paths, tool),
                error_callback=tool.print_pool_error,
            )
            results.append((label, result))
        pool.close()
        pool.join()
    raise_for_failed_samples(results)


def _hla_file(args, config):
    value = args.hla_file
    base = Path.cwd()
    if value is None:
        value = config["path"].get("hla_file")
        base = Path(args.configure).resolve().parent
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError("hla_file must be a non-empty path")
    return str(base / Path(value).expanduser())


def run_pipeline(argv, *, directory, flag, steps, build_jobs, require_tmp=True,
                 typing_switch="hlatyping"):
    """Build (label, worker, sample) jobs, then run them with one shared log."""
    parser = argparse.ArgumentParser(prog=f"mimicneoai {directory.lower()}",
                                     description=f"MimicNeoAI ({directory} pipeline)")
    parser.add_argument("-c", "--configure", type=template_path, required=True,
                        help="Path to configuration YAML")
    parser.add_argument("-p", "--paths", type=template_path, help="Path to paths YAML")
    parser.add_argument("--workdir", help="Log directory root (default: pipeline output directory)")
    parser.add_argument("--hla-file", help="Use an existing HLA-HD result instead of typing. "
                        "For a batch, include {sample} in the path (tumour ID for a pair).")
    if argv and argv[0] == "--":
        argv = argv[1:]
    args = parser.parse_args(argv)

    configure = load_configure(args.configure)
    root = configure.get("path", {}).get("output_dir")
    if not root:
        raise ValueError("configure.path.output_dir must be set")
    output = Path(root).expanduser() / directory
    workdir = Path(args.workdir or output).expanduser().resolve()
    if require_tmp:
        _prepare_runtime_directories(configure)

    if not isinstance(configure.get("samples"), list) or not configure["samples"]:
        raise ValueError("configure.samples must be a non-empty list")
    jobs = list(build_jobs(configure))
    labels = [label for label, _, _ in jobs]
    pool_size = int(configure.get("args", {}).get("pool_size", 1))
    if pool_size < 1:
        raise ValueError("configure.args.pool_size must be positive")

    with Manager() as mgr, closing(tools(str(workdir), flag, mgr.Lock())) as tool:
        tool.write_log(f"work_path: {tool.sys_path}", "info")
        tool.write_log(f"start_log: {tool.start_log}", "info")
        tool.write_log(f"cmd_log: {tool.cmd_log_dir}", "info")
        paths = tool.get_paths(args.paths)
        pattern = _hla_file(args, configure)
        if pattern is not None:
            tumors = [label.split(",", 1)[0].strip() for label in labels]
            import_hla_results(pattern, tumors, output, steps["hla"], tool)
            configure["path"]["hla_file"] = pattern
            configure["others"][typing_switch] = False

        # A saved configure file can be used again without duplicating the source directory.
        tool.cp_configure(configure)
        configure.setdefault("step_name", {}).update(steps)
        configure["path"]["output_dir"] = str(output)
        tool.write_log(f"configures: {configure}", "info")
        tool.write_log(f"paths: {paths}", "info")

        # Paired jobs log both joint steps and steps run on each sample separately.
        members = [part.strip() for label in labels if "," in label for part in label.split(",")]
        tool.sharing_variable(mgr, list(dict.fromkeys(labels + members)))
        try:
            _run_jobs(jobs, pool_size, configure, paths, tool)
        except Exception:
            tool.write_log(f"Pipeline completed with failed sample(s):\n{traceback.format_exc()}", "error")
            return 1
        finally:
            tool.summary()
        return int(tool.has_failures())
