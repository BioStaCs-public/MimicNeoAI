# coding=utf-8
from __future__ import annotations
import argparse
import sys
from typing import List, Callable

def _call_main(func: Callable, rest: List[str]) -> int:
    """
    Always patch sys.argv to only the child-args before calling child's main.
    Works whether the child main is main(argv=None) or main().
    """
    # strip a leading '--' if present
    rest = list(rest or [])
    if rest and rest[0] == "--":
        rest = rest[1:]

    old_argv = sys.argv[:]
    try:
        sys.argv = [old_argv[0]] + rest
        try:
            return int(func(rest) or 0)   # child supports argv
        except TypeError:
            return int(func() or 0)       # child uses sys.argv
    finally:
        sys.argv = old_argv


def _run_download_database(rest: List[str]) -> int:
    from mimicneoai.resources import download
    return _call_main(download.main, rest)

def _run_cryptic(rest: List[str]) -> int:
    from mimicneoai.pipelines.cryptic.pipeline import main as cryptic_main
    return cryptic_main(rest)

def _run_microbial(rest: List[str]) -> int:
    from mimicneoai.pipelines.microbial.pipeline import main as microbial_main
    return microbial_main(rest)

def _run_mutation_derived(rest: List[str]) -> int:
    from mimicneoai.pipelines.mutation.pipeline import main as md_main
    return md_main(rest)

def _run_immunogenicity_prediction(rest: List[str]) -> int:
    from mimicneoai.immunogenicity.cli import main as pred_main
    return _call_main(pred_main, rest)

def _run_mimicry(rest: List[str]) -> int:
    from mimicneoai.mimicry.cli import main as mimicry_main
    return _call_main(mimicry_main, rest)

def _run_tiering(rest: List[str]) -> int:
    from mimicneoai.prioritization.tiering import main as tiering_main
    return tiering_main(rest)

def _run_rsem(rest: List[str]) -> int:
    from mimicneoai.plugins.rsem import main as rsem_main
    return rsem_main(rest)

def main(argv: List[str] | None = None) -> int:
    argv = argv if argv is not None else sys.argv[1:]

    parser = argparse.ArgumentParser(
        prog="mimicneoai",
        description="Discover candidate epitopes from sequencing data or score peptide–HLA pairs.",
        epilog="For input requirements and examples, try mimicneoai cryptic --help.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True, title="commands", metavar="COMMAND")

    # 注意：这里不再为各子命令添加 "rest = REMAINDER"
    subparsers.add_parser("download_database", help="Download and extract the reference database")
    subparsers.add_parser("cryptic",            help="Find cryptic peptides in matched tumour and normal RNA", add_help=False)
    subparsers.add_parser("microbial",          help="Find microbial peptides (matched normal optional)", add_help=False)
    subparsers.add_parser("mutation-derived",   help="Find mutant peptides in tumour and normal exomes", add_help=False)
    subparsers.add_parser("immunogenicity-prediction", help="Score an existing peptide–HLA table")
    subparsers.add_parser("tiering", help="Prioritise candidates for one sample and source", add_help=False)
    subparsers.add_parser("rsem", help="Quantify tumour RNA expression with STAR and RSEM", add_help=False)
    subparsers.add_parser(
        "mimicry",
        help="Compare peptides across sources within a patient",
        add_help=False,
    )

    # 关键：用 parse_known_args，保留未知参数给子命令
    args, rest = parser.parse_known_args(argv)

    # rest 里仍然包含子命令自身后面的全部参数（例如 -c ...）
    if args.command == "download_database":
        return _run_download_database(rest)
    if args.command == "cryptic":
        return _run_cryptic(rest)
    if args.command == "microbial":
        return _run_microbial(rest)
    if args.command == "mutation-derived":
        return _run_mutation_derived(rest)
    if args.command == "immunogenicity-prediction":
        return _run_immunogenicity_prediction(rest)
    if args.command == "tiering":
        return _run_tiering(rest)
    if args.command == "rsem":
        return _run_rsem(rest)
    if args.command == "mimicry":
        return _run_mimicry(rest)

    parser.print_help()
    return 1

if __name__ == "__main__":
    raise SystemExit(main())
