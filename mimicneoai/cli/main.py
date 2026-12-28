"""Dispatch commands without importing unused workflows."""

import argparse
import sys

from mimicneoai import __version_label__


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    parser = argparse.ArgumentParser(
        prog="mimicneoai",
        description="Discover candidate epitopes from sequencing data or score peptide–HLA pairs.",
        epilog="For input requirements and examples, try mimicneoai cryptic --help.",
        allow_abbrev=False,
    )
    parser.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version_label__}")
    commands = parser.add_subparsers(dest="command", required=True, title="commands", metavar="COMMAND")
    commands.add_parser("download_database", help="Download and extract the reference database")
    commands.add_parser("cryptic", help="Find cryptic peptides in matched tumour and normal RNA")
    commands.add_parser("microbial", help="Find microbial peptides (matched normal optional)")
    commands.add_parser("mutation-derived", help="Find mutant peptides in tumour and normal exomes")
    commands.add_parser("immunogenicity-prediction", help="Score an existing peptide–HLA table")
    commands.add_parser("tiering", help="Prioritise candidates for one sample and source")
    commands.add_parser("rsem", help="Quantify tumour RNA expression with STAR and RSEM")
    commands.add_parser("mimicry", help="Compare peptides across sources within a patient")

    # Each command parses its own options, including --help.
    args = parser.parse_args(argv[:1])
    rest = argv[1:]
    if rest[:1] == ["--"]:
        rest = rest[1:]

    if args.command == "download_database":
        from mimicneoai.resources.download import main as run
    elif args.command == "cryptic":
        from mimicneoai.pipelines.cryptic.pipeline import main as run
    elif args.command == "microbial":
        from mimicneoai.pipelines.microbial.pipeline import main as run
    elif args.command == "mutation-derived":
        from mimicneoai.pipelines.mutation.pipeline import main as run
    elif args.command == "immunogenicity-prediction":
        from mimicneoai.immunogenicity.cli import main as run
    elif args.command == "tiering":
        from mimicneoai.prioritization.tiering import main as run
    elif args.command == "rsem":
        from mimicneoai.plugins.rsem import main as run
    elif args.command == "mimicry":
        from mimicneoai.mimicry.cli import main as run
    else:
        parser.error(f"Unknown command: {args.command}")

    return run(rest) or 0


if __name__ == "__main__":
    raise SystemExit(main())
