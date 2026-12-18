"""The ``visualpde-research`` command."""

from __future__ import annotations

import argparse
from pathlib import Path

from .run_directory import run


def main(argv: list[str] | None = None) -> int:
    """Run the command line.

    Parameters
    ----------
    argv : list of str, optional
        The arguments, without the program name. Defaults to ``sys.argv[1:]``.

    Returns
    -------
    int
        The exit status.
    """
    parser = argparse.ArgumentParser(
        prog="visualpde-research", description="Research-grade numerics for VisualPDE models."
    )
    commands = parser.add_subparsers(dest="command", required=True)
    run_command = commands.add_parser(
        "run", help="solve the problem in a run directory (docs/decisions/0005-run-directory.md)"
    )
    run_command.add_argument("directory", type=Path)
    args = parser.parse_args(argv)
    run(args.directory)
    return 0
