"""The ``visualpde-research`` command."""

from __future__ import annotations

import argparse
from pathlib import Path

from .hub import serve
from .run_directory import run
from .sweeps import run_sweep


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
    sweep_command = commands.add_parser(
        "sweep", help="solve a parameter sweep (docs/decisions/0012-parameter-sweeps.md)"
    )
    sweep_command.add_argument("directory", type=Path)
    sweep_command.add_argument(
        "--workers", type=int, help="runs to solve at once (default: one fewer than processors)"
    )
    hub_command = commands.add_parser(
        "hub", help="open the hub, a web interface for every backend, in the browser"
    )
    hub_command.add_argument("--port", type=int, help="default: the first free one from 8737")
    hub_command.add_argument("--no-browser", action="store_true", help="don't open a browser")
    args = parser.parse_args(argv)
    if args.command == "run":
        run(args.directory)
    elif args.command == "sweep":
        run_sweep(args.directory, args.workers)
    else:
        serve(args.port, open_browser=not args.no_browser)
    return 0
