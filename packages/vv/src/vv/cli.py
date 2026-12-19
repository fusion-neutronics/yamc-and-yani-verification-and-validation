"""The ``vv`` command: plan, run, compare and publish a verification.

``vv plan`` shows what would run and ``vv run`` runs it. ``vv run
--release-check`` runs the project's fixed pre-release set with the codes
given and lists what got worse, failed or went missing against the newest
published run (see :mod:`vv.release_check`). ``vv publish <tag>`` attaches
that set's records, made with the tag's commit, to the release (see
:mod:`vv.publish`), and can be run again as more are made. ``vv compare``
shows what changed against the newest published run.

The project comes from the nearest ``vv.toml`` in the current directory or a
parent, which names it as ``module:attribute``::

    project = "my_verification.project:PROJECT"

The folder holding ``vv.toml`` is put on the import path first, so the module
can live in that repository without being installed. Every option is required::

    vv plan --models sphere slab --libraries endf-b8.1 --codes code-a==1.2.0 code-b==0.4.0
    vv run  --models all --libraries endf-b8.1 --codes code-a==1.2.0
    vv compare --models all --libraries endf-b8.1 --codes code-a==1.2.0
    vv run --release-check code-a@v1.3.0
    vv publish v1.3.0 code-a@v1.3.0
"""
from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path
from typing import Optional, Sequence

from . import publish as published
from .release_check import ReleaseCheckError, release_check
from .runner import ALL, Project, SelectionError, plan, run

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

CONFIG = "vv.toml"


def find_config(start: Path) -> Path:
    """The nearest ``vv.toml`` in ``start`` or a parent folder."""
    start = start.resolve()
    for folder in (start, *start.parents):
        if (folder / CONFIG).is_file():
            return folder / CONFIG
    raise FileNotFoundError(
        f"no {CONFIG} in {start} or any parent folder: run vv inside a repository that "
        f"names its project in {CONFIG}, e.g. project = \"package.module:PROJECT\""
    )


def load_project(config: Path) -> Project:
    """Import the :class:`~vv.runner.Project` that ``config`` names."""
    data = tomllib.loads(Path(config).read_text())
    ref = data.get("project")
    if not isinstance(ref, str) or ref.count(":") != 1:
        raise ValueError(f"{config}: set project = \"module:attribute\", got {ref!r}")
    module_name, attribute = ref.split(":")
    root = str(Path(config).resolve().parent)
    if root not in sys.path:
        sys.path.insert(0, root)
    project = getattr(importlib.import_module(module_name), attribute)
    if not isinstance(project, Project):
        raise TypeError(f"{config}: {ref} is a {type(project).__name__}, not a vv Project")
    if project.root is None:
        project.root = Path(root)
    return project


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="vv", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    for name, text in (("plan", "show what would run, what is already done and a rough time"),
                       ("run", "run it, each code in its own environment, with a live display"),
                       ("compare", "show what changed against the newest published run")):
        p = sub.add_parser(name, help=text, description=text)
        # vv run --release-check takes its models, libraries and references from the project.
        required = name != "run"
        p.add_argument("--models", nargs="+", required=required, metavar="MODEL",
                       help=f"models to run, or '{ALL}' for every model on the libraries")
        p.add_argument("--libraries", nargs="+", required=required, metavar="LIBRARY",
                       help="nuclear data libraries to run them on")
        p.add_argument("--codes", nargs="+", required=required, metavar="CODE",
                       help="codes, each with an exact version or commit")
        if name == "run":
            p.add_argument("--release-check", nargs="+", metavar="CODE",
                           help="run the project's fixed pre-release set with these codes and list what got "
                                "worse, failed or went missing against the newest published run, instead of "
                                "naming --models, --libraries and --codes")
    text = "attach the release check's records of these codes, made with the tag's commit, to its release"
    p = sub.add_parser("publish", help=text, description=text)
    p.add_argument("tag", help="the release's tag")
    p.add_argument("codes", nargs="+", metavar="CODE", help="the codes as the release check was given them")
    return ap


def main(argv: Optional[Sequence[str]] = None, config: Optional[Path] = None) -> int:
    """Run the ``vv`` command line; return the exit status.

    ``config`` names the ``vv.toml`` to use, for a repository that starts ``vv``
    itself (``python vv plan ...``); by default it is the nearest one (:func:`find_config`).
    """
    ap = _parser()
    args = ap.parse_args(argv)
    if args.command == "run":
        given = [f"--{n}" for n in ("models", "libraries", "codes") if getattr(args, n) is not None]
        if args.release_check is not None and given:
            ap.error(f"--release-check runs the project's own set: leave out {', '.join(given)}")
        if args.release_check is None and len(given) < 3:
            missing = [f"--{n}" for n in ("models", "libraries", "codes") if getattr(args, n) is None]
            ap.error(f"the following arguments are required: {', '.join(missing)} (or --release-check CODE)")
    try:
        config = Path(config) if config is not None else find_config(Path.cwd())
        project = load_project(config)
        if args.command == "publish":
            print(published.publish(project, args.tag, args.codes).format())
            return 0
        kw = dict(models=ALL if args.models == [ALL] else args.models, libraries=args.libraries, codes=args.codes)
        if args.command == "plan":
            print(plan(project, **kw).format())
            return 0
        if args.command == "compare":
            print(published.compare(project, **kw).format())
            return 0
        if args.release_check is not None:
            result, report = release_check(project, args.release_check)
            print()
            print(report.format())
            return 0 if result.ok and report.ok else 1
        result = run(project, **kw)
    except (SelectionError, FileNotFoundError, published.PublishError, ReleaseCheckError) as e:
        print(f"vv: {e}", file=sys.stderr)
        return 2
    return 0 if result.ok else 1


if __name__ == "__main__":
    sys.exit(main())
