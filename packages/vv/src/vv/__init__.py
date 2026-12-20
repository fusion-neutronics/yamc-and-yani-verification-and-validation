"""Code-agnostic verification and validation runs.

* :mod:`vv.records`: the result record format, one self-describing JSON file
  per result and build.
* :mod:`vv.usage`: the wall time and peak memory of solving a problem, and the
  machine, which each record's ``run`` holds.
* :mod:`vv.runner`: checking a request, planning it and running it, each code in
  its own environment, through a :class:`Project` the repository supplies.
* :mod:`vv.progress` and :mod:`vv.dashboard`: the progress events a run emits
  and the live display that follows them.
* :mod:`vv.publish`: the published runs, each attached to its release as one
  archive: attaching one, reading one back, and comparing with the newest.
* :mod:`vv.release_check`: the pre-release check, a fixed set run with a
  candidate build and graded against the published run.
* :mod:`vv.cli`: the ``vv plan``, ``vv run``, ``vv compare`` and ``vv publish``
  commands, and ``vv run --release-check``.

Nothing here names a particular code: a code is a name plus the recipe for its
environment (:class:`Code`), supplied by the project.
"""
from __future__ import annotations

from . import dashboard, grading, progress, publish, records, release_check
from .runner import (
    ALL,
    Code,
    Command,
    Grade,
    Job,
    Plan,
    Project,
    ReleaseCheck,
    Row,
    RunResult,
    SelectionError,
    plan,
    run,
    run_jobs,
    select,
)

__all__ = [
    "ALL",
    "Code",
    "Command",
    "Grade",
    "Job",
    "Plan",
    "Project",
    "ReleaseCheck",
    "Row",
    "RunResult",
    "SelectionError",
    "dashboard",
    "grading",
    "plan",
    "progress",
    "publish",
    "records",
    "release_check",
    "run",
    "run_jobs",
    "select",
]
