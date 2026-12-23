"""Run one job of a :class:`vv.specproject.SpecProject`: one spec, library and code, every variant and item.

``vv run`` starts it in the code's environment::

    python -m vv.job --runner openmc_runner --code openmc --spec .../spec.toml \\
        --library endf-b8.1 --records .../neutron/sphere --items Fe56 Fe57

The runner module has ``identity()``, the code identity a record stores (with
its ``build_id``), and ``simulate(problem, code)``, the results of one problem
in the layout :mod:`vv.grading` reads, and may have ``data_identity(library)``,
which data files the record says it used; the library's data is named by
``VV_CROSS_SECTIONS`` and ``VV_CHAIN``, or for a case model by the problem's
``data``. A case model's results gain ``values``, its measured quantity derived
from them (:mod:`vv.quantities`). A runner that raises :class:`NoData` for an
item, a library with no evaluation the problem needs, leaves it without a
record: a gap in the library is not a result. An item whose record from this build
already holds the same problem is not run again, so a stopped job continues
where it left off. A fixed model runs once and files the tallies of each cell
as that cell's record. Each record's ``run`` holds the wall time and peak
memory of solving its problem (:mod:`vv.usage`), shared out among a fixed
model's cells. Progress goes to :mod:`vv.progress`.
"""

from __future__ import annotations

import argparse
import importlib

from . import progress, quantities, records, spec, usage
from .specproject import settings


class NoData(Exception):
    """The library has no evaluation a problem needs; the message names the library and what is missing."""


def cell_results(s: spec.Spec, results: dict, cell: str) -> dict:
    """The part of a fixed model's results that scores in ``cell``: its tallies, and the run's rate."""
    names = {t.name for t in s.tallies if t.cell == cell}
    return {**results, "tallies": {n: v for n, v in results["tallies"].items() if n in names},
            "energy_bins": {n: v for n, v in results.get("energy_bins", {}).items() if n in names}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m vv.job", description=__doc__.split("\n\n")[0])
    for name in ("runner", "code", "spec", "library", "records"):
        ap.add_argument(f"--{name}", required=True)
    ap.add_argument("--items", nargs="+", required=True)
    args = ap.parse_args(argv)
    runner = importlib.import_module(args.runner)
    s = spec.load(args.spec)
    identity = runner.identity()
    data = runner.data_identity(args.library) if hasattr(runner, "data_identity") else None
    progress.report_plan(args.items, kind=s.item_kind)
    for variant in s.variant_list():
        label = spec.Spec.code_name(args.code, variant)
        # A fixed model solves one problem for all its items (cells); any other, one per item.
        groups = [(None, args.items)] if s.fixed else [(item, [item]) for item in args.items]
        for item, items in groups:
            problem = s.problem(args.library, item, **variant)
            expected = settings(problem)
            todo = [i for i in items if records.find_record(args.records, args.library, label, i, settings=expected,
                                                            build_id=identity["build_id"]) is None]
            for i in items:
                if i not in todo:
                    progress.report_item(label, i, status="cached")
            if not todo:
                continue
            for i in todo:
                progress.report_item_start(label, i)
            try:
                with usage.Usage() as used:
                    results = runner.simulate(problem, args.code)
                    if problem.measure:
                        results = {**results, "values": quantities.derive(problem, results)}
            except NoData as gap:
                for i in todo:
                    progress.report_item(label, i, status="no-data")
                print(f"{label} {item}: {gap}", flush=True)
                continue
            elapsed = used.seconds / len(todo)
            for i in todo:
                records.save_record(args.records, args.library, label, i, cell_results(s, results, i) if s.fixed
                                    else results, identity=identity, settings=problem.settings(),
                                    elapsed_seconds=elapsed, peak_memory_bytes=used.peak_memory_bytes,
                                    machine=usage.machine(), data=data)
                progress.report_item(label, i, status="computed", seconds=elapsed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
