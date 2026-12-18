"""The OpenMC references: ``vv plan`` and ``vv run`` in this repository.

Runs the specs with a named OpenMC version and files its records beside each
spec, where the references live::

    vv plan --models neutron/sphere --libraries endf-b8.1 --codes openmc==0.16.0
    VV_ITEMS=Fe56,Fe57 vv run --models neutron/sphere --libraries endf-b8.1 --codes openmc==0.16.0

``openmc==<version>`` runs in this environment when it already has that
version, and otherwise in a cached environment made for it, with the OpenMC
wheel from :data:`WHEELS`. A record counts for the version its executable
reports. See :mod:`vv.specproject` for the items, libraries and records.
"""

from __future__ import annotations

import functools
import re
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import vv
from vv import environments
from vv.specproject import SpecProject

ROOT = Path(__file__).resolve().parents[1]
WHEELS = "https://shimwell.github.io/wheels"
"""The index the OpenMC wheels are installed from."""


def _same(reported, wanted: str) -> bool:
    """Whether a version an executable reports (``0.16.1-dev0``) is the package version (``0.16.1.dev0``)."""
    return reported is not None and str(reported).replace("-", ".") == wanted.replace("-", ".")


def _check(wanted: str, python: Path) -> dict:
    out = subprocess.run([str(python.parent / "openmc"), "--version"], capture_output=True, text=True,
                         check=True).stdout
    reported = re.search(r"OpenMC version (\S+)", out)
    if reported is None or not _same(reported.group(1), wanted):
        raise RuntimeError(f"openmc=={wanted}: the environment's executable reports {out.splitlines()[:1]}")
    return {"openmc": reported.group(1)}


class OpenMCProject(SpecProject):
    name = "OpenMC references"
    runner = "openmc_runner"
    runner_path = (ROOT / "runners",)

    def parse_code(self, spec: str) -> vv.Code:
        m = re.fullmatch(r"\s*openmc\s*==\s*([A-Za-z0-9._+-]+)\s*", str(spec))
        if m is None:
            raise ValueError(f"cannot read code {spec!r}: name OpenMC with an exact version, e.g. 'openmc==0.16.0'")
        wanted = m.group(1)
        try:
            here = _same(version("openmc"), wanted)
        except PackageNotFoundError:
            here = False
        if here:
            return vv.Code(spec=f"openmc=={wanted}", name="openmc", environment=lambda: Path(sys.executable),
                           is_ready=lambda: True)
        key = f"openmc-{wanted}"
        return vv.Code(
            spec=f"openmc=={wanted}", name="openmc", build_seconds=300.0,
            environment=functools.partial(environments.ensure, key,
                                          [f"openmc=={wanted}", "openmc_data", "tomli; python_version < '3.11'"],
                                          ["--extra-index-url", WHEELS], functools.partial(_check, wanted)),
            is_ready=functools.partial(environments.is_ready, key),
        )

    def accepts(self, code: vv.Code):
        wanted = code.spec.split("==", 1)[1]
        return lambda record: _same(record.get("code_identity", {}).get("version"), wanted)

    def fixed_records(self, model: str, library: str) -> list[Path]:
        """An experiment's measurement records, which belong to every run of it."""
        folder = self.benchmarks / self.specs[model][0] / "measurement"
        return sorted(folder.glob("*.json")) if folder.is_dir() else []


PROJECT = OpenMCProject(ROOT, ROOT)
