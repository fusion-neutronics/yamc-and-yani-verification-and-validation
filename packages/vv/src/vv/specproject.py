"""A :class:`vv.Project` whose models are the specs of a benchmarks checkout.

Every ``spec.toml`` below ``reference-codes/`` and ``experiments/`` is a model,
named by the two folders above it (``neutron/sphere``, ``oktavian/al27``): its
case models (``items.kind = "case"``) for an inventory code, the rest for a
transport code. A
code family subclasses :class:`SpecProject` and supplies only what is its own:
how a code is named and its environment built (:meth:`~vv.Project.parse_code`),
which stored records belong to a code (:meth:`SpecProject.accepts`), and the
runner module that builds and runs a spec in that code (:attr:`SpecProject.runner`).
Everything else, the items, the records and the job each code runs, comes from
the specs, so every code runs the same items on the same problems.

Items
    A spec's ``items.select`` is resolved against the library's OpenMC data
    (``cross_sections.xml``) and depletion chain, which only need reading, so
    every code runs the items the reference library has:

    * nuclides, ``all``: every neutron nuclide but metastable states, and for a
      spec that transports photons only those whose element has photon data;
    * ``stable``: those the chain holds as stable;
    * ``activates``: those with a reaction to a radionuclide that emits decay
      photons;
    * elements, ``all``: every element with photon data and a natural isotope;
    * a list: those items; a fixed model: the cells it tallies; a case model:
      its cases.

    ``VV_ITEMS`` narrows a plan or run: a comma-separated list of item names,
    or a number for the first that many.

Libraries
    A library's data is the folder ``$VV_NUCLEAR_DATA_<LIBRARY>`` (the name
    upper-cased, ``-`` and ``.`` as ``_``), else :data:`DATA_FOLDERS` below
    ``$VV_NUCLEAR_DATA`` (default ``~/nuclear_data``). Its chain is
    ``$VV_CHAIN_<LIBRARY>``, else ``chain.xml`` in the data folder, else the
    chain ``openmc_data`` ships for it. A library only case models use is named
    by its evaluations (the spec's ``data``), which the code fetches itself, so
    no folder is looked for.

Records
    A code's records are at ``<records>/<benchmark>/<library>/<label>/<item>/<build>.json``,
    ``<benchmark>`` being the spec's folder below the checkout and ``<label>``
    the code with any variant (``openmc-led``). Their settings are the whole
    problem, so a record counts only for the problem it solved.
"""

from __future__ import annotations

import abc
import json
import os
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from functools import cached_property, lru_cache
from pathlib import Path
from typing import Callable, Optional, Sequence

from . import records, spec
from .runner import Code, Command, Grade, Job, Project, Row

ITEMS_ENV = "VV_ITEMS"
DATA_ENV = "VV_NUCLEAR_DATA"
DATA_FOLDERS = {
    "endf-b8.1": "endf-b8.1-hdf5/endfb-viii.1-hdf5",
    "endf-b8.0": "endf-b8.0-hdf5",
    "tendl-2021": "tendl-2021-hdf5/tendl-2021-hdf5",
    "fendl-3.2d": "fendl-3.2d-hdf5",
}
"""Where each library's OpenMC data sits below ``$VV_NUCLEAR_DATA``, as unpacked."""

# Elements with a natural isotope: Z 1-83 but Tc and Pm, and Th, Pa and U.
NATURAL_ELEMENTS = frozenset("""
H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr
Rb Sr Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu
Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th Pa U""".split())

_VSRC = Path(__file__).resolve().parents[1]  # the folder holding the vv package


def _env_name(prefix: str, library: str) -> str:
    return f"{prefix}_{re.sub(r'[-.]', '_', library).upper()}"


def element_of(nuclide: str) -> str:
    return re.match(r"[A-Z][a-z]?", nuclide).group(0)


@dataclass(frozen=True)
class Library:
    """Where one library's OpenMC data and depletion chain are."""

    name: str
    folder: Optional[Path]

    @property
    def cross_sections(self) -> Optional[Path]:
        return self.folder / "cross_sections.xml" if self.folder else None

    @cached_property
    def chain(self) -> Optional[Path]:
        given = os.environ.get(_env_name("VV_CHAIN", self.name))
        candidates = [Path(given)] if given else []
        if self.folder:
            candidates.append(self.folder / "chain.xml")
        try:
            import openmc_data
            depletion = Path(openmc_data.__file__).parent / "depletion"
            candidates += [depletion / f"chain_{self.name.replace('-', '_')}.xml", depletion / "chain_endf_b8.1.xml"]
        except ImportError:
            pass
        return next((p for p in candidates if p.is_file()), None)

    @property
    def missing(self) -> Optional[str]:
        """Why the library cannot be used, or ``None``."""
        if self.folder is None:
            return f"no folder known; set {_env_name('VV_NUCLEAR_DATA', self.name)}"
        if not self.cross_sections.is_file():
            return f"no cross_sections.xml in {self.folder}"
        return None

    @staticmethod
    def find(name: str) -> "Library":
        folder = os.environ.get(_env_name(DATA_ENV, name))
        if not folder and name in DATA_FOLDERS:
            folder = Path(os.environ.get(DATA_ENV) or "~/nuclear_data") / DATA_FOLDERS[name]
        return Library(name, Path(folder).expanduser().resolve() if folder else None)

    def contents(self) -> dict[str, set[str]]:
        """The library's neutron nuclides and photon elements, from ``cross_sections.xml``."""
        return _contents(str(self.cross_sections))

    def chain_nuclides(self) -> tuple[set[str], set[str]]:
        """The stable nuclides of the chain, and those that activate to a decay-photon emitter."""
        if self.chain is None:
            raise FileNotFoundError(f"no depletion chain for {self.name}: set {_env_name('VV_CHAIN', self.name)}")
        return _chain(str(self.chain))


@lru_cache
def _contents(path: str) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {"neutron": set(), "photon": set()}
    for lib in ET.parse(path).getroot().iter("library"):
        if lib.get("type") in out:
            out[lib.get("type")].update(lib.get("materials", "").split())
    return out


@lru_cache
def _chain(path: str) -> tuple[set[str], set[str]]:
    stable, emitters, targets = set(), set(), {}
    for nuc in ET.parse(path).getroot().iter("nuclide"):
        name = nuc.get("name")
        if nuc.get("half_life") is None:
            stable.add(name)
        elif any(s.get("particle") == "photon" for s in nuc.iter("source")):
            emitters.add(name)
        targets[name] = {r.get("target") for r in nuc.iter("reaction")}
    return stable, {n for n, t in targets.items() if t & emitters}


def resolve_items(s: spec.Spec, library: Library) -> list[str]:
    """The items ``s`` runs on ``library`` (see the module docstring), before ``VV_ITEMS``."""
    if s.fixed:
        return s.cells_tallied()
    if s.item_kind == "case":
        return list(s.cases)
    if isinstance(s.item_select, tuple):
        return list(s.item_select)
    data = library.contents()
    if s.item_kind == "element":
        return sorted((e for e in data["photon"] if e in NATURAL_ELEMENTS), key=_Z.get)
    nuclides = {n for n in data["neutron"] if "_m" not in n and re.fullmatch(r"[A-Z][a-z]?\d+", n)}
    if "photon" in s.transport:
        nuclides = {n for n in nuclides if element_of(n) in data["photon"]}
    if s.item_select != "all":
        stable, activates = library.chain_nuclides()
        nuclides &= stable if s.item_select == "stable" else activates
    return sorted(nuclides, key=lambda n: (element_order(n), n))


def element_order(nuclide: str) -> tuple[int, int]:
    """Sort key: atomic number, then mass number."""
    return _Z.get(element_of(nuclide), 999), int(re.search(r"\d+", nuclide).group(0))


_Z = {e: z for z, e in enumerate("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm
Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm""".split(), start=1)}


def narrow(items: list[str], given: Optional[str] = None) -> list[str]:
    """``items`` narrowed by ``VV_ITEMS`` (or ``given``): names, or a number for the first that many."""
    given = os.environ.get(ITEMS_ENV, "") if given is None else given
    given = given.strip()
    if not given:
        return items
    if given.isdigit():
        return items[:int(given)]
    names = [x.strip() for x in given.split(",") if x.strip()]
    return [i for i in items if i in names]


def settings(problem: spec.Problem) -> dict:
    """The problem as a record stores it, so a stored record's settings compare equal."""
    return json.loads(json.dumps(records.encode(problem.settings())))


class SpecProject(Project):
    """The specs of a benchmarks checkout, run by one family of codes, filing records below ``records_root``."""

    runner: str = ""
    """The module, importable in a code's environment with :attr:`runner_path`, with ``simulate`` and ``identity``."""
    runner_path: Sequence[Path] = ()
    """Folders to put on the job's import path for :attr:`runner`."""
    case_models: bool = False
    """Whether the project runs the case models (an inventory code) instead of every other model (a transport code)."""
    graded_against: Sequence[str] = ()
    """What results are graded against (:meth:`grades`), the band coming from the first a result has: the
    names of fixed records (``fispact-ii``) and of the release check's reference codes."""

    def __init__(self, benchmarks: Path | str, records_root: Path | str):
        self.benchmarks = Path(benchmarks)
        self.records_root = Path(records_root)

    @cached_property
    def specs(self) -> dict[str, tuple[Path, spec.Spec]]:
        """Each model's spec, and the benchmark folder below the checkout, in path order."""
        out = {}
        for top in ("reference-codes", "experiments"):
            for path in sorted((self.benchmarks / top).glob("*/**/spec.toml")):
                s = spec.load(path)
                if (s.item_kind == "case") != self.case_models:
                    continue
                if s.model in out:
                    raise ValueError(f"two specs are model {s.model}: {out[s.model][0]} and {path.parent}")
                out[s.model] = (path.parent.relative_to(self.benchmarks), s)
        return out

    def models(self) -> list[str]:
        return list(self.specs)

    def libraries(self) -> dict[str, Optional[str]]:
        names = dict.fromkeys(lib for _, s in self.specs.values() for lib in s.libraries)
        folders = {lib for _, s in self.specs.values() if s.item_kind != "case" for lib in s.libraries}
        return {name: Library.find(name).missing if name in folders else None for name in names}

    def defined(self, model: str, library: str) -> bool:
        return library in self.specs[model][1].libraries

    def items(self, model: str, library: str) -> list[str]:
        return narrow(resolve_items(self.specs[model][1], Library.find(library)))

    def labels(self, model: str, code: Code) -> list[tuple[str, dict]]:
        """The name each variant of ``code``'s results is filed under, with the variant."""
        return [(spec.Spec.code_name(code.name, v), v) for v in self.specs[model][1].variant_list()]

    def record_root(self, model: str) -> Path:
        return self.records_root / self.specs[model][0]

    @abc.abstractmethod
    def accepts(self, code: Code) -> Callable[[dict], bool]:
        """Whether a stored record is ``code``'s (its version, or its commit), judged from the record alone."""

    def find(self, model: str, library: str, label: str, item: str, variant: dict, code: Code):
        problem = self.specs[model][1].problem(library, None if self.specs[model][1].fixed else item, **variant)
        return records.find_record(self.record_root(model), library, label, item, settings=settings(problem),
                                   accept=self.accepts(code))

    def rows(self, model: str, library: str, code: Code, codes: Sequence[Code]) -> list[Row]:
        items = self.items(model, library)
        out = []
        for label, variant in self.labels(model, code):
            done, times = 0, []
            for item in items:
                done += self.find(model, library, label, item, variant, code) is not None
                newest = records.latest_record(self.record_root(model), library, label, item)
                t = newest and newest[1].get("run", {}).get("elapsed_seconds")
                if isinstance(t, (int, float)):
                    times.append(float(t))
            out.append(Row(label, items, done, sum(times) / len(times) if times else None))
        return out

    def records(self, model: str, library: str, code: Code) -> list[Path]:
        out = []
        for label, variant in self.labels(model, code):
            for item in self.items(model, library):
                found = self.find(model, library, label, item, variant, code)
                if found is not None:
                    out.append(found[0])
        return out

    def checkout_records(self, model: str, library: str, name: str) -> list[Path]:
        """The records ``name`` (a reference code, ``openmc``) has in the benchmarks checkout for ``model`` on ``library``.

        For each variant and item, the newest that solved the same problem, so
        the references come pinned with the checkout's tag.
        """
        folder, s = self.specs[model]
        out = []
        for v in s.variant_list():
            for item in self.items(model, library):
                problem = s.problem(library, None if s.fixed else item, **v)
                found = records.find_record(self.benchmarks / folder, library, spec.Spec.code_name(name, v), item,
                                            settings=settings(problem))
                if found is not None:
                    out.append(found[0])
        return out

    def grades(self, run) -> dict[tuple[str, str, str, str], Grade]:
        """Each result of ``run`` graded (:func:`vv.grading.grade`) against each reference beside it.

        A reference is a record of the same item, model and library filed under
        a name in :attr:`graded_against`, with the result's variant
        (``openmc-led`` for ``yamc-cpu-led``) or none. The band is the first
        reference's, and :attr:`~vv.Grade.distances` hold every one, so the
        release check sees a result move away from any of them.
        """
        from . import grading
        from .publish import record_bytes

        names = list(self.graded_against)
        names += [n for n in (self.release_check.references if self.release_check else ()) if n not in names]
        by_key = {e.key: e for e in run.entries}
        results = lambda e: records.decode(json.loads(record_bytes(e)).get("results") or {})  # noqa: E731
        out = {}
        for e in run.entries:
            if e.code in names or e.model not in self.specs:
                continue
            s = self.specs[e.model][1]
            variant = next((v for v in s.variant_list() if spec.Spec.code_name(e.code, v) == e.label), None)
            if variant is None:
                continue
            refs = [(n, by_key[k]) for n in names if (k := next(
                (k for label in (spec.Spec.code_name(n, variant), n)
                 if (k := (e.model, e.library, label, e.item)) in by_key), None)) is not None]
            if not refs:
                continue
            mine = results(e)
            graded = [(n, grading.grade(s, results(r), mine, against=n)) for n, r in refs]
            first = graded[0][1]
            note = first.note if len(graded) == 1 else "; ".join(f"{n}: {g.note}" for n, g in graded)
            out[e.key] = Grade(first.band, note, {n: g.distances[n] for n, g in graded})
        return out

    def command(self, job: Job, codes: Sequence[Code], python: Path) -> Command:
        """``python -m vv.job`` in the code's environment: runs the job's items not yet recorded."""
        folder, _ = self.specs[job.model]
        argv = [str(python), "-m", "vv.job", "--runner", self.runner, "--code", job.code.name,
                "--spec", str(self.benchmarks / folder / "spec.toml"), "--library", job.library,
                "--records", str(self.record_root(job.model)), "--items", *job.rows[0].items]
        library = Library.find(job.library)
        env = {"PYTHONPATH": os.pathsep.join(map(str, [_VSRC, *self.runner_path])),
               "VV_CROSS_SECTIONS": str(library.cross_sections or ""), "VV_CHAIN": str(library.chain or ""),
               "PATH": f"{Path(python).parent}{os.pathsep}{os.environ.get('PATH', '')}"}
        return Command(argv, env, cwd=self.benchmarks)

