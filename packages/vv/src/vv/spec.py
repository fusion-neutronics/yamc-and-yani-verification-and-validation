"""Code-neutral model specs: what a benchmark simulates, read from its ``spec.toml``.

A spec describes the problem, never a code. Each code has a builder that reads
it: OpenMC's in this repository's ``runners/``, yamc's in yamc-and-yani's
``vv/``. :func:`load` reads and checks a spec, and :meth:`Spec.problem` makes it
concrete for one library, item and variant: the :class:`Problem` a builder
turns into a model, and whose :meth:`~Problem.settings` fingerprint the records.

Units: lengths in cm, energies in eV, densities in g/cm3, temperatures in K,
times in s.

A spec file holds::

    schema = 1
    title = "..."                     # one line
    summary = "..."                   # what the model is and what it tests
    libraries = ["endf-b8.1", ...]
    items = {kind = "nuclide", select = "all"}   # or {kind = "cell"}: a fixed model
    transport = ["neutron"]           # the particles transported

    [run]                             batches, seed, particles = {library = n},
                                      and for D1S [run.decay_photons]
    [variants]                        name = [values]: each combination is run
                                      separately and filed under its own code
                                      name, e.g. electron_treatment = ["led", "ttb"]
    [surfaces.<name>]                 kind = sphere | cylinder | plane, boundary
    [materials.<name>]                composition, fractions = "atom" | "mass",
                                      density, temperature
    [cells.<name>]                    region, material
    [source]                          particle; position = [x, y, z] or
                                      ring = {radius, z} (about the z axis);
                                      direction = "isotropic" or [u, v, w];
                                      energies, probabilities
    [[tallies]]                       name, cell, particles, scores, reactions, energy bins

``"{item}"`` in a material's composition stands for the item being run: a
nuclide or element model runs once per item. A fixed model (``kind = "cell"``)
has no ``"{item}"`` and runs once; its items are the cells its tallies score
in, and each is filed as its own record.

Regions are written as half-spaces of named surfaces: ``-s`` is inside or below
``s``, ``+s`` outside or above it, joined by ``&`` (intersection), ``|``
(union) and ``~`` (complement), with parentheses. :func:`fold_region` walks a
parsed region with each code's own operations.

A tally gives one result per score, summed over its ``particles`` and over its
cell, and per energy group when it has ``group_structure`` or ``energy_bins``.
``reactions = true`` adds a score for every reaction MT the item's evaluation
has, apart from ``exclude_mts``; the builder reads that list from the library,
so :meth:`Problem.tally_scores` takes it as an argument.
"""

from __future__ import annotations

import itertools
import re
import sys
from collections.abc import Callable
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

SCHEMA = 1
ITEM = "{item}"
PARTICLES = ("neutron", "photon", "electron", "positron")
ITEM_KINDS = ("nuclide", "element", "cell")
# all: every item the library has data for, for the source particle.
# activates: the nuclides whose activation products emit decay photons.
ITEM_SELECTIONS = ("all", "activates")
SURFACE_PARAMS = {"sphere": {"radius", "center"}, "cylinder": {"radius", "axis"}, "plane": {"axis", "offset"}}
BOUNDARIES = ("transmission", "vacuum")
FRACTIONS = ("atom", "mass")
VARIANTS = ("electron_treatment",)
ELECTRON_TREATMENTS = ("led", "ttb")


class SpecError(ValueError):
    """A spec file that does not describe a model."""


@dataclass(frozen=True)
class Surface:
    kind: str
    radius: float | None = None
    center: tuple[float, float, float] = (0.0, 0.0, 0.0)
    axis: str | None = None
    offset: float | None = None
    boundary: str = "transmission"


@dataclass(frozen=True)
class Material:
    composition: dict[str, float]  # nuclide or element -> fraction
    density: float
    temperature: float
    fractions: str = "atom"


@dataclass(frozen=True)
class Cell:
    region: str
    material: str | None  # None for a void cell

    @property
    def parsed_region(self):
        return parse_region(self.region)


@dataclass(frozen=True)
class Source:
    particle: str
    energies: tuple[float, ...]
    probabilities: tuple[float, ...]
    position: tuple[float, float, float] | None = None  # a point, or
    ring: tuple[float, float] | None = None  # (radius, z): a ring about the z axis
    direction: tuple[float, float, float] | None = None  # None: isotropic


@dataclass(frozen=True)
class Tally:
    name: str
    cell: str
    particles: tuple[str, ...]
    scores: tuple[str, ...] = ()
    reactions: bool = False
    exclude_mts: tuple[int, ...] = ()
    group_structure: str | None = None
    energy_bins: tuple[float, ...] | None = None


@dataclass(frozen=True)
class DecayPhotons:
    """D1S: decay photons of the activation products, time-corrected over a schedule."""

    timesteps: tuple[float, ...]
    source_rates: tuple[float, ...]


@dataclass(frozen=True)
class Problem:
    """One spec made concrete: a library, an item and a variant."""

    model: str
    library: str
    item: str | None  # None for a fixed model
    transport: tuple[str, ...]
    batches: int
    particles: int
    seed: int
    electron_treatment: str | None
    decay_photons: DecayPhotons | None
    surfaces: dict[str, Surface]
    materials: dict[str, Material]
    cells: dict[str, Cell]
    source: Source
    tallies: tuple[Tally, ...]

    def settings(self) -> dict:
        """Everything that defines the run, for the record's settings fingerprint."""
        return asdict(self)

    def tally_scores(self, tally: Tally, reaction_mts=()) -> list[str]:
        """The tally's scores, with the item's reaction MTs added where it asks for them."""
        if not tally.reactions:
            return list(tally.scores)
        excluded = set(tally.exclude_mts)
        return list(tally.scores) + [str(mt) for mt in sorted(reaction_mts) if mt not in excluded]


@dataclass(frozen=True)
class Spec:
    model: str  # its path below reference-codes/<domain> or experiments/<domain>, e.g. neutron/sphere
    title: str
    summary: str
    libraries: tuple[str, ...]
    item_kind: str
    item_select: str | None  # None for a fixed model
    transport: tuple[str, ...]
    batches: int
    particles: dict[str, int]
    seed: int
    decay_photons: DecayPhotons | None
    variants: dict[str, tuple[str, ...]]
    surfaces: dict[str, Surface]
    materials: dict[str, Material]
    cells: dict[str, Cell]
    source: Source
    tallies: tuple[Tally, ...] = field(default=())

    @property
    def fixed(self) -> bool:
        return self.item_kind == "cell"

    def cells_tallied(self) -> list[str]:
        """A fixed model's items: the cells its tallies score in, in tally order."""
        return list(dict.fromkeys(t.cell for t in self.tallies))

    def variant_list(self) -> list[dict[str, str]]:
        """Every combination of the variants, ``[{}]`` when there are none."""
        names = sorted(self.variants)
        return [dict(zip(names, values)) for values in itertools.product(*(self.variants[n] for n in names))]

    @staticmethod
    def code_name(code: str, variant: dict[str, str]) -> str:
        """The name a code's results are filed under for one variant, e.g. ``openmc-led``."""
        return "-".join([code, *(variant[k] for k in sorted(variant))])

    def problem(self, library: str, item: str | None = None, **variant: str) -> Problem:
        if (item is None) != self.fixed:
            raise SpecError(f"{self.model}: " + ("a fixed model takes no item" if self.fixed else "give an item"))
        if library not in self.libraries:
            raise SpecError(f"{self.model}: no library {library!r}; the spec has {list(self.libraries)}")
        if variant not in self.variant_list():
            raise SpecError(f"{self.model}: no variant {variant!r}; the spec has {self.variant_list()}")
        materials = {
            name: replace(m, composition={(item if k == ITEM else k): v for k, v in m.composition.items()})
            for name, m in self.materials.items()
        }
        return Problem(
            model=self.model, library=library, item=item, transport=self.transport,
            batches=self.batches, particles=self.particles[library], seed=self.seed,
            electron_treatment=variant.get("electron_treatment"), decay_photons=self.decay_photons,
            surfaces=self.surfaces, materials=materials, cells=self.cells,
            source=self.source, tallies=self.tallies,
        )


# --------------------------------------------------------------------------
# Regions
# --------------------------------------------------------------------------
_TOKEN = re.compile(r"\s*(?:([-+])([A-Za-z_][\w-]*)|([&|~()]))")


def parse_region(text: str):
    """Parse a region into nested tuples: ``("-", name)``, ``("+", name)``,
    ``("&", a, b, ...)``, ``("|", a, b, ...)`` and ``("~", a)``."""
    tokens, pos = [], 0
    text = text.strip()
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m:
            raise SpecError(f"region {text!r}: cannot read from {text[pos:]!r}")
        tokens.append((m.group(1), m.group(2)) if m.group(2) else m.group(3))
        pos = m.end()
    tokens.append(None)
    i = 0

    def peek():
        return tokens[i]

    def take():
        nonlocal i
        i += 1
        return tokens[i - 1]

    def join(op, sub):
        parts = [sub()]
        while peek() == op:
            take()
            parts.append(sub())
        return parts[0] if len(parts) == 1 else (op, *parts)

    def unary():
        t = take()
        if t == "~":
            return ("~", unary())
        if t == "(":
            node = join("|", lambda: join("&", unary))
            if take() != ")":
                raise SpecError(f"region {text!r}: unbalanced parentheses")
            return node
        if isinstance(t, tuple):
            return t
        raise SpecError(f"region {text!r}: expected a half-space, '~' or '(', found {t!r}")

    node = join("|", lambda: join("&", unary))
    if peek() is not None:
        raise SpecError(f"region {text!r}: unexpected {peek()!r}")
    return node


def region_surfaces(node) -> set[str]:
    """The names of the surfaces a parsed region uses."""
    if node[0] in "-+":
        return {node[1]}
    return set().union(*(region_surfaces(n) for n in node[1:]))


def fold_region(node, halfspace: Callable[[str, str], Any], and_: Callable, or_: Callable, not_: Callable):
    """Build a code's region from a parsed one: ``halfspace(sign, surface_name)``
    for each half-space, then ``and_(a, b)``, ``or_(a, b)`` and ``not_(a)``."""
    op = node[0]
    if op in "-+":
        return halfspace(op, node[1])
    if op == "~":
        return not_(fold_region(node[1], halfspace, and_, or_, not_))
    parts = [fold_region(n, halfspace, and_, or_, not_) for n in node[1:]]
    out = parts[0]
    for p in parts[1:]:
        out = and_(out, p) if op == "&" else or_(out, p)
    return out


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def _only(table: dict, allowed: set, where: str) -> dict:
    unknown = set(table) - allowed
    if unknown:
        raise SpecError(f"{where}: unknown key(s) {sorted(unknown)}; allowed: {sorted(allowed)}")
    return table


def _need(table: dict, key: str, where: str):
    if key not in table:
        raise SpecError(f"{where}: {key!r} is required")
    return table[key]


def _one_of(value, allowed, where: str):
    if value not in allowed:
        raise SpecError(f"{where}: {value!r} is not one of {list(allowed)}")
    return value


def _surface(name: str, t: dict) -> Surface:
    where = f"surfaces.{name}"
    kind = _one_of(_need(t, "kind", where), SURFACE_PARAMS, f"{where}.kind")
    _only(t, SURFACE_PARAMS[kind] | {"kind", "boundary"}, where)
    for key in SURFACE_PARAMS[kind] - {"center"}:
        _need(t, key, where)
    if "axis" in t:
        _one_of(t["axis"], ("x", "y", "z"), f"{where}.axis")
    _one_of(t.get("boundary", "transmission"), BOUNDARIES, f"{where}.boundary")
    return Surface(**{**t, **({"center": tuple(t["center"])} if "center" in t else {})})


def _material(name: str, t: dict) -> Material:
    where = f"materials.{name}"
    _only(t, {"composition", "fractions", "density", "temperature"}, where)
    composition = {str(k): float(v) for k, v in _need(t, "composition", where).items()}
    return Material(composition, float(_need(t, "density", where)), float(_need(t, "temperature", where)),
                    _one_of(t.get("fractions", "atom"), FRACTIONS, f"{where}.fractions"))


def _source(s: dict, transport: tuple) -> Source:
    _only(s, {"particle", "position", "ring", "direction", "energies", "probabilities"}, "source")
    if ("position" in s) == ("ring" in s):
        raise SpecError("source: give position or ring")
    direction = _need(s, "direction", "source")
    if direction != "isotropic":
        if len(direction) != 3 or not any(direction):
            raise SpecError("source.direction: 'isotropic' or a vector [u, v, w]")
        norm = sum(d * d for d in direction) ** 0.5
        direction = tuple(float(d) / norm for d in direction)
    ring = None
    if "ring" in s:
        r = _only(s["ring"], {"radius", "z"}, "source.ring")
        ring = (float(_need(r, "radius", "source.ring")), float(r.get("z", 0.0)))
    source = Source(
        particle=_one_of(_need(s, "particle", "source"), transport, "source.particle"),
        energies=tuple(map(float, _need(s, "energies", "source"))),
        probabilities=tuple(map(float, _need(s, "probabilities", "source"))),
        position=tuple(map(float, s["position"])) if "position" in s else None,
        ring=ring, direction=None if direction == "isotropic" else direction,
    )
    if len(source.energies) != len(source.probabilities):
        raise SpecError("source: one probability per energy")
    return source


def _tally(i: int, t: dict, cells: dict) -> Tally:
    where = f"tallies[{i}]"
    _only(t, {f.name for f in Tally.__dataclass_fields__.values()}, where)
    tally = Tally(
        name=_need(t, "name", where), cell=_need(t, "cell", where),
        particles=tuple(_need(t, "particles", where)), scores=tuple(t.get("scores", ())),
        reactions=bool(t.get("reactions", False)), exclude_mts=tuple(int(m) for m in t.get("exclude_mts", ())),
        group_structure=t.get("group_structure"),
        energy_bins=tuple(float(e) for e in t["energy_bins"]) if "energy_bins" in t else None,
    )
    if tally.cell not in cells:
        raise SpecError(f"{where}: no cell {tally.cell!r}")
    for p in tally.particles:
        _one_of(p, PARTICLES, f"{where}.particles")
    if not (tally.scores or tally.reactions):
        raise SpecError(f"{where}: give scores, reactions = true, or both")
    if tally.group_structure and tally.energy_bins:
        raise SpecError(f"{where}: give group_structure or energy_bins, not both")
    if tally.energy_bins and list(tally.energy_bins) != sorted(set(tally.energy_bins)):
        raise SpecError(f"{where}: energy_bins must increase")
    return tally


def load(path: Path | str, model: str | None = None) -> Spec:
    """Read and check the spec at ``path``. ``model`` names it (default: the
    two folders above the file, e.g. ``neutron/sphere``)."""
    path = Path(path)
    model = model or "/".join(path.parent.parts[-2:])
    with path.open("rb") as f:
        t = tomllib.load(f)
    where = str(path)
    _only(t, {"schema", "title", "summary", "libraries", "items", "transport", "run", "variants",
              "surfaces", "materials", "cells", "source", "tallies"}, where)
    if t.get("schema") != SCHEMA:
        raise SpecError(f"{where}: schema must be {SCHEMA}")
    libraries = tuple(_need(t, "libraries", where))
    items = _only(_need(t, "items", where), {"kind", "select"}, "items")
    item_kind = _one_of(_need(items, "kind", "items"), ITEM_KINDS, "items.kind")
    if item_kind == "cell":
        _only(items, {"kind"}, "items")
        item_select = None
    else:
        item_select = _one_of(_need(items, "select", "items"), ITEM_SELECTIONS, "items.select")
    transport = tuple(_one_of(p, PARTICLES, "transport") for p in _need(t, "transport", where))

    run = _only(_need(t, "run", where), {"batches", "seed", "particles", "decay_photons"}, "run")
    particles = {str(k): int(v) for k, v in _need(run, "particles", "run").items()}
    if set(particles) != set(libraries):
        raise SpecError(f"run.particles: give one count per library {list(libraries)}, found {sorted(particles)}")
    decay = None
    if "decay_photons" in run:
        d = _only(run["decay_photons"], {"timesteps", "source_rates"}, "run.decay_photons")
        decay = DecayPhotons(tuple(map(float, _need(d, "timesteps", "run.decay_photons"))),
                             tuple(map(float, _need(d, "source_rates", "run.decay_photons"))))
        if len(decay.timesteps) != len(decay.source_rates):
            raise SpecError("run.decay_photons: one source rate per timestep")

    variants = {k: tuple(v) for k, v in _only(t.get("variants", {}), set(VARIANTS), "variants").items()}
    for v in variants.get("electron_treatment", ()):
        _one_of(v, ELECTRON_TREATMENTS, "variants.electron_treatment")

    surfaces = {n: _surface(n, s) for n, s in _need(t, "surfaces", where).items()}
    materials = {n: _material(n, m) for n, m in _need(t, "materials", where).items()}
    cells = {}
    for n, c in _need(t, "cells", where).items():
        _only(c, {"region", "material"}, f"cells.{n}")
        cell = Cell(region=_need(c, "region", f"cells.{n}"), material=c.get("material"))
        missing = region_surfaces(cell.parsed_region) - set(surfaces)
        if missing:
            raise SpecError(f"cells.{n}: no surface(s) {sorted(missing)}")
        if cell.material is not None and cell.material not in materials:
            raise SpecError(f"cells.{n}: no material {cell.material!r}")
        cells[n] = cell

    uses_item = any(ITEM in m.composition for m in materials.values())
    if uses_item == (item_kind == "cell"):
        raise SpecError(f"{where}: " + ("a fixed model (kind = 'cell') has no '{item}'" if uses_item
                                        else "no material has '{item}'; a fixed model has items.kind = 'cell'"))
    source = _source(_need(t, "source", where), transport)

    tallies = tuple(_tally(i, x, cells) for i, x in enumerate(_need(t, "tallies", where)))
    names = [x.name for x in tallies]
    if len(set(names)) != len(names):
        raise SpecError(f"tallies: names must be unique, found {names}")
    if item_kind == "cell" and any(x.reactions for x in tallies):
        raise SpecError("tallies: reactions = true scores the item's reactions, so a fixed model cannot use it")

    return Spec(
        model=model, title=_need(t, "title", where), summary=_need(t, "summary", where),
        libraries=libraries,
        item_kind=item_kind, item_select=item_select,
        transport=transport, batches=int(_need(run, "batches", "run")), particles=particles,
        seed=int(run.get("seed", 1)), decay_photons=decay, variants=variants,
        surfaces=surfaces, materials=materials, cells=cells, source=source, tallies=tallies,
    )
