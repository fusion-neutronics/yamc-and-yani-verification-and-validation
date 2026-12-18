"""Code-neutral model specs: what a benchmark simulates, read from its ``spec.toml``.

A spec describes the problem, never a code. Each code has a builder that reads
it: OpenMC's in this repository's ``runners/``, yamc's in yamc-and-yani's
``vv/``. :func:`load` reads and checks a spec, and :meth:`Spec.problem` makes it
concrete for one library, item and variant: the :class:`Problem` a builder
turns into a model, and whose :meth:`~Problem.settings` fingerprint the records.

Units: lengths in cm, energies in eV, densities in g/cm3, temperatures in K,
times in s, volumes in cm3, source rates in particles/s, fluxes in n/cm2/s.

A spec file holds::

    schema = 1
    title = "..."                     # one line
    summary = "..."                   # what the model is and what it tests
    libraries = ["endf-b8.1", ...]
    items = {kind = "nuclide", select = "all"}   # or {kind = "cell"}: a fixed model,
                                      # or {kind = "case"}: the cases in cases.json
    data = "../libraries.toml"        # optional: each library's evaluations, by part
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
    [source] or [[source]]            particle; position = [x, y, z] or
                                      ring = {radius, z} (about the z axis);
                                      direction = "isotropic" or [u, v, w];
                                      energies (discrete) or energy_bins
                                      (histogram), with probabilities; strength
    [[tallies]]                       name, cell or surface, particles, scores,
                                      reactions, energy bins
    [depletion]                       material, volume, timesteps, and either
                                      source_rates (transport-coupled) or
                                      flux = {energy_bins, values} and flux_scale
                                      (flux-driven: no transport, so no run,
                                      surfaces, cells, source or tallies);
                                      decay_heat = true and fissions = true
                                      add those to the results
    [measure]                         quantity: what a case model is compared
                                      on, and parameters its cases share (see
                                      vv.quantities)
    [grading]                         optional bands = [excellent, good, fair]:
                                      upper edges that replace vv.grading.BANDS

``"{item}"`` in a material's composition stands for the item being run: a
nuclide or element model runs once per item. A case model (``kind = "case"``)
runs once per case of ``cases.json`` beside the spec, each an experiment of its
own: ``{"cases": {name: {"materials": {...}, "depletion": {...}, "measure":
{...}}}, "fluxes": {name: {"energy_bins", "values"}}}``. A case's materials
replace the spec's, its depletion and measure keys are laid over the spec's,
and its ``flux`` may name one of the shared ``fluxes``. A fixed model (``kind = "cell"``)
has no ``"{item}"`` and runs once; its items are the cells its tallies score
in, and each is filed as its own record.

Regions are written as half-spaces of named surfaces: ``-s`` is inside or below
``s``, ``+s`` outside or above it, joined by ``&`` (intersection), ``|``
(union) and ``~`` (complement), with parentheses. :func:`fold_region` walks a
parsed region with each code's own operations.

Several sources (``[[source]]``) are sampled in proportion to their
``strength`` (default 1), and results are per unit strength: with a neutron
source of strength 1 and its gammas at 0.0862, they are per source neutron.

A tally gives one result per score, summed over its ``particles`` and over its
cell, and per energy group when it has ``group_structure`` or ``energy_bins``.
A tally on a ``surface`` scores ``current``: the particles crossing it from its
``-`` side to its ``+`` side, less those crossing back, by their energy as they
cross. On a vacuum boundary none cross back, so it is the leakage.
``reactions = true`` adds a score for every reaction MT the item's evaluation
has, apart from ``exclude_mts``; the builder reads that list from the library,
so :meth:`Problem.tally_scores` takes it as an argument.

A depletion model reports the nuclide densities (atom/b-cm) of one material at
the end of each timestep. Transport-coupled, it re-runs the model's transport
at each irradiating step, with the source emitting ``source_rates`` particles
per second. Flux-driven, the material sits in ``flux`` scaled by each step's
``flux_scale``, and nothing is transported. With ``decay_heat = true`` the
results add each step's decay heat by nuclide (W), and with ``fissions = true``
the fissions in the material over the whole schedule.

``data`` names a TOML file of the evaluations each library is made of, one
table per library with ``cross_sections``, ``reactions``, ``branching``,
``decay`` and ``fission_yields``: an inventory code reads these separately, so
a library there is a combination of them.
"""

from __future__ import annotations

import itertools
import json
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
ITEM_KINDS = ("nuclide", "element", "cell", "case")
DATA_PARTS = ("cross_sections", "reactions", "branching", "decay", "fission_yields")
# all: every item the library has data for, for the source particle.
# activates: the nuclides whose activation products emit decay photons.
# stable: the nuclides the library's depletion chain holds as stable.
# A list names the items instead.
ITEM_SELECTIONS = ("all", "activates", "stable")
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
    energies: tuple[float, ...]  # discrete lines, or a histogram's edges
    probabilities: tuple[float, ...]  # per line, or per histogram bin
    histogram: bool = False
    strength: float = 1.0
    position: tuple[float, float, float] | None = None  # a point, or
    ring: tuple[float, float] | None = None  # (radius, z): a ring about the z axis
    direction: tuple[float, float, float] | None = None  # None: isotropic


@dataclass(frozen=True)
class Tally:
    name: str
    cell: str | None  # a cell tally, or
    surface: str | None  # a surface-current tally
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
class Depletion:
    """A material's nuclide densities through a schedule: transport-coupled or flux-driven."""

    material: str
    volume: float
    timesteps: tuple[float, ...]
    source_rates: tuple[float, ...] | None = None  # coupled
    flux_bins: tuple[float, ...] | None = None  # flux-driven: group edges
    flux: tuple[float, ...] | None = None  # flux-driven: per group, while irradiating
    flux_scale: tuple[float, ...] | None = None  # flux-driven: per timestep
    decay_heat: bool = False  # report each step's decay heat by nuclide
    fissions: bool = False  # report the fissions over the schedule

    @property
    def coupled(self) -> bool:
        return self.source_rates is not None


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
    sources: tuple[Source, ...]  # none for a flux-driven depletion
    tallies: tuple[Tally, ...]
    depletion: Depletion | None = None
    data: dict[str, str] | None = None  # the library's evaluations by part, where the spec names them
    measure: dict | None = None  # a case model's quantity, with the case's parameters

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
    item_select: str | tuple[str, ...] | None  # a selection, the items themselves, or None for a fixed model
    transport: tuple[str, ...]
    batches: int
    particles: dict[str, int]
    seed: int
    decay_photons: DecayPhotons | None
    variants: dict[str, tuple[str, ...]]
    surfaces: dict[str, Surface]
    materials: dict[str, Material]
    cells: dict[str, Cell]
    sources: tuple[Source, ...]
    tallies: tuple[Tally, ...] = field(default=())
    depletion: Depletion | None = None
    bands: tuple[float, float, float] | None = None  # grading band edges; None: vv.grading.BANDS
    data: dict[str, dict[str, str]] = field(default_factory=dict)  # library -> evaluations by part
    measure: dict | None = None  # a case model's quantity, and parameters every case shares
    cases: dict[str, tuple[dict, Depletion, dict]] = field(default_factory=dict)  # case -> materials, depletion, measure

    @property
    def fixed(self) -> bool:
        return self.item_kind == "cell"

    def cells_tallied(self) -> list[str]:
        """A fixed model's items: the cells its tallies score in, in tally order."""
        return list(dict.fromkeys(t.cell for t in self.tallies if t.cell))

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
        if isinstance(self.item_select, tuple) and item not in self.item_select:
            raise SpecError(f"{self.model}: no item {item!r}; the spec has {list(self.item_select)}")
        if self.item_kind == "case" and item not in self.cases:
            raise SpecError(f"{self.model}: no case {item!r}")
        if variant not in self.variant_list():
            raise SpecError(f"{self.model}: no variant {variant!r}; the spec has {self.variant_list()}")
        materials, depletion, measure = self.cases.get(item) or (self.materials, self.depletion, None)
        materials = {
            name: replace(m, composition={(item if k == ITEM else k): v for k, v in m.composition.items()})
            for name, m in materials.items()
        }
        return Problem(
            model=self.model, library=library, item=item, transport=self.transport,
            batches=self.batches, particles=self.particles.get(library, 0), seed=self.seed,
            electron_treatment=variant.get("electron_treatment"), decay_photons=self.decay_photons,
            surfaces=self.surfaces, materials=materials, cells=self.cells,
            sources=self.sources, tallies=self.tallies, depletion=depletion, data=self.data.get(library),
            measure={**self.measure, **measure} if self.measure else None,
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


def _increasing(values, where: str) -> tuple[float, ...]:
    values = tuple(map(float, values))
    if list(values) != sorted(set(values)):
        raise SpecError(f"{where} must increase")
    return values


def _depletion(t: dict, materials: dict, fluxes: dict | None = None, where: str = "depletion") -> Depletion:
    _only(t, {"material", "volume", "timesteps", "source_rates", "flux", "flux_scale", "decay_heat", "fissions"}, where)
    if isinstance(t.get("flux"), str):
        if t["flux"] not in (fluxes or {}):
            raise SpecError(f"{where}.flux: no shared flux {t['flux']!r}")
        t = {**t, "flux": fluxes[t["flux"]]}
    material = _need(t, "material", where)
    if material not in materials:
        raise SpecError(f"{where}: no material {material!r}")
    timesteps = tuple(map(float, _need(t, "timesteps", where)))
    if ("source_rates" in t) == ("flux" in t):
        raise SpecError(f"{where}: give source_rates (transport-coupled) or flux (flux-driven)")
    d = Depletion(material=material, volume=float(_need(t, "volume", where)), timesteps=timesteps,
                  decay_heat=bool(t.get("decay_heat", False)), fissions=bool(t.get("fissions", False)))
    if "source_rates" in t:
        _only(t, {"material", "volume", "timesteps", "source_rates"}, where)
        d = replace(d, source_rates=tuple(map(float, t["source_rates"])))
        steps = d.source_rates
    else:
        f = _only(t["flux"], {"energy_bins", "values"}, f"{where}.flux")
        d = replace(d, flux_bins=_increasing(_need(f, "energy_bins", f"{where}.flux"), f"{where}.flux.energy_bins"),
                    flux=tuple(map(float, _need(f, "values", f"{where}.flux"))),
                    flux_scale=tuple(map(float, _need(t, "flux_scale", where))))
        if len(d.flux) != len(d.flux_bins) - 1:
            raise SpecError(f"{where}.flux: one value per group, between each pair of energy_bins")
        steps = d.flux_scale
    if len(steps) != len(timesteps):
        raise SpecError(f"{where}: one {'source rate' if d.coupled else 'flux scale'} per timestep")
    return d


def _source(s: dict, transport: tuple, where: str = "source") -> Source:
    _only(s, {"particle", "position", "ring", "direction", "energies", "energy_bins", "probabilities", "strength"},
          where)
    if ("position" in s) == ("ring" in s):
        raise SpecError(f"{where}: give position or ring")
    if ("energies" in s) == ("energy_bins" in s):
        raise SpecError(f"{where}: give energies (discrete) or energy_bins (a histogram)")
    direction = _need(s, "direction", where)
    if direction != "isotropic":
        if len(direction) != 3 or not any(direction):
            raise SpecError(f"{where}.direction: 'isotropic' or a vector [u, v, w]")
        norm = sum(d * d for d in direction) ** 0.5
        direction = tuple(float(d) / norm for d in direction)
    ring = None
    if "ring" in s:
        r = _only(s["ring"], {"radius", "z"}, f"{where}.ring")
        ring = (float(_need(r, "radius", f"{where}.ring")), float(r.get("z", 0.0)))
    histogram = "energy_bins" in s
    source = Source(
        particle=_one_of(_need(s, "particle", where), transport, f"{where}.particle"),
        energies=_increasing(s["energy_bins"], f"{where}.energy_bins") if histogram
        else tuple(map(float, s["energies"])),
        probabilities=tuple(map(float, _need(s, "probabilities", where))),
        histogram=histogram, strength=float(s.get("strength", 1.0)),
        position=tuple(map(float, s["position"])) if "position" in s else None,
        ring=ring, direction=None if direction == "isotropic" else direction,
    )
    if len(source.probabilities) != len(source.energies) - histogram:
        raise SpecError(f"{where}: one probability per " + ("histogram bin" if histogram else "energy"))
    if source.strength <= 0:
        raise SpecError(f"{where}.strength must be positive")
    return source


def _tally(i: int, t: dict, cells: dict, surfaces: dict) -> Tally:
    where = f"tallies[{i}]"
    _only(t, {f.name for f in Tally.__dataclass_fields__.values()}, where)
    if ("cell" in t) == ("surface" in t):
        raise SpecError(f"{where}: give a cell or a surface")
    tally = Tally(
        name=_need(t, "name", where), cell=t.get("cell"), surface=t.get("surface"),
        particles=tuple(_need(t, "particles", where)), scores=tuple(t.get("scores", ())),
        reactions=bool(t.get("reactions", False)), exclude_mts=tuple(int(m) for m in t.get("exclude_mts", ())),
        group_structure=t.get("group_structure"),
        energy_bins=tuple(float(e) for e in t["energy_bins"]) if "energy_bins" in t else None,
    )
    if tally.cell is not None and tally.cell not in cells:
        raise SpecError(f"{where}: no cell {tally.cell!r}")
    if tally.surface is not None:
        if tally.surface not in surfaces:
            raise SpecError(f"{where}: no surface {tally.surface!r}")
        if tally.scores != ("current",) or tally.reactions:
            raise SpecError(f"{where}: a surface tally scores current alone")
    elif "current" in tally.scores:
        raise SpecError(f"{where}: current is scored on a surface")
    for p in tally.particles:
        _one_of(p, PARTICLES, f"{where}.particles")
    if not (tally.scores or tally.reactions):
        raise SpecError(f"{where}: give scores, reactions = true, or both")
    if tally.group_structure and tally.energy_bins:
        raise SpecError(f"{where}: give group_structure or energy_bins, not both")
    if tally.energy_bins:
        _increasing(tally.energy_bins, f"{where}: energy_bins")
    return tally


def _bands(table: dict | None) -> tuple[float, float, float] | None:
    if table is None:
        return None
    edges = tuple(float(e) for e in _need(_only(table, {"bands"}, "grading"), "bands", "grading"))
    if len(edges) != 3 or not 0 < edges[0] < edges[1] < edges[2] < float("inf"):
        raise SpecError("grading.bands: three increasing positive edges, the upper edges of Excellent, Good and Fair")
    return edges


def _merge(base: dict, over: dict) -> dict:
    return {**base, **over}


def _case_spec(t: dict, path: Path, model: str, libraries: tuple) -> Spec:
    """A spec whose items are the cases of the ``cases.json`` beside it: flux-driven, nothing transported."""
    where = str(path)
    _only(t["items"], {"kind"}, "items")
    transported = {"transport", "run", "variants", "surfaces", "cells", "source", "tallies"} & set(t)
    if transported:
        raise SpecError(f"{where}: a case model transports nothing, so it has no {sorted(transported)}")
    data = {}
    if "data" in t:
        with (path.parent / t["data"]).open("rb") as f:
            table = tomllib.load(f)
        for lib in libraries:
            parts = _only(_need(table, lib, f"data {t['data']}"), set(DATA_PARTS), f"data {t['data']}: {lib}")
            data[lib] = {k: str(_need(parts, k, f"data {t['data']}: {lib}")) for k in DATA_PARTS}
    from .quantities import QUANTITIES

    measure = t.get("measure")
    if measure is not None:
        _one_of(_need(measure, "quantity", "measure"), QUANTITIES, "measure.quantity")
    found = path.parent / "cases.json"
    if not found.is_file():
        raise SpecError(f"{where}: a case model needs {found}")
    doc = json.loads(found.read_text())
    _only(doc, {"cases", "fluxes"}, str(found))
    cases = {}
    for name, c in _need(doc, "cases", str(found)).items():
        w = f"{found}: {name}"
        _only(c, {"materials", "depletion", "measure"}, w)
        materials = {n: _material(n, m) for n, m in _merge(t.get("materials", {}), c.get("materials", {})).items()}
        depletion = _depletion(_merge(t.get("depletion", {}), c.get("depletion", {})), materials,
                               doc.get("fluxes"), f"{w}: depletion")
        if depletion.coupled:
            raise SpecError(f"{w}: a case model is flux-driven")
        cases[name] = (materials, depletion, c.get("measure", {}))
    if not cases:
        raise SpecError(f"{found}: no cases")
    return Spec(model=model, title=_need(t, "title", where), summary=_need(t, "summary", where),
                libraries=libraries, item_kind="case", item_select=None, materials={}, depletion=None,
                bands=_bands(t.get("grading")), transport=(), batches=0, particles={}, seed=0, decay_photons=None,
                variants={}, surfaces={}, cells={}, sources=(), data=data,
                measure=measure, cases=cases)


def load(path: Path | str, model: str | None = None) -> Spec:
    """Read and check the spec at ``path``. ``model`` names it (default: the
    two folders above the file, e.g. ``neutron/sphere``)."""
    path = Path(path)
    model = model or "/".join(path.parent.parts[-2:])
    with path.open("rb") as f:
        t = tomllib.load(f)
    where = str(path)
    _only(t, {"schema", "title", "summary", "libraries", "items", "transport", "run", "variants",
              "surfaces", "materials", "cells", "source", "tallies", "depletion", "grading", "data", "measure"}, where)
    if t.get("schema") != SCHEMA:
        raise SpecError(f"{where}: schema must be {SCHEMA}")
    libraries = tuple(_need(t, "libraries", where))
    items = _only(_need(t, "items", where), {"kind", "select"}, "items")
    item_kind = _one_of(_need(items, "kind", "items"), ITEM_KINDS, "items.kind")
    if item_kind == "case":
        return _case_spec(t, path, model, libraries)
    if {"data", "measure"} & set(t):
        raise SpecError(f"{where}: data and measure are for a case model (items.kind = 'case')")
    if item_kind == "cell":
        _only(items, {"kind"}, "items")
        item_select = None
    else:
        item_select = _need(items, "select", "items")
        if isinstance(item_select, list):
            if not item_select or not all(isinstance(x, str) for x in item_select):
                raise SpecError("items.select: a selection or a list of item names")
            item_select = tuple(item_select)
        else:
            _one_of(item_select, ITEM_SELECTIONS, "items.select")
    materials = {n: _material(n, m) for n, m in _need(t, "materials", where).items()}
    uses_item = any(ITEM in m.composition for m in materials.values())
    if uses_item == (item_kind == "cell"):
        raise SpecError(f"{where}: " + ("a fixed model (kind = 'cell') has no '{item}'" if uses_item
                                        else "no material has '{item}'; a fixed model has items.kind = 'cell'"))
    depletion = _depletion(t["depletion"], materials) if "depletion" in t else None
    common = dict(model=model, title=_need(t, "title", where), summary=_need(t, "summary", where),
                  libraries=libraries, item_kind=item_kind, item_select=item_select,
                  materials=materials, depletion=depletion, bands=_bands(t.get("grading")))
    if depletion is not None and not depletion.coupled:
        transported = {"transport", "run", "variants", "surfaces", "cells", "source", "tallies"} & set(t)
        if transported:
            raise SpecError(f"{where}: a flux-driven depletion transports nothing, so it has no {sorted(transported)}")
        return Spec(**common, transport=(), batches=0, particles={}, seed=0, decay_photons=None, variants={},
                    surfaces={}, cells={}, sources=())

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

    tables = _need(t, "source", where)
    sources = tuple(_source(x, transport, f"source[{i}]") for i, x in enumerate(tables)) if isinstance(tables, list) \
        else (_source(tables, transport),)
    if not sources:
        raise SpecError("source: give at least one")
    if depletion is not None and depletion.material not in {c.material for c in cells.values()}:
        raise SpecError(f"depletion: no cell holds material {depletion.material!r}")

    tally_tables = t.get("tallies", []) if depletion is not None else _need(t, "tallies", where)
    tallies = tuple(_tally(i, x, cells, surfaces) for i, x in enumerate(tally_tables))
    names = [x.name for x in tallies]
    if len(set(names)) != len(names):
        raise SpecError(f"tallies: names must be unique, found {names}")
    if item_kind == "cell" and any(x.reactions for x in tallies):
        raise SpecError("tallies: reactions = true scores the item's reactions, so a fixed model cannot use it")

    return Spec(
        **common, transport=transport, batches=int(_need(run, "batches", "run")), particles=particles,
        seed=int(run.get("seed", 1)), decay_photons=decay, variants=variants,
        surfaces=surfaces, cells=cells, sources=sources, tallies=tallies,
    )
