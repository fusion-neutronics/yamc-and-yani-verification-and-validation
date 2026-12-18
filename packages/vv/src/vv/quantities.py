"""What a case model is compared on: the quantity its experiment measured, one value per point.

A code's runner returns raw depletion results, the densities at the end of each
step and, where the spec asks, each step's decay heat by nuclide (W) and the
fissions over the schedule. :func:`derive` turns those into the measured
quantity with the case's ``measure`` parameters, so every code is compared
through the same derivation; ``vv.job`` stores it as the record's ``values``.
A reference record (a measurement, or a code's published result) holds the
quantity itself under the key :data:`QUANTITIES` names, and :func:`values`
reads either.

The quantities, and the case parameters each takes:

``decay_heat_per_gram``
    Decay heat per gram of the material as loaded (uW/g) at the end of each step
    from ``from_step`` on: the cooling times a foil was measured at.
``effective_cross_section``
    The spectrum-averaged cross section (b) for making ``products`` from
    ``target``: the products' atoms per target atom at the end, per unit fluence.
    The listed products are summed, as a measurement of a bare product counts
    its ground and isomeric states together.
``decay_heat_per_fission``
    Decay heat of the nuclides lighter than ``below_mass_number`` (the fission
    products, not the parent's capture chain) per fission over the irradiation,
    in MeV per fission per second, at each step from ``from_step`` on, then
    multiplied by ``scale``: ``"time"``, the time since the irradiation ended
    (a burst is published as t*f(t)), or a number, the irradiation length (a
    finite irradiation is published per unit fission rate).
"""

from __future__ import annotations

import itertools
import re

MEV_PER_JOULE = 6.241509074e12
BARN = 1e-24
_A = re.compile(r"[A-Za-z]+(\d+)")


def _mass(problem) -> float:
    d = problem.depletion
    return problem.materials[d.material].density * d.volume


def _fluence(d) -> float:
    rate = sum(d.flux)
    return sum(rate * s * dt for s, dt in zip(d.flux_scale, d.timesteps))


def decay_heat_per_gram(problem, results) -> list[float]:
    m = problem.measure
    return [sum(h.values()) / _mass(problem) * 1e6 for h in results["decay_heat"][m["from_step"]:]]


def effective_cross_section(problem, results) -> list[float]:
    m, final = problem.measure, results["densities"][-1]
    target = final.get(m["target"])
    if not target:
        raise ValueError(f"no {m['target']} left at the end, which cannot be right")
    return [sum(final.get(p, 0.0) for p in m["products"]) / target / _fluence(problem.depletion) / BARN]


def decay_heat_per_fission(problem, results) -> list[float]:
    m, d = problem.measure, problem.depletion
    if not results["fissions"] > 0:
        raise ValueError("no fissions over the irradiation, so nothing is per fission")

    def light(n):
        a = _A.match(n)
        return a is None or int(a.group(1)) < m["below_mass_number"]  # unparseable: kept, not lost

    heat = [sum(w for n, w in h.items() if light(n)) for h in results["decay_heat"][m["from_step"]:]]
    times = itertools.accumulate(d.timesteps[m["from_step"]:])
    scale = [float(m["scale"])] * len(heat) if m["scale"] != "time" else list(times)
    return [q * MEV_PER_JOULE / results["fissions"] * s for q, s in zip(heat, scale)]


QUANTITIES = {
    "decay_heat_per_gram": ("heat_uW_per_g", decay_heat_per_gram),
    "effective_cross_section": ("barns", effective_cross_section),
    "decay_heat_per_fission": ("total_MeV_per_fission_s", decay_heat_per_fission),
}
"""Each quantity: the key a reference record holds it under, and its derivation from a code's results."""


def derive(problem, results) -> list[float]:
    """``problem``'s quantity from a code's raw ``results``."""
    return QUANTITIES[problem.measure["quantity"]][1](problem, results)


def values(quantity: str, results: dict) -> list[float | None]:
    """The quantity a record's ``results`` hold: a code's derived ``values``, or a reference's own."""
    if "values" in results:
        return results["values"]
    v = results[QUANTITIES[quantity][0]]
    return v if isinstance(v, list) else [v]
