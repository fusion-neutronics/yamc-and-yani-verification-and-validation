"""Write each inventory benchmark's ``cases.json`` from its ``data/``: one flux-driven problem per experiment.

    python experiments/inventory/build_cases.py

Each case is what was measured, as a code-neutral problem (see ``vv.spec``): the
material as loaded, the irradiation and the cooling steps to each measured time,
the neutron field, and the parameters ``vv.quantities`` derives the measured
quantity with. A field's ``values`` are its shape (summing to one), and each
step's ``flux_scale`` its total flux. The items are those with a measurement
record. ``tests/test_benchmarks.py`` checks the files match this script.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPERATURE = 294.0
UNIT_SECONDS = {"minutes": 60.0, "hours": 3600.0, "days": 86400.0}


def _load(folder: str, name: str) -> dict:
    return json.loads((HERE / folder / "data" / name).read_text())


def _measured(folder: str) -> list[str]:
    return [json.loads(p.read_text())["item"] for p in sorted((HERE / folder / "measurement").glob("*.json"))]


def _field(edges, flux) -> dict:
    total = sum(flux)
    return {"energy_bins": list(edges), "values": [f / total for f in flux]}


def _steps_to(times) -> list[float]:
    """The cooling steps that land on each measured time after the irradiation."""
    return [b - a for a, b in zip([0.0, *times], times)]


def fns_decay_heat() -> dict:
    """1 g foils in a 14 MeV field, their decay heat measured as they cool."""
    doc = _load("fns_decay_heat", "fns_data.json")
    edges = _load("fns_decay_heat", "ccfe_709_boundaries.json")["boundaries_eV"]
    cases = {}
    for item in _measured("fns_decay_heat"):
        foil, campaign = item.split("/")
        c = doc["cases"][foil][campaign]
        irradiation = c["irradiation_s_and_flux"]
        cooling = _steps_to([t * UNIT_SECONDS[c["time_unit"]] for t in c["times"]])
        cases[item] = {
            "materials": {"foil": {"composition": c["composition_mass_fraction"], "fractions": "mass",
                                   "density": c["density_g_per_cm3"], "temperature": TEMPERATURE}},
            "depletion": {"volume": c["mass_g"] / c["density_g_per_cm3"],
                          "timesteps": [s for s, _ in irradiation] + cooling,
                          "flux": f"position-{c['position']}",
                          "flux_scale": [f for _, f in irradiation] + [0.0] * len(cooling)},
            "measure": {"from_step": len(irradiation)},
        }
    fluxes = {f"position-{p}": _field(edges, s) for p, s in sorted(doc["spectra_by_position"].items())}
    return {"cases": cases, "fluxes": fluxes}


PULSE_SECONDS, PULSE_FLUX = 1e-4, 1e21


def effective_cross_sections() -> dict:
    """One target nuclide in a short pulse of each field: the products per target atom per unit fluence.

    The pulse is short and the products few enough to stay linear in the
    fluence, so the answer is the spectrum-averaged cross section; density and
    volume cancel."""
    doc = _load("effective_cross_sections", "rr_data.json")
    rows = {f"{r['spectrum']}/{r['reaction']}": r for r in doc["reactions"]}
    cases = {}
    for item in _measured("effective_cross_sections"):
        r = rows[item]
        cases[item] = {
            "materials": {"target": {"composition": {r["target"]: 1.0}, "density": 1.0,
                                     "temperature": TEMPERATURE}},
            "depletion": {"volume": 1.0, "timesteps": [PULSE_SECONDS], "flux": r["spectrum"],
                          "flux_scale": [PULSE_FLUX]},
            "measure": {"target": r["target"], "products": r["products"]},
        }
    used = sorted({r["spectrum"] for r in rows.values()})
    fluxes = {n: _field(doc["spectra"][n]["boundaries_eV"], doc["spectra"][n]["flux_n_per_cm2_s"]) for n in used}
    return {"cases": cases, "fluxes": fluxes}


FISSION_FLUENCE, BURST_SECONDS = 1e16, 1e-6


def fission_decay_heat() -> dict:
    """A trace of fissile nuclide fissioned in a burst or a finite irradiation, its decay heat per fission.

    The fluence is held at 1e16 n/cm2 whatever the irradiation, so every sample
    burns by the same negligible fraction and stays a trace."""
    doc = _load("fission_decay_heat", "fission_data.json")
    edges = _load("fns_decay_heat", "ccfe_709_boundaries.json")["boundaries_eV"]
    cases = {}
    for item in _measured("fission_decay_heat"):
        system, dataset = item.split("/")
        parent, field = system.split("_", 1)
        c = doc["cases"][system][dataset]
        irradiation = c["irradiation_s"] or BURST_SECONDS
        cooling = _steps_to(c["times_s"])
        cases[item] = {
            "materials": {"sample": {"composition": {c.get("nuclide", parent): 1.0}, "density": 19.0,
                                     "temperature": TEMPERATURE}},
            "depletion": {"timesteps": [irradiation] + cooling, "flux": c.get("field", field),
                          "flux_scale": [FISSION_FLUENCE / irradiation] + [0.0] * len(cooling)},
            # A burst is published as t*f(t), a finite irradiation per unit fission rate.
            "measure": {"scale": c["irradiation_s"] or "time"},
        }
    assert all(f["group_structure"] == "CCFE-709" for f in doc["fields"].values())
    fluxes = {n: _field(edges, f["flux"]) for n, f in sorted(doc["fields"].items())}
    return {"cases": cases, "fluxes": fluxes}


BENCHMARKS = {"fns_decay_heat": fns_decay_heat, "effective_cross_sections": effective_cross_sections,
              "fission_decay_heat": fission_decay_heat}


def text(doc: dict) -> str:
    return json.dumps(doc, indent=1) + "\n"


if __name__ == "__main__":
    for folder, build in BENCHMARKS.items():
        (HERE / folder / "cases.json").write_text(text(build()))
        print(folder, len(build()["cases"]), "cases")
