"""Build and run a spec's problem in OpenMC.

:func:`build` turns a :class:`vv.spec.Problem` into an ``openmc.Model``, and
:func:`run` runs it and returns the results in the shape every code's runner
returns, so the comparison never needs to know which code made them::

    {"tallies": {tally: {score: {"mean": array, "std": array}}},
     "energy_bins": {tally: array},           # spectrum tallies only
     "particles_per_second": float,
     "radionuclides": [...]}                  # D1S only

A scalar score's mean is a 0-d array, a spectrum's is one value per group, and a
D1S spectrum's is one row per timestep. Each score is its own OpenMC tally, so
OpenMC picks each score's estimator as it would alone.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import openmc
import openmc.data
from vv.spec import Problem, fold_region


def reaction_mts(cross_sections: Path | str, nuclide: str) -> list[int]:
    """The reaction MTs ``nuclide``'s evaluation has, from the library's ``cross_sections.xml``."""
    library = openmc.data.DataLibrary.from_xml(cross_sections)
    entry = library.get_by_material(nuclide, data_type="neutron")
    if entry is None:
        raise KeyError(f"{nuclide} has no neutron data in {cross_sections}")
    return sorted(openmc.data.IncidentNeutron.from_hdf5(entry["path"]).reactions)


def _surface(s):
    kw = {"boundary_type": s.boundary}
    if s.kind == "sphere":
        x0, y0, z0 = s.center
        return openmc.Sphere(x0=x0, y0=y0, z0=z0, r=s.radius, **kw)
    if s.kind == "cylinder":
        return {"x": openmc.XCylinder, "y": openmc.YCylinder, "z": openmc.ZCylinder}[s.axis](r=s.radius, **kw)
    return {"x": openmc.XPlane, "y": openmc.YPlane, "z": openmc.ZPlane}[s.axis](s.offset, **kw)


def _energy_filter(tally) -> openmc.EnergyFilter | None:
    if tally.group_structure:
        return openmc.EnergyFilter.from_group_structure(tally.group_structure)
    if tally.energy_bins:
        return openmc.EnergyFilter(list(tally.energy_bins))
    return None


def build(problem: Problem, reaction_mts_of_item=()) -> tuple[openmc.Model, dict]:
    """The OpenMC model of ``problem``, and its tallies keyed ``(tally, score)``.

    ``reaction_mts_of_item`` is the item's reaction MTs, for a tally with
    ``reactions = true`` (see :func:`reaction_mts`).
    """
    openmc.reset_auto_ids()
    surfaces = {name: _surface(s) for name, s in problem.surfaces.items()}
    materials = {}
    for name, m in problem.materials.items():
        mat = openmc.Material(name=name, temperature=m.temperature)
        percent_type = {"atom": "ao", "mass": "wo"}[m.fractions]
        for key, fraction in m.composition.items():
            # An element is a symbol alone; a nuclide carries its mass number.
            (mat.add_nuclide if any(c.isdigit() for c in key) else mat.add_element)(key, fraction, percent_type)
        mat.set_density("g/cm3", m.density)
        materials[name] = mat
    cells = {
        name: openmc.Cell(
            name=name,
            fill=materials[c.material] if c.material else None,
            region=fold_region(
                c.parsed_region,
                lambda sign, s: -surfaces[s] if sign == "-" else +surfaces[s],
                lambda a, b: a & b, lambda a, b: a | b, lambda a: ~a,
            ),
        )
        for name, c in problem.cells.items()
    }

    src = problem.source
    if src.ring:
        radius, z = src.ring
        space = openmc.stats.CylindricalIndependent(
            r=openmc.stats.Discrete([radius], [1.0]), phi=openmc.stats.Uniform(0.0, 2 * np.pi),
            z=openmc.stats.Discrete([z], [1.0]), origin=(0.0, 0.0, 0.0))
    else:
        space = openmc.stats.Point(src.position)
    source = openmc.IndependentSource(
        space=space,
        angle=openmc.stats.Monodirectional(src.direction) if src.direction else openmc.stats.Isotropic(),
        energy=openmc.stats.Discrete(list(src.energies), list(src.probabilities)),
        particle=src.particle,
    )
    settings = openmc.Settings(
        particles=problem.particles, batches=problem.batches, source=source, seed=problem.seed,
        run_mode="fixed source", output={"tallies": False, "summary": False},
    )
    settings.verbosity = 1
    settings.photon_transport = "photon" in problem.transport
    if problem.electron_treatment:
        settings.electron_treatment = problem.electron_treatment
    if problem.decay_photons:
        settings.use_decay_photons = True

    tallies = {}
    for t in problem.tallies:
        filters = [openmc.CellFilter(cells[t.cell]), openmc.ParticleFilter(list(t.particles))]
        energy = _energy_filter(t)
        if energy is not None:
            filters.append(energy)
        for score in problem.tally_scores(t, reaction_mts_of_item):
            tallies[(t.name, score)] = openmc.Tally(name=f"{t.name}/{score}", filters=filters, scores=[score])

    model = openmc.Model(
        geometry=openmc.Geometry(list(cells.values())),
        materials=openmc.Materials(materials.values()),
        settings=settings,
        tallies=openmc.Tallies(tallies.values()),
    )
    return model, tallies


def run(problem: Problem, cross_sections: Path | str, chain_file: Path | str | None = None) -> dict:
    """Run ``problem`` with the library at ``cross_sections`` and return its results.

    ``chain_file`` is the library's depletion chain, needed for D1S.
    """
    openmc.config["cross_sections"] = str(cross_sections)
    reactions = any(t.reactions for t in problem.tallies)
    model, tallies = build(problem, reaction_mts(cross_sections, problem.item) if reactions else ())

    radionuclides = None
    if problem.decay_photons:
        from openmc.deplete import d1s

        if chain_file is None:
            raise ValueError(f"{problem.model} transports decay photons, so it needs the library's chain_file")
        openmc.config["chain_file"] = str(chain_file)
        d1s.prepare_tallies(model=model)
        radionuclides = d1s.get_radionuclides(model)

    with tempfile.TemporaryDirectory() as tmp:
        statepoint = model.run(cwd=tmp, output=False)
        with openmc.StatePoint(statepoint) as sp:
            elapsed = sp.runtime["transport"]
            done = {key: sp.get_tally(name=t.name) for key, t in tallies.items()}

    by_name = {t.name: t for t in problem.tallies}

    def particles_summed(mean, std, tally):
        # One cell, so the bins are particles x groups: sum over the particles.
        n = len(by_name[tally].particles)
        return mean.reshape(n, -1).sum(axis=0), np.sqrt((std.reshape(n, -1) ** 2).sum(axis=0))

    if radionuclides is not None:
        tcf = d1s.time_correction_factors(
            nuclides=radionuclides, timesteps=list(problem.decay_photons.timesteps),
            source_rates=list(problem.decay_photons.source_rates), timestep_units="s",
        )
        steps = range(1, len(problem.decay_photons.timesteps) + 1)

    results = {"tallies": {}, "energy_bins": {},
               "particles_per_second": problem.particles * problem.batches / elapsed}
    for (name, score), t in done.items():
        if radionuclides is None:
            mean, std = particles_summed(t.mean, t.std_dev, name)
        else:
            per_step = [particles_summed(c.mean, c.std_dev, name) for c in (
                d1s.apply_time_correction(tally=t, time_correction_factors=tcf, index=i, sum_nuclides=True)
                for i in steps)]
            mean, std = np.array([m for m, _ in per_step]), np.array([s for _, s in per_step])
        energy = _energy_filter(by_name[name])
        if energy is None:
            mean, std = mean.squeeze(), std.squeeze()
        else:
            results["energy_bins"][name] = np.concatenate([[energy.bins[0, 0]], energy.bins[:, 1]])
        results["tallies"].setdefault(name, {})[score] = {"mean": mean, "std": std}
    if radionuclides is not None:
        results["radionuclides"] = list(radionuclides)
    return results
