"""The OpenMC builder makes the model each sphere spec describes. Needs OpenMC, not nuclear data."""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

openmc = pytest.importorskip("openmc")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "runners"))
import openmc_runner
from vv import spec

MTS = [1, 2, 3, 4, 16, 27, 51, 101, 102, 103, 203, 301, 444]


@pytest.fixture(autouse=True)
def cross_sections(tmp_path, monkeypatch):
    # Elements expand to the nuclides the library lists, so a stand-in list is enough to build.
    xml = tmp_path / "cross_sections.xml"
    xml.write_text("<cross_sections>" + "".join(
        f'<library materials="{n}" path="{n}.h5" type="neutron"/>' for n in openmc.data.NATURAL_ABUNDANCE)
        + '<library materials="Fe" path="Fe.h5" type="photon"/></cross_sections>')
    monkeypatch.setitem(openmc.config, "cross_sections", xml)


def _build(model, item, **variant):
    s = spec.load(ROOT / "reference-codes/transport" / model / "spec.toml")
    problem = s.problem(s.libraries[0], item, **variant)
    return problem, *openmc_runner.build(problem, MTS)


def _filter(tally, kind):
    return next((f for f in tally.filters if isinstance(f, kind)), None)


def test_neutron_sphere():
    _, model, tallies = _build("neutron/sphere", "Fe56")
    (surface,) = model.geometry.get_all_surfaces().values()
    assert isinstance(surface, openmc.Sphere) and surface.r == 35.0 and surface.boundary_type == "vacuum"
    (material,) = model.geometry.get_all_materials().values()
    assert [n.name for n in material.nuclides] == ["Fe56"] and material.density == 1.0
    assert material.temperature == 294.0
    s = model.settings
    assert (s.particles, s.batches, s.seed, s.photon_transport) == (5_000_000, 10, 1, False)
    assert s.source[0].energy.x[0] == 14.06e6
    assert [score for name, score in tallies if name == "neutron"][10:] == ["2", "16", "51", "102", "103", "203", "301", "444"]
    spectrum = tallies[("neutron_spectrum", "flux")]
    assert len(_filter(spectrum, openmc.EnergyFilter).bins) == 175


def test_photon_sphere_expands_the_element_and_bins_by_the_spec():
    problem, model, tallies = _build("photon/sphere", "Fe")
    (material,) = model.geometry.get_all_materials().values()
    assert sorted(n.name for n in material.nuclides) == ["Fe54", "Fe56", "Fe57", "Fe58"]
    assert model.settings.source[0].particle == "photon" and model.settings.photon_transport
    energy = _filter(tallies[("photon_spectrum", "flux")], openmc.EnergyFilter)
    assert list(energy.values) == list(problem.tallies[1].energy_bins)


@pytest.mark.parametrize("treatment", ["led", "ttb"])
def test_secondary_photon_sphere(treatment):
    _, model, tallies = _build("secondary-photon/sphere", "Fe56", electron_treatment=treatment)
    assert model.settings.electron_treatment == treatment and model.settings.photon_transport
    heating = tallies[("photon_heating", "heating")]
    assert list(_filter(heating, openmc.ParticleFilter).bins) == ["photon", "electron", "positron"]
    assert "301" not in [score for name, score in tallies]


def test_decay_photon_sphere():
    _, model, tallies = _build("decay-photon/sphere", "Fe56")
    assert model.settings.use_decay_photons and model.settings.photon_transport
    assert list(tallies) == [("decay_photon_spectrum", "flux")]


def test_tokamak_ring_source_and_a_tally_per_component():
    s = spec.load(ROOT / "reference-codes/transport/neutron/tokamak/spec.toml")
    model, tallies = openmc_runner.build(s.problem("endf-b8.1"))
    space = model.settings.source[0].space
    assert isinstance(space, openmc.stats.CylindricalIndependent) and list(space.r.x) == [300.0]
    assert isinstance(model.settings.source[0].angle, openmc.stats.Isotropic)
    assert [name for name, _ in tallies] == s.cells_tallied()
    cell = _filter(tallies[("inner_vessel", "flux")], openmc.CellFilter).bins[0]
    assert model.geometry.get_all_cells()[cell].fill is None


def test_slab_beam_and_mass_fractions():
    s = spec.load(ROOT / "reference-codes/transport/neutron/multimaterial-slab/spec.toml")
    model, _ = openmc_runner.build(s.problem("endf-b8.1"))
    angle = model.settings.source[0].angle
    assert isinstance(angle, openmc.stats.Monodirectional) and list(angle.reference_uvw) == [1.0, 0.0, 0.0]
    problem = s.problem("endf-b8.1")
    steel = spec.Material({"Fe": 1.0}, 7.85, 294.0, fractions="mass")
    model, _ = openmc_runner.build(replace(problem, materials={**problem.materials, "steel": steel}))
    (fe,) = [m for m in model.geometry.get_all_materials().values() if m.name == "steel"]
    assert {n.percent_type for n in fe.nuclides} == {"wo"}


def test_oktavian_histogram_sources_and_leakage_through_the_vessel():
    s = spec.load(ROOT / "experiments/transport/oktavian/al27/spec.toml")
    problem = s.problem("endf-b8.1", "Al27")
    model, tallies = openmc_runner.build(problem)
    neutrons, gammas = model.settings.source
    assert gammas.strength == 0.0862 and str(gammas.particle) == "photon"
    src = problem.sources[0]
    # OpenMC's histogram takes densities: each bin's probability over its width.
    widths = np.diff(src.energies)
    assert np.allclose(neutrons.energy.p[:-1] * widths, src.probabilities)
    leak = tallies[("neutron_leakage", "current")]
    assert _filter(leak, openmc.SurfaceFilter).bins[0] == next(
        x.id for x in model.geometry.get_all_surfaces().values() if x.boundary_type == "vacuum")
    steel = next(m for m in model.materials if m.name == "steel")
    assert {n.percent_type for n in steel.nuclides} == {"wo"}


def test_the_depleting_material_has_its_volume():
    s = spec.load(ROOT / "reference-codes/transport/transmutation/material-reaction-rate/spec.toml")
    model, tallies = openmc_runner.build(s.problem("endf-b8.1", "Fe56"))
    (material,) = model.materials
    assert material.depletable and material.volume == 4 / 3 * np.pi * 5**3 and not tallies


def test_regions_with_several_surfaces():
    s = spec.load(ROOT / "reference-codes/transport/neutron/sphere/spec.toml")
    problem = s.problem("endf-b8.1", "Fe56")
    surfaces = {
        "side": spec.Surface(kind="cylinder", axis="z", radius=1.0, boundary="vacuum"),
        "bottom": spec.Surface(kind="plane", axis="z", offset=-50.0, boundary="vacuum"),
        "top": spec.Surface(kind="plane", axis="z", offset=50.0, boundary="vacuum"),
    }
    cells = {"sphere": spec.Cell(region="-side & +bottom & -top", material="item")}
    problem = problem.__class__(**{**problem.__dict__, "surfaces": surfaces, "cells": cells})
    model, _ = openmc_runner.build(problem, MTS)
    (cell,) = model.geometry.get_all_cells().values()
    assert (0, 0, 49) in cell.region and (0, 0, 51) not in cell.region and (2, 0, 0) not in cell.region
