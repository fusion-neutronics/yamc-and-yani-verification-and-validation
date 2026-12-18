"""Every model spec loads, and the spec format reads what it promises."""

from pathlib import Path

import pytest
from vv import spec
from vv.records import settings_hash

ROOT = Path(__file__).resolve().parents[1]
SPECS = sorted(p for top in ("reference-codes", "experiments") for p in (ROOT / top).rglob("spec.toml"))


def test_there_are_specs():
    assert SPECS


@pytest.mark.parametrize("path", SPECS, ids=lambda p: str(p.parent.relative_to(ROOT)))
def test_spec_loads_and_every_problem_is_concrete(path):
    s = spec.load(path)
    assert s.model == "/".join(path.parent.parts[-2:])
    item = (None if s.fixed else next(iter(s.cases)) if s.cases
            else s.item_select[0] if isinstance(s.item_select, tuple) else "Fe56")
    for library in s.libraries:
        for variant in s.variant_list():
            p = s.problem(library, item, **variant)
            assert all(spec.ITEM not in m.composition for m in p.materials.values())
            assert len(settings_hash(p.settings())) == 16


def test_item_variant_and_code_name():
    s = spec.load(ROOT / "reference-codes/transport/secondary-photon/sphere/spec.toml")
    p = s.problem("endf-b8.1", "Li7", electron_treatment="ttb")
    assert p.materials["item"].composition == {"Li7": 1.0}
    assert p.electron_treatment == "ttb"
    assert [s.code_name("openmc", v) for v in s.variant_list()] == ["openmc-led", "openmc-ttb"]
    assert s.problem("endf-b8.1", "Li7", electron_treatment="led").settings() != p.settings()
    with pytest.raises(spec.SpecError, match="no variant"):
        s.problem("endf-b8.1", "Li7")
    with pytest.raises(spec.SpecError, match="no library"):
        s.problem("fendl-3.2d", "Li7", electron_treatment="led")


def test_fixed_model_runs_once_and_files_each_tallied_cell():
    s = spec.load(ROOT / "reference-codes/transport/neutron/tokamak/spec.toml")
    assert s.fixed and s.item_select is None
    assert s.cells_tallied()[:4] == ["central_column", "firstwall", "blanket", "inner_vessel"]
    p = s.problem("endf-b8.1")
    assert p.item is None and p.sources[0].ring == (300.0, 0.0) and p.sources[0].direction is None
    assert p.cells["inner_vessel"].material is None
    with pytest.raises(spec.SpecError, match="takes no item"):
        s.problem("endf-b8.1", "Fe56")
    with pytest.raises(spec.SpecError, match="give an item"):
        spec.load(ROOT / "reference-codes/transport/neutron/sphere/spec.toml").problem("endf-b8.1")


def test_beam_source():
    p = spec.load(ROOT / "reference-codes/transport/neutron/multimaterial-slab/spec.toml").problem("endf-b8.1")
    assert p.sources[0].position == (0.01, 0.0, 0.0) and p.sources[0].direction == (1.0, 0.0, 0.0)


def test_named_items_several_sources_and_a_surface_tally():
    s = spec.load(ROOT / "experiments/transport/oktavian/al27/spec.toml")
    assert s.item_select == ("Al27",)
    neutrons, gammas = s.problem("endf-b8.1", "Al27").sources
    assert neutrons.histogram and len(neutrons.energies) == len(neutrons.probabilities) + 1
    assert gammas.strength == 0.0862 and s.tallies[0].surface == "vessel" and s.tallies[0].cell is None
    with pytest.raises(spec.SpecError, match="no item 'Fe56'"):
        s.problem("endf-b8.1", "Fe56")


def test_depletion_coupled_and_flux_driven():
    coupled = spec.load(ROOT / "reference-codes/transport/transmutation/material-reaction-rate/spec.toml")
    p = coupled.problem("endf-b8.1", "Ag107")
    assert p.depletion.coupled and p.depletion.source_rates[0] == 1e18 and not p.tallies
    flux = spec.load(ROOT / "reference-codes/transport/transmutation/material-flux-spectrum/spec.toml")
    p = flux.problem("endf-b8.1", "Ag107")
    assert not p.depletion.coupled and p.sources == () and p.cells == {} and sum(p.depletion.flux) == 1.06e14


def test_reaction_scores_leave_out_the_excluded_mts():
    s = spec.load(ROOT / "reference-codes/transport/neutron/sphere/spec.toml")
    p = s.problem("endf-b8.1", "Fe56")
    scores = p.tally_scores(p.tallies[0], [1, 2, 4, 16, 102])
    assert scores[-3:] == ["2", "16", "102"] and "1" not in scores and "4" not in scores
    assert p.tally_scores(p.tallies[1], [1, 2]) == ["flux"]


@pytest.mark.parametrize("text, parsed", [
    ("-s", ("-", "s")),
    ("+a & -b", ("&", ("+", "a"), ("-", "b"))),
    ("-a | +b & -c", ("|", ("-", "a"), ("&", ("+", "b"), ("-", "c")))),
    ("~(-a | +b)", ("~", ("|", ("-", "a"), ("+", "b")))),
    ("(-wall_in-x & +z_bot)", ("&", ("-", "wall_in-x"), ("+", "z_bot"))),
])
def test_parse_region(text, parsed):
    assert spec.parse_region(text) == parsed


@pytest.mark.parametrize("text", ["s", "-a &", "(-a", "-a)", "-a -b", "-a & & -b"])
def test_parse_region_refuses(text):
    with pytest.raises(spec.SpecError):
        spec.parse_region(text)


def test_fold_region_with_strings():
    node = spec.parse_region("-a & ~(+b | -c)")
    out = spec.fold_region(node, lambda sign, s: sign + s, lambda x, y: f"({x} & {y})",
                           lambda x, y: f"({x} | {y})", lambda x: f"~{x}")
    assert out == "(-a & ~(+b | -c))"


def test_grading_bands(tmp_path):
    assert spec.load(_write(tmp_path, GOOD)).bands is None
    assert spec.load(_write(tmp_path / "b", GOOD + "\n[grading]\nbands = [2, 4, 8]\n")).bands == (2.0, 4.0, 8.0)
    for i, bad in enumerate(["bands = [3.0, 1.5, 5.0]", "bands = [1.5, 3.0]", "edges = [1.5, 3.0, 5.0]"]):
        with pytest.raises(spec.SpecError, match="three increasing|unknown key"):
            spec.load(_write(tmp_path / str(i), f"{GOOD}\n[grading]\n{bad}\n"))


def _write(tmp_path, text):
    path = tmp_path / "family" / "model" / "spec.toml"
    path.parent.mkdir(parents=True)
    path.write_text(text)
    return path


GOOD = (ROOT / "reference-codes/transport/neutron/sphere/spec.toml").read_text()


@pytest.mark.parametrize("change, message", [
    (("schema = 1", "schema = 2"), "schema must be 1"),
    (('region = "-outer"', 'region = "-inner"'), "no surface"),
    (('material = "item"', 'material = "steel"'), "no material"),
    (('kind = "sphere"', 'kind = "torus"'), "is not one of"),
    (('"fendl-3.2d" = 500_000', '"tendl-2021" = 500_000'), "one count per library"),
    (('cell = "sphere"', 'cell = "box"'), "no cell"),
    (("batches = 10", "batches = 10\nbatch = 3"), "unknown key"),
    (('kind = "nuclide", select = "all"', 'kind = "cell"'), "has no '{item}'"),
    (('{ "{item}" = 1.0 }', '{ Fe = 1.0 }'), "no material has '{item}'"),
    (("temperature = 294.0", 'temperature = 294.0\nfractions = "volume"'), "is not one of"),
    (("position = [0.0, 0.0, 0.0]", "ring = { radius = 3.0 }\nposition = [0.0, 0.0, 0.0]"), "position or ring"),
    (('direction = "isotropic"', "direction = [0.0, 0.0, 0.0]"), "a vector"),
])
def test_bad_specs_are_refused(tmp_path, change, message):
    old, new = change
    assert old in GOOD
    with pytest.raises(spec.SpecError, match=message):
        spec.load(_write(tmp_path, GOOD.replace(old, new, 1)))


FLUX = (ROOT / "reference-codes/transport/transmutation/material-flux-spectrum/spec.toml").read_text()
OKTAVIAN = (ROOT / "experiments/transport/oktavian/mn55/spec.toml").read_text()


@pytest.mark.parametrize("text, change, message", [
    (FLUX, ("flux_scale = [1.0, 1.0, 1.0, 0.0, 0.0]", "flux_scale = [1.0, 0.0]"), "one flux scale per timestep"),
    (FLUX, ("values = [1e12, 5e12, 1e14]", "values = [1e12, 5e12]"), "one value per group"),
    (FLUX, ("volume = 1.0", "volume = 1.0\nsource_rates = [1.0]"), "give source_rates .* or flux"),
    (FLUX, ('[materials.item]', 'transport = ["neutron"]\n\n[materials.item]'), "transports nothing"),
    (FLUX, ('material = "item"', 'material = "steel"'), "no material 'steel'"),
    (OKTAVIAN, ('scores = ["current"]', 'scores = ["flux"]'), "scores current alone"),
    (OKTAVIAN, ('surface = "vessel"', 'surface = "shell"'), "no surface 'shell'"),
    (OKTAVIAN, ('surface = "vessel"', 'surface = "vessel"\ncell = "sample"'), "a cell or a surface"),
    (OKTAVIAN, ("strength = 0.0862", "strength = 0.0"), "strength must be positive"),
    (OKTAVIAN, ('select = ["Mn55"]', "select = []"), "a list of item names"),
    (OKTAVIAN, ("strength = 0.0862", "strength = 0.0862\nenergies = [1e6]"), "energies .* or energy_bins"),
])
def test_bad_depletion_source_and_surface_specs_are_refused(tmp_path, text, change, message):
    old, new = change
    assert old in text
    with pytest.raises(spec.SpecError, match=message):
        spec.load(_write(tmp_path, text.replace(old, new, 1)))


def test_case_model():
    s = spec.load(ROOT / "experiments/inventory/fns_decay_heat/spec.toml")
    assert s.model == "inventory/fns_decay_heat" and len(s.cases) == 132
    p = s.problem("tendl-2017+ukdd-2012", "SS304/1996exp_7hour")
    d, foil = p.depletion, p.materials["foil"]
    assert foil.fractions == "mass" and set(foil.composition) >= {"Fe", "Cr", "Ni"}
    assert d.decay_heat and not d.fissions and abs(sum(d.flux) - 1) < 1e-12
    irradiating = p.measure["from_step"]
    assert all(x > 1e9 for x in d.flux_scale[:irradiating]) and not any(d.flux_scale[irradiating:])
    assert p.measure["quantity"] == "decay_heat_per_gram" and p.data["decay"] == "ukdd-2012"
    with pytest.raises(spec.SpecError, match="no case"):
        s.problem("tendl-2017", "Unobtainium/1996exp_5min")
    fission = spec.load(ROOT / "experiments/inventory/fission_decay_heat/spec.toml")
    p = fission.problem("endf-b8.1", "U235_thermal/Lott_100")
    assert p.measure == {"quantity": "decay_heat_per_fission", "from_step": 1, "below_mass_number": 200,
                         "scale": 100.0}
    assert p.depletion.flux_scale[0] * p.depletion.timesteps[0] == 1e16
