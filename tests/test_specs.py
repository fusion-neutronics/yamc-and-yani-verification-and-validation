"""Every model spec loads, and the spec format reads what it promises."""

from pathlib import Path

import pytest
from vv import spec
from vv.records import settings_hash

ROOT = Path(__file__).resolve().parents[1]
SPECS = sorted(ROOT.glob("*/*/*/*/spec.toml"))


def test_there_are_specs():
    assert SPECS


@pytest.mark.parametrize("path", SPECS, ids=lambda p: str(p.parent.relative_to(ROOT)))
def test_spec_loads_and_every_problem_is_concrete(path):
    s = spec.load(path)
    assert s.model == "/".join(path.parent.parts[-2:])
    item = None if s.fixed else "Fe56"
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
    assert p.item is None and p.source.ring == (300.0, 0.0) and p.source.direction is None
    assert p.cells["inner_vessel"].material is None
    with pytest.raises(spec.SpecError, match="takes no item"):
        s.problem("endf-b8.1", "Fe56")
    with pytest.raises(spec.SpecError, match="give an item"):
        spec.load(ROOT / "reference-codes/transport/neutron/sphere/spec.toml").problem("endf-b8.1")


def test_beam_source():
    p = spec.load(ROOT / "reference-codes/transport/neutron/multimaterial-slab/spec.toml").problem("endf-b8.1")
    assert p.source.position == (0.01, 0.0, 0.0) and p.source.direction == (1.0, 0.0, 0.0)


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
