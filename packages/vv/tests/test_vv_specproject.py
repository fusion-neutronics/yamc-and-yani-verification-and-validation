"""Planning and running the specs through a stand-in runner, on a small made-up library."""
import io
import json
import sys
from pathlib import Path

import numpy as np
import pytest
import vv
from vv import records, specproject, usage
from vv.publish import Entry, Run, blob_id

ROOT = Path(__file__).resolve().parents[3]

XS = """<?xml version='1.0' encoding='utf-8'?>
<cross_sections>
  <library materials="H1" path="n/H1.h5" type="neutron" />
  <library materials="Fe56" path="n/Fe56.h5" type="neutron" />
  <library materials="Fe58" path="n/Fe58.h5" type="neutron" />
  <library materials="Co59" path="n/Co59.h5" type="neutron" />
  <library materials="Am242_m1" path="n/Am242_m1.h5" type="neutron" />
  <library materials="Tc99" path="n/Tc99.h5" type="neutron" />
  <library materials="H" path="p/H.h5" type="photon" />
  <library materials="Fe" path="p/Fe.h5" type="photon" />
  <library materials="Tc" path="p/Tc.h5" type="photon" />
  <library materials="c_H_in_H2O" path="t.h5" type="thermal" />
</cross_sections>
"""
CHAIN = """<depletion_chain>
  <nuclide name="H1"><reaction type="(n,gamma)" Q="0" target="H2"/></nuclide>
  <nuclide name="H2"/>
  <nuclide name="Fe56"><reaction type="(n,gamma)" Q="0" target="Fe57"/></nuclide>
  <nuclide name="Fe58"><reaction type="(n,gamma)" Q="0" target="Fe59"/></nuclide>
  <nuclide name="Fe59" half_life="3.8e6"><source type="discrete" particle="photon"/></nuclide>
  <nuclide name="Co59"><reaction type="(n,gamma)" Q="0" target="Co60"/></nuclide>
  <nuclide name="Co60" half_life="1.6e8"><source type="discrete" particle="photon"/></nuclide>
  <nuclide name="Tc99" half_life="6.6e12"/>
</depletion_chain>
"""
RUNNER = '''
import json, os
from vv import records
CALLS = os.environ["FAKE_CALLS"]

def identity():
    return {"name": "fake", "version": "1.0", "commit": "abc", "dirty": False, "binary_sha": None,
            "build_id": records.build_id("1.0", "abc", False, None)}

def data_identity(library):
    return {"library": library, "cross_sections": os.path.basename(os.environ["VV_CROSS_SECTIONS"])}

def simulate(problem, code):
    with open(CALLS, "a") as f:
        f.write(json.dumps([code, problem.item, problem.electron_treatment, os.environ["VV_CROSS_SECTIONS"]]) + "\\n")
    if problem.depletion is not None:
        return {"densities": [{problem.item: 1.0}]}
    return {"tallies": {t.name: {"flux": {"mean": 1.0, "std": 0.1}} for t in problem.tallies}}
'''


class FakeProject(specproject.SpecProject):
    name = "fake"
    runner = "fake_runner"

    def parse_code(self, spec):
        if spec != "fake==1.0":
            raise ValueError("fake==1.0 only")
        return vv.Code(spec=spec, name="fake", environment=lambda: Path(sys.executable), is_ready=lambda: True)

    def accepts(self, code):
        return lambda r: r["code_identity"]["version"] == "1.0"


@pytest.fixture
def project(tmp_path, monkeypatch):
    lib = tmp_path / "lib"
    lib.mkdir()
    (lib / "cross_sections.xml").write_text(XS)
    (lib / "chain.xml").write_text(CHAIN)
    (tmp_path / "runner").mkdir()
    (tmp_path / "runner" / "fake_runner.py").write_text(RUNNER)
    monkeypatch.setenv("VV_NUCLEAR_DATA_ENDF_B8_1", str(lib))
    monkeypatch.setenv("VV_NUCLEAR_DATA_FENDL_3_2D", str(tmp_path / "nowhere"))
    monkeypatch.setenv("FAKE_CALLS", str(tmp_path / "calls.jsonl"))
    monkeypatch.delenv("VV_ITEMS", raising=False)
    p = FakeProject(ROOT, tmp_path / "records")
    p.runner_path = (tmp_path / "runner",)
    return p


def test_models_are_the_specs(project):
    models = project.models()
    assert {"neutron/sphere", "photon/sphere", "neutron/tokamak", "oktavian/al27",
            "transmutation/material-flux-spectrum"} <= set(models)
    assert project.specs["oktavian/al27"][0] == Path("experiments/transport/oktavian/al27")
    assert project.libraries()["endf-b8.1"] is None
    assert "no cross_sections.xml" in project.libraries()["fendl-3.2d"]
    assert project.defined("neutron/sphere", "fendl-3.2d") and not project.defined("neutron/tokamak", "fendl-3.2d")


@pytest.mark.parametrize("model, items", [
    ("neutron/sphere", ["H1", "Fe56", "Fe58", "Co59", "Tc99"]),  # no metastable state
    ("secondary-photon/sphere", ["H1", "Fe56", "Fe58", "Tc99"]),  # Co has no photon data
    ("photon/sphere", ["H", "Fe"]),  # Tc has no natural isotope
    ("decay-photon/sphere", ["Fe58"]),  # Co59 activates, but Co has no photon data
    ("transmutation/material-reaction-rate", ["H1", "Fe56", "Fe58", "Co59"]),  # stable
    ("oktavian/al27", ["Al27"]),
    ("neutron/tokamak", None),  # the cells it tallies
])
def test_items(project, model, items):
    assert project.items(model, "endf-b8.1") == (items or project.specs[model][1].cells_tallied())


def test_narrow(monkeypatch):
    items = ["H1", "Fe56", "Fe58"]
    assert specproject.narrow(items, "2") == ["H1", "Fe56"]
    assert specproject.narrow(items, "Fe58, H1") == ["H1", "Fe58"]
    monkeypatch.setenv("VV_ITEMS", "Fe56")
    assert specproject.narrow(items) == ["Fe56"]


def test_run_files_records_and_a_second_run_reuses_them(project, tmp_path, monkeypatch):
    monkeypatch.setenv("VV_ITEMS", "Fe56,Fe58")
    kw = dict(models=["neutron/sphere", "secondary-photon/sphere", "neutron/tokamak",
                      "transmutation/material-flux-spectrum"], libraries=["endf-b8.1"], codes=["fake==1.0"])
    before = vv.plan(project, **kw)
    assert [(j.model, [(r.label, r.done, len(r.items)) for r in j.rows]) for j in before.jobs] == [
        ("neutron/sphere", [("fake", 0, 2)]),
        ("secondary-photon/sphere", [("fake-led", 0, 2), ("fake-ttb", 0, 2)]),
        ("neutron/tokamak", [("fake", 0, 0)]),
        ("transmutation/material-flux-spectrum", [("fake", 0, 2)]),
    ]
    monkeypatch.setenv("VV_ITEMS", "Fe56,Fe58,firstwall,blanket")
    result = vv.run(project, **kw, stream=io.StringIO())
    assert result.ok, [p.read_text() for _, p in result.failures]
    calls = (tmp_path / "calls.jsonl").read_text().splitlines()
    # Two items, two variants of secondary-photon, the tokamak once for both its cells, two depletions.
    assert len(calls) == 2 + 4 + 1 + 2
    path, record = records.find_record(tmp_path / "records/reference-codes/transport/neutron/tokamak", "endf-b8.1",
                                       "fake", "blanket")
    assert list(record["results"]["tallies"]) == ["blanket"] and path.name == "1.0+gabc.json"
    assert record["code_identity"]["version"] == "1.0" and record["run"]["elapsed_seconds"] is not None
    assert record["data"] == {"library": "endf-b8.1", "cross_sections": "cross_sections.xml"}
    assert record["run"]["machine"] == usage.machine()
    assert (record["run"]["peak_memory_bytes"] or 0) > 0 if usage.can_take_peak() else \
        record["run"]["peak_memory_bytes"] is None
    after = vv.plan(project, **kw)
    assert all(r.done == len(r.items) for j in after.jobs for r in j.rows)
    assert len(project.records("secondary-photon/sphere", "endf-b8.1", project.parse_code("fake==1.0"))) == 4
    assert vv.run(project, **kw, stream=io.StringIO()).ok
    assert len((tmp_path / "calls.jsonl").read_text().splitlines()) == len(calls)


def test_a_record_of_another_problem_does_not_count(project, tmp_path, monkeypatch):
    monkeypatch.setenv("VV_ITEMS", "Fe56")
    kw = dict(models=["neutron/sphere"], libraries=["endf-b8.1"], codes=["fake==1.0"])
    assert vv.run(project, **kw, stream=io.StringIO()).ok
    path = next((tmp_path / "records").rglob("*.json"))
    record = records.read_record(path)
    record["settings"]["particles"] += 1
    path.write_text(__import__("json").dumps(record))
    assert vv.plan(project, **kw).jobs[0].rows[0].done == 0


def _entry(folder, model, code, label, item, results):
    path = folder / f"{label}-{model.replace('/', '-')}-{item}.json"
    data = json.dumps({"results": records.encode(results)}).encode()
    path.write_bytes(data)
    return Entry(model, "endf-b8.1", code, label, item, "b", None, False, str(path), blob_id(data))


def test_grades_take_each_result_against_the_reference_with_its_variant(project, tmp_path):
    project.graded_against = ("openmc",)
    flux = lambda m: {"tallies": {"t": {"flux": {"mean": np.array([m, 1.0]), "std": np.array([0.01] * 2)}}}}  # noqa: E731
    variants = project.specs["secondary-photon/sphere"][1].variant_list()
    label = lambda code, v: vv.spec.Spec.code_name(code, v)  # noqa: E731
    e = [_entry(tmp_path, "neutron/sphere", "fake", "fake", "Fe56", flux(1.0)),
         _entry(tmp_path, "neutron/sphere", "openmc", "openmc", "Fe56", flux(1.0)),
         _entry(tmp_path, "neutron/sphere", "fake", "fake", "H1", flux(1.0))]  # no reference: not graded
    for v, (mine, ref) in zip(variants, ((1.0, 1.0), (1.0, 2.0))):
        e += [_entry(tmp_path, "secondary-photon/sphere", "fake", label("fake", v), "Fe", flux(mine)),
              _entry(tmp_path, "secondary-photon/sphere", "openmc", label("openmc", v), "Fe", flux(ref))]
    grades = project.grades(Run([], [], [], e))
    assert set(grades) == {("neutron/sphere", "endf-b8.1", "fake", "Fe56")} | {
        ("secondary-photon/sphere", "endf-b8.1", label("fake", v), "Fe") for v in variants}
    assert grades[("neutron/sphere", "endf-b8.1", "fake", "Fe56")].band == "Excellent"
    first, second = (grades[("secondary-photon/sphere", "endf-b8.1", label("fake", v), "Fe")] for v in variants)
    assert first.band == "Excellent" and first.distances == {"openmc": 0.0}
    assert second.band == "Poor" and second.distances["openmc"] > 1000


def test_checkout_records_are_the_references_that_solved_the_same_problem(project, tmp_path):
    import shutil

    checkout = tmp_path / "checkout"
    folder = checkout / "reference-codes/transport/neutron/sphere"
    folder.mkdir(parents=True)
    shutil.copy(ROOT / "reference-codes/transport/neutron/sphere/spec.toml", folder)
    p = FakeProject(checkout, tmp_path / "records")
    s = p.specs["neutron/sphere"][1]
    ident = lambda v: {"name": "openmc", "version": v, "build_id": v}  # noqa: E731
    same = specproject.settings(s.problem("endf-b8.1", "Fe56"))
    match = records.save_record(folder, "endf-b8.1", "openmc", "Fe56", {}, identity=ident("1"), settings=same)
    other = specproject.settings(s.problem("endf-b8.1", "H1"))
    records.save_record(folder, "endf-b8.1", "openmc", "H1", {}, identity=ident("1"),
                        settings={**other, "particles": other["particles"] + 1})  # an older problem
    assert p.checkout_records("neutron/sphere", "endf-b8.1", "openmc") == [match]
