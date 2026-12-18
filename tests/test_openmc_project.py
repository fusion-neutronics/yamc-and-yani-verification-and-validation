"""The OpenMC references project that vv.toml names."""
from pathlib import Path

import pytest
from vv.cli import find_config, load_project

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def project():
    return load_project(find_config(ROOT))


def test_vv_toml_names_the_openmc_project(project):
    assert project.name == "OpenMC references" and project.records_root == ROOT
    assert "neutron/sphere" in project.models()


def test_codes(project, monkeypatch):
    with pytest.raises(ValueError, match="exact version"):
        project.parse_code("openmc")
    code = project.parse_code("openmc==99.0")
    assert (code.spec, code.name, code.build_seconds) == ("openmc==99.0", "openmc", 300.0)
    accepts = project.accepts(project.parse_code("openmc==0.16.1.dev0"))
    assert accepts({"code_identity": {"version": "0.16.1-dev0"}})
    assert not accepts({"code_identity": {"version": "0.16.0"}}) and not accepts({})


def test_measurements_belong_to_every_run_of_an_experiment(project):
    assert [p.name for p in project.fixed_records("oktavian/al27", "endf-b8.1")] == ["Al27.json"]
    assert project.fixed_records("neutron/sphere", "endf-b8.1") == []
