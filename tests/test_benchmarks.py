"""Every stored result is a readable vv record, filed where its own fields say it belongs."""

import hashlib
from pathlib import Path

import pytest
from vv.records import read_record, record_dir

ROOT = Path(__file__).resolve().parents[1]
# A code's run, as vv run files it: <benchmark>/<library>/<code>/<item>/<build_id>.json.
_runs = [p for p in (ROOT / "experiments").rglob("*.json") if (p.parents[3] / "spec.toml").is_file()]
REFERENCE = sorted([*(ROOT / "reference-codes").rglob("*.json"), *_runs])
# Measurements and other codes' results that come with an experiment, one file per item.
EXPERIMENT = sorted(p for p in (ROOT / "experiments").rglob("*.json")
                    if p.parent.name != "data" and p.name != "cases.json" and p not in _runs)
# experiments/<domain>/<benchmark> and reference-codes/<domain>/<family>/<model>.
BENCHMARKS = sorted(p for p in {*(ROOT / "experiments").glob("*/*"), *(ROOT / "reference-codes").glob("*/*/*")}
                    if p.is_dir() and not p.name.startswith(("_", ".")))


def test_there_is_something_to_check():
    assert REFERENCE and EXPERIMENT and BENCHMARKS


@pytest.mark.parametrize("path", REFERENCE, ids=lambda p: str(p.relative_to(ROOT)))
def test_reference_record_is_filed_by_library_code_item_and_build(path):
    record = read_record(path)
    assert record is not None, "not a readable schema-1 vv record"
    benchmark = path.parents[3]
    assert path == record_dir(benchmark, record["library"], record["code"], record["item"]) / (
        record["code_identity"]["build_id"] + ".json"
    )


@pytest.mark.parametrize("path", EXPERIMENT, ids=lambda p: str(p.relative_to(ROOT)))
def test_experiment_record_is_filed_by_code_and_item(path):
    record = read_record(path)
    assert record is not None, "not a readable schema-1 vv record"
    assert path.parent.name == record["code"]
    assert path.stem == record["item"].replace("/", "_")
    source = record["code_identity"].get("source") or {}
    if "file" in source:
        # Records keep the path they were made from in yani-verification-and-validation.
        data = ROOT / source["file"].replace("benchmarks/", "experiments/inventory/", 1)
        assert hashlib.sha256(data.read_bytes()).hexdigest() == source["sha256"]


@pytest.mark.parametrize("benchmark", BENCHMARKS, ids=lambda p: str(p.relative_to(ROOT)))
def test_benchmark_states_its_provenance(benchmark):
    assert (benchmark / "PROVENANCE.md").is_file()


def test_inventory_cases_are_what_build_cases_writes():
    import importlib.util

    spec = importlib.util.spec_from_file_location("build_cases", ROOT / "experiments/inventory/build_cases.py")
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    for folder, make in build.BENCHMARKS.items():
        path = ROOT / "experiments/inventory" / folder / "cases.json"
        assert path.read_text() == build.text(make()), f"{path} is stale: run build_cases.py"
