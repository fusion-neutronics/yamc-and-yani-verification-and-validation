"""Every stored result is a readable vv record, filed where its own fields say it belongs."""

import hashlib
from pathlib import Path

import pytest
from vv.records import read_record, record_dir

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = sorted((ROOT / "reference-codes").rglob("*.json"))
# Measurements and other codes' results that come with an experiment, one file per item.
EXPERIMENT = sorted(p for p in (ROOT / "experiments").rglob("*.json") if p.parent.name != "data")
# experiments/<domain>/<benchmark> and reference-codes/<domain>/<family>/<model>.
BENCHMARKS = sorted({*(ROOT / "experiments").glob("*/*"), *(ROOT / "reference-codes").glob("*/*/*")})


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
