"""The site builder (``site/build.py``), from runs made here: no GitHub and no code is run."""

import importlib.util
import json
from pathlib import Path

import pytest
from vv import publish
from vv.runner import Grade

ROOT = Path(__file__).resolve().parents[1]
MODEL = "inventory/fission_decay_heat"
LIBRARY = "tendl-2017+ukdd-2012"


@pytest.fixture(scope="module")
def build():
    spec = importlib.util.spec_from_file_location(
        "site_build", ROOT / "site" / "build.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _entry(path: Path, code: str, item: str, build_id: str) -> publish.Entry:
    return publish.Entry(
        MODEL,
        LIBRARY,
        code,
        code,
        item,
        build_id,
        None,
        None,
        str(path),
        publish.blob_id(path.read_bytes()),
    )


def _run(tmp_path: Path, tag: str, items: list[str]) -> publish.Run:
    """A yani run of ``items``, each beside its stored measurement."""
    entries = []
    for item in items:
        mine = tmp_path / tag / f"{item.replace('/', '_')}.json"
        mine.parent.mkdir(parents=True, exist_ok=True)
        mine.write_text(
            json.dumps({"code": "yani", "item": item, "tag": tag, "results": {}})
        )
        entries += [
            _entry(mine, "yani", item, f"yani-{tag}"),
            _entry(
                ROOT
                / "experiments"
                / MODEL
                / "measurement"
                / f"{item.replace('/', '_')}.json",
                "measurement",
                item,
                "conderc",
            ),
        ]
    return publish.Run(
        ["yani"], [MODEL], [LIBRARY], entries, tag=tag, date="2026-12-01T00:00:00Z"
    )


@pytest.fixture
def graded(build, monkeypatch):
    """Grades set per run tag and item, in place of grading real results."""
    bands = {}

    def grades(self, run):
        out = {}
        for e in run.entries:
            if e.code == "yani" and (band := bands.get((run.tag, e.item))):
                out[e.key] = Grade(
                    band, f"{band} note", {"measurement": 0.01 * len(band)}
                )
        return out

    monkeypatch.setattr(build.Family, "grades", grades)
    return bands


ITEMS = ["Pu239_fast/Akiyama_pulse", "Pu239_thermal/Tobias_pulse"]


def test_with_nothing_published_every_benchmark_still_has_a_page(build, tmp_path):
    out = tmp_path / "site"
    index = build.build(out, {})
    assert index["rows"] == [] and all(r["run"] is None for r in index["runs"].values())
    models = {m for f in build.FAMILIES for m in f.models()}
    assert set(index["models"]) == models
    for model in models:
        assert (out / "benchmarks" / f"{model}.html").is_file()
    page = (out / "index.html").read_text()
    assert "<!-- vv:header -->" not in page and 'href="benchmarks/index.html"' in page
    assert json.loads((out / "index.json").read_text())["bands"] == [
        "Excellent",
        "Good",
        "Fair",
        "Poor",
    ]


def test_rows_carry_their_grade_records_and_the_grade_of_the_run_before(
    build, graded, tmp_path
):
    graded.update(
        {
            ("v2", ITEMS[0]): "Good",
            ("v1", ITEMS[0]): "Excellent",
            ("v1", ITEMS[1]): "Fair",
        }
    )
    new, old = _run(tmp_path, "v2", ITEMS), _run(tmp_path, "v1", ITEMS)
    out = tmp_path / "site"
    index = build.build(out, {"yani": [new, old]})

    assert (
        index["runs"]["yani"]["run"]["tag"] == "v2"
        and index["runs"]["yani"]["previous"]["tag"] == "v1"
    )
    rows = {r["item"]: r for r in index["rows"]}
    assert set(rows) == set(ITEMS) and all(r["code"] == "yani" for r in rows.values())
    first, second = rows[ITEMS[0]], rows[ITEMS[1]]
    assert (first["band"], first["distances"], first["previous"]["band"]) == (
        "Good",
        {"measurement": 0.04},
        "Excellent",
    )
    assert second["band"] is None and second["note"] == "nothing to grade it against"
    assert second["previous"]["band"] == "Fair"
    assert set(first["files"]) == {"yani", "measurement"}
    for path in first["files"].values():  # each record is in the site, byte for byte
        assert (out / path).is_file()
    assert json.loads((out / first["files"]["yani"]).read_text())["tag"] == "v2"

    model = index["models"][MODEL]
    assert (model["kind"], model["family"], model["page"]) == (
        "case",
        "yani",
        f"benchmarks/{MODEL}.html",
    )
    assert model["value"] and model["x"] == "times_s" and model["sigma"]

    page = (out / "benchmarks" / f"{MODEL}.html").read_text()
    assert "2 results in the newest published run, 1 graded: 1 Good" in page
    assert (
        'href="../../index.html#model=inventory/fission_decay_heat"' in page
    )  # one folder deeper
    assert 'href="../../site.css"' in page


def test_a_result_new_in_this_run_has_no_previous(build, graded, tmp_path):
    index = build.build(
        tmp_path / "site",
        {"yani": [_run(tmp_path, "v2", ITEMS), _run(tmp_path, "v1", ITEMS[:1])]},
    )
    assert {r["item"]: r["previous"] for r in index["rows"]}[ITEMS[1]] is None
