"""Publishing a release check's records as a release asset, reading them back and comparing with them.

A stand-in project keeps its records in a temporary folder, and a stand-in
for GitHub keeps releases and their assets in memory.
"""
import io
import json
import sys
import tarfile

import numpy as np
import pytest
import vv
from vv import publish
from vv.records import save_record

COMMIT = "abc123def456"


class RecordsProject(vv.Project):
    """One model, ``sphere``, on ``lib-a``; ``code-a==V`` has the newest record of version V of each item."""

    repository = "owner/codes"
    release_check = vv.ReleaseCheck(models=["sphere"], libraries=["lib-a"], references=[])
    items = ("Fe56", "H1", "Li6")

    def __init__(self, root):
        self.root = root

    def models(self):
        return ["sphere"]

    def libraries(self):
        return {"lib-a": "no data here, which publishing does not need"}

    def defined(self, model, library):
        return True

    def parse_code(self, spec):
        name, _, version = spec.partition("==")
        if name != "code-a" or not version:
            raise ValueError(f"cannot read code {spec!r}")
        return vv.Code(spec, name, lambda: sys.executable, lambda: False,
                       check=lambda: (_ for _ in ()).throw(ValueError("not installable here")))

    def rows(self, model, library, code, codes):
        return [vv.Row(code.name, list(self.items), 0, None)]

    def command(self, job, codes, python):
        return vv.Command([str(python)])

    def records(self, model, library, code):
        version = code.spec.split("==")[1]
        out = []
        for item_dir in sorted((self.root / "cache" / library / code.name).glob("*")):
            found = vv.records.find_record(self.root / "cache", library, code.name, item_dir.name,
                                           accept=lambda r: r["code_identity"]["version"] == version)
            if found:
                out.append(found[0])
        return out


def save(root, item, version, value, *, dirty=False, commit=COMMIT):
    ident = {"name": "code-a", "version": version, "commit": commit, "dirty": dirty,
             "build_id": vv.records.build_id(version, commit, dirty, "ff" if dirty else None)}
    return save_record(root / "cache", "lib-a", "code-a", item, {"flux": np.array([1.0, value])}, identity=ident)


@pytest.fixture
def root(tmp_path):
    out = tmp_path / "repo"
    save(out, "Fe56", "1.0", 2.0)
    save(out, "H1", "1.0", 3.0)
    return out


KW = dict(models=["sphere"], libraries=["lib-a"])


def members(hub, tag, name="vv-records.tar.gz"):
    release = next(r for r in hub.releases_ if r["tag_name"] == tag)
    asset = next(a for a in release["assets"] if a["name"] == name)
    with tarfile.open(fileobj=io.BytesIO(hub.blobs[asset["id"]]), mode="r:gz") as tar:
        return {m.name: tar.extractfile(m).read() for m in tar.getmembers()}


def test_collecting_needs_no_data_or_install_and_names_each_record_by_its_blob(root):
    run = publish.collect(RecordsProject(root), codes=["code-a==1.0"], **KW)
    assert [e.item for e in run.entries] == ["Fe56", "H1"]
    for e in run.entries:
        assert e.blob == publish.blob_id(publish.record_bytes(e))
        assert e.build_id == f"1.0+g{COMMIT}" and e.code == e.label == "code-a"


def test_before_anything_is_published_every_record_is_new(root, hub):
    hub.add("v1.0")  # a release with no run attached is not a published run
    comparison = publish.compare(RecordsProject(root), codes=["code-a==1.0"], **KW)
    assert comparison.against is None and comparison.count("new") == 2
    assert "nothing is published yet" in comparison.format()


def test_publishing_attaches_the_records_and_what_is_missing_is_listed(root, hub):
    hub.add("v1.0")
    done = publish.publish(RecordsProject(root), "v1.0", ["code-a==1.0"])
    assert [e.item for e in done.run.entries] == ["Fe56", "H1"]
    assert done.missing == [("sphere", "lib-a", "code-a", "Li6")]
    assert "2 records (2 code-a)" in done.format() and "1 items have no record yet" in done.format()
    files = members(hub, "v1.0")
    manifest = json.loads(files["manifest.json"])
    assert manifest["tag"] == "v1.0" and manifest["codes"] == ["code-a==1.0"]
    for r in manifest["records"]:
        assert r["path"] == f"records/{r['blob']}.json" and publish.blob_id(files[r["path"]]) == r["blob"]
    # Read back, the run is the same records.
    (release,) = publish.published(RecordsProject(root))
    back = publish.load(RecordsProject(root), release)
    assert [(e.key, e.blob) for e in back.entries] == [(e.key, e.blob) for e in done.run.entries]


def test_publishing_again_keeps_what_was_attached_and_adds_what_is_new(root, hub, tmp_path):
    hub.add("v1.0")
    publish.publish(RecordsProject(root), "v1.0", ["code-a==1.0"])
    # Another machine, with only the record still missing.
    other = tmp_path / "other"
    save(other, "Li6", "1.0", 4.0)
    done = publish.publish(RecordsProject(other), "v1.0", ["code-a==1.0"])
    assert done.kept == 2 and done.missing == []
    assert [e.item for e in done.run.entries] == ["Fe56", "H1", "Li6"]
    assert len(next(r for r in hub.releases_ if r["tag_name"] == "v1.0")["assets"]) == 1


def test_the_asset_is_the_same_bytes_for_the_same_run(root, hub):
    hub.add("v1.0")
    project = RecordsProject(root)
    publish.publish(project, "v1.0", ["code-a==1.0"])
    first = members(hub, "v1.0")
    publish.publish(project, "v1.0", ["code-a==1.0"])
    assert members(hub, "v1.0") == first


def test_records_not_from_the_tags_commit_or_dirty_are_refused(root, hub):
    hub.add("v1.0", commit="0123456789ab")
    with pytest.raises(publish.PublishError, match="not from v1.0"):
        publish.publish(RecordsProject(root), "v1.0", ["code-a==1.0"])
    hub.add("v1.1")
    save(root, "Fe56", "1.1", 2.5, dirty=True)
    with pytest.raises(publish.PublishError, match="uncommitted changes"):
        publish.publish(RecordsProject(root), "v1.1", ["code-a==1.1"])
    assert hub.uploads == 0


def test_a_release_must_exist_and_the_project_must_name_its_repository(root, hub):
    with pytest.raises(publish.PublishError, match="has no release v9"):
        publish.publish(RecordsProject(root), "v9", ["code-a==1.0"])

    class Nowhere(RecordsProject):
        repository = None

    with pytest.raises(publish.PublishError, match="has no repository"):
        publish.compare(Nowhere(root), codes=["code-a==1.0"], **KW)


def test_after_publishing_compare_shows_what_a_new_version_changed(root, hub):
    project = RecordsProject(root)
    hub.add("v1.0")
    publish.publish(project, "v1.0", ["code-a==1.0"])
    assert publish.compare(project, codes=["code-a==1.0"], **KW).count("same") == 2

    save(root, "Fe56", "1.1", 2.2)   # results moved by 10%
    save(root, "H1", "1.1", 3.0)     # a new build, the same results
    save(root, "Li7", "1.1", 1.0)
    comparison = publish.compare(project, codes=["code-a==1.1"], **KW)
    by_item = {c.key[3]: c for c in comparison.changes}
    assert by_item["Fe56"].status == "changed" and by_item["Fe56"].where == "flux"
    assert by_item["Fe56"].difference == pytest.approx(0.2 / 2.2)
    assert by_item["H1"].status == "rerun" and by_item["Li7"].status == "new"
    assert "1 new, 0 missing, 1 changed, 1 rerun, 0 same" in comparison.format()

    hub.add("v1.1")
    publish.publish(project, "v1.1", ["code-a==1.1"])
    assert [r["tag_name"] for r in publish.published(project)] == ["v1.1", "v1.0"]
    assert publish.newest(project).tag == "v1.1"
    assert publish.newest(project, besides="v1.1").tag == "v1.0"


def test_drafts_are_not_published_runs_until_they_are_released(root, hub):
    project = RecordsProject(root)
    hub.add("v1.0", draft=True)
    publish.publish(project, "v1.0", ["code-a==1.0"])
    assert publish.newest(project) is None
    hub.releases_[0].update(draft=False, published_at="2026-12-09T00:00:00Z")
    assert publish.newest(project).tag == "v1.0"


def test_an_asset_holding_anything_but_a_run_is_refused(root, hub):
    hub.add("v1.0")
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w:gz") as tar:
        tar.addfile(tarfile.TarInfo("../escape.json"), io.BytesIO(b""))
    hub.upload(hub.releases_[0], "vv-records.tar.gz", raw.getvalue())
    with pytest.raises(publish.PublishError, match="escape"):
        publish.newest(RecordsProject(root))


@pytest.mark.parametrize("old, new, diff, where", [
    ({"a": 1.0}, {"a": 1.0}, 0.0, ""),
    ({"a": [0.0, np.nan]}, {"a": [0.0, np.nan]}, 0.0, ""),
    ({"a": [1.0, 4.0]}, {"a": [1.0, 5.0]}, 0.2, "a"),
    ({"s": {"x": 1.0}}, {"s": {"x": 1.0, "y": 2.0}}, float("inf"), "s.y"),
    ({"a": [1.0]}, {"a": [1.0, 2.0]}, float("inf"), "a"),
    ({"a": 1.0, "name": "Fe"}, {"a": 1.0, "name": "Fe"}, 0.0, ""),
])
def test_results_difference(old, new, diff, where):
    assert publish.results_difference(old, new) == (pytest.approx(diff), where)


def test_fixed_records_are_part_of_the_run_and_published_with_it(root, hub):
    """A measurement, say: no code makes it, every run of the model carries it."""
    measured = save_record(root / "measured", "lib-a", "measurement", "Fe56", {"flux": np.array([1.0, 2.1])},
                           identity={"name": "measurement", "version": "report-1", "build_id": "report-1"})

    class WithMeasurement(RecordsProject):
        def fixed_records(self, model, library):
            return [measured]

    project = WithMeasurement(root)
    run = publish.collect(project, codes=["code-a==1.0"], **KW)
    assert [(e.code, e.item) for e in run.entries] == [("code-a", "Fe56"), ("code-a", "H1"), ("measurement", "Fe56")]
    assert run.code_names == ["code-a", "measurement"]
    hub.add("v1.0")
    publish.publish(project, "v1.0", ["code-a==1.0"])
    by_key = {c.key[2:]: c.status for c in publish.compare(project, codes=["code-a==1.0"], **KW).changes}
    assert by_key == {("code-a", "Fe56"): "same", ("code-a", "H1"): "same", ("measurement", "Fe56"): "same"}
