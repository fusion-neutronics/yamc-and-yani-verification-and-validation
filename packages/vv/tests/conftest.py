"""What the vv tests share: a stand-in for a GitHub repository's releases."""
import json

import pytest
from vv import publish

COMMIT = "abc123def456"


class FakeGitHub:
    """Releases with assets, in memory, answering as ``gh api`` does."""

    def __init__(self):
        self.releases_ = []
        self.blobs = {}
        self.tags = {}
        self.uploads = 0

    def add(self, tag, commit=COMMIT, draft=False):
        n = len(self.releases_) + 1
        self.releases_.append({"id": n, "tag_name": tag, "draft": draft, "assets": [],
                               "published_at": None if draft else f"2026-12-{n:02d}T00:00:00Z"})
        self.tags[tag] = commit

    def releases(self):
        return json.loads(json.dumps(self.releases_))

    def commit(self, ref):
        return self.tags[ref]

    def download(self, asset):
        return self.blobs[asset["id"]]

    def upload(self, release, name, data):
        self.uploads += 1
        mine = next(r for r in self.releases_ if r["id"] == release["id"])
        mine["assets"] = [a for a in mine["assets"] if a["name"] != name]
        asset = {"id": 100 + self.uploads, "name": name}
        mine["assets"].append(asset)
        self.blobs[asset["id"]] = data
        return asset


@pytest.fixture
def hub(monkeypatch, tmp_path):
    """Releases in memory in place of GitHub, and a published-run cache in ``tmp_path``."""
    fake = FakeGitHub()
    monkeypatch.setattr(publish, "GitHub", lambda repository: fake)
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "cache"))
    return fake
