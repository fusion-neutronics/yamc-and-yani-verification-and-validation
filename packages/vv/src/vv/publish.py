"""Published runs: the records of a release, attached to it as one archive.

A *run* is the record each item has for a set of codes on a set of models and
libraries: what :meth:`vv.Project.records` picks from the stored records, with
no simulation, nuclear data or environment needed.

A published run is the release check's run of a release (see
:mod:`vv.release_check`), attached to that release of the code's repository
(:attr:`vv.Project.repository`) as one asset, :attr:`vv.Project.asset`: a
``.tar.gz`` of ``manifest.json`` (the codes, models, libraries and every
record's key, build and git blob id) and each record at
``records/<blob>.json``. Records are never committed: the releases are their
only durable home, and a release is not finished until its run is attached.

:func:`publish` attaches the records the codes have now to a release, and can
be run again: records already attached and not made again here are kept, so a
run can be built up over several sessions and machines. :func:`published`
lists the releases that have a run, newest first, and :func:`load` downloads
one into a cache (``$XDG_CACHE_HOME/vv/published``). :func:`compare` shows
what changed between the records the codes have now and the newest published
run. GitHub is reached with the ``gh`` command line, logged in.
"""
from __future__ import annotations

import datetime
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from .records import decode, read_record
from .runner import ALL, Project, select

SCHEMA = 2
MANIFEST = "manifest.json"


class PublishError(RuntimeError):
    """The records cannot be published or read back; the message says why."""


def blob_id(data: bytes) -> str:
    """The id git gives ``data`` as a blob: a published record's name, from its exact bytes."""
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


@dataclass(frozen=True)
class Entry:
    """One record in a run."""

    model: str
    library: str
    code: str      # the code's name, e.g. yamc-cpu
    label: str     # the name its results are filed under, e.g. yamc-cpu-ttb
    item: str
    build_id: str
    commit: Optional[str]
    dirty: Optional[bool]
    path: str      # where its bytes are on this machine; records/<blob>.json in a published run's archive
    blob: str

    @property
    def key(self) -> tuple[str, str, str, str]:
        return self.model, self.library, self.label, self.item

    def to_json(self) -> dict:
        return dict(self.__dict__)


@dataclass
class Run:
    """A run: its codes, models and libraries, and the record of each item."""

    codes: list[str]
    models: list[str]
    libraries: list[str]
    entries: list[Entry]
    tag: Optional[str] = None
    date: Optional[str] = None
    code_names: Optional[list[str]] = None
    """The codes' names, which say which published records are in scope (from the entries if unset)."""

    def manifest(self) -> dict:
        """The run as its archive holds it, each record at ``records/<blob>.json``."""
        return {"schema": SCHEMA, "tag": self.tag, "date": self.date, "codes": self.codes,
                "models": self.models, "libraries": self.libraries,
                "records": [{**e.to_json(), "path": f"records/{e.blob}.json"} for e in self.entries]}

    @classmethod
    def from_manifest(cls, data: dict, folder: Path) -> "Run":
        """The run an archive unpacked in ``folder`` holds."""
        if data.get("schema") != SCHEMA:
            raise PublishError(f"a published run of schema {data.get('schema')}, not {SCHEMA}: update vv")
        return cls(data["codes"], data["models"], data["libraries"],
                   [Entry(**{**e, "path": str(folder / e["path"])}) for e in data["records"]],
                   data.get("tag"), data.get("date"))


def record_bytes(entry: Entry) -> bytes:
    """The exact bytes of a record, checked against its blob id."""
    path = Path(entry.path)
    try:
        data = path.read_bytes()
    except OSError as e:
        raise PublishError(f"the record of {entry.key} is not at {path}: {e}") from e
    if blob_id(data) != entry.blob:
        raise PublishError(f"{path} has changed since it was collected: collect the run again")
    return data


def collect(project: Project, *, models, libraries, codes) -> Run:
    """The run the codes have now: the record :meth:`Project.records` picks for each item.

    The project's :meth:`~Project.fixed_records` (a measurement, say) of every
    model a code runs are part of it too. Every argument is required, as for
    :func:`vv.plan`, but nothing is installed or run and no nuclear data is
    needed.
    """
    sel = select(project, models=models, libraries=libraries, codes=codes, records_only=True)
    entries = []
    names = [c.name for c in sel.codes]

    def entry(model, library, code_name, path):
        path = Path(path).resolve()
        record = read_record(path)
        if record is None:
            raise PublishError(f"{path} is not a readable record")
        ci = record.get("code_identity", {})
        return Entry(model, library, code_name or record["code"], record["code"], record["item"],
                     ci["build_id"], ci.get("commit"), ci.get("dirty"), str(path), blob_id(path.read_bytes()))

    for model, library in sel.pairs:
        running = [code for code in sel.codes if project.runs(model, library, code)]
        for code in running:
            for path in project.records(model, library, code):
                entries.append(entry(model, library, code.name, path))
        if running:
            for path in project.fixed_records(model, library):
                fixed = entry(model, library, None, path)
                entries.append(fixed)
                if fixed.code not in names:
                    names.append(fixed.code)
    entries.sort(key=lambda e: e.key)
    return Run([c.spec for c in sel.codes], sel.models, sel.libraries, entries, code_names=names)


# --- GitHub ------------------------------------------------------------------


class GitHub:
    """A repository's releases, through ``gh api``."""

    def __init__(self, repository: str):
        self.repository = repository

    def _api(self, *args: str, input: Optional[bytes] = None) -> bytes:
        out = subprocess.run(["gh", "api", *args], input=input, capture_output=True)
        if out.returncode != 0:
            raise PublishError(f"gh api {' '.join(args)} failed:\n{out.stderr.decode().strip()}")
        return out.stdout

    def releases(self) -> list[dict]:
        """Every release, drafts included where the login can see them."""
        out, page = [], 1
        while True:
            batch = json.loads(self._api(f"repos/{self.repository}/releases?per_page=100&page={page}"))
            out += batch
            if len(batch) < 100:
                return out
            page += 1

    def commit(self, ref: str) -> str:
        """The full id of the commit ``ref`` (a tag, say) names."""
        return json.loads(self._api(f"repos/{self.repository}/commits/{ref}"))["sha"]

    def download(self, asset: dict) -> bytes:
        return self._api("-H", "Accept: application/octet-stream",
                         f"repos/{self.repository}/releases/assets/{asset['id']}")

    def upload(self, release: dict, name: str, data: bytes) -> dict:
        """Attach ``data`` to ``release`` as ``name``, replacing an asset of that name."""
        for asset in release.get("assets", []):
            if asset["name"] == name:
                self._api("-X", "DELETE", f"repos/{self.repository}/releases/assets/{asset['id']}")
        return json.loads(self._api(
            "-X", "POST", "-H", "Content-Type: application/gzip", "--input", "-",
            f"https://uploads.github.com/repos/{self.repository}/releases/{release['id']}/assets?name={name}",
            input=data))


def _github(project: Project) -> GitHub:
    if not project.repository:
        raise PublishError(f"{type(project).__name__} has no repository: set Project.repository to the "
                           "GitHub repository its releases are made in, e.g. 'owner/name'")
    return GitHub(project.repository)


def cache_root() -> Path:
    return Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "vv" / "published"


def published(project: Project, github: Optional[GitHub] = None) -> list[dict]:
    """The releases (not drafts) that have the project's run attached, newest first."""
    github = github or _github(project)
    out = [r for r in github.releases()
           if not r.get("draft") and any(a["name"] == project.asset for a in r.get("assets", []))]
    return sorted(out, key=lambda r: r.get("published_at") or r.get("created_at") or "", reverse=True)


def load(project: Project, release: dict, github: Optional[GitHub] = None) -> Run:
    """The run attached to ``release``, downloaded once into :func:`cache_root`."""
    github = github or _github(project)
    asset = next(a for a in release["assets"] if a["name"] == project.asset)
    folder = cache_root() / project.repository.replace("/", "__") / str(asset["id"])
    if not (folder / MANIFEST).exists():
        tmp = folder.with_name(folder.name + ".part")
        shutil.rmtree(tmp, ignore_errors=True)
        tmp.mkdir(parents=True)
        with tarfile.open(fileobj=io.BytesIO(github.download(asset)), mode="r:gz") as tar:
            for member in tar.getmembers():
                name = member.name
                if not member.isfile() or not (name == MANIFEST or (
                        name.startswith("records/") and name.count("/") == 1 and name.endswith(".json"))):
                    raise PublishError(f"{project.asset} of {release['tag_name']} holds {name!r}, "
                                       "which a published run does not")
                (tmp / name).parent.mkdir(exist_ok=True)
                (tmp / name).write_bytes(tar.extractfile(member).read())
        shutil.rmtree(folder, ignore_errors=True)
        tmp.rename(folder)
    return Run.from_manifest(json.loads((folder / MANIFEST).read_text()), folder)


def newest(project: Project, *, besides: Optional[str] = None, github: Optional[GitHub] = None) -> Optional[Run]:
    """The newest published run, other than the one attached to the release ``besides``; ``None`` if none."""
    github = github or _github(project)
    for release in published(project, github):
        if release["tag_name"] != besides:
            return load(project, release, github)
    return None


def archive(run: Run) -> bytes:
    """``run`` as a published run's asset: the same bytes for the same run."""
    files = {MANIFEST: json.dumps(run.manifest(), indent=1, sort_keys=True).encode()}
    for e in run.entries:
        files[f"records/{e.blob}.json"] = record_bytes(e)
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name in sorted(files):
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(files[name]), 0o644
            tar.addfile(info, io.BytesIO(files[name]))
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as gz:
        gz.write(raw.getvalue())
    return out.getvalue()


# --- comparing ---------------------------------------------------------------


def _leaves(obj, prefix=""):
    """``(path, array)`` for every numeric value in a decoded results dict."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _leaves(v, f"{prefix}.{k}" if prefix else str(k))
    elif isinstance(obj, (list, tuple)) and obj and all(isinstance(v, dict) for v in obj):
        for i, v in enumerate(obj):
            yield from _leaves(v, f"{prefix}[{i}]")
    else:
        try:
            arr = np.asarray(obj, dtype=float)
        except (TypeError, ValueError):
            return
        yield prefix, arr


def results_difference(old: dict, new: dict) -> tuple[float, str]:
    """The largest relative difference between two results dicts, and where it is.

    Relative to the larger magnitude of the two values; values that are zero in
    both count as equal and NaN in both as equal. A value only one of them has,
    or whose shape changed, counts as a difference of ``inf``.
    """
    a, b = dict(_leaves(old)), dict(_leaves(new))
    worst, where = 0.0, ""
    for key in sorted(a.keys() | b.keys()):
        if key not in a or key not in b or a[key].shape != b[key].shape:
            return float("inf"), key
        x, y = a[key], b[key]
        both_nan = np.isnan(x) & np.isnan(y)
        scale = np.maximum(np.abs(x), np.abs(y))
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(both_nan | (scale == 0), 0.0, np.abs(x - y) / scale)
        rel = np.nan_to_num(rel, nan=np.inf)
        if rel.size and rel.max() > worst:
            worst, where = float(rel.max()), key
    return worst, where


@dataclass
class Change:
    """How one item's record differs from the published run."""

    key: tuple[str, str, str, str]
    status: str  # new, missing, changed, rerun (same results, new record) or same
    new: Optional[Entry] = None
    old: Optional[Entry] = None
    difference: float = 0.0
    where: str = ""


@dataclass
class Comparison:
    """What changed between the records the codes have now and a published run."""

    run: Run
    against: Optional[Run]
    changes: list[Change]

    def count(self, status: str) -> int:
        return sum(c.status == status for c in self.changes)

    def format(self) -> str:
        if self.against is None:
            lines = ["nothing is published yet: every record is new"]
        else:
            lines = [f"compared with {self.against.tag} (published {self.against.date}, "
                     f"codes {', '.join(self.against.codes)})"]
        group = None
        for c in self.changes:
            if c.status == "same":
                continue
            model, library, label, item = c.key
            if (model, library) != group:
                group = (model, library)
                lines += ["", f"{model} {library}"]
            if c.status == "new":
                note = c.new.build_id
            elif c.status == "missing":
                note = f"was {c.old.build_id}"
            else:
                note = f"{c.new.build_id}, was {c.old.build_id}"
                if c.status == "changed":
                    diff = "a value added, removed or reshaped" if c.difference == float("inf") \
                        else f"largest relative difference {c.difference:.3g}"
                    note += f"; {diff} in {c.where}"
            lines.append(f"    {label:14s} {item:12s} {c.status:8s} {note}")
        counts = ", ".join(f"{self.count(s)} {s}" for s in ("new", "missing", "changed", "rerun", "same"))
        return "\n".join(lines + ["", f"{len(self.changes)} records: {counts}"])


def compare_runs(run: Run, against: Optional[Run]) -> Comparison:
    """Compare ``run`` with the published run ``against`` over the models, libraries and codes of ``run``."""
    names = set(run.code_names if run.code_names is not None else (e.code for e in run.entries))
    old = {} if against is None else {e.key: e for e in against.entries
                                      if e.model in run.models and e.library in run.libraries and e.code in names}
    new = {e.key: e for e in run.entries}
    changes = []
    for key in sorted(old.keys() | new.keys()):
        n, o = new.get(key), old.get(key)
        if o is None:
            changes.append(Change(key, "new", new=n))
        elif n is None:
            changes.append(Change(key, "missing", old=o))
        elif n.blob == o.blob:
            changes.append(Change(key, "same", n, o))
        else:
            before = decode(json.loads(record_bytes(o)).get("results", {}))
            after = decode(json.loads(record_bytes(n)).get("results", {}))
            diff, where = results_difference(before, after)
            changes.append(Change(key, "changed" if diff > 0 else "rerun", n, o, diff, where))
    return Comparison(run, against, changes)


def compare(project: Project, *, models, libraries, codes) -> Comparison:
    """What changed between the records the codes have now and the newest published run."""
    return compare_runs(collect(project, models=models, libraries=libraries, codes=codes), newest(project))


# --- publishing --------------------------------------------------------------


@dataclass
class Published:
    """What :func:`publish` attached."""

    tag: str
    asset: str
    run: Run
    kept: int
    """Records already attached and not made again here."""
    missing: list[tuple[str, str, str, str]] = field(default_factory=list)
    """Items of the release check's set the candidates have no record of."""

    def format(self) -> str:
        counts: dict[str, int] = {}
        for e in self.run.entries:
            counts[e.code] = counts.get(e.code, 0) + 1
        lines = [f"attached {self.asset} to {self.tag}: {len(self.run.entries)} records "
                 f"({', '.join(f'{n} {c}' for c, n in counts.items())})"
                 + (f", {self.kept} of them kept from what was attached before" if self.kept else "")]
        if self.missing:
            lines.append(f"{len(self.missing)} items have no record yet, e.g. "
                         + ", ".join(" ".join(k) for k in self.missing[:3])
                         + ": run them (vv run --release-check) and publish again, from any machine")
        return "\n".join(lines)


def publish(project: Project, tag: str, codes) -> Published:
    """Attach the release check's records of ``codes``, built from the commit ``tag`` names, to that release.

    ``codes`` are the candidates as :func:`vv.release_check.release_check` was
    given them. Every candidate record must come from the tag's commit with no
    uncommitted changes; the references are the ones the check grades against.
    What the release already has attached is kept where nothing here replaces
    it, so this can be run again as more records are made.
    """
    from .release_check import pinned_environment, setup

    github = _github(project)
    release = next((r for r in github.releases() if r["tag_name"] == tag), None)
    if release is None:
        raise PublishError(f"{project.repository} has no release {tag}: make the release (a draft will do), "
                           "then publish its records")
    commit = github.commit(tag)
    s = setup(project, codes, besides=tag, github=github)
    models = ALL if s.check.models == ALL else list(s.check.models)
    with pinned_environment(s.check.environment):
        run = collect(project, models=models, libraries=list(s.check.libraries), codes=s.codes)
        sel = select(project, models=models, libraries=list(s.check.libraries), codes=s.codes, records_only=True)
        expected = {(model, library, row.label, item)
                    for model, library in sel.pairs for code in sel.codes if code.name in s.names
                    and project.runs(model, library, code)
                    for row in project.rows(model, library, code, sel.codes) for item in row.items}
    wrong = [e for e in run.entries if e.code in s.names and (e.commit != commit or e.dirty)]
    if wrong:
        raise PublishError(f"{len(wrong)} records of {', '.join(sorted(s.names))} are not from {tag} "
                           f"({commit[:12]}) with no uncommitted changes, e.g. " + ", ".join(
                               f"{e.path} ({e.build_id})" for e in wrong[:3]))
    entries = {e.key: e for e in run.entries}
    kept = 0
    if any(a["name"] == project.asset for a in release.get("assets", [])):
        before = load(project, release, github)
        for e in before.entries:
            if e.key not in entries and e.model in run.models and e.library in run.libraries:
                entries[e.key] = e
                kept += 1
        run.codes = list(dict.fromkeys(before.codes + run.codes))
    run = Run(run.codes, run.models, run.libraries, sorted(entries.values(), key=lambda e: e.key), tag,
              datetime.date.today().isoformat())
    github.upload(release, project.asset, archive(run))
    return Published(tag, project.asset, run, kept, sorted(expected - entries.keys()))


__all__ = ["Change", "Comparison", "Entry", "GitHub", "PublishError", "Published", "Run", "archive", "blob_id",
           "collect", "compare", "compare_runs", "load", "newest", "publish", "published", "record_bytes"]
