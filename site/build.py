"""Build the verification and validation site: ``python site/build.py [out]`` (default ``_site``).

The site shows yamc against OpenMC and yani against FISPACT-II and the
measurements, from the benchmark data of this checkout (its tag, in CI) and
the newest published runs: the records attached to the releases of
yamc-and-yani (see :mod:`vv.publish`), and the run before each, to show what
moved. Nothing is simulated and no nuclear data is read; it needs ``gh``
logged in with read access to yamc-and-yani's releases.

It writes:

* ``index.html``, the results explorer, and ``index.json``, one row per
  graded result (or per result with nothing to grade it against);
* ``records/<blob>.json``, every record of the runs, which the explorer
  fetches when a row is opened;
* ``benchmarks/<model>.html``, each benchmark's summary, set-up and
  provenance, from its spec and ``PROVENANCE.md``.
"""

from __future__ import annotations

import argparse
import html
import json
import re
import shutil
import sys
import time
from pathlib import Path
from typing import Optional

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "packages" / "vv" / "src"))

from vv import publish, quantities  # noqa: E402
from vv import site as vv_site  # noqa: E402
from vv import grading  # noqa: E402
from vv.grading import GRADES  # noqa: E402
from vv.specproject import SpecProject  # noqa: E402

REPOSITORY = "fusion-neutronics/yamc-and-yani"
"""Where the published runs are: the releases of this repository."""
SOURCE = (
    "https://github.com/fusion-neutronics/yamc-and-yani-verification-and-validation"
)
NAME = "yamc and yani verification and validation"

UNITS = {
    "decay_heat_per_gram": "µW/g",
    "effective_cross_section": "b",
    "decay_heat_per_fission": "MeV/fission",
}
LABELS = {
    "decay_heat_per_gram": "Decay heat",
    "effective_cross_section": "Effective cross section",
    "decay_heat_per_fission": "Decay power",
}
REFERENCES = {
    "openmc": "OpenMC",
    "fispact-ii": "FISPACT-II",
    "measurement": "Measurement",
}


class Family(SpecProject):
    """One code's side of the benchmarks, as the site reads it: its specs, its asset and what it is graded against."""

    repository = REPOSITORY

    def __init__(
        self, code: str, asset: str, case_models: bool, graded_against: tuple[str, ...]
    ):
        super().__init__(ROOT, ROOT)
        self.code, self.asset, self.case_models, self.graded_against = (
            code,
            asset,
            case_models,
            graded_against,
        )

    def parse_code(self, spec):
        raise ValueError("the site runs no code")

    def accepts(self, code):
        raise ValueError("the site runs no code")


FAMILIES = [
    Family("yamc", "vv-yamc.tar.gz", False, ("openmc",)),
    Family("yani", "vv-yani.tar.gz", True, ("fispact-ii", "measurement")),
]


def runs(family: Family) -> list[publish.Run]:
    """The newest published run of ``family`` and the one before, newest first."""
    github = publish.GitHub(family.repository)
    return [
        publish.load(family, r, github) for r in publish.published(family, github)[:2]
    ]


def _rows(family: Family, run: publish.Run) -> list[dict]:
    """One row per result of a code in ``run``: its grade, and the records it is shown with."""
    grades = family.grades(run)
    names = set(family.graded_against)
    by_item: dict = {}
    for e in run.entries:
        by_item.setdefault((e.model, e.library, e.item), []).append(e)
    rows = []
    for e in run.entries:
        if e.code in names or e.model not in family.specs:
            continue
        suffix = e.label[len(e.code) :]  # the variant, e.g. -led
        files = {e.label: vv_site.record_path(e)}
        for other in by_item[(e.model, e.library, e.item)]:
            if other.code in names and other.label in (other.code + suffix, other.code):
                files.setdefault(other.code, vv_site.record_path(other))
        g = grades.get(e.key)
        rows.append(
            {
                "id": "/".join(e.key),
                "family": family.code,
                "model": e.model,
                "library": e.library,
                "code": e.code,
                "label": e.label,
                "variant": suffix.lstrip("-"),
                "item": e.item,
                "band": g.band if g else None,
                "note": g.note if g else "nothing to grade it against",
                "distances": dict(g.distances) if g else {},
                "build": e.build_id,
                "files": files,
            }
        )
    return rows


def _model(family: Family, model: str, run: Optional[publish.Run]) -> dict:
    folder, s = family.specs[model]
    out = {
        "title": s.title,
        "family": family.code,
        "domain": folder.parts[1],
        "page": f"benchmarks/{model}.html",
        "kind": "case"
        if s.item_kind == "case"
        else "depletion"
        if s.depletion is not None
        else "transport",
        "measure": grading.measure(s),
    }
    if out["kind"] == "case":
        q = s.measure["quantity"]
        keys = set()
        for e in run.entries if run else ():
            if e.model == model and e.code == "measurement":
                keys = set(json.loads(publish.record_bytes(e)).get("results", {}))
                break
        out.update(
            quantity=LABELS.get(q, q),
            unit=UNITS.get(q, ""),
            value=quantities.QUANTITIES[q][0],
            sigma=next((k for k in sorted(keys) if "sigma" in k), None),
            x=next((k for k in ("times", "times_s") if k in keys), None),
        )
    return out


def build_index(
    families_runs: dict[str, list[publish.Run]], site: Optional[Path] = None
) -> dict:
    """The index of each family's newest run, with the run before's grade beside each row."""
    rows, models, shown = [], {}, {}
    for family in FAMILIES:
        found = families_runs.get(family.code) or []
        run = found[0] if found else None
        previous = found[1] if len(found) > 1 else None
        for model in family.models():
            models[model] = _model(family, model, run)
        shown[family.code] = {
            "run": vv_site.run_summary(run),
            "previous": vv_site.run_summary(previous),
        }
        if run is None:
            continue
        if site is not None:
            vv_site.item_records(run, site)
        mine = _rows(family, run)
        if previous is not None:
            before = {r["id"]: r for r in _rows(family, previous)}
            for r in mine:
                was = before.get(r["id"])
                r["previous"] = (
                    {
                        "band": was["band"],
                        "distances": was["distances"],
                        "build": was["build"],
                    }
                    if was
                    else None
                )
        rows += mine
    return {
        "schema_version": 1,
        "generated_unix": int(time.time()),
        "runs": shown,
        "bands": list(GRADES),
        "references": REFERENCES,
        "models": models,
        "rows": rows,
    }


# --- pages -------------------------------------------------------------------


def header(prefix: str, current: str) -> str:
    links = [("Results", "index.html"), ("Benchmarks", "benchmarks/index.html")]
    nav = "".join(
        f'<a href="{prefix}{page}"'
        + (' aria-current="page"' if page == current else "")
        + f">{title}</a>"
        for title, page in links
    )
    return (
        f'<header class="page"><p class="site-name"><a href="{prefix}index.html">{NAME}</a></p>'
        f'<nav class="site" aria-label="Site">{nav}</nav></header>'
    )


def frame(title: str, body: str, prefix: str, current: str, source: str = "") -> str:
    foot = (
        f'<footer>Built from <a href="{SOURCE}/tree/main/{source}">{html.escape(source)}</a>.</footer>'
        if source
        else ""
    )
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)} · yamc and yani V&amp;V</title>
<link rel="stylesheet" href="{prefix}vv.css">
<link rel="stylesheet" href="{prefix}site.css">
</head>
<body>
<main>
{header(prefix, current)}
<article class="prose">
{body}
</article>
{foot}
</main>
</body>
</html>
"""


def markdown(text: str) -> str:
    import markdown as md

    return md.markdown(text, extensions=["tables", "fenced_code", "sane_lists"])


def _items(s) -> str:
    if s.item_kind == "case":
        return f"{len(s.cases)} cases"
    if s.fixed:
        return "the cells " + ", ".join(
            f"<code>{html.escape(c)}</code>" for c in s.cells_tallied()
        )
    select = (
        s.item_select
        if isinstance(s.item_select, str)
        else ", ".join(s.item_select or ())
    )
    return f"{html.escape(s.item_kind)}s, <code>{html.escape(select)}</code>"


def benchmark_page(family: Family, model: str, rows: list[dict]) -> str:
    folder, s = family.specs[model]
    mine = [r for r in rows if r["model"] == model]
    counts = {b: sum(r["band"] == b for r in mine) for b in GRADES}
    graded = sum(counts.values())
    against = ", ".join(REFERENCES.get(n, n) for n in family.graded_against)
    parts = [
        f"<h1>{html.escape(s.title)}</h1>",
        markdown(s.summary),
        "<h2>Set-up</h2><ul>",
        f"<li>Run by {family.code}, graded against {html.escape(against)}.</li>",
        f"<li>Libraries: {', '.join(f'<code>{html.escape(lib)}</code>' for lib in s.libraries)}.</li>",
        f"<li>Items: {_items(s)}.</li>",
        f"<li>Transport: {html.escape(', '.join(s.transport)) or 'none'}"
        + (
            f"; {s.batches} batches of {', '.join(f'{n:,} {p}s' for p, n in s.particles.items())}"
            if s.transport
            else ""
        )
        + (f"; variants {html.escape(str(dict(s.variants)))}" if s.variants else "")
        + ".</li>",
        "</ul>",
        "<h2>Results</h2>",
    ]
    if mine:
        parts.append(
            f"<p>{len(mine)} results in the newest published run, {graded} graded: "
            + ", ".join(f"{n} {b}" for b, n in counts.items() if n)
            + f'. <a href="../index.html#model={model}">Open them in the explorer</a>.</p>'
        )
    else:
        parts.append("<p>No published run has results for this benchmark yet.</p>")
    provenance = ROOT / folder / "PROVENANCE.md"
    if provenance.is_file():
        parts += [
            "<h2>Provenance</h2>",
            markdown(re.sub(r"^# .*\n", "", provenance.read_text(), count=1)),
        ]
    return frame(s.title, "\n".join(parts), "../", "", f"{folder.as_posix()}/spec.toml")


def benchmarks_index(index: dict) -> str:
    groups: dict = {}
    for model, m in index["models"].items():
        groups.setdefault((m["family"], m["domain"]), []).append((model, m))
    parts = [
        "<h1>Benchmarks</h1>",
        "<p>Every model, with its set-up and where its data comes from.</p>",
    ]
    for (family, domain), items in sorted(groups.items()):
        parts.append(f"<h2>{family}: {domain.replace('-', ' ')}</h2><ul>")
        for model, m in items:
            parts.append(
                f'<li><a href="{model}.html">{html.escape(m["title"])}</a> <code>{model}</code></li>'
            )
        parts.append("</ul>")
    return frame("Benchmarks", "\n".join(parts), "../", "benchmarks/index.html")


def build(
    out: Path | str, families_runs: Optional[dict[str, list[publish.Run]]] = None
) -> dict:
    """Write the whole site into ``out``; return its index."""
    out = Path(out)
    if out.exists():
        shutil.rmtree(out)
    (out / "benchmarks").mkdir(parents=True)
    if families_runs is None:
        families_runs = {f.code: runs(f) for f in FAMILIES}
    vv_site.copy_assets(out)
    shutil.copyfile(HERE / "site.css", out / "site.css")
    index = build_index(families_runs, out)
    (out / "index.json").write_text(
        json.dumps(index, separators=(",", ":"), allow_nan=False)
    )
    (out / "index.html").write_text(
        (HERE / "index.html")
        .read_text()
        .replace("<!-- vv:header -->", header("", "index.html"))
    )
    for family in FAMILIES:
        for model in family.models():
            page = out / "benchmarks" / f"{model}.html"
            page.parent.mkdir(parents=True, exist_ok=True)
            depth = model.count("/")
            text = benchmark_page(family, model, index["rows"])
            if depth:  # pages nested by the model's folders link up that much further
                text = text.replace(
                    'href="../', 'href="' + "../" * (depth + 1)
                ).replace('src="../', 'src="' + "../" * (depth + 1))
            page.write_text(text)
    (out / "benchmarks" / "index.html").write_text(benchmarks_index(index))
    return index


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="python site/build.py", description=__doc__.split("\n\n")[0]
    )
    ap.add_argument(
        "out",
        nargs="?",
        default="_site",
        help="folder to write the site into (default: _site)",
    )
    args = ap.parse_args(argv)
    index = build(args.out)
    for code, r in index["runs"].items():
        print(
            f"{code}: "
            + (f"run {r['run']['tag']}" if r["run"] else "no published run yet")
        )
    print(
        f"{args.out}: {len(index['rows'])} rows, {len(index['models'])} benchmark pages"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
