"""Write the OKTAVIAN measurement records from the pinned report files.

Reads the FENDL-2 benchmark sublibrary's scans of JAERI-M 94-014 (downloaded
once into ``~/.cache/yamc-verification/oktavian`` and checked against their
sha256 pins) and writes each sphere's ``<sphere>/measurement/<item>.json``::

    python experiments/transport/oktavian/build_measurement.py

The files are scanned report pages. The parsers undo the OCR substitutions
they can undo safely (O for 0, l for 1, a stray ~ or comma) and repair lost
exponent signs only where the bin edges must join up. A value that cannot be
read safely is left out of the comparison (``None`` in the record) and
reported, never guessed.

The record holds the measured neutron leakage per unit lethargy and photon
leakage per MeV, per source neutron, with their errors, and the experiment's
source neutron spectrum and the tritium target's gamma rays. Each sphere's
``spec.toml`` repeats the source spectra and the leakage bins, and
``tests/test_oktavian.py`` checks that they agree.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import urllib.request
from pathlib import Path

from vv.records import SCHEMA, encode, settings_hash

HERE = Path(__file__).resolve().parent

# --- the experiment ----------------------------------------------------------

# The spheres, by sample nuclide. To add one, take its density from Table 4.1,
# its vessel type and source table from n-leak/report.txt, and pin its two
# .dat files.
SPHERES = {
    "Al27": {"element": "Al", "density": 1.223, "vessel": "Type-II", "steel": "SUS-304",
             "source": "MCNP deck",
             "neutrons": ("n-leak/al40.dat", "3fdefe48a9a45157b7b1109fd387e7b1841460cadc77ca4f13022c56007e4aaf"),
             "photons": ("g-leak/al40.dat", "bfba2b0b0e164f04328165dbcbaa856d23095230cea850ca881541eb3288437f")},
    "Mn55": {"element": "Mn", "density": 4.37, "vessel": "Type-I", "steel": "SS-41",
             "source": "Table 4.2 Neutron source spectrum for LiF, Mn, Cu, Mo and W.",
             "neutrons": ("n-leak/mn60.dat", "51aaf22e1a735248e5e2156b4df025ffd39498fb5a0cc55d83995b80104f5464"),
             "photons": ("g-leak/mn60.dat", "09d2dd28dfd0936a08dce6f15e4ec526222f118d88069be87999a11e0fd293fb")},
}

REPORT = "JAERI-M 94-014"
SOURCE_URL = ("https://www.oecd-nea.org/dbforms/data/eva/evatapes/fendl_20/"
              "validation/benchmarks/jaerim94014/oktavian/")
REPORTS = {
    "n-leak/report.txt": "39c07f467e6208532cc96f151160be9df94b6e6ea3fb3c7f68725e867e963b91",
    "g-leak/report.txt": "30969b2ddcf928e7b37ef48487545ff1f27063c0edc512f311b909f863bd24c0",
}
TARGET_PHOTONS_PER_NEUTRON = 0.0862  # Table 3.1, the same target for every sphere

MEASUREMENT = "measurement"
"""The name the measurement is filed under, beside the codes' names."""


def _download_dir() -> Path:
    root = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    return root / "yamc-verification" / "oktavian"


def download(name: str, sha256: str) -> str:
    """The text of one report file, downloaded once and checked against its pin."""
    path = _download_dir() / name
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(SOURCE_URL + name, headers={"User-Agent": "Mozilla/5.0"})
        path.write_bytes(urllib.request.urlopen(request).read())
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha256:
        raise ValueError(f"{path} does not match its sha256 pin; delete it and run again")
    return path.read_text().replace("\r", "")


# --- reading the scanned report ----------------------------------------------


def number(token: str) -> float:
    """A number from the scan, with the substitutions that are safe to undo."""
    return float(token.replace("O", "0").replace("l", "1").replace("~", "")
                 .replace(",", ".").replace("Ee", "E+"))


def flips(token: str) -> list[float]:
    """The value as read, and with its exponent sign flipped either way."""
    value = number(token)
    match = re.search(r"E[-+]?(\d+)$", token)
    k = int(match.group(1)) if match else 0
    return [value] if k == 0 else [value, value * 10 ** (2 * k), value / 10 ** (2 * k)]


def read_bins(text: str, name: str, need_error: bool = True, notes: list | None = None):
    """The (upper, lower, value, error) rows of a scanned spectrum in MeV, descending.

    Edges are repaired only where they must join up: each bin's upper edge is
    the previous bin's lower edge, so a lost exponent sign is put back and a
    missing row is an error, not a silently widened bin. A value (or, with
    ``need_error``, an error) that cannot be read is ``None``, and that bin is
    left out of the comparison. The files mark an empty bin with 1E-38 or 0.
    What was left out is appended to ``notes``.
    """
    rows = []
    for line in text.splitlines():
        tokens = line.split()
        if len(tokens) < 3 or not re.match(r"[~\d.]", tokens[0]):
            continue
        try:
            first, second = number(tokens[0]), number(tokens[1])
        except ValueError:
            continue
        # Some files list the lower edge first and some the upper.
        up_tok, lo_tok = (tokens[0], tokens[1]) if first > second else (tokens[1], tokens[0])
        rows.append((up_tok, lo_tok, tokens[2:]))
    if len(rows) > 1 and number(rows[0][0]) < number(rows[1][0]):
        rows.reverse()  # ascending in the file
    out, unreadable, empty = [], [], []
    for up_tok, lo_tok, rest in rows:
        if out:
            upper = out[-1][1]
            printed = min(flips(up_tok), key=lambda c: abs(math.log(c / upper)))
            if not math.isclose(printed, upper, rel_tol=2e-3):
                raise ValueError(f"{name}: the bin below {upper:.5g} MeV starts at {up_tok}: "
                                 "a row is missing or misread")
        else:
            upper = number(up_tok)
        lower = min(flips(lo_tok), key=lambda c: abs(math.log(c * 1.08 / upper)))
        values = []
        for token in (rest + [None, None])[:2]:
            try:
                values.append(None if token is None else number(token))
            except ValueError:
                values.append(None)
        value, error = values
        where = f"{lower:.4g}-{upper:.4g} MeV"
        if value is None or (need_error and error is None):
            unreadable.append(f"{where} ({' '.join(rest)})")
            value = None
        elif value < 1e-30:
            empty.append(where)
            value = None if need_error else 0.0
        out.append((upper, lower, value, error))
    if notes is not None:
        if unreadable:
            notes.append(f"{name}: {len(unreadable)} bins unreadable in the scan, left out: "
                         + "; ".join(unreadable))
        if empty and need_error:
            notes.append(f"{name}: {len(empty)} bins have no measurement (1E-38 or 0), left out: "
                         + ", ".join(empty))
    return out


def source_spectrum(sphere: dict) -> tuple[list[float], list[float]]:
    """Ascending source bin edges (eV) and the fraction of neutrons in each."""
    text = download("n-leak/report.txt", REPORTS["n-leak/report.txt"])
    if sphere["source"] == "MCNP deck":
        # The SI1/SP1 histogram of Fig. 4.21. One SP1 entry, 8.581E-03 at
        # 0.50-0.57 MeV, is ten times its neighbours and makes the
        # probabilities sum to 1.007; read as 8.581E-04 they sum to 0.9993, so
        # that is taken as a digit lost in the scan.
        def values(s):
            return [number(t) for t in s.split()]
        edges = values(text.split("SI1")[1].split("C    *** SOURCE")[0])
        probs = values(text.split("SP1")[1].split("C     *****")[0])[1:]
        probs = [8.581e-4 if p == 8.581e-3 else p for p in probs]
        return [e * 1e6 for e in edges], [p / sum(probs) for p in probs]
    # A table of lethargy flux: each bin's share is the flux times ln(up/low).
    body = re.split(r"\nTable 4\.\d|\nFig", text.split(sphere["source"])[-1])[0]
    bins = read_bins(body, sphere["source"], need_error=False)[::-1]
    if any(v is None for _, _, v, _ in bins):
        raise ValueError(f"{sphere['source']}: a source bin is unreadable in the scan")
    probs = [v * math.log(up / lo) for up, lo, v, _ in bins]
    edges = [bins[0][1]] + [up for up, _, _, _ in bins]
    return [e * 1e6 for e in edges], [p / sum(probs) for p in probs]


def target_photons() -> tuple[list[float], list[float]]:
    """Table 3.1: the target's own gammas, 0.1 MeV groups given by upper edge (eV)."""
    text = download("g-leak/report.txt", REPORTS["g-leak/report.txt"])
    body = text.split("Table 3.1")[-1].split("Total number")[0]
    table = []
    for line in body.splitlines():
        tokens = line.split()
        if len(tokens) == 2:
            try:
                table.append((number(tokens[0]), number(tokens[1])))
            except ValueError:
                pass
    edges = [(table[0][0] - 0.1) * 1e6] + [upper * 1e6 for upper, _ in table]
    return edges, [p / sum(p for _, p in table) for _, p in table]


def measured(sphere: dict, particle: str, notes: list | None = None):
    """Ascending edges (eV), values and errors; ``None`` marks an unusable bin."""
    name, sha256 = sphere[f"{particle}s"]
    bins = read_bins(download(name, sha256), name, notes=notes)[::-1]
    edges = [bins[0][1] * 1e6] + [up * 1e6 for up, _, _, _ in bins]
    return edges, [b[2] for b in bins], [b[3] for b in bins]


# --- the measurement record --------------------------------------------------


def measurement_path(item: str) -> Path:
    """Where the sphere's measurement record is committed: beside its spec."""
    return HERE / item.lower() / MEASUREMENT / f"{item}.json"


def measurement(item: str) -> tuple[dict, dict, list[str]]:
    """The measured results of one sphere, the record's identity, and what was left out."""
    sphere = SPHERES[item]
    notes: list[str] = []
    n_edges, n_value, n_error = measured(sphere, "neutron", notes)
    p_edges, p_value, p_error = measured(sphere, "photon", notes)
    source_edges, source_probs = source_spectrum(sphere)
    target_edges, target_probs = target_photons()
    files = {name: sha for name, sha in (sphere["neutrons"], sphere["photons"], *REPORTS.items())}
    digest = hashlib.sha256("".join(f"{k}={v}\n" for k, v in sorted(files.items())).encode()).hexdigest()
    identity = {"name": MEASUREMENT, "version": REPORT, "commit": None, "dirty": None, "binary_sha": None,
                "backend": None, "build_id": f"{REPORT.replace(' ', '-')}+sha{digest[:12]}",
                "source": {"url": SOURCE_URL, "files": files}}
    results = {
        "n_energy_bins": n_edges, "neutron_leakage": n_value, "neutron_leakage_error": n_error,
        "p_energy_bins": p_edges, "photon_leakage": p_value, "photon_leakage_error": p_error,
        "units": {"neutron": "leakage per unit lethargy per source neutron",
                  "photon": "leakage per MeV per source neutron"},
        "source_neutrons": {"energy_bins": source_edges, "probabilities": source_probs},
        "target_photons": {"energy_bins": target_edges, "probabilities": target_probs,
                           "per_source_neutron": TARGET_PHOTONS_PER_NEUTRON},
        "left_out": notes,
    }
    return results, identity, notes


def write_measurement(item: str) -> Path:
    """Write the measurement record of one sphere; return its path.

    The same shape as a code's record (:mod:`vv.records`), with no library: a
    measurement is the same whatever data a code runs with.
    """
    results, identity, _ = measurement(item)
    sphere = SPHERES[item]
    settings = {"sphere": item, "vessel": sphere["vessel"], "steel": sphere["steel"],
                "density": sphere["density"], "report": REPORT}
    record = {"schema": SCHEMA, "library": None, "code": MEASUREMENT, "item": item,
              "code_identity": identity, "settings": settings, "settings_hash": settings_hash(settings),
              "run": {"date": None, "host": None, "elapsed_seconds": None},
              "results": encode(results)}
    path = measurement_path(item)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=1, allow_nan=False) + "\n")
    return path


def main() -> int:
    for item in sorted(SPHERES):
        path = write_measurement(item)
        _, _, notes = measurement(item)
        print(f"wrote {path.relative_to(HERE)}")
        for note in notes:
            print(f"  {note}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
