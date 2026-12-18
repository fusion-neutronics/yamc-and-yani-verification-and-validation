"""The OKTAVIAN spheres: the scan parser, the measurement records, and their specs.

Nothing is downloaded: the parser is driven with text written for the test, and
the rest reads the committed records and specs.
"""

import json
import math
import sys
from pathlib import Path

import pytest
from vv import spec

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments/transport/oktavian"
sys.path.insert(0, str(HERE))
import build_measurement as oktavian  # noqa: E402


# --- reading the scan ---------------------------------------------------------


def test_the_parser_undoes_safe_ocr_substitutions_and_joins_the_bins():
    text = "\n".join([
        "  upper     lower     value      error",
        "  2.0E+0l   1.5E+00   3.0E-02    1.0E-03",   # l for 1 in the exponent
        "  1.5E+00   1.0E+0O   2.0E-02    1,0E-03",   # O for 0, comma for point
        "  1.0E+00   5.0E-01   1.0E-02    5.0E-04",
        "  5.0E+01   2.5E-01   1E-38      0.0E+00",   # the upper edge lost its exponent sign; no measurement
        "  2.5E-01   1.0E-01   ~4.0E-03   abc",       # its error cannot be read
    ])
    notes = []
    rows = oktavian.read_bins(text, "test.dat", notes=notes)
    uppers = [r[0] for r in rows]
    lowers = [r[1] for r in rows]
    assert uppers[0] == pytest.approx(20.0) and uppers[3] == pytest.approx(0.5)  # 5.0E+01 read as 5.0E-01
    assert all(math.isclose(lo, up) for lo, up in zip(lowers, uppers[1:]))
    assert [r[2] for r in rows] == [pytest.approx(0.03), pytest.approx(0.02), pytest.approx(0.01), None, None]
    assert any("1 bins unreadable" in n for n in notes) and any("1 bins have no measurement" in n for n in notes)


def test_a_missing_row_is_an_error_not_a_wider_bin():
    text = "2.0E+00 1.5E+00 3.0E-02 1.0E-03\n1.0E+00 5.0E-01 1.0E-02 5.0E-04\n"
    with pytest.raises(ValueError, match="a row is missing or misread"):
        oktavian.read_bins(text, "test.dat")


# --- the committed measurement records ----------------------------------------


@pytest.mark.parametrize("item", sorted(oktavian.SPHERES))
def test_each_sphere_has_a_measurement_record_from_the_pinned_files(item):
    record = json.loads(oktavian.measurement_path(item).read_text())
    assert record["schema"] == 1 and record["code"] == oktavian.MEASUREMENT and record["item"] == item
    ident = record["code_identity"]
    sphere = oktavian.SPHERES[item]
    assert ident["version"] == oktavian.REPORT and ident["build_id"].startswith("JAERI-M-94-014+sha")
    assert ident["source"]["files"] == {sphere["neutrons"][0]: sphere["neutrons"][1],
                                        sphere["photons"][0]: sphere["photons"][1], **oktavian.REPORTS}
    r = record["results"]
    for p, bins in (("neutron", "n_energy_bins"), ("photon", "p_energy_bins")):
        edges = r[bins]
        assert len(r[f"{p}_leakage"]) == len(r[f"{p}_leakage_error"]) == len(edges) - 1
        assert all(a < b for a, b in zip(edges, edges[1:]))
        assert sum(v is not None for v in r[f"{p}_leakage"]) > 40
    for spectrum in (r["source_neutrons"], r["target_photons"]):
        assert len(spectrum["probabilities"]) == len(spectrum["energy_bins"]) - 1
        assert sum(spectrum["probabilities"]) == pytest.approx(1.0)
    assert r["target_photons"]["per_source_neutron"] == oktavian.TARGET_PHOTONS_PER_NEUTRON
    # the D-T source peaks near 14 MeV
    probs, edges = r["source_neutrons"]["probabilities"], r["source_neutrons"]["energy_bins"]
    peak = max(range(len(probs)), key=probs.__getitem__)
    assert 13e6 < edges[peak] < 15e6


@pytest.mark.parametrize("item", sorted(oktavian.SPHERES))
def test_the_spec_runs_the_measured_sphere_with_its_source_and_bins(item):
    s = spec.load(HERE / item.lower() / "spec.toml")
    record = json.loads(oktavian.measurement_path(item).read_text())
    r, sphere = record["results"], oktavian.SPHERES[item]
    assert s.item_select == (item,) and s.materials["sample"].density == sphere["density"]
    neutrons, gammas = s.problem("endf-b8.1", item).sources
    assert (neutrons.particle, neutrons.strength, gammas.particle) == ("neutron", 1.0, "photon")
    assert gammas.strength == r["target_photons"]["per_source_neutron"]
    for source, measured in ((neutrons, r["source_neutrons"]), (gammas, r["target_photons"])):
        assert source.histogram and list(source.energies) == measured["energy_bins"]
        assert list(source.probabilities) == measured["probabilities"]
    tallies = {t.name: t for t in s.tallies}
    assert list(tallies["neutron_leakage"].energy_bins) == r["n_energy_bins"]
    assert list(tallies["photon_leakage"].energy_bins) == r["p_energy_bins"]
    assert all(t.surface == "vessel" and s.surfaces["vessel"].boundary == "vacuum" for t in tallies.values())
