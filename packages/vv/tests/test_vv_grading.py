from types import SimpleNamespace

import numpy as np
import pytest

from vv import grading

TRANSPORT = SimpleNamespace(depletion=None, bands=None)
DEPLETION = SimpleNamespace(depletion=object(), bands=None)


def tallies(**scores):
    return {"tallies": {"t": {k: {"mean": np.asarray(m, float), "std": np.asarray(s, float)}
                              for k, (m, s) in scores.items()}}}


def test_measure_follows_the_spec():
    assert grading.measure(TRANSPORT) == "chi2"
    assert grading.measure(DEPLETION) == "max-rel-diff-%"


@pytest.mark.parametrize("value, band", [(0.0, "Excellent"), (1.49, "Excellent"), (1.5, "Good"),
                                         (4.99, "Fair"), (5.0, "Poor"), (np.inf, "Poor")])
def test_band_edges(value, band):
    assert grading.band(value, grading.BANDS["chi2"]) == band


def test_identical_results_are_excellent():
    r = tallies(flux=([1.0, 2.0, 3.0], [0.1, 0.1, 0.1]))
    g = grading.grade(TRANSPORT, r, r)
    assert (g.band, g.distances) == ("Excellent", {"reference": 0.0})


def test_chi2_combines_both_codes_standard_deviations():
    # Each bin differs by 2 combined sigma (sqrt(0.3^2 + 0.4^2) = 0.5): chi2/N = 4.
    ref = tallies(flux=([1.0, 2.0], [0.3, 0.3]))
    new = tallies(flux=([2.0, 1.0], [0.4, 0.4]))
    g = grading.grade(TRANSPORT, ref, new, against="openmc")
    assert g.band == "Fair" and g.distances["openmc"] == pytest.approx(4.0)
    assert g.note.startswith("chi2/N 4 (t)")


def test_bins_only_one_code_scores_in_are_reported_not_graded():
    ref = tallies(flux=([1.0, 1.0, 0.0], [0.1, 0.1, 0.0]))
    new = tallies(flux=([1.0, 1.0, 1.0], [0.1, 0.1, 0.1]))
    s = grading.chi2(*(ref["tallies"]["t"]["flux"][k] for k in ("mean", "std")),
                     *(new["tallies"]["t"]["flux"][k] for k in ("mean", "std")))
    assert list(s["terms"]) == [0.0, 0.0]
    assert s["only_graded"] == pytest.approx(1 / 3) and s["only_reference"] == 0.0
    assert "of the graded flux where the other scores none" in grading.grade(TRANSPORT, ref, new).note


def test_bins_below_a_millionth_of_the_peak_are_left_out():
    ref = tallies(flux=([1.0, 1e-8], [0.1, 1e-12]))
    new = tallies(flux=([1.0, 2e-8], [0.1, 1e-12]))
    assert grading.grade(TRANSPORT, ref, new).band == "Excellent"


def test_a_difference_with_no_uncertainty_is_poor():
    ref = tallies(flux=([1.0], [0.0]))
    assert grading.grade(TRANSPORT, ref, tallies(flux=([1.1], [0.0]))).band == "Poor"
    assert grading.grade(TRANSPORT, ref, ref).band == "Excellent"


def test_a_tallys_scores_are_pooled_and_the_worst_tally_sets_the_grade():
    # heating is 3.54 sigma off (12.5), flux agrees: pooled chi2/N 6.25.
    ref = tallies(flux=([1.0], [0.1]), heating=([1.0], [0.1]))
    new = tallies(flux=([1.0], [0.1]), heating=([1.5], [0.1]))
    g = grading.grade(TRANSPORT, ref, new)
    assert g.band == "Poor" and g.distances["reference"] == pytest.approx(6.25)
    assert "(t; worst score heating 12.5)" in g.note
    both = {"tallies": {**ref["tallies"], "u": new["tallies"]["t"]}}
    worse = {"tallies": {**ref["tallies"], "u": ref["tallies"]["t"]}}
    assert "(u;" in grading.grade(TRANSPORT, worse, both).note


def test_time_steps_are_graded_as_more_bins():
    ref = tallies(flux=([[1.0, 2.0], [3.0, 4.0]], [[0.1] * 2] * 2))
    assert grading.grade(TRANSPORT, ref, ref).distances["reference"] == 0.0


def test_a_tally_or_score_in_one_result_only_is_an_error():
    with pytest.raises(ValueError, match=r"one result only: \[\('t', 'flux'\), \('t', 'heating'\)\]"):
        grading.grade(TRANSPORT, tallies(flux=([1.0], [0.1])), tallies(heating=([1.0], [0.1])))


def test_spec_bands_replace_the_defaults():
    ref, new = tallies(flux=([1.0], [0.5])), tallies(flux=([2.0], [0.5]))  # chi2/N 2
    assert grading.grade(TRANSPORT, ref, new).band == "Good"
    assert grading.grade(SimpleNamespace(depletion=None, bands=(10.0, 20.0, 30.0)), ref, new).band == "Excellent"


def test_depletion_is_graded_on_the_largest_relative_difference():
    ref = {"densities": [{"Fe56": 1.0}, {"Fe56": 0.99, "Mn56": 1e-6, "H1": 1e-20}]}
    new = {"densities": [{"Fe56": 1.0}, {"Fe56": 0.99, "Mn56": 1.02e-6, "Co60": 1e-9}]}
    g = grading.grade(DEPLETION, ref, new)
    assert g.distances["reference"] == pytest.approx(100 * 0.02e-6 / 1.02e-6)
    assert g.band == "Fair" and "(Mn56 step 1)" in g.note and "1 nuclide(s) in one code only" in g.note


def test_depletion_steps_must_match():
    with pytest.raises(ValueError, match="1 reference steps but 2"):
        grading.grade(DEPLETION, {"densities": [{}]}, {"densities": [{}, {}]})
