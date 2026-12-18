"""The measured quantities a case model is compared on, derived from made-up depletion results."""

import json

import pytest
from vv import grading, quantities, spec


def _spec(tmp_path, quantity, case, **measure):
    (tmp_path / "cases.json").write_text(json.dumps({"cases": {"a/b": case}, "fluxes": {
        "f": {"energy_bins": [1.0, 2.0, 3.0], "values": [0.25, 0.75]}}}))
    shared = "".join(f"{k} = {json.dumps(v)}\n" for k, v in measure.items())
    (tmp_path / "spec.toml").write_text(f'schema = 1\ntitle = "t"\nsummary = "s"\nlibraries = ["lib"]\n'
                                        f'items = {{ kind = "case" }}\n[measure]\nquantity = "{quantity}"\n{shared}')
    return spec.load(tmp_path / "spec.toml")


def _case(timesteps, scale, composition, density=2.0, volume=0.5, **measure):
    return {"materials": {"m": {"composition": composition, "density": density, "temperature": 294.0}},
            "depletion": {"material": "m", "volume": volume, "timesteps": timesteps, "flux": "f",
                          "flux_scale": scale}, "measure": measure}


def test_decay_heat_per_gram(tmp_path):
    s = _spec(tmp_path, "decay_heat_per_gram", _case([10.0, 5.0, 5.0], [1e10, 0, 0], {"Fe": 1.0}, from_step=1))
    p = s.problem("lib", "a/b")
    heat = [{"Mn56": 9.0}, {"Mn56": 1e-6, "Fe55": 1e-6}, {"Mn56": 5e-7}]
    assert quantities.derive(p, {"decay_heat": heat}) == pytest.approx([2.0, 0.5])  # uW/g of 1 g


def test_effective_cross_section_sums_the_listed_products(tmp_path):
    s = _spec(tmp_path, "effective_cross_section",
              _case([1e-4], [1e21], {"Cr50": 1.0}, target="Cr50", products=["Cr49", "Cr49_m1"]))
    p = s.problem("lib", "a/b")
    final = {"Cr50": 0.5, "Cr49": 0.5 * 2e-27 * 1e17, "Cr49_m1": 0.5 * 1e-27 * 1e17, "V49": 1.0}
    assert quantities.derive(p, {"densities": [final]}) == pytest.approx([3e-3])  # barns, fluence 1e17


def test_decay_heat_per_fission_counts_fission_products_and_scales(tmp_path):
    heat = [{}, {"Cs137": 1e-3, "U239": 5.0}, {"Cs137": 5e-4, "Np239": 5.0, "weird": 5e-4}]
    burst = _spec(tmp_path, "decay_heat_per_fission", _case([1e-6, 2.0, 3.0], [1e22, 0, 0], {"U235": 1.0}),
                  from_step=1, below_mass_number=200, scale="time")
    f = quantities.MEV_PER_JOULE / 1e9
    assert quantities.derive(burst.problem("lib", "a/b"), {"decay_heat": heat, "fissions": 1e9}) == pytest.approx(
        [1e-3 * f * 2.0, 1e-3 * f * 5.0])
    finite = _spec(tmp_path, "decay_heat_per_fission", _case([100.0, 2.0], [1e14, 0], {"U235": 1.0}),
                   from_step=1, below_mass_number=200, scale=100.0)
    assert quantities.derive(finite.problem("lib", "a/b"), {"decay_heat": heat[:2], "fissions": 1e9}) == \
        pytest.approx([1e-3 * f * 100.0])
    with pytest.raises(ValueError, match="no fissions"):
        quantities.derive(finite.problem("lib", "a/b"), {"decay_heat": heat[:2], "fissions": 0.0})


def test_grading_a_case_model_on_the_mean_log_difference(tmp_path):
    s = _spec(tmp_path, "decay_heat_per_gram", _case([10.0, 5.0, 5.0], [1e10, 0, 0], {"Fe": 1.0}, from_step=1))
    reference = {"heat_uW_per_g": [2.0, 1.0, None], "heat_sigma_uW_per_g": [0.1, 0.1, 0.1]}
    g = grading.grade(s, reference, {"values": [2.0, 1.01, 3.0]}, against="measurement")
    assert g.band == "Good" and g.distances["measurement"] == pytest.approx(50 * 0.00995033, rel=1e-6)
    assert "over 2 of 3 points" in g.note
    with pytest.raises(ValueError, match="reference points"):
        grading.grade(s, reference, {"values": [1.0]})


def test_a_case_model_refuses_a_transport_table(tmp_path):
    s = _spec(tmp_path, "decay_heat_per_gram", _case([1.0], [1.0], {"Fe": 1.0}))
    text = (tmp_path / "spec.toml").read_text()
    (tmp_path / "spec.toml").write_text(text.replace("[measure]", 'transport = ["neutron"]\n[measure]'))
    with pytest.raises(spec.SpecError, match="transports nothing"):
        spec.load(tmp_path / "spec.toml")
    assert s.item_kind == "case"
