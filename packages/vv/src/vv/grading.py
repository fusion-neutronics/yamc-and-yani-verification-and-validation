"""Grade one code's results on a spec against a reference code's, in four bands.

Both results are in the code-neutral layout the runners return: transport as
``{"tallies": {tally: {score: {"mean", "std"}}}}``, depletion as
``{"densities": [{nuclide: atom/b-cm} per step]}``. What is measured follows
from the spec, so a spec only ever chooses where the band edges sit:

* **Transport** is graded on the reduced chi-squared per bin, the two codes'
  standard deviations in quadrature, so a Monte Carlo difference is told apart
  from noise and the same bands hold at any particle count. Only bins where both
  codes score above a millionth of the larger peak count; a bin only one code
  scores in is reported as that code's share of its total, not graded. The
  bins of every score of one tally are pooled into one reduced chi-squared, so
  a tally of fifty one-bin reaction rates is not graded Poor by chance alone,
  and the result takes the worst tally.
* **Depletion** is graded on the largest relative difference, in percent, over
  the nuclides both codes hold above 1e-15 atom/b-cm at any step, because the
  densities carry no uncertainty.
* **A case model** is graded on its measured quantity (:mod:`vv.quantities`):
  the mean of ``|ln(C/R)|`` over the points both hold above zero, as a percent,
  the factor by which the two differ on average whichever way round.

Default band edges are :data:`BANDS`; a spec's ``[grading] bands`` moves them.
"""

from __future__ import annotations

import numpy as np

from .runner import Grade

GRADES = ("Excellent", "Good", "Fair", "Poor")
"""The bands, best first."""

BANDS = {"chi2": (1.5, 3.0, 5.0), "max-rel-diff-%": (0.1, 1.0, 5.0), "mean-log-diff-%": (0.1, 1.0, 5.0)}
"""The upper edge of Excellent, Good and Fair for each measure; anything above is Poor."""

PEAK_FRACTION = 1e-6
DENSITY_FLOOR = 1e-15


def measure(spec) -> str:
    """What ``spec``'s results are graded on: ``chi2``, ``max-rel-diff-%`` or ``mean-log-diff-%``."""
    if getattr(spec, "measure", None):
        return "mean-log-diff-%"
    return "max-rel-diff-%" if spec.depletion is not None else "chi2"


def band(value: float, edges) -> str:
    return next((g for g, e in zip(GRADES, edges) if value < e), GRADES[-1])


def chi2(ref_mean, ref_std, mean, std) -> dict:
    """The chi-squared term of each bin both score in, and the share of each one's total outside them."""
    r, rs, o, os_ = (np.ravel(np.asarray(x, dtype=float)) for x in (ref_mean, ref_std, mean, std))
    if r.shape != o.shape:
        raise ValueError(f"{r.size} reference bins but {o.size} bins to grade")
    floor = max(r.max(initial=0.0), o.max(initial=0.0)) * PEAK_FRACTION
    r_on, o_on = r > floor, o > floor
    both = r_on & o_on
    d = (o - r)[both]
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(d == 0, 0.0, (d / np.hypot(rs, os_)[both]) ** 2)
    share = lambda x, on: float(x[on].sum() / x[x > 0].sum()) if (x > 0).any() else 0.0  # noqa: E731
    return {"terms": terms, "only_reference": share(r, r_on & ~o_on), "only_graded": share(o, o_on & ~r_on)}


def max_rel_diff(ref_steps, steps) -> dict:
    """The largest relative difference (%) over the nuclides both hold above the floor, and where."""
    if len(ref_steps) != len(steps):
        raise ValueError(f"{len(ref_steps)} reference steps but {len(steps)} to grade")
    worst, at, shared, one_side = 0.0, None, set(), set()
    for i, (r, o) in enumerate(zip(ref_steps, steps)):
        for n in set(r) | set(o):
            a, b = abs(r.get(n, 0.0)), abs(o.get(n, 0.0))
            if max(a, b) < DENSITY_FLOOR:
                continue
            if min(a, b) < DENSITY_FLOOR:
                one_side.add(n)
                continue
            shared.add(n)
            d = 100 * abs(b - a) / max(a, b)
            if d > worst:
                worst, at = d, f"{n} step {i}"
    return {"max-rel-diff-%": worst, "at": at, "nuclides": len(shared), "one_side": sorted(one_side - shared)}


def mean_log_diff(ref_values, values) -> dict:
    """The mean ``|ln(C/R)|`` (%) over the points both hold above zero, and how many there are."""
    if len(ref_values) != len(values):
        raise ValueError(f"{len(ref_values)} reference points but {len(values)} to grade")
    pairs = [(r, c) for r, c in zip(ref_values, values) if r is not None and c is not None and r > 0 and c > 0]
    if not pairs:
        raise ValueError("no point both hold above zero")
    logs = np.abs(np.log([c / r for r, c in pairs]))
    return {"mean-log-diff-%": 100 * float(logs.mean()), "points": len(pairs), "of": len(values)}


def grade(spec, reference: dict, result: dict, against: str = "reference") -> Grade:
    """The grade of ``result`` against ``reference``, both runs of ``spec``.

    ``against`` names the reference in :attr:`Grade.distances`, which holds the
    measure itself (the worst tally's chi-squared, or the largest relative
    difference), so the release check sees a result move further away.
    """
    m = measure(spec)
    edges = spec.bands or BANDS[m]
    if m == "mean-log-diff-%":
        from .quantities import values

        s = mean_log_diff(values(spec.measure["quantity"], reference), values(spec.measure["quantity"], result))
        note = f"mean |ln(C/R)| {s[m]:.3g}% over {s['points']}" + (f" of {s['of']} points" if s["of"] > s["points"] else
                                                                     " points")
        return Grade(band(s[m], edges), note, {against: s[m]})
    if m == "max-rel-diff-%":
        s = max_rel_diff(reference["densities"], result["densities"])
        note = f"max rel diff {s['max-rel-diff-%']:.3g}%" + (f" ({s['at']})" if s["at"] else "")
        if s["one_side"]:
            note += f"; {len(s['one_side'])} nuclide(s) in one code only"
        return Grade(band(s[m], edges), note, {against: s[m]})
    keys = lambda t: {(n, k) for n, scores in t["tallies"].items() for k in scores}  # noqa: E731
    unmatched = keys(reference) ^ keys(result)
    if unmatched:
        raise ValueError(f"tallies and scores in one result only: {sorted(unmatched)}")
    worst, where, extra = -1.0, None, ""
    for name, scores in result["tallies"].items():
        per_score = {}
        for score, r in scores.items():
            ref = reference["tallies"][name][score]
            per_score[score] = chi2(ref["mean"], ref["std"], r["mean"], r["std"])
        terms = np.concatenate([c["terms"] for c in per_score.values()])
        value = float(terms.mean()) if terms.size else 0.0
        if value > worst:
            worst, where = value, name
            if len(per_score) > 1:
                top, c = max(per_score.items(), key=lambda kv: kv[1]["terms"].mean() if kv[1]["terms"].size else 0)
                if c["terms"].size:
                    where += f"; worst score {top} {c['terms'].mean():.3g}"
            extra = "".join(f"; {100 * c[k]:.2g}% of the {w} {score} where the other scores none"
                            for score, c in per_score.items()
                            for k, w in (("only_reference", "reference"), ("only_graded", "graded")) if c[k] > 0)
    if where is None:
        raise ValueError("no tallies to grade")
    return Grade(band(worst, edges), f"chi2/N {worst:.3g} ({where}){extra}", {against: worst})
