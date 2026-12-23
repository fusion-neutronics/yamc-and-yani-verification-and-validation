# yamc-and-yani-verification-and-validation

The reference side of yamc and yani verification and validation: benchmark
measurements, other codes' results for the same models, and the shared `vv`
package that runs, records, compares and publishes them.

The code that calls the yamc and yani API lives in
[yamc-and-yani](https://github.com/fusion-neutronics/yamc-and-yani), in its
top-level `vv/`, so an API change there is caught by that repository's own pull
request checks. yamc's and yani's results are attached to that repository's
releases, not committed here. This repository changes when a model, a reference
result or a measurement changes, not when yamc or yani does. The plan is
fusion-neutronics/yamc-and-yani#106, and issues are tracked there.

## Layout

```
experiments/
  transport/<benchmark>/       measured, for yamc (OKTAVIAN)
  inventory/<benchmark>/       measured, for yani (CoNDERC FNS decay heat,
                               effective cross sections, fission decay heat),
                               with FISPACT-II's results where the archive has them
reference-codes/
  transport/<family>/<model>/  no measurement: OpenMC results to compare yamc with
runners/                       builds each spec in OpenMC, and the OpenMC project
                               vv.toml names
site/                          builds the site (python site/build.py)
packages/vv/                   the shared package (records, specs, vv plan/run/publish,
                               release check, site assets)
tests/                         checks every stored record and spec
```

A benchmark is filed by where its truth comes from: one with a measurement goes
under `experiments/`, even when it also has another code's results, so no model
is defined twice. Each benchmark has a `PROVENANCE.md` saying where its data
came from, on what terms and whether it is stored or fetched.

Records use the `vv` layout, `<library>/<code>/<item>/<build_id>.json` below the
benchmark folder, so a new library or code version adds files and moves none.
Experiment records are one file per item in a folder named after their source
(`measurement/`, `fispact-ii/`).

## Specs

A benchmark's `spec.toml` says what is simulated, in no code's terms: the
surfaces, cells and materials, the source, the tallies, the run size per
library, and any variants run side by side (such as the electron treatment).
`vv.spec` reads and checks it, and its docstring is the format's reference.
Each code has a builder that reads the same spec: OpenMC's is
`runners/openmc_runner.py`, and yamc's is in yamc-and-yani's `vv/`. A record's
settings are the whole concrete problem, so two results are compared only when
they solved the same one.

Every yamc model has a spec: the code-to-code transport and transmutation
models under `reference-codes/transport/`, and the OKTAVIAN spheres under
`experiments/transport/oktavian/`, one spec per sphere beside its measurement.
A fixed model such as the tokamak runs once and files a record for each cell it
tallies. A depletion model (`[depletion]`) reports the depleted material's
nuclide densities at the end of each timestep.

yani's models are case models (`items = {kind = "case"}`), under
`experiments/inventory/`: each experiment is a case in the `cases.json` beside
the spec, a material in a fixed neutron field through its irradiation and
cooling, written from the benchmark's `data/` by `build_cases.py`. The spec
names the quantity the experiment measured (`[measure]`): decay heat per gram,
an effective cross section, or decay heat per fission, which `vv.quantities`
derives from any code's densities, decay heat and fissions, so every code is
compared through the same derivation. A library there is a combination of
evaluations, one per part an inventory code reads (cross sections, reactions,
branching, decay, fission yields), listed in `experiments/inventory/libraries.toml`. The runners use each code's
closest equivalent method where a spec leaves the method open: OpenMC's coupled
depletion uses CE/LI, the predictor-corrector scheme yamc's uses.

## Grading

`vv.grading` grades one code's results on a spec against a reference code's,
both in the layout the runners return, in four bands: Excellent, Good, Fair,
Poor. The spec decides what is measured, so nothing else needs choosing:

| Results | Measure | Default band edges |
|---|---|---|
| Transport | reduced chi-squared per bin, both codes' standard deviations in quadrature, every score of a tally pooled, worst tally | 1.5, 3, 5 |
| Depletion | largest relative difference over the nuclides both hold above 1e-15 atom/b-cm, any step | 0.1%, 1%, 5% |
| Case model | mean of \|ln(C/R)\| over the points both hold above zero, against a measurement or another code's result | 0.1%, 1%, 5% |

Chi-squared measures a difference against both codes' noise, so the same
bands hold at any particle count. A spec moves the edges with
`[grading] bands = [excellent, good, fair]`, so a band change is reviewed
here, apart from the code it judges. Bins only one code scores in are reported
in the grade's note, not graded.

## Running

`vv plan` shows what a run would do and what already has a record; `vv run`
runs it, each code in its own environment, with a live display. Here they make
the OpenMC references, filed beside each spec:

```bash
vv plan --models neutron/sphere --libraries endf-b8.1 --codes openmc==0.16.0
VV_ITEMS=Fe56,Fe57 vv run --models neutron/sphere --libraries endf-b8.1 --codes openmc==0.16.0
```

yamc-and-yani's `vv/` runs the same specs with yamc, and the case models with
yani. All are a `vv.specproject.SpecProject`, so they run the same items on the
same problems:

- **Items** come from the library's OpenMC data and depletion chain (see
  `vv.specproject`), or for a case model are its cases. `VV_ITEMS` narrows a
  run to some names, or to the first N.
- **Libraries** are found below `$VV_NUCLEAR_DATA` (default `~/nuclear_data`),
  or at `$VV_NUCLEAR_DATA_<LIBRARY>`; the chain is `chain.xml` there,
  `$VV_CHAIN_<LIBRARY>`, or the one `openmc_data` ships.
- **OpenMC's references** for `endf-b8.1` use the official
  [OpenMC library](https://openmc.org/data/) (its thermal-scattering folder is
  not needed and can be left unpacked) and `chain_endf_b8.1.xml` from the
  `openmc_data` 2.4.0 wheel, the last release to ship it. The HDF5 files do not
  record the NJOY version, so `runners/openmc_runner.py` records the one
  openmc.org states (NJOY 2016.78), with the archive's sha256 and those of the
  `cross_sections.xml` and chain a run read, in each record's `data`.
- **A job** (`python -m vv.job`) runs each item a record of this build does not
  already hold, so a stopped run carries on where it stopped. A fixed model
  runs once and files each cell's tallies as that cell's record. A runner that
  finds the library has no evaluation a problem needs raises `vv.job.NoData`,
  and the item is left without a record: a gap in the library is not a result.
- **Speed and memory**: each record's `run` holds how long its problem took,
  the peak memory of the process while it solved it (on Linux, which can reset
  that mark between problems; `vv.usage`), and the CPU and threads it had. The
  site shows them when a result is opened.
- **A code** runs in the current environment when that has the version asked
  for, and otherwise in a cached environment built for it (`vv.environments`).

## Site

The site, at https://fusion-neutronics.github.io/yamc-and-yani-verification-and-validation/,
shows yamc against OpenMC and yani against FISPACT-II and the measurements. CI
builds it (`.github/workflows/pages.yml`) from this repository's benchmark data
and the newest two runs attached to yamc-and-yani's releases, so a change in a
grade from one release to the next is marked; nothing generated is committed.
It rebuilds daily, so a newly published run appears without a change here.
To build it locally, with `gh` logged in:

```bash
pip install ./packages/vv markdown
python site/build.py _site
```

The results explorer is `index.html`; each benchmark's set-up and provenance
is a page under `benchmarks/`, made from its spec and `PROVENANCE.md`.

## Tests

```bash
pip install "./packages/vv[test]"
python -m pytest tests/ packages/vv/tests/
```

The OpenMC builder's tests need OpenMC (from conda-forge, for example) and are
skipped without it. They build the models but run nothing, so they need no
nuclear data.
