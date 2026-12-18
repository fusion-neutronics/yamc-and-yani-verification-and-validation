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
runners/                       builds each spec in OpenMC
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
nuclide densities at the end of each timestep. The runners use each code's
closest equivalent method where a spec leaves the method open: OpenMC's coupled
depletion uses CE/LI, the predictor-corrector scheme yamc's uses.

## Tests

```bash
pip install "./packages/vv[test]"
python -m pytest tests/ packages/vv/tests/
```

The OpenMC builder's tests need OpenMC (from conda-forge, for example) and are
skipped without it. They build the models but run nothing, so they need no
nuclear data.
