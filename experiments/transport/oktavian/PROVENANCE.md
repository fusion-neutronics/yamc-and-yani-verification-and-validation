# OKTAVIAN spheres: neutron and photon leakage spectra

- **Source:** the OKTAVIAN pulsed-sphere measurements of JAERI-M 94-014, as distributed with the FENDL-2.0 validation benchmarks at <https://www.oecd-nea.org/dbforms/data/eva/evatapes/fendl_20/validation/benchmarks/jaerim94014/oktavian/>. Each record lists the source files it was read from, with their SHA-256.
- **Copied from:** `tasks/oktavian/sphere/measurement/` of fusion-neutronics/yamc-verification-and-validation@2d7faf2, now `<sphere>/measurement/`. `build_measurement.py` rewrites them from the pinned report files; it is the old harness's `write_measurement`, moved here.
- **Specs:** `<sphere>/spec.toml` models each sphere in its vessel. Their source spectra and leakage bins repeat the measurement record's, and `tests/test_oktavian.py` checks that they agree.
- **Terms:** not yet checked. Stored here on the assumption that it may be copied while this repository is private; check before it is made public.
- **Stored or fetched:** stored, as converted records (Al27, Mn55).
