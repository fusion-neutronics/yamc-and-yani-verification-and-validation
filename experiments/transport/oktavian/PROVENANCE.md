# OKTAVIAN spheres: neutron and photon leakage spectra

- **Source:** the OKTAVIAN pulsed-sphere measurements of JAERI-M 94-014, as distributed with the FENDL-2.0 validation benchmarks at <https://www.oecd-nea.org/dbforms/data/eva/evatapes/fendl_20/validation/benchmarks/jaerim94014/oktavian/>. Each record lists the source files it was read from, with their SHA-256.
- **Copied from:** `tasks/oktavian/sphere/measurement/` of fusion-neutronics/yamc-verification-and-validation@2d7faf2, now `<sphere>/measurement/`. `build_measurement.py` rewrites them from the pinned report files; it is the old harness's `write_measurement`, moved here.
- **Specs:** `<sphere>/spec.toml` models each sphere in its vessel. Their source spectra and leakage bins repeat the measurement record's, and `tests/test_oktavian.py` checks that they agree.
- **Terms:** derived data: records converted from the FENDL-2.0 distribution of the measurements by `build_measurement.py`. The source files themselves are not stored here.
- **Cite:**
  - C. Ichihara, K. Kobayashi, S. A. Hayashi, I. Kimura, J. Yamamoto and A. Takahashi, "Leakage Neutron Spectra from Various Sphere Piles with 14 MeV Neutrons", chapter 4 of F. Maekawa, J. Yamamoto, C. Ichihara, K. Ueki, Y. Ikeda et al., "Collection of Experimental Data for Fusion Neutronics Benchmark", JAERI-M 94-014, Japan Atomic Energy Research Institute (1994).
  - J. Yamamoto, T. Kanaoka, I. Murata, A. Takahashi and K. Sumita, "Gamma-ray Energy Spectra Emitted from Spheres with 14 MeV Neutron Source", chapter 3 of the same report, JAERI-M 94-014 (1994).
  - The FENDL-2.0 validation benchmarks of the IAEA Nuclear Data Section, which distribute both: <https://www-nds.iaea.org/fendl2/validation/benchmarks/jaerim94014/oktavian/>.
- **Stored or fetched:** stored, as converted records (Al27, Mn55).
