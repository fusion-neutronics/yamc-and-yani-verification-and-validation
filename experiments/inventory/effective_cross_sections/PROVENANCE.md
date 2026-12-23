# Effective cross sections

- **Source:** the IAEA CoNDERC effective reaction-rate and spectra datasets, <https://nds.iaea.org/data/effective/effective.zip> and <https://nds.iaea.org/data/spectra/spectra.zip>: 365 measured spectrum-averaged cross sections in 23 neutron fields, each with FISPACT-II's TENDL-2017 value.
- **Copied from:** `benchmarks/effective_cross_sections/` of fusion-neutronics/yani-verification-and-validation@8eb8daf. `build_data.py` derives `data/rr_data.json` from the two archives; `measurement/` and `fispact-ii/` (365 each) are records made from that JSON.
- **Record paths:** each record's `code_identity.source.file` still names the old `benchmarks/effective_cross_sections/data/` path. Its SHA-256 still matches the file here.
- **Terms:** derived data: records converted and processed from the CoNDERC archives by `build_data.py`. The archives themselves are not stored here. Acknowledgement: the IAEA Nuclear Data Section's CoNDERC project, under the IAEA's terms of use (<https://www.iaea.org/about/terms-of-use>).
- **Stored or fetched:** stored, converted. The archives themselves are not stored.
