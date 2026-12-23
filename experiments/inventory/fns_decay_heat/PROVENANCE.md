# FNS decay heat

- **Source:** the IAEA CoNDERC FNS decay-heat archive, <https://nds.iaea.org/conderc/fusion/files/fns.zip>: decay heat measured at JAEA's FNS after 5 min and 7 h irradiations with 14 MeV neutrons, with the neutron spectra, the FISPACT-II input decks and UKAEA's FISPACT-II results (TENDL-2017 and decay_2012).
- **Copied from:** `benchmarks/fns_decay_heat/` of fusion-neutronics/yani-verification-and-validation@8eb8daf. `build_data.py` derives `data/fns_data.json` from the archive; `measurement/` (132 cases) and `fispact-ii/` (130 cases) are records made from that JSON. `data/ccfe_709_boundaries.json` is the CCFE 709-group structure the spectra use.
- **Record paths:** each record's `code_identity.source.file` still names the old path, `benchmarks/fns_decay_heat/data/fns_data.json`. Its SHA-256 still matches `data/fns_data.json` here.
- **Terms:** derived data: records converted and processed from the CoNDERC archives by `build_data.py`. The archives themselves are not stored here. Acknowledgement: the IAEA Nuclear Data Section's CoNDERC project, under the IAEA's terms of use (<https://www.iaea.org/about/terms-of-use>).
- **Stored or fetched:** stored, converted. The archive itself is not stored.
