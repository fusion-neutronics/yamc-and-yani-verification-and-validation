# Fission decay heat

- **Source:** the IAEA CoNDERC fission decay-heat archive, <https://nds.iaea.org/data/fission/fission.zip>: 48 measured decay-heat curves across ten fissioning systems. The archive has FISPACT-II and ORIGEN inputs but no calculated results, so this benchmark has a measurement only.
- **Copied from:** `benchmarks/fission_decay_heat/` of fusion-neutronics/yani-verification-and-validation@8eb8daf. `build_data.py` derives `data/fission_data.json` from the archive; `measurement/` (13 records) is made from that JSON.
- **Record paths:** each record's `code_identity.source.file` still names the old `benchmarks/fission_decay_heat/data/` path. Its SHA-256 still matches the file here.
- **Terms:** derived data: records converted and processed from the CoNDERC archives by `build_data.py`. The archives themselves are not stored here. Source acknowledged: the IAEA Nuclear Data Section's CoNDERC project. The IAEA's terms of use (<https://www.iaea.org/about/terms-of-use>) allow its content to be adapted and used in commercial and non-commercial products, with appropriate acknowledgement of the IAEA as the source and no IAEA endorsement stated or implied: the IAEA does not endorse this repository or its results.
- **Stored or fetched:** stored, converted. The archive itself is not stored.
