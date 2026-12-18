# Fission decay heat

- **Source:** the IAEA CoNDERC fission decay-heat archive, <https://nds.iaea.org/data/fission/fission.zip>: 48 measured decay-heat curves across ten fissioning systems. The archive has FISPACT-II and ORIGEN inputs but no calculated results, so this benchmark has a measurement only.
- **Copied from:** `benchmarks/fission_decay_heat/` of fusion-neutronics/yani-verification-and-validation@8eb8daf. `build_data.py` derives `data/fission_data.json` from the archive; `measurement/` (13 records) is made from that JSON.
- **Record paths:** each record's `code_identity.source.file` still names the old `benchmarks/fission_decay_heat/data/` path. Its SHA-256 still matches the file here.
- **Terms:** not yet checked. Stored here on the assumption that it may be copied while this repository is private; check before it is made public.
- **Stored or fetched:** stored, converted. The archive itself is not stored.
