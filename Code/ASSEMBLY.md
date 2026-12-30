# Assemble the local Chaos release candidate

The core download contains the entire original code baseline, recovered revision code, saved FHN/GS fields, diagnostics, Drosophila analysis tables/plots, and release documentation. Three original large input files are omitted solely to keep downloads manageable. Restore them without changing their content, using the two companion state ZIPs and your already supplied original `dnos_dpc_proneural_numba(1).zip`.

1. Extract the core ZIP to a new directory. Keep its `Code` folder name unchanged.
2. Save `TuringP_05_22.zip` and `TuringP_05_29.zip` intact. Do not extract either state ZIP.
3. From the extraction directory, run (PowerShell, adjust the paths to your actual downloads):

```powershell
python .\Code\ASSEMBLE_RELEASE.py --proneural-zip "$HOME\Downloads\dnos_dpc_proneural_numba(1).zip" --s2-22 "$HOME\Downloads\TuringP_05_22.zip" --s2-29 "$HOME\Downloads\TuringP_05_29.zip"
```

The script checks the source hashes, restores the omitted files, and verifies every file listed in `Code/SOURCE_MANIFEST.csv`. It does not rerun simulations or overwrite mismatched files. The existing `Code(6).zip` is not modified. The assembled `Code` tree contains the release candidate described by the README, not a completed Zenodo deposit. Resolve the two missing historical source families and the license/metadata issues first.
