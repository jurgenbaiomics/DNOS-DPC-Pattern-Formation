# Chaos Paper I — final revision source recovery report

**15 December 2026 — local release candidate.** The user-supplied `Code(6).zip` has the same 44 file members and CRC values as `Code(5).zip`. The archive is extended, not rewritten. Prior pilot archives and current Paper II reservoir analyses are excluded from the new additions. Exact final files have been recovered where possible; no new scientific experiments were introduced.

## C03 — Linear spectral benchmark: partial recovery

Recovered `linear_turing_validation_spectral_maps.png` from `Chaos_Supplement_Convergence_Revision.zip` (the archived supplementary S1 asset). The current revised benchmark needs the actual original generator, numeric arrays and plotting source. Earlier project history identifies `P1_spectral_map_calculation_export.py`, `P1_spectral_map_visualization.ipynb`, `linear_turing_spectral_maps.npz`/`.csv`, and `linear_turing_core_spectral_maps.png` as recovery leads. Earlier recorded sampling settings were 5,000 Jacobian samples, 41 diffusion values and 400 wavenumbers; these are **leads**, not verified settings from the missing original code. The exact seed is not recovered. The legacy C++ implementation is retained but not represented as the revised generator.

## C04 — Final sensitivity experiments: recovered and verified

Recovered the actual final `Chaos_FHN_New_Sample_Convergence.zip` and `Chaos_GS_New_Sample_Convergence.zip`, including the original source hashes, wrapper scripts, manifests and all ten A–E saved output files (two fields each). These are not the earlier five-run pilot. Original verification metadata records a source/Numba parity check for FHN and a source-kernel check for Gray–Scott. The recovered final manifests specify:

| Model | Parameters (Da, Db, alpha, beta) | Baseline grid | Actual Euler updates | Seed |
|---|---|---|---:|---:|
| FHN | (1, 30, 0.05, 2) | 50 x 50 | 20,000 | 20261121 |
| Gray–Scott | (0.16, 0.08, 0.04, 0.06) | 50 x 50 | 5,000 | 20261121 |

The new verifier recomputed all eight relative L2, RMSE, DNOS and DPC comparison rows per model from the saved fields, including matched coarse nodes for C–D; the source SHA-256, grid sizes and physical durations also passed. **Maximum difference from the recovered CSV numeric values: zero for both models in this environment.** No PDE simulation reruns were needed.

| Comparison | FHN a / b relative L2 (%) | Gray–Scott a / b relative L2 (%) |
|---|---:|---:|
| A–B | 0.02222 / 0.01910 | 0.76450 / 1.40545 |
| B–C | 0.01115 / 0.00958 | 0.34477 / 0.63850 |
| C–D | 20.06636 / 18.80723 | 5.58695 / 10.34327 |
| A–E | 13.25277 / 9.54633 | 10.36658 / 18.46383 |

These are the final selected examples for Supplement S7, not evidence of uniform spatial convergence. The duration comparison is physical evolution, not an error estimate against an exact solution.

## C05 — Supplementary diagnostics

- **S2:** Original `TuringP_05_22.zip` and `TuringP_05_29.zip` input archives recovered; hashes match the earlier provenance record. Independent verification checked 11 folders, 1,600 states per folder, 17,600 finite 80x80 states, 15,345 constant states, zero unmatched image/state pairs, zero errors. All six published-resolution summary rows match the saved results within numerical tolerance. Agreement between the independent calculations is approximately 1.1e-16 or better. The final diagnostic is the recovered `FigS2_sigmoid_CA_recomputed.png`, not a rerun of the earlier five-pool estimate.
- **S3 permutation control:** Original final script and A/D/E input fields recovered. The script reran successfully, all 15 output rows match the saved CSV to numerical tolerance, including all nine Table S1 rows. The continuous IID reference has DNOS 507 and DPC 1.0092 before and after the permutation median. No new simulation was performed. Earlier package placeholders and superseded manuscript-edit files are excluded from the release.
- **S5:** Exact 400-row `DPC_DNOS_Combined_advanced_4_3.csv` recovered. The original script reproduced the full-covariance GMM (ARI 0.477556, NMI 0.401846) and Ward (ARI 0.781604, NMI 0.669774) comparisons against k-means, k=2. These round to the values in Table S2. This is the grouped-row comparison, not the per-image full parameter ensemble. Its secondary FHN/GS S2 plot is superseded by the actual final CA S2 above.
- **S3 codec and S4 pooled UME:** Original `FigC_codec_invariance.png` and `FigB_overlay_pooled_DPC_D1_UME.png` recovered. The original notebook is known from earlier project traces as `PDE_Computational_Regimes_REFEREE_v2_updated.ipynb`, under `C:\GitHub\UCL-Research\python\ReCA Models`. Exact notebook and numeric pooled inputs/tables are not recovered. Earlier trace points to cell 8 for FigC. The plot's six comparisons use zlib, lzma, bz2, png. The supplement describes gzip instead of zlib. This is a concrete caption/source discrepancy to check, not an invitation to relabel or fabricate data. Recover `Table_codec_invariance_pools.csv` and the actual original notebook, especially the UME calculation and pool-selection definitions. The historical plot assets are retained unchanged.

## Drosophila package and original baseline

The release includes the original curated package v0.2.0 and paper-scale saved results copied from the supplied `dnos_dpc_proneural_numba(1).zip`: checkpoints, run table, manifests, primary metric and trajectory CSVs, and the five main endpoint/dynamics figure families. No unrelated transform/relaxer outputs have been added. The prior archive-update checklist documents sample-based checks of these outputs; all 4,000 runs were not re-simulated. All original baseline source files and notebooks are preserved; the prior README is archived.

## C06 — README and deposit metadata

The new root README maps the manuscript to the recovered archive locations and gives recheck commands. `ZENODO_METADATA_DRAFT.json` proposes a release candidate and records the DOI already cited by the manuscript. It deliberately does not assign a new Zenodo DOI, declare a new deposit, or resolve licensing without author confirmation. See the root README for the existing MIT citation/license-text inconsistency and the outstanding source gaps.

## Remaining local action

Run `RECOVER_REMAINING_LOCAL_FILES.ps1` from PowerShell, for example:

```powershell
powershell -NoProfile -File .\RECOVER_REMAINING_LOCAL_FILES.ps1 -Root 'C:\GitHub\UCL-Research'
```

The script searches only the specified research tree for named/related generator, notebook and result files and copies matching files into a new folder with a SHA-256 manifest, then creates a collection ZIP. It does not change the original files. Review the collected files before sharing. If the sources are on another data drive, rerun with its actual research directory. This script is an unexecuted Windows recovery helper; its output must be examined to confirm that the historical source gaps are resolved.

Do not treat this local release candidate as a complete validated Zenodo release until the two historical source gaps and release license/DOI have been resolved.
