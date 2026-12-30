# DNOS/DPC pattern-formation paper — revision recovery archive

**Release candidate:** `2026.12.15-rc1` (local recovery build; not a new Zenodo deposit). This archive supports the revised Chaos manuscript by Jurgen Riedel and Chris P. Barnes. The manuscript currently cites Zenodo DOI `10.5281/zenodo.14525543`. No new DOI or version on Zenodo has been assigned by this recovery.

## What this release contains

The original `Code(6).zip` is the baseline. All 44 original files are preserved byte-for-byte, except that the previous top-level README is moved to `archive/README_ZENODO_CODE_ARCHIVE_previous.md` and this document replaces it. The existing curated proneural-wave package remains version 0.2.0. The recovered final scientific implementations and their saved outputs are added under `revision_reproducibility/`; no scientific solver has been rewritten. The paper-scale Drosophila outputs have been copied from the original `dnos_dpc_proneural_numba(1).zip` into `dnos_dpc_proneural_numba/outputs/paper_like/`. Exploratory relaxer analyses, unrelated Paper II CA/reservoir experiments and the preliminary numerical-sensitivity pilots are not added. The S2 archived sigmoid CA states are included solely because they are the actual inputs to the Chaos supplementary diagnostic.

## Contents and manuscript mapping

| Manuscript component | Location under Code/ | Evidence status |
|---|---|---|
| Historical linear Turing simulations | `Linear Turing Pattern/` | Original code/notebooks retained; not the revised spectral scan |
| Revised linear spectral benchmark (main Fig. 1 and Fig. S1) | `revision_reproducibility/S1_spectral_archived/` | S1 validation image recovered; original final generator and numeric arrays still missing |
| S2: DNOS bin sensitivity (Fig. S2) | `revision_reproducibility/S2_DNOS/` | Final code, both source-state archives, original image and numerical verification recovered |
| S3: permutation controls (Table S1) | `revision_reproducibility/S3_permutation/` | Final FHN/GS inputs, code, saved results, provenance and rerun verification recovered |
| S3: codec comparison (Fig. S3); S4: historical pooled comparison (Fig. S4) | `revision_reproducibility/S3_S4_pooled_archived/` | Historical plot assets recovered; exact notebook, pool selections and numerical tables still missing; see release blockers |
| S5: grouped FHN clustering sensitivity (Table S2) | `revision_reproducibility/S5_clustering/` | Exact historical grouped input and generator, reproduced ARI/NMI |
| S6: auxiliary descriptor methods | `Gray-Scott and FitzHugh Nagumo/` | Original notebook retained; no independent recovery of every historical cached feature input |
| S7: FHN and GS sensitivity (Tables S3–S5) | `revision_reproducibility/S7_FHN/`, `S7_GrayScott/` | Exact final solver sources, wrapper scripts, A–E saved fields, run plans, manifests, metrics and comparisons |
| Original Notch endpoint analysis | `Notch-mediated lateral inhibition/` | Original scripts/notebooks retained |
| Revised Notch–Delta–EGF analysis, including endpoint and dynamic figures | `dnos_dpc_proneural_numba/` | Curated package and original paper-scale outputs; see package README and prior audit |
| Legacy toggle-switch results | `Toggle_switch/` | Original source and notebooks retained |

See `revision_reproducibility/RECOVERY_REPORT.md` for the numerical checks and remaining gaps, `SOURCE_MANIFEST.csv` for member-level SHA-256/source attribution, and `ZENODO_METADATA_DRAFT.json` for suggested local deposit metadata. The earlier root README has detailed Drosophila commands and figure mapping; it is preserved as a historical document and is not the current release-status authority.

## Minimal verification (no new PDE simulations)

Run from `Code/revision_reproducibility` in an existing Python scientific environment (`numpy`, `pandas`, `scikit-learn`, `scipy`, `matplotlib`; see original packages for additional requirements). New outputs are written to a separate `recheck` directory, not over the original results.

```powershell
python verify_recovered_revision.py
python S2_DNOS/verify_s2_provenance.py --archives S2_DNOS/inputs/TuringP_05_22.zip S2_DNOS/inputs/TuringP_05_29.zip --out recheck/S2 --prior-summary S2_DNOS/S2_two_archive_summary.csv
python S2_DNOS/recreate_s2_sigmoid.py --archives S2_DNOS/inputs/TuringP_05_22.zip S2_DNOS/inputs/TuringP_05_29.zip --out recheck/S2_plot
python S3_permutation/run_joint_fhn_gs_control.py --inputs S3_permutation/inputs --out recheck/S3
python S5_clustering/reproduce_p2_checks.py --fhn S7_FHN/Chaos_FHN_New_Sample_Convergence.zip --gs S7_GrayScott/Chaos_GS_New_Sample_Convergence.zip --cluster-csv S5_clustering/DPC_DNOS_Combined_advanced_4_3.csv --out recheck/S5
```

The S5 original generator also writes a preliminary four-field S2 diagnostic. **Do not use that secondary output in the final Chaos supplement**; the final S2 uses all 17,600 saved CA states from the 11 folders in `S2_DNOS/`. The generator has been retained unmodified for provenance. The original FHN and GS ZIPs are included in their S7 folders because the S5 generator reads their embedded NPZ files directly. Their small duplicate copies are intentional.

The S7 rerun commands are optional; existing saved outputs suffice for the numerical audit. From `revision_reproducibility/S7_FHN/` run `python run_fhn_new_sample.py --out recheck_fhn`; from `S7_GrayScott/` run `python run_gs_new_sample.py --out recheck_gs`. The wrappers default to the final S7 parameter choices and use unchanged solver files. Review package READMEs before running. Never use the preliminary alternatives as final manuscript evidence.

For the paper-scale Drosophila workflow, work in `dnos_dpc_proneural_numba/` (the original installation instructions are in its README). The recovered `outputs/paper_like/` is the original evidence, not a new simulation. To regenerate the paper figures from saved results, first copy `outputs/paper_like/analysis` to a new directory (for example `outputs/recheck_analysis`). Then run `python scripts/plot_paper_figures.py --analysis-dir outputs/recheck_analysis`. The script writes figures into the supplied analysis directory. Do not overwrite the archived results. See the previous recovery checklist for the sampled verification: all four genotypes, 4,000 run manifest entries, 220,000 saved metric records and 1,320 sampled metric checks. A full rerun of all trajectories was not performed in this recovery.

## Scope and limitations

The S7 numerical-sensitivity tests demonstrate differences in selected examples only, not convergence across all parameter space. S5 compares algorithms on 400 grouped historical FHN rows, not the full per-image ensembles. S3 uses paired histogram-preserving permutation controls, not a universal complexity ordering. S2 demonstrates sensitivity to bin resolution, not convergence of occupied-bin DNOS to an entropy-based reference. Legacy notebooks and original historical outputs may depend on machine-specific paths and unavailable cached data; this candidate is not certified as a complete from-scratch reproduction of every paper figure.

## Release blockers before new Zenodo version

1. Recover the original revised spectral generator, plot notebook, numeric arrays, configuration and exact sampling seed; S1 plot alone does not establish end-to-end reproducibility. Do not substitute the older C++ benchmark.
2. Recover the original five-pool codec/UME notebook, exact pool selections and numeric tables. The archived codec plot explicitly labels **zlib**, not **gzip**. Check final supplement wording/caption against the actual generator; do not relabel the archived plot or infer a gzip comparison from zlib. The current manuscript text should be corrected if that source confirms zlib.
3. Review source/data rights and licensing. The existing package `CITATION.cff` lists MIT, but its `LICENSE` is only an as-is research-code notice; do not infer that MIT terms have been granted for the entire archive. Confirm the applicable license before publishing the new version. Keep the existing DOI citation until the actual Zenodo version and citation are confirmed.

Run the optional `revision_reproducibility/RECOVER_REMAINING_LOCAL_FILES.ps1` locally to collect matching original source files and results without modifying the repository. The script creates a new collection ZIP outside the repository. A proposed metadata JSON is a draft for review, not deposit-ready metadata; this archive was not uploaded to Zenodo.
