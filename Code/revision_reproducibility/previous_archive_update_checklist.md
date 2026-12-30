# Chaos - code archive update checklist

**Scope:** final revision of *A comparative operational framework for realized pattern diversity and structural complexity in reaction-diffusion and gene-regulatory models*. Main source: `paper_1_main-v2_Chaos.tex`. Supplement: `Chaos_supplementary_material(20261204-141348).pdf` (11 pages, S1-S7).

**Inputs:** `Code(5).zip` (44 files) and `dnos_dpc_proneural_numba(1).zip` (2,795 files). Neither original ZIP was modified. This is an audit and release plan, not a completed updated archive.

## C01 - Preserve the original archive as the source baseline (required)

Retain all historical model code and notebooks in `Code/`. Preserve the curated `Code/dnos_dpc_proneural_numba/` version 0.2.0, including its README, CHANGELOG, CITATION, analysis configuration, pipeline, trajectory and plotting modules. The supplied larger archive contains version 0.1.0: it is useful as a data source, not as a replacement for the curated package. The simulation, gate, parameter, metrics, config and IO modules are byte-identical between the archives. The paper-like and smoke configurations are also identical.

Do not reintroduce `transforms.py`, the transform-enabled `pipeline.py`, the older `analysis.yaml`, or `plotting_before_v*.py`/`plotting_old.py` into the primary paper-facing workflow. The front-bridge script and its outputs are exploratory relative to the final manuscript. Preserve separately if needed. Do not include `CA_Figure2_Dual_Model_Error_Bars/` (a different paper), generated executable files, `__pycache__/`, `.egg-info/`, or redundant notebook checkpoints in the clean release. Keep untouched originals offline.

## C02 - Add the actual Drosophila paper-scale evidence (required)

Copy the following members from `dnos_dpc_proneural_numba(1).zip`, under `dnos_dpc_proneural_numba/outputs/paper_like/`, to `Code/dnos_dpc_proneural_numba/outputs/paper_like/`:

- `manifest.json`
- `checkpoints.npz`
- `run_table.csv`
- `analysis/analysis_manifest.json`
- `analysis/per_checkpoint_metrics.csv`
- `analysis/arrangement_dpc.csv`
- `analysis/trajectory_summary.csv`
- `analysis/regime_transitions.csv`
- `analysis/final_endpoint_summary.csv`
- `analysis/trajectory_group_summary.csv`
- `analysis/figures/paper_field_resolved_landscapes.pdf` (Fig. 9)
- `analysis/figures/paper_endpoint_summary_organization_score.pdf` (Fig. 10)
- `analysis/figures/paper_trajectory_cloud_A.pdf` (Fig. 11a)
- `analysis/figures/paper_trajectory_summary_A.pdf` (Fig. 11b)
- `analysis/figures/paper_regime_transitions_A.pdf` (Fig. 12)
- Optional: matching PNG versions for preview.

Retain the original analysis manifest unchanged (it records transform settings from the historical workflow). Explain in the release README that the archived raw metrics are produced by the earlier analysis run and are compatible with the curated transform-free 0.2.0 pipeline. Omit unrelated derived `sigmoid_relaxer_summary.csv` (213,905,935 bytes), relaxer plots and exploratory front-bridge tables/plots from the paper-facing evidence directory. Do not mix smoke/medium outputs into the paper-scale dataset.

### Actual validation performed

- 4,000 run-table records, 1,000 per genotype, 4,000 distinct run IDs and seeds.
- Checkpoint tensor `(4000, 11, 4, 20, 20)`, float32, finite; E/N/D/A channels.
- 2,000 iterations, dt=0.01, noise scale 0.1, Set C, base seed 2026; checkpoints `[0,10,25,50,100,200,400,800,1200,1600,2000]`.
- 220,000 unique raw metric keys, 20,000 trajectory summaries, 16,000 arrangement-control records (single fields only, final checkpoint).
- Replayed the first complete run of each genotype (IDs 0, 1000, 2000, 3000) with the original curated source and archived seeds/parameters. All four checkpoint tensors matched exactly after float32 conversion.
- Recomputed all metrics for 24 sampled runs (six per genotype), all checkpoints and all five views: 1,320 rows; DNOS and DPC exact, maximum UME discrepancy below 1e-16.
- Recomputed normalization and pooled quartile classification for all 220,000 rows: normalization differences at floating-point precision; every regime label matched. Thresholds DPC=0.22678458622867972, DNOS=0.10747663551401869.
- Aggregated A-field transition counts reproduce the rounded probabilities in final Fig. 12 (WT HH->HH 0.73, EGF 1.00, Delta 0.61, Notch 0.62).
- Both existing smoke tests passed. Curated `scripts/plot_paper_figures.py` successfully regenerated figures and summary tables from a temporary copy of saved CSVs.

This is strong sample-based verification, not an independent replay of all 4,000 simulations or every metric record. The originally saved paper PDFs were not compared pixel-for-pixel with the manuscript assets. No new scientific simulations are needed for this component.

To reproduce plots on Windows in the package root, with the existing environment and package installed:

```powershell
python scripts/plot_paper_figures.py --analysis-dir .\outputs\paper_like\analysis
```

This command writes plots and summary CSVs; use a copy of the archived output directory if preserving the exact original files. Reanalysis from checkpoints is supported by `python scripts/analyze_experiment.py --run-dir .\outputs\paper_like --analysis-config .\configs\analysis.yaml`, also on a copy.

## C03 - Recover the final linear spectral benchmark (required)

Main Figure 1 and Supplementary Figure S1 must be linked to the actual revised spectral scan and analytic cross-check. The original `Linear Turing Pattern/LinOrigTuringPatternStabilityAnalysisV6.cpp` is a historical implementation, not the revised experiment: it uses linearly spaced diffusion coefficients, a Cartesian reaction-parameter grid, wavenumbers up to 1000 and older bifurcation counters, while the manuscript uses a logarithmic diffusion grid, uniform Jacobian sampling and k in [0,100]. Its determinant expression also differs from det(J_k) = (a-Du*k^2)*(d-Dv*k^2)-b*c. Do not delete or silently rewrite the legacy source. Add the final script/notebook, configuration/seed, source data and plot files for the revised spectral figures in a separate `Linear Turing Pattern/revised_spectral_benchmark/` folder (proposed name). The exact final source was not identified in either ZIP.

## C04 - Recover final FHN and Gray-Scott refinement experiments (required)

Supplement S7, Tables S3-S5, specifies FHN `(Da,Db,alpha,beta)=(1,30,0.05,2)` and Gray-Scott `(0.16,0.08,0.04,0.06)`, seed 20261121. The newly supplied `Chaos_Paper_I_FHN_Five_Run_Protocol/FHN_results/manifest.json` instead records `(1,2,0.3,0.1)`. Its C-D relative L2 values are about 0.00925% and 0.00125%, whereas final Table S4 reports 20.07% and 18.81%. The supplied outputs are **not the final FHN evidence**. The accompanying `fhn_five_run.py` is a useful earlier wrapper; the final supplement refers to an accelerated stencil implementation, whose exact final version must be recovered. Do not mislabel the pilot outputs. No final Gray-Scott five-run package was identified in either archive.

Add the exact final source and results for both models in `Gray-Scott and FitzHugh Nagumo/numerical_sensitivity_S7/` (proposed). Retain:

- original solver files and parity-checked final wrappers;
- parameters, seed, manifests, grids, actual Euler update counts, dt/dx;
- A-E final arrays and comparison tables;
- Table S3-S5-generation instructions/results.

Final comparison protocol: A 50x50 dx=1 baseline; B and C successively halve dt at fixed T; D 100x100 dx=0.5 at C's dt, with periodic interpolation; E baseline grid/dt and 1.5T. FHN A-E updates 20000,40000,80000,80000,30000; Gray-Scott 5000,10000,20000,20000,7500. Confirm final output against the supplement rather than running the pilot defaults.

## C05 - Recover supporting diagnostics (required for evidence completeness)

Add the actual generating scripts and saved numerical tables/inputs for the following, where not already traceable to a legacy notebook. The exact final versions were not identified in the supplied archives:

- S2: occupied-bin DNOS versus entropy-effective counts, bin-resolution diagnostics;
- S3, Fig. S3: five-pool codec comparison (retain archived records and scope; no new robustness claim);
- S3, Table S1: the 32-permutation controls on final FHN and Gray-Scott A/D arrays, plus independent continuous-noise reference. These are distinct from Drosophila's arrangement-control outputs;
- S5: grouped FHN k-means/GMM/Ward comparison, including feature matrix and labels/summary data.

Existing Gray-Scott/FHN notebook includes resistance, spectral and wavelet calculations for the auxiliary descriptors in S6. Retain it and document which archived inputs/cells generate the reported figures. S4 UME definitions are already represented in the metric module; map the historical cross-model plotting inputs separately. For any archived analysis whose provenance cannot be recovered, document the limitation rather than claiming exact reproduction or substituting a new run. Legacy notebooks contain machine-specific paths; their cached outputs are not proof that a clean rerun is possible.

## C06 - Update the root README and deposit metadata (required)

Update `Code/README_ZENODO_CODE_ARCHIVE.md` to distinguish historical code, curated runnable code and final numerical evidence; give an explicit figure/table-to-script/data map; record the analysis configurations, original seeds and software environment if available; explain that exploratory runs and the separate CA paper are not included. Update the archive/version and DOI after the Zenodo deposit is actually versioned; check the main manuscript Data Availability statement against that version. Do not claim a new Zenodo upload has occurred. Verify licensing: `CITATION.cff` names MIT, but `LICENSE` is currently only a brief research-code notice, not the MIT license text; align these only with the authors' authorization.

## Final release gate

- C01-C02 are ready using the supplied archives; sampled Drosophila reproduction and plotting checks passed.
- C03-C05 need the final missing source/data packages or explicitly documented provenance limitations before the complete revised archive can be called reproducible.
- No changes to the accepted scientific model equations or paper text are proposed by this audit, except a DOI update if required after depositing a new version.
- Do not replace the archive wholesale, rerun the full historical sweeps, or import the separate CA study into Chaos Paper I.
