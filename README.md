# DNOS and DPC — pattern formation

Code and recovered numerical evidence for **A comparative operational framework for realized pattern diversity and structural complexity in reaction–diffusion and gene-regulatory models**.

Jurgen Riedel and Chris P. Barnes · University College London

Journal: Chaos · Manuscript CHA26-AR-01667R

**Repository package 1.0-rc1 · 30 December 2026** — assembled for author review and GitHub migration. This is not a new Zenodo deposit or a claim that every historical analysis can be regenerated from scratch.

## Repository structure

The `Code/` tree preserves the original release-candidate layout and all 147 manifest-listed files byte-for-byte. It includes the three previously omitted original large inputs.

| Directory | Scientific content |
|---|---|
| `Code/Linear Turing Pattern/` | Original linear RD simulations and analysis |
| `Code/Gray-Scott and FitzHugh Nagumo/` | Nonlinear RD models and legacy notebooks |
| `Code/Toggle_switch/` | Gene-regulatory toggle-switch models |
| `Code/DNOS and DPC compute space/` | Comparative DNOS/DPC analysis |
| `Code/Notch-mediated lateral inhibition/` | Historical Notch endpoint workflow |
| `Code/dnos_dpc_proneural_numba/` | Curated v0.2.0 Drosophila simulator, metrics, plotting, 4,000 saved trajectories and analysis tables |
| `Code/revision_reproducibility/` | Supplementary checks S1–S7, final available scripts, inputs and outputs |
| `manuscript_figure_assets/` | Main Figure 1 and S1 from the final LaTeX source |
| `verification/` | Fresh saved-evidence audit logs |

Refer to [the detailed scientific archive guide](Code/README_ZENODO_CODE_ARCHIVE.md) for manuscript-to-code mapping, source-specific commands, and scientific scope. Its original assembly instructions and recovery report have been retained for provenance. The full ZIP is already assembled: no companion download or assembly step is necessary.

## Quick verification

From the extracted repository root:

```bash
python verify_repository.py
python -m venv .venv
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -r requirements-recheck.txt
python verification/check_drosophila_sample.py
cd Code/revision_reproducibility
python verify_recovered_revision.py
python S2_DNOS/verify_s2_provenance.py --archives S2_DNOS/inputs/TuringP_05_22.zip S2_DNOS/inputs/TuringP_05_29.zip --out recheck/S2 --prior-summary S2_DNOS/S2_two_archive_summary.csv
python S2_DNOS/recreate_s2_sigmoid.py --archives S2_DNOS/inputs/TuringP_05_22.zip S2_DNOS/inputs/TuringP_05_29.zip --out recheck/S2_plot
python S3_permutation/run_joint_fhn_gs_control.py --inputs S3_permutation/inputs --out recheck/S3
python S5_clustering/reproduce_p2_checks.py --fhn S7_FHN/Chaos_FHN_New_Sample_Convergence.zip --gs S7_GrayScott/Chaos_GS_New_Sample_Convergence.zip --cluster-csv S5_clustering/DPC_DNOS_Combined_advanced_4_3.csv --out recheck/S5
```

The S5 script also generates a separate four-field preliminary S2 diagnostic: do **not** use it instead of the final 17,600-field CA S2 figure.

For Drosophila simulation, use the package's own [installation and model README](Code/dnos_dpc_proneural_numba/README.md) and requirements in that directory. Use a new output path for any simulations or analyses; do not overwrite `outputs/paper_like/`. To regenerate plots from saved tables, copy `outputs/paper_like/analysis` to a new `outputs/recheck_analysis` directory first, then run `python scripts/plot_paper_figures.py --analysis-dir outputs/recheck_analysis` from the package directory after its installation.

## Verification on 30 December 2026

- All 147 original release-manifest entries match size and SHA-256; the two S2 source ZIPs and Drosophila checkpoints match their expected original hashes.
- S7: all 16 FHN/Gray–Scott comparison rows match the recovered numerical values.
- S2: 17,600 finite saved CA fields, 11 folders, 15,345 constant fields and zero source pairing errors; the six resolution summaries match.
- S3: all recovered joint/permutation table rows match.
- S5: grouped FHN clustering agreement values reproduce.
- Drosophila: all four genotypes, 4,000 runs, 220,000 raw metric records; 1,320 sampled DNOS, DPC and UME values agree with saved results. The unchanged plotting driver successfully regenerates the figure families from saved tables.

See [release notes](RELEASE_NOTES.md) and the logs in `verification/`. These checks reuse the saved numerical fields and tables, not newly simulated full parameter sweeps.

## Uploading to GitHub (author)

Create an empty **private** repository initially, e.g. `DNOS-DPC-Pattern-Formation`. The ZIP contains one top-level repository folder; extract it and open a terminal inside that folder (the one containing this README). Install Git and Git LFS, then run:

```bash
git init
git lfs install
git add .
git status
git lfs ls-files
git commit -m "Import Chaos paper reproducibility archive"
git branch -M main
git remote add origin https://github.com/YOUR-ACCOUNT/DNOS-DPC-Pattern-Formation.git
git push -u origin main
```

Large original inputs are configured in `.gitattributes` for Git LFS; three paths should appear in `git lfs ls-files`. Check your account's LFS storage allowance before pushing. Do not use an ordinary browser bulk upload for this archive. After cloning, use `git lfs pull` before checking file hashes. No repository has been created or uploaded for you by this package.

## Remaining publication checks

The revised spectral generator and numeric arrays, and the historical five-pool codec/UME notebook and numeric inputs, are still unavailable. Original plot evidence is included; it is not a replacement for the lost original computational workflows. Legacy notebooks can also depend on local paths and historical cached inputs.

The earlier recovery report flags a zlib/gzip discrepancy in the supplement. The final LaTeX source now explicitly labels the five-pool comparison zlib, lzma, bz2 and PNG. This wording correction does not imply recovery of the missing original notebook.

The archived proneural `CITATION.cff` identifies MIT, but the corresponding `LICENSE` only contains an as-is research-code notice. No new archive-wide license has been assigned. Confirm code and data publication rights and the intended license with the authors before switching the repository to public. The manuscript currently cites the existing Zenodo DOI [10.5281/zenodo.14525543](https://doi.org/10.5281/zenodo.14525543); no new DOI has been issued.
