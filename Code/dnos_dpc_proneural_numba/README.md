# DNOS/DPC proneural-wave analysis toolkit

This directory contains a paper-facing, reproducible Python/Numba implementation of
our Notch-Delta-EGF proneural-wave analysis. It is designed to complement the legacy
notebook and script archive in the surrounding `Code/` folder while providing a clean
workflow for the dynamic DNOS/DPC analyses used in the revised manuscript.

The code implements:

- wild-type, EGF, Delta, and Notch gate configurations;
- Numba-accelerated checkpointed simulation of the Drosophila proneural-wave model;
- field-resolved DNOS/DPC/UME metrics for `E`, `N`, `D`, and `A`;
- multichannel DNOS/DPC/UME metrics for the joint `[E,N,D,A]` tissue state;
- histogram-conditioned, arrangement-specific DPC controls;
- time-resolved DNOS-DPC trajectories;
- coarse-grained LL/HL/LH/HH regime labels and transition matrices;
- paper-ready figures for endpoint, trajectory, and regime-transition analyses;
- reproducibility manifests, random seeds, parameter tables, and analysis settings.

The simulator is adapted from the original C++/Python model code into a documented
Numba implementation. The old binary `ba` switches are replaced by named biological
gates in `dnos_dpc_proneural/gates.py`. The Delta-to-Notch neighbor-coupling parameter
is named `dt_neigh` in the code to avoid confusion with the numerical integration time
step `dtt`.

## Installation

From this directory:

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
pip install -e .
```

The editable install (`pip install -e .`) ensures that scripts can import the
`dnos_dpc_proneural` package from any working directory.

## Quick smoke test

```bash
python scripts/run_experiment.py --config configs/smoke.yaml --out outputs/smoke
python scripts/analyze_experiment.py --run-dir outputs/smoke --analysis-config configs/analysis.yaml
python scripts/plot_paper_figures.py --analysis-dir outputs/smoke/analysis
```

## Paper-scale run

Edit `configs/paper_like.yaml` if needed, then run:

```bash
python scripts/run_experiment.py --config configs/paper_like.yaml --out outputs/paper_like
python scripts/analyze_experiment.py --run-dir outputs/paper_like --analysis-config configs/analysis.yaml
python scripts/plot_paper_figures.py --analysis-dir outputs/paper_like/analysis
```

## Output structure

```text
outputs/<run>/
  manifest.json
  checkpoints.npz
  run_table.csv
  analysis/
    analysis_manifest.json
    per_checkpoint_metrics.csv
    arrangement_dpc.csv
    trajectory_summary.csv
    regime_transitions.csv
    final_endpoint_summary.csv
    trajectory_group_summary.csv
    figures/
      paper_field_resolved_landscapes.pdf
      paper_endpoint_summary_organization_score.pdf
      paper_trajectory_cloud_A.pdf
      paper_trajectory_summary_A.pdf
      paper_regime_transitions_A.pdf
```

## Measurement protocol

The default analysis settings are in `configs/analysis.yaml` and match the manuscript
measurement protocol:

- DNOS: occupied-bin count with `B = 512` bins after min-max normalization.
- DPC: gzip compression ratio of row-major, unsigned 8-bit raw array bytes.
- UME: entropy over the same normalized 512-bin intensity histogram.
- Arrangement controls: histogram-preserving pixel permutations at the final checkpoint.
- Dynamic regimes: pooled upper-quantile thresholds in normalized DPC-DNOS space,
  yielding LL, HL, LH, and HH coarse-grained states.

## Biological gate model

The named gate vector is:

1. `E_diffusion`
2. `E_decay`
3. `E_self`
4. `N_to_E`
5. `A_to_E`
6. `N_decay`
7. `D_to_N_neighbor`
8. `D_cis`
9. `D_decay`
10. `E_to_D`
11. `A_to_D`
12. `A_activation`

See `dnos_dpc_proneural/gates.py` for exact wild-type and mutant gate definitions.

## Notes for Zenodo archival

This directory is self-contained for the Drosophila dynamic analysis. For a complete
paper archive, keep it together with the legacy model notebooks and scripts in the parent
`Code/` directory. The run manifests and analysis manifests written by the scripts record
random seeds, parameter-design choices, checkpoint schedules, metric settings, and output
file names.
