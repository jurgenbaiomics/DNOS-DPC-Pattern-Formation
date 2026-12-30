# DNOS/DPC pattern-formation paper code archive

This archive contains the code supporting the DNOS/DPC pattern-formation manuscript. It combines the original exploratory and legacy analysis code used during development of the paper with a curated, documented Python/Numba workflow for the revised Drosophila Notch-Delta-EGF proneural-wave analysis.

The archive is designed for two complementary purposes:

1. **Historical reproducibility of the full paper development path.** The legacy folders preserve the notebooks, C++ simulators, and Python scripts used for the linear Turing, nonlinear reaction-diffusion, gene-regulatory, and original endpoint Notch-mediated lateral-inhibition analyses.
2. **Clean reproduction of the revised Drosophila dynamic analysis.** The `dnos_dpc_proneural_numba/` package provides a modern, scripted workflow for the field-resolved, multichannel, time-resolved, and coarse-grained trajectory results added in the revised manuscript.

The recommended entry point for reproducing the new Drosophila figures is:

```text
Code/dnos_dpc_proneural_numba/README.md
```

The top-level archive is intentionally broader than a minimal software package. It keeps the development record visible while making the final Drosophila analysis reproducible through a cleaner workflow.

---

## Contents

- [1. Archive structure](#1-archive-structure)
- [2. What is legacy and what is curated?](#2-what-is-legacy-and-what-is-curated)
- [3. Recommended quick start](#3-recommended-quick-start)
- [4. Paper-scale Drosophila workflow](#4-paper-scale-drosophila-workflow)
- [5. Dynamic Drosophila analysis: generated files](#5-dynamic-drosophila-analysis-generated-files)
- [6. CSV file schemas](#6-csv-file-schemas)
- [7. Measurement protocol implemented in code](#7-measurement-protocol-implemented-in-code)
- [8. Coarse-grained trajectory analysis](#8-coarse-grained-trajectory-analysis)
- [9. Mapping code outputs to revised manuscript figures](#9-mapping-code-outputs-to-revised-manuscript-figures)
- [10. Configuration files](#10-configuration-files)
- [11. Reproducibility and provenance](#11-reproducibility-and-provenance)
- [12. Suggested Zenodo citation text](#12-suggested-zenodo-citation-text)
- [13. Troubleshooting](#13-troubleshooting)
- [14. Known limitations](#14-known-limitations)

---

## 1. Archive structure

```text
Code/
  README_ZENODO_CODE_ARCHIVE.md

  DNOS and DPC compute space/
    Legacy notebooks for early DNOS/DPC measure exploration.

  Linear Turing Pattern/
    Legacy C++ and notebook code for the linearized Turing benchmark.

  Gray-Scott and FitzHugh Nagumo/
    Legacy Python/notebook code for nonlinear reaction-diffusion benchmarks.

  Toggle_switch/
    Legacy C++ and notebook code for gene-regulatory toggle-switch analyses.

  Notch-mediated lateral inhibition/
    Legacy Python scripts for the original endpoint Notch-mediated
    lateral-inhibition analysis.

  dnos_dpc_proneural_numba/
    Curated Python/Numba workflow for the revised Drosophila Notch-Delta-EGF
    analysis, including checkpointed simulations, DNOS/DPC metrics,
    arrangement-conditioned DPC controls, time-resolved trajectories,
    LL/HL/LH/HH regime transitions, and paper-ready plotting scripts.
```

---

## 2. What is legacy and what is curated?

The archive contains two types of material.

### 2.1 Legacy analysis folders

The following folders preserve the original computational work used during manuscript development:

- `DNOS and DPC compute space/`
- `Linear Turing Pattern/`
- `Gray-Scott and FitzHugh Nagumo/`
- `Toggle_switch/`
- `Notch-mediated lateral inhibition/`

These folders include notebooks, C++ files, and older Python scripts. They are retained for transparency and traceability. Some paths, filenames, and notebook states reflect their original development environment. They should therefore be interpreted as the historical analysis record rather than a polished software library.

### 2.2 Curated Drosophila workflow

The folder:

```text
dnos_dpc_proneural_numba/
```

is the reproducible, paper-facing workflow for the updated Drosophila Notch-Delta-EGF analysis. It contains:

- named biological gate definitions for WT, EGF, Delta, and Notch perturbations;
- a Numba-accelerated simulation of the proneural-wave model;
- checkpointed output for dynamic DNOS/DPC analysis;
- field-resolved metrics for `E`, `N`, `D`, and `A`;
- multichannel metrics for the joint `[E,N,D,A]` tissue state;
- histogram-conditioned DPC surrogate controls;
- trajectory summaries and nearest-WT distances;
- LL/HL/LH/HH coarse-grained regime labels;
- regime-transition matrices;
- publication-ready plotting scripts.

---

## 3. Recommended quick start

From the curated Drosophila workflow directory:

```bash
cd Code/dnos_dpc_proneural_numba
```

Create and activate a Python environment:

```bash
python -m venv .venv
source .venv/bin/activate
```

On Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

Install dependencies and the local package:

```bash
pip install -r requirements.txt
pip install -e .
```

Run the small smoke workflow:

```bash
python scripts/run_experiment.py --config configs/smoke.yaml --out outputs/smoke
python scripts/analyze_experiment.py --run-dir outputs/smoke --analysis-config configs/analysis.yaml
python scripts/plot_paper_figures.py --analysis-dir outputs/smoke/analysis
```

The smoke run is intended to check that installation, simulation, analysis, and plotting are functioning. It is not intended to reproduce the final paper statistics.

---

## 4. Paper-scale Drosophila workflow

The paper-scale Drosophila analysis is controlled by:

```text
configs/paper_like.yaml
configs/analysis.yaml
```

Run:

```bash
python scripts/run_experiment.py --config configs/paper_like.yaml --out outputs/paper_like
python scripts/analyze_experiment.py --run-dir outputs/paper_like --analysis-config configs/analysis.yaml
python scripts/plot_paper_figures.py --analysis-dir outputs/paper_like/analysis
```

On Windows PowerShell:

```powershell
cd "Code\dnos_dpc_proneural_numba"
python scripts/run_experiment.py --config configs/paper_like.yaml --out outputs/paper_like
python scripts/analyze_experiment.py --run-dir outputs/paper_like --analysis-config configs/analysis.yaml
python scripts/plot_paper_figures.py --analysis-dir outputs/paper_like/analysis
```

The default `paper_like.yaml` currently uses:

```yaml
simulation:
  grid_size: 20
  n_iterations: 2000
  dtt: 0.01
  noise_scale: 0.1
  checkpoints: [0, 10, 25, 50, 100, 200, 400, 800, 1200, 1600, 2000]

experiment:
  genotypes: ["WT", "EGF", "Delta", "Notch"]
  n_runs_per_genotype: 1000
  parameter_design: "set_c"
  seed: 2026
```

The full paper-like run can take substantial time depending on CPU and Numba compilation overhead. For development or debugging, use `configs/smoke.yaml` first.

---

## 5. Dynamic Drosophila analysis: generated files

A typical run writes:

```text
outputs/<run_name>/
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
      paper_field_resolved_landscapes.png
      paper_endpoint_summary_organization_score.pdf
      paper_endpoint_summary_organization_score.png
      paper_trajectory_cloud_A.pdf
      paper_trajectory_cloud_A.png
      paper_trajectory_summary_A.pdf
      paper_trajectory_summary_A.png
      paper_regime_transitions_A.pdf
      paper_regime_transitions_A.png
```

### 5.1 `manifest.json`

Written by `scripts/run_experiment.py`. Records simulation settings, checkpoint schedule, genotype list, parameter-design choice, random seed, and names of the main output files.

### 5.2 `checkpoints.npz`

Compressed NumPy archive containing the checkpointed simulation fields. The core array has dimensions corresponding to:

```text
run x checkpoint x channel x grid_row x grid_column
```

The channel order is defined in `dnos_dpc_proneural/simulation.py` as the four model fields:

```text
E, N, D, A
```

### 5.3 `run_table.csv`

One row per simulation run. It records genotype, run identifier, sampled parameter values, and other metadata required to connect each checkpointed field to its simulation condition.

### 5.4 `analysis_manifest.json`

Written by `scripts/analyze_experiment.py`. Records the DNOS/DPC measurement settings, arrangement-control settings, trajectory-regime thresholding rule, and the actual pooled DPC/DNOS thresholds used for LL/HL/LH/HH classification.

---

## 6. CSV file schemas

### 6.1 `per_checkpoint_metrics.csv`

This is the central table for dynamic analysis. It contains one row per:

```text
run_id x genotype x checkpoint time x species x mode
```

where `species` is one of:

```text
E, N, D, A, multi
```

and `multi` denotes the multichannel `[E,N,D,A]` tissue state.

Typical columns:

| Column | Meaning |
|---|---|
| `run_id` | Integer simulation run identifier. |
| `genotype` | `WT`, `EGF`, `Delta`, or `Notch`. |
| `time` | Simulation checkpoint time in model iterations. |
| `species` | Field analyzed: `E`, `N`, `D`, `A`, or `multi`. |
| `mode` | Currently `raw` for the main analysis. |
| `dnos` | Raw DNOS occupied-bin count. |
| `dpc` | Raw DPC compression ratio. |
| `ume` | Uniformity/entropy metric over the same histogram bins. |
| `dpc_norm` | Min-max normalized DPC coordinate used for plotting/regimes. |
| `dnos_norm` | Min-max normalized DNOS coordinate used for plotting/regimes. |
| `regime` | Coarse-grained LL/HL/LH/HH state label. |

### 6.2 `arrangement_dpc.csv`

Histogram-conditioned DPC surrogate-control table. It is used to ask whether DPC reflects spatial arrangement beyond the marginal value distribution.

Typical columns:

| Column | Meaning |
|---|---|
| `run_id`, `genotype`, `time`, `species`, `mode` | Metadata matching the metric table. |
| `dpc_raw` | DPC of the original field. |
| `dpc_perm_median` | Median DPC over histogram-preserving permutations. |
| `dpc_arr_diff` | `dpc_raw - dpc_perm_median`. |
| `dpc_arr_ratio` | `dpc_raw / dpc_perm_median`. |
| `dpc_arr_z` | Z-score relative to the permutation distribution. |
| `dpc_perm_mean` | Mean DPC over permutations. |
| `dpc_perm_sd` | Standard deviation over permutations. |

The number of surrogates is controlled by `metrics.arrangement_surrogates` in `configs/analysis.yaml`. The current default is 32.

### 6.3 `trajectory_summary.csv`

One row per trajectory, grouped by genotype, run, field, and mode.

Typical columns:

| Column | Meaning |
|---|---|
| `genotype` | Genotype or perturbation condition. |
| `run_id` | Simulation run identifier. |
| `species` | `E`, `N`, `D`, `A`, or `multi`. |
| `mode` | Metric mode, currently `raw`. |
| `n_timepoints` | Number of checkpoints in the trajectory. |
| `trajectory_length` | Path length through `(DPC_norm, DNOS_norm, UME)` space. |
| `final_dpc` | Final normalized DPC coordinate. |
| `final_dnos` | Final normalized DNOS coordinate. |
| `final_ume` | Final UME value. |
| `max_dpc` | Maximum normalized DPC over the trajectory. |
| `max_dnos` | Maximum normalized DNOS over the trajectory. |
| `first_HH_time` | First checkpoint time at which the trajectory reaches HH; `-1` if never reached. |
| `dwell_HH` | Number of checkpoints assigned to HH. |
| `regime_sequence` | Full checkpoint regime sequence, e.g. `LL->LL->LH->HH`. |
| `distance_to_nearest_WT` | Mean time-aligned distance to the closest WT trajectory with matching species and mode. WT trajectories are assigned zero by convention. |

### 6.4 `regime_transitions.csv`

Transition table for the coarse-grained developmental state machine.

Typical columns:

| Column | Meaning |
|---|---|
| `genotype`, `run_id`, `species`, `mode` | Trajectory metadata. |
| `from` | Source regime at checkpoint `t`. |
| `to` | Target regime at checkpoint `t+1`. |
| `count` | Count of this transition within the run. |
| `probability` | Transition probability normalized over outgoing transitions from the source state within the same run/group. |

The plotting function aggregates these transition tables by genotype to produce the regime-transition heatmaps.

### 6.5 `final_endpoint_summary.csv`

Summary table for final checkpoint endpoint measurements by field and genotype. It reports means, standard deviations, and standard errors for DPC, DNOS, UME, and the display statistic `DPC x DNOS`.

### 6.6 `trajectory_group_summary.csv`

Summary table for trajectory-level statistics grouped by genotype, field, and mode. It is useful for reporting mean trajectory length, HH dwell, nearest-WT distance, and endpoint coordinates.

---

## 7. Measurement protocol implemented in code

The curated workflow implements the measurement protocol used in the revised manuscript.

### 7.1 Normalization

Each analyzed field is normalized to `[0, 1]` using a reference minimum and maximum. In the Drosophila workflow, the reference range is computed per run and per channel over all checkpoints. The multichannel state uses the range over all channels and checkpoints for that run.

### 7.2 DNOS

DNOS is implemented as an occupied-bin count. After normalization to `[0, 1]`, values are assigned to `B` equally spaced bins. The default is:

```yaml
bins: 512
```

The raw `dnos` value is the number of occupied bins.

### 7.3 UME

UME is a normalized Shannon entropy over the same `B = 512` histogram bins. It is used as an auxiliary distributional diagnostic and as the third coordinate in trajectory-length calculations.

### 7.4 DPC

DPC is implemented as a lossless compression ratio:

```text
DPC = compressed_byte_length / raw_byte_length
```

The default procedure is:

1. normalize to `[0, 1]`;
2. quantize to unsigned 8-bit integers;
3. serialize the array as row-major C-order raw bytes;
4. compress the byte string with gzip at compression level 9;
5. divide compressed length by raw length.

The default settings are defined in `configs/analysis.yaml`:

```yaml
metrics:
  bins: 512
  codec: "gzip"
  dtype: "uint8"
```

The metric is intended as a relative structural-complexity score under a fixed measurement protocol, not as an absolute Kolmogorov-complexity estimate.

### 7.5 Multichannel state

For `species = multi`, the four fields are stacked into a three-dimensional array:

```text
[E, N, D, A]
```

DNOS, DPC, and UME are then computed on this joint representation. This provides a compact readout of the integrated signalling state rather than any single molecular field.

### 7.6 Arrangement-conditioned DPC

The function `histogram_conditioned_dpc` computes DPC for the original field and compares it to DPC values from histogram-preserving pixel/value permutations. This separates compression effects due to the marginal value distribution from effects due to spatial arrangement.

---

## 8. Coarse-grained trajectory analysis

The revised Drosophila analysis converts checkpointed DNOS/DPC trajectories into a coarse-grained state machine.

### 8.1 Regime labels

Each point in normalized DNOS-DPC space is assigned to one of four regimes:

| Regime | DNOS | DPC | Interpretation |
|---|---|---|---|
| `LL` | low | low | low occupancy and low structural complexity |
| `HL` | high | low | broad occupancy without strong structural complexity |
| `LH` | low | high | structurally complex but low occupied-state diversity |
| `HH` | high | high | high occupancy and high structural complexity |

The first letter refers to DNOS and the second to DPC.

### 8.2 Thresholds

Unless manually supplied, thresholds are computed from pooled quantiles of the normalized DPC and DNOS columns. The default is:

```yaml
trajectory:
  regime_quantile: 0.75
```

The actual thresholds used in a given run are written to:

```text
outputs/<run_name>/analysis/analysis_manifest.json
```

### 8.3 Trajectory length

Trajectory length is computed in the three-dimensional coordinate system:

```text
(DPC_norm, DNOS_norm, UME)
```

This captures movement through both structural-complexity space and distributional state space.

### 8.4 HH dwell and entry

`dwell_HH` counts the number of checkpoints assigned to the HH regime. `first_HH_time` records the first checkpoint time at which HH is reached, or `-1` if a run never reaches HH.

### 8.5 Nearest-WT trajectory distance

For non-WT trajectories, `distance_to_nearest_WT` is computed as the smallest mean time-aligned Euclidean distance to any WT trajectory with the same field and mode. WT trajectories are set to zero by convention.

### 8.6 Transition matrices

`regime_transitions.csv` records transitions between consecutive checkpoint regimes. The plotting code aggregates these into genotype-specific transition matrices. These matrices are used in the paper to interpret developmental route differences, such as entry bottlenecks into organized A-field states and altered maintenance of high-organization regimes.

---

## 9. Mapping code outputs to revised manuscript figures

The exact figure numbering may change between manuscript versions. The intended mapping is:

| Code output | Analysis shown |
|---|---|
| `paper_field_resolved_landscapes.pdf/png` | Field-resolved and multichannel endpoint DNOS-DPC landscapes for `E`, `N`, `D`, `A`, and `[E,N,D,A]`. |
| `paper_endpoint_summary_organization_score.pdf/png` | Endpoint summary statistic `DPC_norm x DNOS_norm` across fields and genotypes. |
| `paper_trajectory_cloud_A.pdf/png` | Time-resolved A-field DNOS-DPC trajectory clouds with genotype-mean trajectories and full-context inset. |
| `paper_trajectory_summary_A.pdf/png` | A-field trajectory length, HH dwell time, and nearest-WT trajectory distance. |
| `paper_regime_transitions_A.pdf/png` | Coarse-grained A-field LL/HL/LH/HH transition matrices. |

The plotting code is located in:

```text
dnos_dpc_proneural_numba/dnos_dpc_proneural/plotting.py
```

The paper figure entry point is:

```text
dnos_dpc_proneural_numba/scripts/plot_paper_figures.py
```

---

## 10. Configuration files

### 10.1 `configs/smoke.yaml`

Small run for installation and pipeline testing. Uses two runs per genotype and a short simulation.

### 10.2 `configs/paper_like.yaml`

Larger run intended to reproduce the revised Drosophila paper figures. Uses WT, EGF, Delta, and Notch genotypes with 1000 runs per genotype by default.

### 10.3 `configs/analysis.yaml`

Analysis settings for DNOS, DPC, UME, arrangement-conditioned controls, and trajectory regime thresholds.

Current defaults:

```yaml
seed: 2025
metrics:
  bins: 512
  codec: "gzip"
  dtype: "uint8"
  arrangement_surrogates: 32
  arrangement_final_only: true
trajectory:
  regime_quantile: 0.75
```

---

## 11. Reproducibility and provenance

The workflow records reproducibility information at two stages.

### 11.1 Simulation provenance

`manifest.json` records:

- grid size;
- number of integration steps;
- numerical time step;
- noise scale;
- checkpoint schedule;
- genotype list;
- parameter-design label;
- random seed;
- output filenames.

### 11.2 Analysis provenance

`analysis_manifest.json` records:

- DNOS bin count;
- DPC codec;
- DPC quantization dtype;
- arrangement-surrogate count;
- whether arrangement controls are final-only;
- pooled regime thresholding quantile;
- actual DPC and DNOS thresholds used for LL/HL/LH/HH labels.

### 11.3 Random seeds

Simulation and analysis seeds are specified separately. The default paper-like simulation seed is in `configs/paper_like.yaml`; the default analysis seed is in `configs/analysis.yaml`.

### 11.4 Package dependencies

The curated workflow lists dependencies in:

```text
dnos_dpc_proneural_numba/requirements.txt
```

The local package metadata are in:

```text
dnos_dpc_proneural_numba/pyproject.toml
```

For exact reproduction, create a fresh environment and record the output of:

```bash
python --version
pip freeze
```

alongside any generated results.

---

## 12. Suggested Zenodo citation text

If this archive is deposited on Zenodo, cite the DOI assigned to the deposited version. For the manuscript version associated with this paper, use the DOI stated in the manuscript Data Availability Statement.

Suggested wording:

```text
The code, configuration files, parameter manifests, random seeds, and plotting workflows
used for the analyses are available in the Zenodo archive associated with this manuscript,
DOI: 10.5281/zenodo.14525543.
```

If the archive is updated after manuscript submission, cite the exact version DOI generated by Zenodo for the new release.

---

## 13. Troubleshooting

### 13.1 `ModuleNotFoundError: No module named 'dnos_dpc_proneural'`

Run the scripts from inside `Code/dnos_dpc_proneural_numba/` after installing the package:

```bash
pip install -e .
```

Alternatively, set `PYTHONPATH` to include the package root.

### 13.2 Numba compilation delay on first run

The first simulation call may be slower because Numba compiles numerical kernels. Later runs are usually faster in the same environment.

### 13.3 Plotting without rerunning simulations

If the analysis CSVs already exist, rerun only:

```bash
python scripts/plot_paper_figures.py --analysis-dir outputs/<run_name>/analysis
```

### 13.4 Reanalyzing without rerunning simulations

If `checkpoints.npz` and `run_table.csv` already exist, rerun only:

```bash
python scripts/analyze_experiment.py --run-dir outputs/<run_name> --analysis-config configs/analysis.yaml
```

### 13.5 Large output folders

The paper-like run stores checkpointed fields for many simulations. Disk usage depends on grid size, number of checkpoints, and number of runs. Delete or archive intermediate `outputs/` directories if running repeated experiments.

---

## 14. Known limitations

- The legacy folders are preserved for transparency and may contain environment-specific paths or exploratory notebook state.
- The curated Drosophila workflow is the recommended route for reproducing the new dynamic Notch-Delta-EGF analyses.
- DNOS and DPC are operational descriptors under a fixed measurement protocol; they are not intended as universal, representation-free measures.
- DPC is compression-based and depends on the chosen serialization, quantization, and codec. The manuscript addresses this through robustness and arrangement-conditioned controls.
- The Drosophila analysis is a mechanistic-model analysis. It is not a direct fit to experimental imaging data.

---

## Contact

For questions about the paper analyses, use the contact information provided in the manuscript or the Zenodo record.
