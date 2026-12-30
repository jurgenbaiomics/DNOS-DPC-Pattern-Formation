# Chaos Paper I: fresh FHN five-run numerical-sensitivity sample

## What this package does

This is a **NEW** controlled numerical test using the FitzHugh--Nagumo equations, periodic five-point Laplacian, and forward Euler method from the untouched `PDE_FHN_TuringPattern_param_V4.py`.

- A and E call the original `simulate_pattern` function directly (with fixed random seed).
- B, C and D use a Numba-compiled implementation of precisely the same update, with adjustable grid spacing and time step.
- The compiled implementation was checked against the original source for the *entire* 20,000-step baseline. Maximum absolute difference: `3.5041e-16`.
- All runs use one paired random initial condition. The finer grid starts from a periodic bilinear interpolant of the coarse-grid initial condition, with matching values at coarse nodes.
- The historical simulation source and the archived data are never edited or deleted.

## Reproduce on Windows (Anaconda Prompt)

Extract all files into a **new directory outside the historic parameter-sweep folder**. In Anaconda Prompt, `cd` to that directory, then run:

```bat
RUN_NEW_FHN_SAMPLE.cmd
```

or:

```bat
python run_fhn_new_sample.py --Da 1 --Db 30 --alpha 0.05 --beta 2 --width 50 --steps 20000 --seed 20261121 --out NEW_FHN_CONVERGENCE_RESULTS
```

Requires NumPy and Numba; Matplotlib is optional for the plot. The script reports a clear error if source parity fails or the diffusion CFL is exceeded. The *diffusion-only* CFL check is not a complete nonlinear stability proof.

## The five runs

| Run | Grid | dx | dt | Euler steps | T |
|---|---:|---:|---:|---:|---:|
| A - baseline | 50x50 | 1 | 0.001 | 20,000 | 20 |
| B - half timestep | 50x50 | 1 | 0.0005 | 40,000 | 20 |
| C - quarter timestep | 50x50 | 1 | 0.00025 | 80,000 | 20 |
| D - double spatial resolution | 100x100 | 0.5 | 0.00025 | 80,000 | 20 |
| E - longer duration | 50x50 | 1 | 0.001 | 30,000 | 30 |

Parameter choice: `Da=1`, `Db=30`, `alpha=0.05`, `beta=2`. The baseline produces a visibly structured state (field-a standard deviation ~0.609). This parameter set was deliberately chosen as a **new numerical validation case**, NOT copied from the historical 20-point alpha sweep. Do not present it as direct convergence proof for Figure 5's historic data.

## Outcomes

The percent values below are paired relative L2 differences of concentration fields, not errors against an exact solution:

| Comparison | Field a | Field b |
|---|---:|---:|
| A to B: half dt | 0.02222% | 0.01910% |
| B to C: halve dt again | 0.01115% | 0.00958% |
| C to D: half dx at same dt | 20.06636% | 18.80723% |
| A to E: extend T 20 to 30 | 13.25277% | 9.54633% |

Field a: C to D, on a common 50x50 observation grid: `Delta DPC=+0.0084`, `Delta DNOS=+7` bins. A to E: `Delta DPC=-0.0048`, `Delta DNOS=+10` bins.

**Interpretation:** the temporal differences reduce by about two under each dt halving, consistent with first-order Euler convergence. Grid sensitivity of the full field is much larger. The duration comparison indicates the patterned state still evolves; it is not a discretisation error. The DPC/DNOS descriptors are less sensitive here than pointwise fields, but it is not legitimate to claim that the spatial solution is converged.

## Outputs

Inside `verified_results/`:

- `FHN_A.npz` ... `FHN_E.npz`: raw a and b fields for all five runs
- `run_plan.csv`: grid, time step, steps, duration and diffusion ratio
- `run_metrics.csv`: field min/max/spread/standard deviation, 512-bin occupancy, gzip DPC
- `comparisons.csv`: relative L2, RMSE, delta DNOS and delta DPC
- `fhn_pattern_comparison.png`: same-scale pattern snapshots of both fields
- `fhn_supplementary_table.tex`: candidate supplementary table for the **new validation case**
- `manifest.json`: parameters, seed, source SHA-256, numerical parity evidence and caveats

## Data-processing qualifications

DNOS and DPC are calculated here according to the **currently documented manuscript measurement protocol** (per-field min-max normalization, 512 equal bins, gzip level 9 on raw uint8 intensities). The original notebook's cached feature calculation has not yet been shown to use exactly this implementation. Near-constant fields should not be min-max normalized without special care.

### Recommended manuscript wording

"As a separate numerical verification case, we selected a patterned FitzHugh--Nagumo state and repeated the computation under temporal and spatial refinements. The time-step discrepancies decreased approximately by a factor of two with successive halving of the Euler step. The detailed field remained sensitive to the spatial grid, while compression-based summary statistics changed less strongly. Extending the simulation duration led to further physical evolution. Accordingly, we report this as a sensitivity audit rather than claiming a universal sub-1% convergence tolerance across parameter space."

Any stronger claim for historical Figure 5 needs configuration-matched evidence and/or a further spatial-resolution trend.
