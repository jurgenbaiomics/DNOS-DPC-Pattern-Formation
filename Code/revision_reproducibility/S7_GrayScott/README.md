# Chaos Paper I — Gray–Scott fresh five-run numerical-sensitivity experiment

**Status:** Results generated and independently verified. This is a **new auxiliary validation example**, not a reproduction of the historical Figure 4 dataset.

## What was used

The package contains the user's uploaded, **unchanged** `PDE_GSE_TuringPattern_param(1).py`. Each of the five runs calls its actual Numba-compiled `update()` function, with the original periodic five-point Laplacian, Euler update, and original noisy square-patch `gs_initialiser()`.

The original `main()` method is not executed: it deletes existing result directories and contains a nested integration loop (`for step in range(steps)` calling `update(..., steps)`), so its CLI `--steps=s` actually runs **s² Euler updates** per parameter combination. This controlled study invokes `update()` once per run with the explicitly stated actual Euler step count. The source code was neither changed nor patched. The new test leaves all historical files alone.

The selected structured example is `Da=0.16, Db=0.08, alpha=0.04, beta=0.06`, grid 50×50, fixed seed 20261121. These alpha/beta values are within the broad example range shown in the original program but **outside the alpha/beta <= 0.01 ranges printed in the submitted manuscript's Table 2**. It is **not defensible** to claim this one example establishes numerical convergence for the full manuscript sweep.

## Five exact calculations

| Run | Grid | dx | dt | Actual Euler updates | Physical T | Purpose |
|---|---:|---:|---:|---:|---:|---|
| A | 50×50 | 1 | 1 | 5,000 | 5,000 | Baseline |
| B | 50×50 | 1 | 0.5 | 10,000 | 5,000 | Time refinement |
| C | 50×50 | 1 | 0.25 | 20,000 | 5,000 | Further time refinement |
| D | 100×100 | 0.5 | 0.25 | 20,000 | 5,000 | Spatial refinement at same dt as C |
| E | 50×50 | 1 | 1 | 7,500 | 7,500 | Duration sensitivity |

Initial states for A/B/C/E are **identical**. The fine-grid initial state for D is a periodic bilinear interpolation of the same coarse initial field, with all original nodes exactly preserved. Fine grid and coarse grid represent the **same physical domain**. To compare C vs D, the D field is sampled at common coarse-grid nodes. DPC is then evaluated on the same 50×50 observation grid.

The diffusion-only forward-Euler ratio `max(Da, Db) * dt / dx**2` is 0.16 in A and D and lower in B/C. All satisfy the standard 2D pure-diffusion condition <=0.25. This condition is not a full nonlinear stability theorem.

## Verified results

| Comparison | Field a rel. L2 (%) | Field b rel. L2 (%) |
|---|---:|---:|
| A–B: half time step | 0.7645 | 1.4055 |
| B–C: half time step again | 0.3448 | 0.6385 |
| C–D: half spatial step | 5.5870 | 10.3433 |
| A–E: extend duration | 10.3666 | 18.4638 |

Spatial DPC change on the common 50×50 grid: field a **+0.0012**, field b **+0.0044**. Spatial DNOS changes: +10 and +16 bins. Field-level spatial differences remain larger; *do not claim exact spatial convergence*.

Temporal refinement yields approximately a factor-of-two decline in field error under each further halving of the Euler time step. Extending the time horizon produces physical evolution, not a discretisation error. A single parameter choice and seed cannot establish accuracy across all sampled models and regimes.

**Exploratory sensitivity qualification:** A different structured parameter choice (`Da=0.16, Db=0.08, alpha=0.03, beta=0.062`) proved much more sensitive, especially at T=10,000 (A–B field-a rel. L2 ≈24.0%, C–D ≈30.6%, and spatial ΔDPC ≈−0.2944). The current benchmark was chosen to illustrate a stable patterned example, not to claim that *all* Gray–Scott regimes behave similarly. This distinction should be disclosed if using the example in rebuttal.

## Reproduce on Windows

Extract ZIP to a fresh folder; open **Anaconda Prompt** in that folder:

```bat
RUN_NEW_GS_SAMPLE.cmd
```

Or:

```bat
python run_gs_new_sample.py --Da 0.16 --Db 0.08 --alpha 0.04 --beta 0.06 --width 50 --steps 5000 --seed 20261121 --out NEW_GS_CONVERGENCE_RESULTS
python verify_results.py NEW_GS_CONVERGENCE_RESULTS
```

Dependencies: Python 3.10+, NumPy, Numba and Matplotlib. The original script imports Matplotlib itself.

The source step check agrees with an independently evaluated one-step Euler update to maximum absolute discrepancy **2.22e−16**. `verified_results/` contains the outputs from the run already completed here.

## Output files

- `GS_A.npz` … `GS_E.npz`: raw concentration fields a/b
- `run_plan.csv`: actual numerical parameters and simulated times
- `run_metrics.csv`: ranges, spatial variation, 512-bin DNOS and gzip-DPC
- `comparisons.csv`: field-level rel. L2, RMSE, DNOS and DPC changes
- `gs_pattern_comparison.png`: 2×4 pattern figure
- `gs_supplementary_table.tex`: standalone Gray–Scott LaTeX table
- `manifest.json`: reproducibility and provenance notes, original-source SHA-256
- `verify_results.py`: independent comparison integrity check
- `fhn_gs_combined_sensitivity_table.tex`: optional combined FHN + GS supplementary table (both **new test cases**, not historical sweeps); `fhn_reference_comparisons.csv` is its original FHN data input

## Suggested precise interpretation for a referee response

> We added a separate Gray–Scott refinement example using the same forward-Euler finite-difference kernel as the source simulations, paired seeded initial data, and matched observation times. Successive time-step halving reduced the field discrepancies from 0.765% to 0.345% (activator), and from 1.405% to 0.639% (inhibitor). At the common observation resolution, halving spatial spacing changed the activator and inhibitor DPC values by 0.0012 and 0.0044 respectively, although the full concentration fields changed by 5.59% and 10.34%. The longer-duration run showed continued dynamics. We present these as configuration-specific numerical sensitivity tests, not as a universal sub-1% convergence guarantee.

## Scientific limitations

1. This is a new structured example; it does **not** establish which parameters and update counts produced Figure 4.
2. The currently submitted Gray–Scott Table 2 gives different alpha/beta ranges from this auxiliary sample. Its historical provenance should be checked before claiming this confirms the published sweep.
3. Only one spatial refinement (50×50 vs 100×100) was run; no Richardson extrapolation or spatial order-of-convergence claim is justified.
4. The 512-bin / raw uint8 gzip measurement follows the submitted manuscript's written Methods, but is not verified to match all cached outputs of the historical notebook (some notebook paths compress RGB images).
5. The separate exploratory `alpha=0.03, beta=0.062` test is a clear example of greater sensitivity and limits the generality of the selected case.
