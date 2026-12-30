# Chaos referee #2: joint DNOS--DPC controls for FHN and Gray--Scott only

## Purpose and scope

This is a **minimal correction** to the DPC-versus-randomness reviewer response. It uses **only** (a) the uploaded original FHN and Gray--Scott PDE solver source, (b) the fresh 2026-11-21 numerical-validation state outputs generated from them, and (c) synthetic histogram-preserving shuffles, iid noise, and stripes. No Turing cellular automaton output or code is used.

The original two uploaded PDE Python files are byte-for-byte identical to the source copies used for the earlier FHN/GS numerical-validation runs.

The two saved baseline (50x50) PDE examples were **independently reproduced from the newly uploaded original source** with random seed `20261121`, yielding a maximum absolute difference of **0** for both fields in each model. FHN baseline: Da=1, Db=30, alpha=0.05, beta=2, 20,000 Euler updates at dt=0.001. Gray--Scott baseline: Da=0.16, Db=0.08, alpha=0.04, beta=0.06, 5,000 actual Euler updates at dt=1. The Gray--Scott simulation uses original `update()` directly rather than the source's nested `main()` integration loop, which would otherwise perform steps squared updates.

The refined D 100x100 states are from the prior five-run numerical-validation experiment. The Gray--Scott D state was generated through the original `update` kernel; the FHN D state was generated using a numerically cross-checked accelerated implementation of the **same** five-point forward-Euler scheme. It was not produced by invoking original FHN `simulate_pattern` unmodified, because that function hard-codes dx=1 and dt=0.001. Do not describe FHN D as a literal invocation of the unmodified source with dx=0.5.

These are **new auxiliary validation configurations**, not historical figure-specific sweep outputs and not independent replicates of a parameter ensemble.

## Why this control responds to the reviewer

For each original PDE field, compute:
- `DNOS_B512` = number of nonempty bins from 512 bins on the **normalized continuous-value image**;
- `DPC_original` = len(gzip.compress(round(255*x_norm) as uint8 row-major bytes, level=9)) / raw byte count;
- `DPC_shuffled_median` = median DPC of 32 random permutations of the *same original float image pixels*, processed identically.

All pixel permutations preserve the empirical intensity histogram, making DNOS **exactly invariant**. A DPC difference at equal DNOS reflects the image's pixel arrangement, not its intensity occupancy. No claim is made that DNOS+DPC by themselves distinguish pattern formation from randomness. The observation that iid noise can have both high DNOS and high DPC is explicitly preserved.

One methodological caution: the historical P1 feature-extraction notebook also contains RGB-colourmap/gzip measurements and parameter-ensemble binning. Those legacy values are **not numerically identical** to the operational per-image uint8/gzip protocol in the current submitted main-paper Methods. We used the latter because this package is intended to support the *current* manuscript's referee response. We do not silently substitute the notebook's older implementation.

## Contents

- `Chaos_supplementary_material_FHN_GS_DNOS_DPC_updated.tex`: complete updated supplement, S1--S7 retained, with small S3 amendment. This is the file to use in your LaTeX project.
- `S3_joint_DNOS_DPC_addition.tex`: the same S3 replacement passage separately, in case you prefer to merge it manually. **Do not input it again into the complete updated supplement.**
- `reviewer_response.md`: narrowly targeted reviewer response.
- `main_manuscript_sentence.tex`: optional one-sentence interpretation clarification; not yet integrated into the main manuscript.
- `results/joint_DNOS_DPC.csv`: all per-image joint results (including 50x50, 100x100, both fields, longer-time snapshots, artificial noise and stripes).
- `results/permutation_scores.csv`: all individual shuffle scores.
- `results/provenance.json`: parameters and measurement definitions, including baseline source parity.
- `run_joint_fhn_gs_control.py`: reproducible analysis; requires NumPy.
- `PDE_FHN_TuringPattern_param_V4.py`, `PDE_GSE_TuringPattern_param.py`: exact copies of the user's newly attached sources, unmodified.
- `inputs/`: FHN/Gray--Scott saved numerical-validation fields A (baseline), D (spatial refinement), E (longer time). Original inputs are unchanged.
- `RUN_JOINT_FHN_GS_CONTROL.cmd`: Windows Anaconda Prompt one-click reanalysis.
- `make_supplement_patch.py`, `prior_supplement.tex`, `prior_S3_histogram_permutation_addition.tex`, `supplement_S3_changes.diff`: reproducible minimal edit/trace.
- `REVIEW_PREVIEW_placeholder_original_figures.pdf`: compiled layout-only PDF. **The old supplementary figures in this preview are generated placeholders from a previous QA build; do not submit this preview.** The LaTeX source retains original figure paths for your local project.

## Reproduce

Run `RUN_JOINT_FHN_GS_CONTROL.cmd` from an extracted directory, or in Anaconda Prompt:

```bat
python run_joint_fhn_gs_control.py
python make_supplement_patch.py
```

No PDE simulations are required for this reanalysis; original states are included in `inputs/`. To *optionally* rerun the original **two baseline** solvers and confirm exact parity (not a parameter sweep):

```bat
python run_joint_fhn_gs_control.py --verify-baselines
```

The baseline verification was completed successfully here. The supplemental LaTeX was compiled for QA to 11 pages without LaTeX errors or overfull boxes. The S3 table and surrounding pages were visually inspected.

## Scientific limitations

This test is a controlled, sample-specific numerical illustration. DPC is sensitive to image size, serialization and compression method. Differences were small at 50x50, more pronounced at 100x100 in these selected cases. Random images can have both high DNOS and high DPC. No universal structure classification or parameter-space-wide convergence claim follows. The primary purpose is to clarify the operational interpretation of the joint descriptors with a histogram-matched arrangement control.
