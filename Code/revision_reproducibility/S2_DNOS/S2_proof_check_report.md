# Chaos Supplementary Figure S2: independent provenance and mathematical check

## Audit outcome

The earlier five-pool Figure S2 **has not been reproduced**. Its precise selection of five pools, its blue-curve transform/normalisation, and the constant bin-free entropy reference estimator are not present in the available source code. The two newly supplied ZIP archives do, however, support an independently validated, transparent replacement using 11 original sigmoid Turing CA folders. **These conclusions do not imply that the original historical measurements were false**; a different sampling or transformation could have been used.

## Independent source checks

Input archives: `TuringP_05_22.zip` and `TuringP_05_29.zip` (SHA-256 in `verified_provenance.json`). Their contents comprise 11 non-overlapping folders: `TuringP_05_16`--`TuringP_05_22`, and `_25`, `_26`, `_28`, `_29`. Each holds exactly 1,600 saved `.txt` state arrays and 1,600 correspondingly named PNG files. All 17,600 numeric arrays have 6,400 finite numbers in `[0,1]`, consistent with 80 x 80 fields; no state-image pair is missing. There are 15,345 constant fields at the saved numeric precision (87.1875%); uniformity is not assumed for any of the other 2,255 fields.

The new independent calculation in `verify_s2_provenance.py` uses `numpy.histogram` directly at each B. The earlier reconstruction `recreate_s2_sigmoid.py` uses a single 1,024-bin count and exact regrouping. Their means differ by no more than 1.1e-16. All states satisfy `exp(H_B) <= N_occ(B)`.

## Definitions and mathematical checks

With `n_i` the counts of the bins occupied by a single state, `p_i=n_i/N`, and `B` the number of equal-width bins on `[0,1]`, the main DNOS measure is `N_occ(B)=#{i:n_i>0}`. Shannon histogram entropy is `H_B=-sum_{i:p_i>0} p_i ln(p_i)`. The entropy-effective count is `N_eff(B)=exp(H_B)`.

**Proof A: the original caption's raw quantity is impossible on the shown scale.** Since a histogram has nonnegative Shannon entropy, `H_B >= 0` and `exp(H_B) >= 1` always. The historical blue curve is below 1 throughout (~0.69 down to ~0.10). It therefore cannot be unnormalised `exp(H_B)` as the original caption claimed. The original axis and legend use a normalized quantity, without enough information to uniquely establish its formula.

**Proof B: entropy-effective count differs from occupied-bin DNOS.** Entropy is maximized by the uniform probability distribution on its m populated bins: `H_B <= ln(m)`, so `1 <= exp(H_B) <= N_occ(B) <= B`. The equality `exp(H_B)=N_occ(B)` holds only for equal probability among all occupied bins. Consequently, occupied-bin DNOS and entropy-effective counts are distinct finite-sample descriptors.

**Proof C: full-folder data cannot yield the original 32-bin point under the stated occupied-bin fraction.** In any complete folder, let f be the fraction of states exactly spatially constant. Such states have `N_occ(B)=1`, and all other states have `N_occ(B)<=B`. Thus the mean normalized count obeys

```
mean[N_occ(B)/B] <= f/B + (1-f).
```

The smallest constant-state fraction across the 11 available folders is f=0.85875. At B=32, every complete folder's mean is bounded above by 0.16808594. Independent recomputation gives an actual maximum of 0.13808594. Any five-folder mean drawn from these 11 complete folders must also be at or below those values, not 0.69. This rules out a reproduction from *any five complete available folders* with the stated binning and normalization, **not** a reconstruction using unknown image selections, different five folders, or another transformed quantity.

**Proof D: convergence to a bin-free reference requires a matched quantity.** For a sufficiently regular continuous density f on `[0,1]`, well-resolved probabilities satisfy `H_B = log(B)+h(f)+o(1)`, so `exp(H_B)/B -> exp(h(f))` in the population/sufficient-sampling limit. The occupied-bin fraction need not have that limit: for the positive density `f(x)=2x`, its population occupied fraction approaches 1 but `exp(h(f))=sqrt(e)/2`, approximately 0.82436. Thus the original caption must not claim convergence of occupied-bin DNOS to a general entropy reference. At fixed finite N, both fractions are bounded by N/B and decrease toward zero as B becomes much larger than N.

## Numerical result (all states, equally weighted folders)

| B | Mean N_occ(B)/B | Mean exp(H_B)/B |
|---:|---:|---:|
| 32 | 0.1238884943 | 0.0544685572 |
| 64 | 0.1081702770 | 0.0369184934 |
| 128 | 0.0980504261 | 0.0277069072 |
| 256 | 0.0884392756 | 0.0227181561 |
| 512 | 0.0769240501 | 0.0197901971 |
| 1024 | 0.0632786421 | 0.0177303120 |

The uncertainty bands in the figure are descriptive standard deviations across the 11 complete folder means, not confidence intervals and not proofs of convergence. The strong prevalence of spatially constant states materially affects all-state averages and is explicitly described; selecting only variable states yields a different population, for which no retrospective selection is justified.

## Minimal submission recommendation

1. Keep the established operational definition `DNOS=N_occ(B^*)` with `B^*=512` unchanged.
2. Replace the historical S2 convergence graphic with `FigS2_sigmoid_CA_recomputed.png` calculated from the supplied **original sigmoid CA** numeric states.
3. Use `Chaos_supplementary_material_S2_proof_checked_CA.tex` as the latest P2 supplement source. Only S2's scientific content is replaced; a pre-existing overfull S5 heading was shortened solely for layout.
4. Do not claim reproduction of the old five-pool figure or validation of its constant Hill-entropy reference.
5. No model reruns, FHN/Gray--Scott substitutions, or additional conceptual sections are needed.

## Reproducibility

Run `verify_s2_provenance.py --archives TuringP_05_22.zip TuringP_05_29.zip --out audit --prior-summary S2_two_archive_summary.csv` to repeat the independent check. Run `recreate_s2_sigmoid.py --archives TuringP_05_22.zip TuringP_05_29.zip --out plot` to regenerate the figure. The original full archives are not embedded in the lightweight audit package; preserve their source copies. For the LaTeX figure path, install `FigS2_sigmoid_CA_recomputed.png` in `figures/Methods/`, with the supplement under a sibling `supplement/` directory.

## Compile QA

The corrected supplement compiled successfully using existing figure assets available in the working project. The separate compile check used placeholder assets for some unrelated original figures; the QA PDF is intentionally *not* a submission-ready file and is not delivered.
