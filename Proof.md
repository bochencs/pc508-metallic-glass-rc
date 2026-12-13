# Predicting critical cooling rates in dilute binary EAM alloys

**Result.** One eight-term ridge recipe achieves **0.030187938338979436 MSE** (RMSE 0.17374676) against the frozen MAGPIE kernel-ridge MSE of **0.04988357889629531**. This is a **39.4832%** reduction. It wins all four repeats and 14 of 20 folds, but only three of eight alloy systems. Those three account for the pooled gain.

## What is predicted

The response is the archived decimal $y=\log_{10}(R_c/(1\thinspace\mathrm{K/ps}))$, not a newly interpolated rate. In the simulations, the threshold corresponds to 50% amorphization under the specified quench protocol [1]. Lower rates indicate better glass formation. The score uses 58 distinct binary compositions with minority fraction in $(0,0.10]$, each predicted four times. The four predictions for one composition are not independent measurements.

The comparison uses the same test memberships as `MAGPIE/KernelRidge_RepeatedKFold_NoPreprocessor_NoSelect_07_08_16_39_12` in the frozen archive [1]. Each fit excludes **all** test rows from the 78-row pool before restricting scoring to eligible binaries. Pure endpoints and Pd–Si can enter calibration, never the score. This is not the paper's all-row cross-validation metric. The recipe uses simulated properties in addition to elemental features; the comparator uses MAGPIE. The gain cannot be attributed to the regression algorithm alone.

## Physical model

Let $I,H,V,C,E,G,W$ denote fold-scaled `ico_tlow`, `enthalpy_difference`, `variance`, `minority_fraction`, `Electronegativity_difference`, `tg` and `AtomicWeight_composition_average`. The model separates a structural and energetic response from a composition-dependent correction:

$$
\hat y = a + b_I I + b_H H + b_V V + b_{VH}VH
       + C(b_C + b_{CE}E + b_{CG}G + b_{CW}W).
$$

- **Local structure.** $I$ is the fraction of icosahedral-like environments at 100 K. Its negative fitted coefficient is consistent with local order that competes with periodic packing. $V$ measures the unevenness of Voronoi cluster populations; the source uses the maximum variance over the number of included cluster types [1]. It is not uncertainty in the prediction.
- **Competition with crystallization.** $H$ is the archived signed enthalpy descriptor comparing a quenched amorphous state with candidate bcc, hcp and fcc solid solutions [1]. It is neither a measured free-energy barrier nor a heat of mixing. The $VH$ term lets the conditional slope $b_H+b_{VH}V$ change with the distribution of local environments. Its sign need not be constant across the data.
- **Dilute response.** $CE$ allows chemical contrast to matter in proportion to solute content. $CG$ lets that correction vary with the simulated glass-transition scale. $CW$ distinguishes host-rich sides through the composition-weighted mass, even when elemental contrast is symmetric. Mass can proxy for host identity here; the fit does not establish an isotope effect. Because these descriptors themselves vary with composition, the parenthesis is not a total derivative. All calibration sets contain endpoints, so $C=0$ there.
- **Alternatives.** Inoue's size and mixing criteria for multicomponent glasses [2] motivate testing radius contrast and chemistry, not imposing a threshold on these binaries. Covalent-radius contrast is not a fractional metallic-radius mismatch. Neither it nor reduced transition temperature, packing density or diffusivity was required in the selected basis. The two leading simulation features in the source's LASSO analysis were crystallization enthalpy and low-temperature icosahedral-like fraction [1].

Coefficients below summarize 20 separate fits in scaled units, not a set of weights used for prediction. Seven of eight slopes retain their sign. Ranges measure fold sensitivity, not confidence intervals.

| Term | Minimum | Median | Maximum |
|:--|--:|--:|--:|
| $I$ | −1.070 | −0.986 | −0.782 |
| $H$ | −2.217 | −1.765 | −1.067 |
| $V$ | −0.015 | 0.164 | 0.408 |
| $C$ | 0.395 | 0.529 | 0.618 |
| $CE$ | −0.973 | −0.682 | −0.461 |
| $CG$ | −0.480 | −0.281 | −0.089 |
| $VH$ | 1.517 | 2.105 | 2.586 |
| $CW$ | −1.079 | −0.913 | −0.647 |

## Selection and validation

The exploratory study followed three questions: which structural and energetic descriptors give a useful reference level, which contrasts change the dilute slope, and does coupling local order to energetics help? `diagnostics.py` records 127 candidate entries representing 126 distinct bases, including ablations and alternative interactions. It compares ridge powers −6, −5, −4, −3 and nearest-neighbor counts 1, 2, 3. This is a restricted comparison, not an optimum over all legal recipes. The exploratory calculations use float64, with a $10^{-14}$ distance tolerance for neighbor ties. Only the submitted ridge fit and archived comparator enter the exact verification.

| Illustrative basis | Setting | Replay MSE | Leave-system-out MSE |
|:--|--:|--:|--:|
| Reduced transition temperature, $I,H$, diffusion, $C$ | ridge −3 | 0.089659 | 0.128582 |
| $G$, liquidus, $I,H,C$, concentration × radius contrast, $CE$ | ridge −3 | 0.062405 | 0.112206 |
| $I,H,V,C,CE,CG$ | ridge −4 | 0.038625 | 0.076469 |
| Same six plus $VH$ | ridge −4 | 0.034142 | 0.063347 |
| Same seven plus $C$ × reduced transition temperature | ridge −3 | 0.033300 | 0.056469 |
| Same seven plus $CW$ | ridge −4 | **0.030188** | 0.060517 |
| $I,H,V$, liquidus, $C,CE$, concentration × mean atomic volume | best replay neighbors, 2 | 0.051622 | — |

The submitted recipe minimizes replay MSE in this comparison and also minimizes an illustrative 80:20 blend of replay and leave-system-out MSE. It does **not** minimize transfer error. The same eight terms give replay MSEs 0.030831, 0.030750, 0.030188 and 0.031185 in ascending order of ridge power. The gain does not depend on a narrow penalty choice.

### Nested selection audit

For each outer fold, use only its 62 or 63 calibration rows for the inner splits. For composition validation, hold out each of the other four folds of that repeat in turn. For system validation, remove every available row of one named pair, including its endpoints and both host directions. Skip empty validation groups. Score only eligible compositions, weighting rows equally. Recompute scaling and fits inside each split. Choose the minimum inner MSE (or the stated blend), refit on the full outer calibration set and evaluate once on the outer scored rows. The table pools these outer squared errors over 232 predictions.

| Inner criterion | All bases and both families | Eight terms, tune penalty only | Neighbors only, tune basis and count |
|:--|--:|--:|--:|
| Composition | 0.043575 | 0.031425 | 0.067619 |
| System | 0.039637 | 0.032053 | 0.075418 |
| 80% composition, 20% system | 0.039995 | 0.031810 | 0.063484 |

The mixed selector chose the submitted basis in 8 of 20 folds, four times at the submitted power, three at −3 and once at −5. The system-only selector favored a different six-term basis in seven folds, six times at −3 and once at −6. The full search is less stable than tuning a single basis. Candidate development used this same public archive, including inspection of replay errors. Nesting repeats the numerical selection **conditional on that library**; it cannot undo adaptive design or supply an independent prospective test. The fixed-basis column is a sensitivity analysis, not an unbiased estimate of feature selection.

## Alloy breakdown

The first two MSE columns use the exact official memberships. The last column is a separate diagnostic: leave out one entire named pair from all 78 rows, refit the fixed recipe and score its eligible compositions once. Other pairs involving the same elements remain available. There is no archived comparator for that split.

| Pair | Replay predictions | Ridge | Archived | System held out |
|:--|--:|--:|--:|--:|
| Al–Ag | 40 | 0.03249195 | 0.02401938 | 0.15286247 |
| Al–La | 4 | 0.05334061 | 0.02399462 | 0.05434305 |
| Al–Zr | 32 | 0.05471891 | 0.04758868 | 0.05369544 |
| Cu–Mg | 16 | 0.01933100 | 0.17827676 | 0.01898618 |
| Cu–Ni | 48 | 0.00526769 | 0.00109586 | 0.00540932 |
| Cu–Zr | 32 | 0.01948672 | 0.06422174 | 0.05051905 |
| Mg–Y | 28 | 0.04462587 | 0.03151018 | 0.06470494 |
| Ni–Zr | 32 | 0.04075973 | 0.09846839 | 0.06244183 |
| Pooled | 232 | **0.03018794** | 0.04988358 | 0.06051740 |

Cu–Mg gives the largest reduction in summed squared error. Even excluding its 16 predictions from both scores without refitting gives 0.03099216 versus 0.04037297. Removing any single system from the score preserves the pooled win. This differs from removing it from training: system holdout roughly doubles the submitted model's pooled error, with particularly poor transfer to Al–Ag. Al–La has just one eligible composition. The evidence supports prediction within the archive, not uniform superiority, continuous composition optimization, or extrapolation to laboratory rates.

## Fold stability

Split IDs are zero-based as archived. Counts exclude unscored test rows. Repeat totals are weighted by these counts, not simple averages of five MSEs.

| Split | Count | Ridge | Archived |
|:--|--:|--:|--:|
| 0 | 15 | 0.01206048 | 0.02914897 |
| 1 | 16 | 0.02965788 | 0.02407862 |
| 2 | 8 | 0.06815357 | 0.09453654 |
| 3 | 10 | 0.04742998 | 0.01575807 |
| 4 | 9 | 0.02007521 | 0.07052892 |
| **Repeat 1** | **58** | **0.03199377** | **0.04088148** |
| 5 | 15 | 0.03339958 | 0.05121944 |
| 6 | 10 | 0.01806233 | 0.00540271 |
| 7 | 12 | 0.06326631 | 0.10367680 |
| 8 | 10 | 0.03228596 | 0.03604026 |
| 9 | 11 | 0.01100415 | 0.03885496 |
| **Repeat 2** | **58** | **0.03249514** | **0.04921116** |
| 10 | 11 | 0.04045575 | 0.05762563 |
| 11 | 12 | 0.02737236 | 0.07600469 |
| 12 | 13 | 0.03859893 | 0.03643989 |
| 13 | 11 | 0.02031818 | 0.01312995 |
| 14 | 11 | 0.01271058 | 0.12591644 |
| **Repeat 3** | **58** | **0.02825145** | **0.06119254** |
| 15 | 11 | 0.05886226 | 0.05868912 |
| 16 | 14 | 0.01266498 | 0.05012152 |
| 17 | 11 | 0.01110518 | 0.02258192 |
| 18 | 12 | 0.02131009 | 0.03280788 |
| 19 | 10 | 0.04219888 | 0.08090727 |
| **Repeat 4** | **58** | **0.02801140** | **0.04824914** |

## Exact verification

For each descriptor, subtract its calibration minimum and divide by its calibration range. A constant maps to zero everywhere. Do not clip test values. Take products only after scaling. With $X$ the calibration design including a leading column of ones and $n$ its row count, solve

```math
\left(X^\top X+n\cdot 10^{-4}\mathrm{diag}(0,1,1,1,1,1,1,1,1)\right)\beta=X^\top y.
```

The factor $n$ converts a mean-loss penalty to a sum-loss penalty. The matrix is positive definite: a zero quadratic form would require all penalized slopes to vanish and then the nonempty intercept column forces the intercept to vanish. Thus exact elimination has nonzero pivots. `verify.py` uses rational Gauss–Jordan elimination including the intercept; the official checker instead centers the regressors and response. Both compute the same reduced pooled fraction.

The archived predictions reproduce the `records.json` fraction exactly:

```text
289324757598512789035079527388717060239535980826361/5800000000000000000000000000000000000000000000000000
```

The new MSE is the sum of 232 rational squared residuals divided by 232. Its reduced numerator has 6,956 digits and its denominator 6,957. The SHA-256 of the ASCII `numerator/denominator` without a newline is `60a8b54219e12a56bf396d9bbbb9fb29ea6ef404b041b77ba01053c878e133da` in both implementations. `verify.py --exact` prints the full fractions, including the fold and system scores rounded here for readability. The strict comparison precedes conversion to floating point. Standard, optimized and doubly optimized runs with bytecode writing disabled give byte-identical reports.

The unmodified checker returns `valid: true`, `improves_record: true`, level A, milestone L3. See [the complete verdict](trace/checker_verdict.json).

## References

1. B. T. Afflerbach et al., “Molecular simulation-derived features for machine learning predictions of metal glass forming ability,” *Computational Materials Science* **199**, 110728 (2021). DOI: `10.1016/j.commatsci.2021.110728`. Sections 2–3 and Tables 1–2 define the simulation features and discuss their utility. Section 5 identifies the associated Figshare archive, DOI: `10.6084/m9.figshare.13202912.v1`. Numerical replay uses the supplied frozen extract, not a fresh reconstruction of the workbooks.
2. A. Inoue, “Stabilization of metallic supercooled liquid and bulk amorphous alloys,” *Acta Materialia* **48**, 279–306 (2000). DOI: `10.1016/S1359-6454(99)00300-6`.
