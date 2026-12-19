# YM-N27r — Independent interpretation review of the three-regulator trend

**REVIEW changes** of YM-N27 at d9b164ca4. The registered finite-regulator descriptive outcomes are accepted at the level of their model and reported statistical errors. The later-time pairing and the continuum extrapolation need qualification. This is a paper and printed-summary arithmetic review, without reopening raw streams or reproducing their Monte Carlo reduction.

## 1. Seal and registered outcomes

Sources opened directly at the reviewed commit: the registration (Sections 6–9 and addenda A–B), production/fixtures-and-stop.txt, production/trend.txt, production/crossover.txt, production/descriptive.txt, production/reduction-e-t2345.txt, and second/PI-RESOLUTIONS.md, all beneath ledger/evidence/YM-N27. I also checked the interpolation, pooling and trend modes of Rust/lattice-gauge/examples/dispersion_fit.rs.

Both fixture digests agree. The independent Grok reducer was frozen at d89eac14 before the streams were read, with the declared numerical agreement criterion. Addendum B records the desktop interruption before data examination and allows all completed bins. N27 commits seven input digests, with independent and producer summaries agreeing on the printed crossover and trend values. The present audit verifies the recorded manifest and arithmetic, and leaves raw-stream verification to the production readers.

The trend z values follow by independent-error quadrature: the reference-time crossing shifts by -0.071125 and -0.073256, with z=-4.6251 and -4.9751. The reference-time model costs at e versus G6 decrease by -0.0107274136 and -0.0136479915, giving z=-4.3904 and -4.2318. At e, the primary label is STRADDLES, including the actual failure of the above-line prediction. These are the registered outcomes; the trend sign has no unconditional relation to the true physical cost. The later N25 review withdrawing the M0 spectral lower-bound reading applies here too.

## 2. D5 needs a change of interpretation

The recorded estimate pairing of e at t*=4 against N25 at t*=2 is DOWN (z=-3.0216 and -3.4093). This confirms the sign without using reference-time interpolation. The further sentence claiming that time bias works against a decrease has no general proof for the measured estimators. Correlators are evaluated in a finite periodic trace with thermal transitions; the selected classes and fit/fallback times may change with t*, and MA contains estimated completion terms. Even if a fixed vacuum effective energy decreases with t, those facts do not prove monotonicity of the algorithm's complete model cost.

There is a direct control within the printed N27 result:

| e | t*=3 | t*=4 |
|---|---:|---:|
| M0 | 0.0297611868 | 0.0258741052 |
| MA | 0.0360935764 | 0.0302021872 |
| MB | 0.0426478957 | 0.0385532331 |

All three central estimates decrease between these times. The reported errors allow fluctuations, so this does not establish an opposite systematic bias either. Replace the word "conservative" by "later-time pairing" in the interpretation and preserve its registered DOWN label.

## 3. The three-point intercept is model-sensitive

A new arithmetic control fits the three reference-time costs to several simple families, using only the printed estimates. With a=a sqrt(sigma) in the notation of N27, take the nominal values a=(2.05/6,2.05/8,2.05/10). For each linear family use the reported errors as independent fixed standard deviations, minimizing sum_i ((v_i-b-m x_i)/s_i)^2. The inverse normal matrix gives the printed standard errors. The three-point quadratic in a² interpolates exactly; its intercept coefficients are (0.7232142857,-4.0634920635,4.3402777778), applied also to error propagation. There are no data-driven weights or changes to the registered model.

| Fit | M0 intercept | MA intercept | M0 chi² | MA chi² |
|---|---:|---:|---:|---:|
| linear a², all three | 0.022575 ± 0.002781 | 0.027872 ± 0.003600 | 0.00949 | 0.27372 |
| linear a², last two | 0.021962 ± 0.006882 | 0.023523 ± 0.009059 | 0 | 0 |
| linear a, all three | 0.011787 ± 0.004862 | 0.014679 ± 0.006302 | 0.03040 | 0.07150 |
| quadratic a², all three | 0.021437 ± 0.012011 | 0.019908 ± 0.015642 | 0 | 0 |

The first row reproduces registered D3 (including slopes 0.141957 ± 0.028111 and 0.170347 ± 0.036167). The alternate fits are descriptive sensitivity examples; they demonstrate the insufficiency of the three estimates for bounding the continuum intercept without a regulator-error model. In particular, the linear-in-a curve has a comparably small residual at all three points and a markedly lower intercept. No claim is made that this curve is the correct lattice-artifact expansion. The two-point crossover extrapolation also incurs a model assumption and the supplied scale uncertainties. The correct conclusion is a resolved downward trend in the registered estimated quantities at the available regulators, with a model-dependent extrapolation near the line.

## 4. Error and scope qualifications

The original unequal-group jackknife concern persists. For an elementary iid scalar mean with group sizes m_j and total M, Var(theta_(-j)) = sigma²/(M-m_j) and Cov(theta_(-j),theta_(-k)) = sigma² (M-m_j-m_k)/[(M-m_j)(M-m_k)] for j != k. Substitution into the ordinary equal-delete-group variance formula gives expected variance relative to sigma²/M of 1.02319 for d (eight groups each of 3 and 11 original bins) and 1.01506 for e (24 groups of 1 and 16 of 5). This illustrative control indicates no dramatic unequal-size effect for the elementary iid case; it gives no coverage guarantee for dependent streams or the nonlinear fit, where finite-block and between-stream dependence remain. The reported z values are standardized estimates under the specified error model.

The 0.0015 G3 witness bound inherited in the c reanalysis command is stale after its correction to 0.00081. The printed c models are far above either value, and G3 does not change the crossover interpolation. Future reports and commands should use the corrected bound.

**Verdict:** changes to the interpretation, not to the registered numerical result. Keep the DOWN, STRADDLES and D1–D7 numerical outputs, distinguish the later-time pairing from a proven conservative comparison, and explicitly label the extrapolated intercept and crossing as conditional on the fit and nominal scale. A finite-regulator exclusion using a vacuum spectral witness and valid simultaneous correlator bounds is a separate route (YM-N28).
