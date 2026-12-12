# A direct neutral-observable upper witness for finite Wilson purity

**Conditional paper identity and statistical design.** On one periodic Wilson box of even short period \(n\), use the actual opposite-slice law \(p(x,y)=A(x,y)^2/Z_n\), where \(A=T^{n/2}\) is its positive half-period kernel. Use two independent copies, and call their law \(P_2\). Let \(S\) swap only the \(y\) boundaries of the two copies and put \(Q_2=S_\#P_2\). The classical affinity is exactly the full transfer purity,
\[
 \int\sqrt{dP_2\,dQ_2}=
 Z_n^{-2}\int A(x,y)A(x',y')A(x,y')A(x',y)=Z_{2n}/Z_n^2.
\]
This is the opposite-slice, replica-swap identity of R13. It concerns the full trace. Center-neutral measurements used below do not select a single electric-flux sector.

Let \(H(x,y)\in[0,1]\) be any frozen measurable score of these two boundaries. On one pair of replicas put
\[
 D=\tfrac12[H(x,y)+H(x',y')-H(x,y')-H(x',y)].
\]
Thus \(D\circ S=-D\). For any fixed \(\lambda\), arithmetic-geometric mean applied pointwise to \(e^{-\lambda D}dP_2\) and \(e^{\lambda D}dQ_2\), followed by the swap, gives
\[
        e^{-\kappa} \le \mathbb E_{P_2}\exp(-\lambda D).             \tag{1}
\]
More generally a positive test weight \(w\) satisfying \(w\circ S=1/w\) works in place of \(e^{-\lambda D}\). The infimum over positive weights measurable in the finite score \(D\) equals \(\sum_d\sqrt{\Pr(D=d)\Pr(D=-d)}\): apply arithmetic-geometric mean to each pair of bins and choose reciprocal square-root probability ratios. Endpoints with zero probability are handled by limits.

YM-R49 and R65 compare fine and coarse purity by Cauchy–Schwarz on finite bins. Formula (1) permits a test on the entire quadruple which need not factor into a partition of each boundary. Here it uses the original N18 event on center-neutral spatial plaquette features. N18 tested a sufficient *reconstruction method*. The new target is a statistically significant *lower* bound on \(\kappa\) itself: an upper confidence limit for the expectation in (1) below \(e^{-d}\) is evidence against \(\kappa\le d\) on that regulator. Failure to cross the line gives no upper bound on \(\kappa\). Neither outcome decides the seed on every sufficiently late regulator of the physical filter.

**Time-origin rule.** The swap identity applies to four boundaries at one time origin. Compute \(e^{-\lambda D}\) separately for each origin, then average over origins within the same pair of configurations. Exponentiating the average over time origins does not follow from (1). The two replicas must be independent runs; time origins from the same pair count together for uncertainty. The thermal and fixed-box qualifications remain those of N18.

## Registered outcome on the three native boxes

All 268 streams are accounted for in the three sealed manifests. The registered pilot, null, and hot/cold and precision checks passed on each geometry. The two-sided intervals use the registered multiplier of 3.8 and depend on the equilibration and error assumptions. Here \(W\) is the positive weight in (1). An upper bound on its expectation gives a lower bound on \(\kappa\).

| Short side | Bare coupling | \(W\), mean | Interval for \(\mathbb E W\) | Primary \(1/45\) | Nested \(1/80\) |
|---:|---:|---:|---:|---|---|
| 4 | 2.3000 | 0.9784296609 | [0.9770278375, 0.9798314843] | Inconclusive | Excludes |
| 6 | 2.3898 | 0.9981256085 | [0.9974178771, 0.9988333398] | Witness above | Witness above |
| 8 | 2.4734 | 1.0010620503 | [1.0004447918, 1.0016793088] | Witness above | Witness above |

The lower cost estimates are 0.0203746769, 0.0011673413 and zero, respectively. The primary exclusion predicted at side four did not occur. Its nested secondary result is descriptive for that specific box. At sides six and eight this statistic leaves the true purity cost undetermined. The side-eight weight can exceed one because (1) is a one-sided bound. The archived author outputs give the separate error estimates and diagnostics.

Independent Rust implementations by Kimi and Claude reproduce all six classifications. The Kimi implementation was written blind to all three cells. Claude disclosed seeing the side-four interval before freezing its reducer. Its side-six and side-eight results were blinded. The numerical operator for the Kimi code had access to the author results and ran the frozen source unchanged.
