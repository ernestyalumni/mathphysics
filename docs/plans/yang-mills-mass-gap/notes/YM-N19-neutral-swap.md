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
