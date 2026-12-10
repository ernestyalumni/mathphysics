# Reduction specified before opening the H6 runs

**Source-claims.** This specification records the reading of the YM-N13 registration at `de51a6c` and the published YM-N09 method. It precedes inspection of run files, job lists, and the two YM-N13 reduction source files. The stage-1 headline was supplied with the packet.

For each of the plain and link-integrated measurements of the stack sum of plaquette traces divided by two, estimate
\[
 L=\log r_1=-\beta\int_{-1}^1\langle X\rangle_z\,dz
       \simeq-\beta\sum_j w_j\bar X_j .
\]
Use six Gauss–Legendre abscissas and affine weights on each of $[0,1/4]$ and $[1/4,1]$ and reflect both panels, retaining positive weights. Use the 24 nodes in increasing order. Symmetry removes the odd component algebraically. A zero even component is a testable null, stronger than that cancellation.

Each node has four independently seeded runs, two hot (0, 2) and two cold (1, 3), with 3,000 discarded updates, then 8,750 ordered means of 100 updates each. Check unique node–replica slots, job and header fields, the registered seeds $150000000+10000p+100j+r$, finite rows, indices and final completion marker before counting a label. Pool the 35,000 equal-exposure block means at a node. For each estimator separately, use the pooled sample variance divided by the number of blocks, multiplied by $\max(1,2\max_r\tau_{jr})$. Estimate integrated autocorrelation times in the individual ordered replica series. Across independent nodes use $s_L^2=\beta^2\sum_j w_j^2 s_j^2$. Report $r=\exp L$ and $1-r$ with first-order error $r s_L$.

The link-integrated result is primary. The registered interval is $1-r\pm1.96 r s_L$. An upper endpoint at or below 0.02222 satisfies the condition, a lower endpoint strictly above it violates the condition, and all other outcomes are undecided. Keep the unconstrained estimator for this reading. Reduce the hot/cold, replica 0–1/2–3 and early/late subsets separately and compare their log ratios in units of the quadrature sum of their errors. Report the twelve symmetric sums, their errors and the largest autocorrelation time. Stage 2 additionally requires three complete labels and the registered interval for $U$.

**Implementation choices.** The registration does not specify the lag covariance denominator, stopping/window convention, treatment of noisy negative correlations, or detailed split-error algorithm. The F6 audit gives a self-consistent window of six integrated times. The initial calculation will use lag-specific pair counts, stop at the first lag reaching six estimated times, and floor the error multiplier at one. The registration describes the even part without fixing whether to print its half-sum or its sum. The YM-N09 convention uses the sum on the positive half interval. For the half-run diagnostic the two samples are adjacent in each chain, so independence of the halves is an approximation. Independent batch and between-replica calculations will check the sensitivity of the uncertainty. The registration specifies a statistical error and gives examples of quadrature bias for assumed shapes. It supplies no uniform quadrature remainder for H6.
