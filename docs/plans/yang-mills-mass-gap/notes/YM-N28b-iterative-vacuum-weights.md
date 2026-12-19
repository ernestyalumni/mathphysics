# YM-N28b — Iterative excited-weight control from a conditional vacuum witness

## Result (proposed paper extension)

Under the conditional seed hypothesis of YM-N28 (647c7b906), lower estimates
of individually counted excitation weights tighten the upper bound on every
other excitation. This reduces the absolute nuisance allowance for every
measured correlator and permits further applications of the same N28
inequality. The procedure uses the same simultaneously valid interval event.
The iterative comparison is exact for rational intervals. Its numerical
application is conditional on equilibrium and the empirical uncertainty
envelopes as in N28.

## 1. A common upper bound from the lower weights

Fix the finite spatial torus and put \(x_i=\exp(-nE_i)\) for the excited
spectrum, repeated according to multiplicity. Write \(g=\sum_i x_i\).
Under the candidate seed \(\kappa_n\le d\), N28 proves \(g<g_*\) for the
registered rational \(g_*\).

Let \(y_i\le x_i\) be finitely many nonnegative certified lower weights,
with zero for every remaining excitation. The assignments can be fixed
throughout the procedure. In every disjoint momentum/flux/irrep sector
counted in N28 choose its maximum excited weight (or zero if it is empty).
Every candidate observable for that sector can only certify a smaller
weight. For the rest scalar the maximum excludes the vacuum. Symmetry
equates the chosen weights in the equivalent sectors, and a rest E
excitation supplies two independent states of the same energy. Therefore
taking a maximum of different candidate weights or weights obtained at
different iterations in a class preserves one actual state per counted
sector, with the original multiplicities. No distinct-state count is
added by another iteration.

Set \(S=\sum_i y_i\) and \(m=\max_i y_i\), with \(m=0\) for an empty list.
If \(S\ge g_*\), the strict bound on \(g\) is contradicted. Otherwise the
positive rational number
\[
 q=g_*-S+m
\]
satisfies \(x_i<q\) for each actual excitation. Indeed,
\(\sum_{j\ne i}x_j\ge S-y_i\), so \(x_i=g-\sum_{j\ne i}x_j
<g_*-S+y_i\le q\). The same inequality applies to an excitation outside
the counted classes by setting its \(y_i=0\). Also \(q\le g_*\).
If there are no positive lower estimates, the initial bound is
\(q=g_*\).

## 2. Improved nuisance allowance

Continue with the normalizations and trace decomposition of N28 at
\(T=4n\). For \(r=t/n\), at all selected \(t\) we have \(0\le r\le 2\).
The thermal trace weight satisfies
\[
 g(T)=\sum_i x_i^4\le q^3 g_*=:H.
\]
Let \(O\) be a bounded multiplication observable with norm at most \(M\).
The excited-to-excited term, before division by \(1+g(T)\), obeys
\[
 R_t
 \le\sum_i x_i^{4-r}\sum_j x_j^r |O_{ij}|^2
 \le M^2 q^r\sum_i x_i^{4-r}
 \le M^2 q^3 g_* = M^2 H .
\]
Here both sums are over the excited states. Use \(x_j\le q\), the row
norm bound, and \(4-r\ge1\) in that order. The terms are nonnegative
and the argument passes to a countable physical spectrum by monotone
convergence. The adjoint average of a complex observable satisfies the
same estimate.

For a nontrivial symmetry sector the vacuum-to-vacuum term vanishes
and the nuisance allowance is \(M^2 H\). For the mean-subtracted rest
scalar \(O'=O-m_T I\), use the same estimate with norm at most \(2M\).
The exact thermal mean obeys
\(|m_T-m_0|\le 2M g(T)/(1+g(T))\le2MH\).
This bounds the vacuum term by \(4M^2 H^2\). The combined allowance is
\(4M^2(H+H^2)\).

At \(q=g_*\) these allowances are exactly the registered N28 allowances.
All later allowances are no larger, and they depend on exact nonnegative
rational weights. No fractional power is needed in the inference itself.

## 3. Iteration and stopping

Initialize all class weights to zero and set \(q=g_*\). In one stage
compute the nuisance allowances in section 2 from this common \(q\).
Use the same N28 candidate directions, correlation intervals, times,
grid inversion and multiplicities. For each class retain the largest of
its previous grid value and every current eligible grid value. Form the
updated list of weights \(y_i\) and compare against \(g_*\) and the
rational purity threshold of N28. A successful comparison is a
contradiction under the seed and the interval event.

If neither comparison succeeds, update the common \(q\) from section 1.
The updated \(q\) cannot increase. Indeed \(S-m\), the sum of all
coordinates except a largest one, is the minimum of the sums with any
one coordinate removed and is nondecreasing as the coordinates increase.
The absolute allowance \(H\) therefore cannot increase. The weight list
remains coordinatewise certified by induction. If the updated \(q\) is
unchanged, the next deterministic stage would test identical ratios and
produce identical retained weights, so the procedure may stop. A fixed
finite cap also preserves validity. If an interval incompatibility occurs
at the primary envelope, apply the N28 unresolved gate.

This tightening does not require new measurements. The same simultaneous
event on all raw-sample means supports every iteration because every
lower-weight inference on that event is deterministic. No new assertion
about the coverage of that event is made. The finite-box claim is
conditional seed exclusion only. Failure to exclude remains inconclusive.

## 4. A separate optional refinement

For an observable in a nontrivial translation or flux sector, its diagonal
matrix elements vanish in a basis of simultaneous symmetry and energy
eigenvectors. One can exploit the fact that the two excited indices in
each nonzero term are distinct. Under the same seed, \(x_j\le g_*-x_i\)
for \(i\ne j\). For \(0<r\le 2\) this yields
\[
 R_t\le M^2 g_*^4 \max_{0\le z\le1}
 z^{3-r}(1-z)^r
 = M^2g_*^4
 \left(1-\frac r3\right)^{3-r}\left(\frac r3\right)^r .
\]
The first inequality uses the row norm bound to sum over j, then
\(\sum_i x_i\le g_*\). The maximum follows by the derivative of the
logarithm on the open unit interval. This is an additional analytic
option valid when the stated selection rule applies. It is not used in
the N28b registration, which uses only the shared rational bound H.

## Status

The paper and the accompanying registration are to be frozen before
access to the absolute correlator amplitudes. Cross-family review of the
theorem and reader is required before reliance. This note depends on the
N28 deterministic theorem and does not change the N28 primary test.
