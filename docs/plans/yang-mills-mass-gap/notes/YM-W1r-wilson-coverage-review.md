# YM-W1r. Review of the Wilson hypotheses and their coverage

**Accept with scope changes** W1 at `d62f0c90`. This is a correct
formulation of the problem, with the updated strong-coupling
coverage from W2 and the restrictions on invariant and averaged
tests described below.

## 1. Source and the conditional spaces

Read Hexagon 2610.00341v7 main.tex 8940–8965 (the exterior
and Thm. 114 hypotheses), 9308–9323 (Thm. 119), 9397–9489
(Thm. 120), 9497–9511 (SU(2) normalization), and 9640–9671
(the source's coverage statement).

The larger-cube fine exterior joined with the inner coarse
exterior is a subalgebra of the fine exterior of the inner
cube. The inner coarse links' complement uses only fine paths
outside that inner cube. Thus orthogonal projection monotonicity
gives (S_c) with any bound for (X) on the inner cube, and (S)
is weaker still. Theorem 119(i), which applies to every
centered coarse \(L^2\) function, gives
\(q=(9\beta_W/2)/(1-9\beta_W/2)\) for \(\beta_W<2/9\).
The quoted \(q\) is strictly below one precisely when
\(\beta_W<1/9\).

The essential-supremum interpretation over \(w\) is an exact
norm identity for the unrestricted centered spaces. For the
gauge-invariant subspace used in (S) and (X), it is a sufficient
upper bound; equality requires a justification of admissible
invariant localized tests. An unrestricted conditional
estimate uniform in \(w\) is a valid way of proving the
required estimate. A bound on the averages for one mark
does not provide that uniform estimate.

The coherent family in averaged (X) is smaller than an
independent direct sum of all conditional residual spaces.
A large per-cube constant or a rare exterior need not refute
the *averaged* inequality without constructing a common
coarse \(F\) whose summed quotient is large. This distinction
also qualifies the discussion of rare exteriors in E3.

## 2. The layer loss and the coverage

For \(P=P_T\le P''=P_{T''}\), Pythagoras gives
\[
 \|(P''-P)F\|^2=\|(I-P)F\|^2-\|(I-P'')F\|^2 .
\]
Summing and translating the inner cube positions proves the
equality relating (L) to the quantities \(n'^4\Sigma_{n'}\)
and \(n''^4\Sigma_{n''}\). The increasing-size monotonicity
comes from this same nesting. The source's comparison
of \(\Sigma_{n'}\) to \(\mathcal E^c_n\) is a different
comparison of sets, so should not be called the literal
reverse of (L).

The source provides the fibre bound (F) and the almost
orthogonality bound (D) under \(\xi=9\beta_W/2<1\), with
the additional \(\alpha_{n'}<1\) for (F). Its proof of
(D) uses the summable boundary separation estimates
independently of the final split threshold. The quoted
\(\beta=0\) result for (L) follows from the product-cell
argument because at Haar the straight disjoint path products
are independent Haar variables. The new W2 proof
(`82ce3a00`, cross-review `9ae3e7da1`) extends (L) and screening
to the strong-coupling interval; the coverage table in
W1 is historical and must be updated for current use.

Read R129 on master, R428c D at `a068e134` and D2 at `01b85110`
and the finite D audit `97495915b`. Their stated \(\kappa\)
endpoints concern a full time transfer on fixed boxes
\(2\times4^3,4^4\) including all spins and sectors.
None of the cited proofs supplies an inequality on the
coherent exterior projections or on the conditional
correlation for each exterior. This verifies the claimed
absence of a provided implication; it is not an assertion
that these estimates could never be used to establish a
new Wilson-specific implication.

## 3. Observable distinction in the proposed check

The identity for two independent conditional replicas is
\(\frac12\mathbb E(g_a-g_b)^2=\mathbb E\operatorname{Var}(g\mid
\mathcal A)\). A comparison on a single trace \(g\) estimates
a lower bound for the associated worst-case squared norm
(if the denominator is nonzero). It can refute a proposed
numerical upper bound only when the quotient itself exceeds
that bound with its error budget.

For example the two quotients \(10^{-4}\) without a collar
and \(8\times10^{-5}\) with a collar have ratio \(0.8\).
That fails the proposed relative decay test, but is
consistent with an absolute conditional norm squared below
\(0.03\). Thus a collar ratio above 0.6 can contradict
a *relative one-mark decay prediction*, and does not by
itself contradict a stated small absolute screening
constant. This is an independent scope control for the
unrun design. The actual Wilson experiment requires its
constrained conditional sampler.

No computations or new measurements were run. All claims
about calm-background asymptotics and large-field estimates
remain open.
