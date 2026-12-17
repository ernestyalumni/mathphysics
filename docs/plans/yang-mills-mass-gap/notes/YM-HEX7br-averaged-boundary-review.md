# YM-HEX7br. Cross-family review of the Hexagon exterior estimate

## Result

- **Accept** the HEX7 projection identity, adjoint interpretation of (X),
  and unequal charges in the split. The geometry and law needed for the
  R552 stationary two-cut input remain separate.
- **Accept** averaged (X) in place of per-cube (X) in the proof of
  Hexagon v7 Theorem 114. Both (F) and the required almost-orthogonality
  bound remain in force.
- **Accept with changes** the equivalent forms and finite-volume
  minorization of HEX7b. The Gram inequality for projected test vectors
  is squared. The lift in the coarse Markov chain is the conditional
  Wilson law. A Haar lift applies to its Haar-refinement control.
- New paper bounds: the finite-volume minorization loses an exponential
  in boundary area. An independent-cell reveal model has a uniform
  boundary-to-volume averaged estimate for all square-integrable coarse
  tests.

## Labels

Cross-family paper review of HEX7 at `5d2eab7a` and HEX7b at
`d470adff`, both in this branch's ancestry. The independent finite
calculations and new conditional bounds below await separate review under
the program standard. No four-dimensional cutoff-uniform Wilson estimate
or measurement is supplied.

## Evidence

### 1. Norm and law in HEX7 and HEX7b

Source: Hexagon Math 2610.00341v7, TeX at the hash in HEX7, Prop. 109
(lines 8664–8708), Thm. 114 (8955–9018), and Thm. 119 (9308–9367).
Use \(P_{\mathcal G}\) for conditional expectation onto the coarse
exterior record, \(P_{\mathcal F}\) onto the fine exterior, and
\(P_{\mathcal S}\) onto all coarse data. Because
\(\mathcal G\subset\mathcal F\cap\mathcal S\), \(P_{\mathcal F}\)
maps \(L^2(\mathcal S)\ominus L^2(\mathcal G)\) to
\(L^2(\mathcal F)\ominus L^2(\mathcal G)\), with adjoint the
restriction of \(P_{\mathcal S}\) in the other direction.
All three projections commute with gauge transformations for the
gauge-invariant law and the stated gauge-stable records. The adjoint
norm equality also holds when both spaces are restricted to invariant
functions. A bound on one of these norms still needs the law, cut and
record identifications to become either of the R552 two-cut hypotheses.

Take \(\mathcal H=\mathcal F\vee\mathcal S\). Then
\[
 P_\mathcal F f-P_\mathcal G f
 =P_\mathcal F(P_\mathcal H-P_\mathcal S)f
  +(P_\mathcal F-P_\mathcal G)P_\mathcal S f .
\]
This follows from \(P_\mathcal FP_\mathcal H=P_\mathcal F\) and
\(P_\mathcal GP_\mathcal S=P_\mathcal G\). The first norm is bounded
by \(\|(P_\mathcal H-P_\mathcal S)f\|_2\). For the second use the
coarse exterior norm. The R546 quantity is bounded first in \(L^1\)
against the local coarse predictor \(F_R\). On the same records, if
\(\|P_\mathcal H f-F_R\|_1\le\varepsilon\) for a bounded \(f\), then
\(F_R\in L^2(\mathcal S)\), \(\|F_R\|_\infty\le\|f\|_\infty\), and
\[
 \|P_\mathcal H f-P_\mathcal S f\|_2^2
 \le\|P_\mathcal H f-F_R\|_2^2
 \le 2\|f\|_\infty\varepsilon .
\]
The first inequality is Pythagoras. An operator-norm bound still
requires relative control of all residuals in its stated class.

For the unrestricted norm, conditioning on \(w\), the value of the
coarse exterior record, gives the essential supremum of fiberwise
maximal correlations. The inequality in one direction is conditional
Cauchy–Schwarz. For the reverse, choose a countable dense family of
bounded functions on the coarse coordinate space. Center every function
at its conditional mean. If the fiber norm exceeds a threshold on a
set of positive measure, at least one rational combination from that
family has ratio above the threshold on a positive-measure subset.
Multiplying by the indicator of that subset gives an admissible
global input with at least that ratio. This argument shows why
the essential supremum and centering are needed. The unrestricted
fiberwise statistic does not by itself compute the gauge-restricted
operator norm.

The compressed chain lifts a coarse field by the conditional **Wilson**
law \(\nu_V^\varphi\) of v7 Lemma 116 (lines 9127–9137),
resamples the fine cube at its genuine conditional law and applies \(c\).
It is \(A^*A\) for \(A=P_{\mathcal F}\) on the centered coarse
subspace and has norm \(\rho^2\). In the formula in HEX7b E1(c),
replace \(\nu_V\) by \(\nu_V^\varphi\) in the paper's notation. If the
unadorned symbol is intended as a new shorthand for the Wilson law,
state it explicitly. Finite support gives the second singular value
of the normalized joint matrix after dropping zero-marginal rows
and columns, with value zero if one centered space vanishes.

For trial Gram matrices in E1(e), use their positive quotients.
The quoted general singular-value lower bound for \(\rho\) is
correct. For \(k_i=P_{\mathcal F}g_i\) one has \(B=C\), and it is the
**square** of this lower bound that equals the largest generalized
eigenvalue of \((C,A)\). In particular that eigenvalue bounds
\(\rho^2\) from below. Example: the joint law on signs
\((x,y)\) with probability \((1+rxy)/4\) for \(0<r<1\) has \(\rho=r\).
The trial \(g=x,\ k=ry\) gives \(A=1,\ B=C=r^2\). The normalized
cross singular value is \(r\) and the generalized eigenvalue is
\(r^2\).

### 2. What averaged (X) buys

For one fine test \(f\) in Thm. 114, let \(F\circ c=P_\mathcal S f\),
\(k=f-F\circ c\), \(g_x=F-P_{T(x)}F\),
\(u_x=P_{\mathcal F_x}(g_x\circ c)\), and
\(w_x=(I-P_\mathcal S)u_x\). Write
\(B=n'^{-4}\sum_x\|g_x\|^2\). If for every coarse \(F\)
\[
 \sum_x\|u_x\|^2\le\bar\rho^{\,2}\sum_x\|g_x\|^2 ,
\]
the coarse quadratic contribution in the summed projection expansion
is at least \((1-\bar\rho^2)B\). The mixed term is at most
\(2\eta\sqrt{\Phi(f)B}\), where
\(\eta=\bar\rho\sqrt{R C_F}/n'^2\), by Cauchy–Schwarz, (F), and
(D) on the simultaneous family generated by this \(F\).
This verifies exactly both places where the printed proof used (X),
at lines 8995–9008. In fact (D) is needed only for this simultaneous
family. Equivalently for coarse-only tests the averaged inequality
is the lower side of Thm. 119(ii) by Prop. 109(ii).

The original split proof and the unequal-charge variant both follow.
For the latter and \(0<\theta<1\), its positive coefficients are
\(1-\theta\) on \(\Phi\) and \(1-\bar\rho^2-\eta^2/\theta\)
on \(B\). Existence of such a \(\theta\) follows exactly when
\(\bar\rho^2+\eta^2<1\) for this quadratic estimate. Keep separate
what is needed for (F) and (D). Even for the averaged term,
ratios calculated for one plaquette or the total action provide
**lower** bounds on the supremum over \(F\). They cannot be read
as an upper bound on \(\bar\rho^2\).

### 3. Finite Wilson minorization with a boundary cost

Take the fundamental SU(2) convention with Wilson weight
\(\exp(\beta_W\sum_p\tau(U_p))\), \(|\tau|\le1\), and the straight
disjoint-path block map of v7. Work on a periodic fine torus of side
at least \(2n'+4\) with nearest-neighbor plaquettes, cube on link base
points, and product probability Haar on its \(n'^d\) sites' links.
Write \(e,e'\) for two fine exteriors, \(A\) for the number of
coarse paths having links both inside and outside the cube, and
\(N_\times\) for the number of mixed inside–outside plaquettes.

Choose a single inside anchor on each of the \(A\) paths. For fixed
all other inside links, change its anchor so the coarse path product
with exterior \(e'\) equals its former value with exterior \(e\).
An ordered product along a path is \(L g R\) in its anchor \(g\).
Thus this change is a left and right multiplication of \(g\) by
fixed elements once the other links are fixed. Distinct paths are
link-disjoint so these changes give an invertible transformation
preserving product Haar. Paths entirely inside are unchanged.
The transformed inside-to-coarse map agrees on every touched
coarse link. A plaquette wholly exterior is absent from the
conditional law; the matched interior weights differ only in the
\(N_\times\) mixed plaquettes and at most \(2(d-1)A\) other plaquettes
incident with the changed anchors. The difference of conditional
actions is bounded in absolute value by
\[
 \Delta=2\beta_W\,[N_\times+2(d-1)A].
\]
Include the normalization by comparing the two full integrals
under the same change of variables. Each conditional law \(p_e\)
of the touched coarse variables given a fine exterior dominates
\(e^{-2\Delta}p_{e'}\) for every other exterior.
The coarser record \(w\) is measurable in \(e\), so averaging
\(p_{e'}\) conditionally on \(w\) gives
\(p_e\ge e^{-2\Delta}p_w\) almost everywhere, where \(p_w\) is the
true coarse conditional law. This explicitly pays the upper-density
step of E5, and uses no comparison to a global Haar density.

For any square-integrable coarse mark, the infimum over constant
centers shows \(\operatorname{Var}_{p_e}(g)\ge
e^{-2\Delta}\operatorname{Var}_{p_w}(g)\).
Averaging and subtracting from the variance identity proves
\[
 \rho^2\le 1-\exp\{-4\beta_W[N_\times+2(d-1)A]\}.
\]
The corresponding bound on the coarse Markov kernel follows by
lifting and averaging the same minorization. Each cut path crosses
one of the \(2d n'^{d-1}\) oriented boundary adjacencies of base
points, and two distinct straight cut paths cannot share that
adjacency. In each plaquette orientation, a mixed plaquette either
has its base inside and a forward base outside, or has its base
outside and a forward base inside. The four contributing face
strips have at most \(4n'^{d-1}\) sites in total. Hence
\(A\le 2d n'^{d-1}\), \(N_\times\le4\binom d2 n'^{d-1}\).
In four dimensions this gives the bound \(1-e^{-288\beta_W n'^3}\).
At \(\beta_W=0\) the minorization constant is one, as it must be.
This strengthens the finite-torus volume estimate in E5 while
still allowing \(\rho\) close to one at large coupling or cube size.

### 4. Independent controls and the next test

**Rare exterior lower control.** In the product formula of HEX7b E2,
condition on odd total sign \(z=-1\) in a fixed region \(R\), then send
\(\tau\uparrow1\). Exactly one negative fine plaquette remains at
leading order, uniformly among the \(4|R|\) plaquettes. This follows
by counting independent sign configurations of each odd size.
The coarse variable identifies its coarse cell, and the fine
exterior identifies the cell only if that plaquette was unresampled.
In the stated \((1,0)\) class for side two there are two cells with
three unresampled plaquettes each. The bounded contrast of their
coarse signs is conditionally centered by symmetry. In the one-flip
limit its conditional mean is zero on the no-reveal event and
equals the contrast when either of the two cells is revealed.
The ratio of explained variance for this contrast tends to \(3/4\).
This proves \(\liminf\rho_{\rm inv}^2\ge3/4\) within that control,
conditional on the E2 reduction of the gauge law to this formula.
It neither proves a limit for the full spectrum nor uses a table
of fitted singular values.

**Uniform averaged estimate in an independent-cell reveal model.**
As a benchmark for the averaging argument, let the coarse variables
\(X_P\) be independent in all cells. Assume for each translated
cube \(x\) the exterior is a product of independent observations
across cells, jointly with the \(X_P\)'s. It contains \(X_P\) for
\(P\notin T_x\) and gives no information about \(X_P\) for
\(P\in I_x\subset T_x\). Between those two sets it may reveal
arbitrary information from the individual cell. The coarse exterior
is the record of \(X_P\) with \(P\notin T_x\).

Expand \(F\) into its orthogonal product components \(F_S\),
mean zero separately in the represented coordinates \(P\in S\).
The residual for cube \(x\) keeps exactly \(S\) meeting \(T_x\).
The exterior projection is zero if \(S\) meets \(I_x\). Otherwise
its norm is at most \(\|F_S\|\). This follows by applying the
cell projections to tensor products and passing to the closed
mean-zero product spaces. Distinct projected components stay
orthogonal by independence and their cellwise zero means.
Consequently the squared averaged ratio on *all* \(F\) is bounded by
\[
 \sup_{S\ne\varnothing}
 \frac{\#\{x:S\cap T_x\ne\varnothing,\ S\cap I_x=\varnothing\}}
      {\#\{x:S\cap T_x\ne\varnothing\}} .
\]
Suppose that for each cell the translations \(x\) meeting \(I_x\)
and \(T_x\) make inner and outer boxes of widths \(s_-\) and \(s_+\)
respectively, shifted by its cell anchor and fixed common offsets.
Their union over \(S\) is a Minkowski sum of the anchor set with
each box. Enlarging a one-dimensional interval sum from width
\(s_-\) to \(s_+\) increases cardinality by a factor at most
\(s_+/s_-\): each component initially contains at least \(s_-\)
points and gains at most \(s_+-s_-\). The same proof applies to
a cyclic fiber, with a whole fiber unchanged. Enlarge one
coordinate at a time to get a factor at most \((s_+/s_-)^d\).
Hence \(\bar\rho^2\le1-(s_-/s_+)^d\) in this abstract model.
For width-\(b\) cells with an \(n'\)-site cube mask the widths
are \(n'\mp(b-1)\), giving an \(O(b/n')\) upper bound.

This last control uses exact independence of the cell records and
a completely hidden region defined by those records. In an
interacting Wilson law the corresponding decomposition is not
orthogonal. In a gauge model the fine *link* exterior can disclose
collections of plaquettes through surrounding loops. Even
abelian periodic gauge fields have a global constraint missing
from this benchmark. The calculation establishes the combinatorial
part of the desired boundary-to-volume mechanism, and isolates
the missing covariance and record comparison.

## Not done / not checked

No replay of the 19 recorded computations, no new experiments,
and no verification of the strong-coupling constants or
monotonicity claims in the control table. The minorization and the
averaging mechanism give no cutoff-uniform interacting estimate.
In particular no theorem of v7 has been used to identify the
stationary two-cut law. That is a separate assigned packet.

## Resume here

Keep the averaged target, with its quantifier over every coarse
test. As a finite discriminator, look for slow modes correlated
with coarse variables that are fully hidden in the product
control. If the exact gauge records produce such a mode, the
geometry argument must pay for it rather than dropping it.
A proof needs a replacement for the independent product
decomposition and a separate joint bound for the exterior
fluctuations of different cubes.
