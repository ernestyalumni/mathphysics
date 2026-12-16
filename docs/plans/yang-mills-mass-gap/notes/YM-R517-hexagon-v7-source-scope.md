# YM-R517. Hexagon v7 comparison for the Wilson fiber and effective action

## Result

Hexagon v7 contains the same straight-path reference lift as R507,
the induced-action Hessian identity used in R509, and the classical
action comparison in R516. Its straight-path coercivity also gives
R516's global energy-excess comparison at flat coarse data. For
small nonzero curvature, the actual constrained stationary minimizer
in R516 and the ordinary-law local predictor in R507 have different
hypotheses and conclusions from the cut-off-average chart in v7.
[v7, pp. 190–191](https://hexagonmath.org/pdf/2610.00341v7#page=190)
[v7, Proposition 144, p. 78](https://hexagonmath.org/pdf/2610.00341v7#page=78)
[v7, Proposition 525, p. 293](https://hexagonmath.org/pdf/2610.00341v7#page=293)

Section X bootstraps a cube inequality along the actual coarse laws.
Section XIII studies the relative and local error of an induced
Hessian and the normalization of its rough-field weights. The first
has a coarsest-scale result on a growing, finite range of tori for
each cutoff. The second gives a conditional induction at the trivial
background. The bounds in R507, R509, and R516 do not meet either
iteration's stated hypotheses.
[v7, Corollaries 102 and 166, pp. 57 and 87–89](https://hexagonmath.org/pdf/2610.00341v7#page=57)
[v7, Theorem 652, p. 356](https://hexagonmath.org/pdf/2610.00341v7#page=356)
[v7, Corollary 663 and Remark 664, p. 361](https://hexagonmath.org/pdf/2610.00341v7#page=361)

## Labels

- **Source-claims.** Numbered statements below were read in the specified
  version. The targeted proof reading establishes the stated scope of
  the comparison.
- **Reproduced.** The normalization conversions and the deduction
  for flat coarse data follow from the displayed source formulas.
  The comparisons of hypotheses distinguish volume, coarse-data,
  and scale quantifiers.

## Evidence

Source is Bhattacharjee, Bhattacharya, Lockwood and Romanov, *One Cube
Estimate Implies the Yang–Mills Mass Gap*, Hexagon v7. References use
printed pages. The public PDF read has SHA-256
`96f56eac2b1b568e80b8e78d61a282cfa6d538811e8e87fae217879ba6211f64`.
The program comparisons use R507 §§1–4, R509 §§1–3 and R516 §§1–3.
[v7 record](https://hexagonmath.org/2610.00341v7)

### Conventions

For SU(2) write \(\tau=\tfrac12\operatorname{ReTr}\) and
\(H=\sum_p(1-\tau(U_p))\). The program's \(\beta\), used in
\(e^{-\beta H}\), is the conventional \(\beta_W\) of v7.
In v7 §XIII, \(Q=\sum_p\|I-U_p\|_{\rm HS}^2=4H\) and
\(\lambda=\beta_W/4\). Thus \(e^{-\lambda Q}=e^{-\beta_W H}\).
The introductory v7 bare \(\beta\) is also \(\beta_W/4\) for
SU(2). A quaternion angle \(\theta\) gives the Hilbert–Schmidt
chord \(2\sqrt2\sin(\theta/2)\), the operator-norm chord
\(2\sin(\theta/2)\), and the Hilbert–Schmidt geodesic distance
\(\sqrt2\theta\). Section X uses the geodesic diameter
\(D=\sqrt2\pi\) in its coefficient bound \(D^2/4=\pi^2/2\).
Section XIII P uses the operator-norm chord in its curved-window
estimates. [v7, p. 1 n. 1](https://hexagonmath.org/pdf/2610.00341v7#page=1)
[v7, pp. 80 and 85](https://hexagonmath.org/pdf/2610.00341v7#page=85)
[v7, pp. 316, 327 and Eq. (54), p. 351](https://hexagonmath.org/pdf/2610.00341v7#page=351)

### R507. Reference, covariant Hessian, and local residual

- **Exact reconstruction.** Section XII B fixes the product along the
  straight path between roots in the tree gauge, leaving 45
  product-Haar variables per four-dimensional block. Its \(R(v)\)
  assigns identity inside a cell and the appropriate coarse link
  to every crossing link. Proposition 348 computes its
  plaquette sum. Proposition 525(i) states the identical facewise
  formula for arbitrary SU(2) coarse links, including the two-crossing
  case. It shows that \(R(v)\) is also a section of the cut-off average
  \(V^\sharp\). The fluctuating fibers of the two block maps differ.
  [v7, §XII B and Proposition 348, pp. 190–191](https://hexagonmath.org/pdf/2610.00341v7#page=190)
  [v7, Proposition 525(i), p. 293](https://hexagonmath.org/pdf/2610.00341v7#page=293)

- **Hessian and covariance on the chart.** Lemmas 566 and 570 give
  ordered plaquette fillings, differentiation of their conjugators,
  and the loop Hessian with its velocity-square and commutator terms.
  This includes the plaquette computation in R507 §2 after changing
  tangent convention. Theorem 330 gives flat coercivity for linear
  averages. Theorems 363 and 367 establish local Hessian and weighted
  product-chart covariance bounds on the small-curvature
  \(V^\sharp\) fiber, including coarea. Proposition 369 makes the
  exponential covariance rate \(1/4000\) and the amplitude
  proportional to \(1/\lambda\). Theorem 526 adds an error
  proportional to the conditional mass \(p\) off the chart. Its
  explicit SU(2) hypotheses include \(\beta_W\ge 2.3\cdot10^{17}\)
  and \(\kappa+s\le6.0\cdot10^{-13}\) in its chord convention.
  Theorem 529 and Corollary 530 show that \(p\) tends to one at a
  fixed coupling as the component grows.
  [v7, Theorem 330, p. 182](https://hexagonmath.org/pdf/2610.00341v7#page=182)
  [v7, Theorems 363 and 367 and Proposition 369, pp. 200–205](https://hexagonmath.org/pdf/2610.00341v7#page=200)
  [v7, Theorems 526 and 529 and Corollary 530, pp. 293–295](https://hexagonmath.org/pdf/2610.00341v7#page=293)
  [v7, Lemmas 566 and 570, pp. 314 and 316](https://hexagonmath.org/pdf/2610.00341v7#page=316)

- **Ordinary-law localization.** R507 takes the bad event on an enlarged
  finite patch, including all faces used by the path swaps and
  conjugator comparisons. It uses the ordinary Wilson marginal
  plaquette tail there. R507 (3) is an \(L^1\) estimate for a
  straight-path predictor centered at the copied exterior. V7
  Theorem 498 and Corollary 499 already give fiber covariance
  estimates averaged over the coarse field, using the labels and
  islands of \(V^\sharp\). Proposition 503 and Remarks 501 and 527
  distinguish those averages from bounds at every coarse field
  and exterior. The inspected source sections do not give the
  combined straight-path predictor and reflected residual-band
  statement of R507.
  [v7, Theorem 498 and Corollary 499, pp. 278–279](https://hexagonmath.org/pdf/2610.00341v7#page=278)
  [v7, Remark 501 and Proposition 503, p. 280](https://hexagonmath.org/pdf/2610.00341v7#page=280)
  [v7, Remark 527, p. 294](https://hexagonmath.org/pdf/2610.00341v7#page=294)

### R509. Force identities and annealed derivatives

- **Exact differentiated fiber.** Lemma 116 gives the ordinary
  straight-path conditional law for an arbitrary marking. Lemma 128
  treats the induced density and exact composition of the straight-path
  maps. Proposition 144 gives a direct differentiated-action term minus
  the conditional force covariance, with a variance on the diagonal.
  In the program's convention \(S=\beta_W H\), the off-diagonal terms
  are \(\beta_W\mathbb E_W H_{ij}-
  \beta_W^2\operatorname{Cov}_W(H_i,H_j)\).
  Its right-insertion and R509's left-insertion tangent directions are
  related by an adjoint rotation. Section XIII also differentiates
  kernels by cumulants. Theorem 518 requires finite-range, bounded
  derivatives and the stated weighted Hessian condition. Lemma 520
  applies cumulants to its island integrals. R509 derives the
  fixed-order cumulant formula and an annealed derivative estimate in
  its one-step straight-path density, rather than in those layer laws.
  [v7, Lemma 116, p. 64](https://hexagonmath.org/pdf/2610.00341v7#page=64)
  [v7, Lemma 128 and Proposition 144, pp. 70 and 78](https://hexagonmath.org/pdf/2610.00341v7#page=78)
  [v7, Theorem 518 and Lemma 520, pp. 289 and 291](https://hexagonmath.org/pdf/2610.00341v7#page=289)

- **The missing uniform column estimate.** In Proposition 148 the side
  is \(b\ge3\) and the marks are strictly interior. Distinct marks
  share no Wilson plaquette, so the direct term vanishes there.
  R509 uses \(b=2\) and retains the local direct term. Lemma 146
  bounds the single-link coefficient by \((D^2/4)J_{ej}\), with
  \(J_{ej}\) the supremum of the mixed derivatives. Corollary 149
  wants a common column-sum bound \(c<1\) and a tail
  at most \((1-c)/16\) outside a fixed coarse radius \(R\),
  uniform in the coarse data, cutoff, and allowed tori.
  This yields \(BP(n_0,1/2)\) for
  \(n_0\ge\max(2,16Rc/(1-c))\).
  The annealed bound R509 (3) supplies neither the supremum
  nor an arbitrarily large summable tail, because it has
  an additive rare-field term.
  [v7, Lemmas 146–147, Proposition 148 and Corollary 149, pp. 79–81](https://hexagonmath.org/pdf/2610.00341v7#page=79)

- **Coarse curvature and the Gaussian control.** Proposition 156
  gives gauge covariance of the marked force bounds and compares
  each coarse plaquette to its fine square. Its SU(2) lower
  action bound has coefficient \(\beta_W/(\pi^2b^2)\) on
  the squared coarse geodesic curvatures. That coefficient
  tends to zero for \(b=2^k,\ \beta_W=O(k)\). R509 (4) also
  uses a joint ordinary Wilson curvature estimate, with
  bounded fine-square overlap and \(\gamma\beta_W\) in the
  exponential moment after the first step. The inspected
  statements do not identify that same moment bound for
  the successive induced laws. Separately, Propositions
  152–153 compute the Gaussian straight-path force covariances
  through the Schur complement \(\Gamma\). Theorem 173 and
  Corollary 174 give the row-sum order \((\log b)/b\) uniformly
  in the torus. This supplies a Gaussian benchmark along
  logarithmic bare tuning and rules out the stated \(O(1/b)\)
  proposal for that benchmark.
  [v7, Propositions 152–153 and 156, pp. 81–84](https://hexagonmath.org/pdf/2610.00341v7#page=81)
  [v7, Theorem 173 and Corollary 174, pp. 91–92](https://hexagonmath.org/pdf/2610.00341v7#page=91)

### R516. Classical comparison and the actual stationary background

- **Exact classical overlap.** Theorem 347 gives
  \(D_v(U)^2\le224Q_f(U)\) on the straight-path fiber, for
  \(D_v\) the product chordal displacement from \(R(v)\).
  Proposition 348 gives \(Q_c(v)\le4Q_f(U)\) and
  \(Q_f(R(v))=4Q_c(v)\). In four dimensions the minimized
  fine action is therefore already between \(Q_c/4\)
  and \(4Q_c\). At \(Q_c(v)=0\) the copied field has zero
  action and \(Q_f(U)\le24D_v(U)^2\). Thus it is the unique
  constrained minimum in the rooted section, with two-sided
  energy excess, including flat winding data. Theorem 349 gives
  related partition bounds with multiplicative factors per
  integrated link. For nonflat \(v\), Theorem 347 bounds
  distance to the trial reconstruction in terms of total
  energy. It does not give the energy excess from an actual
  minimizing field.
  [v7, Theorems 347 and 349 and Proposition 348, p. 191](https://hexagonmath.org/pdf/2610.00341v7#page=191)

- **Small nonzero curvature.** R516 takes a true stationary
  field near the copied reference, compares the relative
  plaquette words of any field to those of the stationary
  field in the same hard fiber, and uses stationarity to
  remove the linear term. Its claimed outcome is global
  quadratic excess with only the comparator curvature small.
  In v7, Theorems 363 and 367 are local chart statements for
  the cut-off average and its coarea law. Theorems 598 and 643
  bound values of \(A_1=-\log Z\) by the classical infimum and
  coarse plaquette cost with extensive entropy terms. They
  do not identify the curved straight-path excess of R516.
  Remark 584(c) credits expansion at a constrained minimum
  to Bałaban's background-field method. His 1985 variational
  paper constructs a minimum unique up to gauge on the
  regular-field class with fixed averages.
  [v7, Theorems 363 and 367, pp. 200–204](https://hexagonmath.org/pdf/2610.00341v7#page=200)
  [v7, Remark 584(c), p. 323](https://hexagonmath.org/pdf/2610.00341v7#page=323)
  [v7, Theorem 598, p. 328, and Theorem 643, p. 351](https://hexagonmath.org/pdf/2610.00341v7#page=351)
  [Bałaban, CMP 102 (1985), 277–309](https://link.springer.com/article/10.1007/BF01229381)

- **Different curvature coercivity problems.** In §XIII P the low
  Fourier modes of the coarse window off its gauge directions
  have a gap of order \(n^{-2}\). An assumed absolute chart
  error in Proposition 565 costs a factor \(C_n=O(n^2)\) when
  converted to a relative error, with a separate Haar term.
  Lemma 571 includes curvature
  on the enlarged window and gives an explicit regime
  \(\kappa(n+2)^2\le10^{-2}\). Proposition 572's relative
  correction consequently costs order \(\kappa n^2\).
  Proposition 573 and Proposition 662 exhibit a negative
  direction of the coarse plaquette Hessian for a sufficiently
  large \(\kappa(n+1)^2\). Proposition 577 and Theorem 661
  give alternative bounds using the square root of total
  curvature energy, under their own hypotheses. These forms
  act on coarse variations. R507 and R516 constrain the fine
  variables at fixed coarse values. A fiber gap and positivity
  of the coarse physical Hessian require different estimates.
  [v7, Lemma 562 and Proposition 565, pp. 312–314](https://hexagonmath.org/pdf/2610.00341v7#page=312)
  [v7, Lemma 571 and Propositions 572–573, pp. 316–318](https://hexagonmath.org/pdf/2610.00341v7#page=316)
  [v7, Proposition 577, p. 320, and Theorem 661 and Proposition 662, pp. 360–361](https://hexagonmath.org/pdf/2610.00341v7#page=360)

### Scale hypotheses and physical normalizations

1. **Splitting the cube Dirichlet form.** Definition 99 compares
   \(\mu'(\operatorname{Var}(f\mid c))/C_A+
   \mathcal E_n^c(F_f)/C_B\) to the fine form
   \(\mathcal E_{n'}'(f)\), where \(F_f\circ c=\mathbb E[f\mid c]\)
   and \(f\) is gauge invariant. The form at each scale divides the
   sum over cube placements by \(n^4\) for that scale's cube side.
   Theorems 100–101 propagate the coarse constant with a product
   of the \(C_B\)'s. Corollary 102 requires \(C_{A,j}\le C_A\) and
   \(\prod_{i=j}^k C_{B,i}\le\Gamma\) on the actual induced laws,
   with \(n_j a_j=\ell\) fixed. It gives
   \(\varpi=\min(\varpi_0,C_A^{-1})/\Gamma\).
   Theorem 114 obtains the split from a fiber Poincaré estimate (F),
   an operator norm estimate for exterior information (X), and
   almost orthogonality of the exterior contributions (D).
   Its coarse constant is
   \((n'/(bn))^4/(1-\rho^2-\eta)\) with
   \(\eta=\rho\sqrt{RC_F}/n'^2\), so the numerator is one
   for matched sizes. R507's bound on a bounded local predictor
   residual does not give these all-function inequalities.
   Theorem 120 and Remark 123 provide the uniform split at strong
   coupling and identify the missing induced-law and weak-coupling
   steps.
   [v7, Definition 99, Theorems 100–101 and Corollary 102, pp. 56–57](https://hexagonmath.org/pdf/2610.00341v7#page=56)
   [v7, Theorem 114, pp. 62–63](https://hexagonmath.org/pdf/2610.00341v7#page=62)
   [v7, Theorem 120 and Remark 123, pp. 66–68](https://hexagonmath.org/pdf/2610.00341v7#page=66)

2. **Coarsest condition and the volume limit.** Corollary 162
   proves cancellation in the coarse diagonal force identity
   along logarithmically growing bare coupling, uniformly in
   the coarse data and tori. Theorem 164 gives posterior-score
   covariances and a small bound on each entry. Corollary 166
   obtains \(BP(n,1/2)\) with \(b=2^k,\ k\ge12,\ 0\le\beta_W\le k+2\)
   for even coarse side \(2n+4\le L_0\le\exp(2^k/(17k))\).
   Theorem 66 needs infinitely many even tori at every fixed
   cutoff to take the thermodynamic limit first. It gives
   the physical lower bound \(16\varpi/(625e^2\ell)\) in
   every nontrivial continuum limit from the normalized lattice
   lower bound \(16\varpi/(625e^2 n_k)\) and \(n_k a_k\le\ell\).
   Theorem 84 permits the local-observable condition in place
   of full BP. It still requires cube-chain spectral support
   with deficit \(\varpi n_k^4/L^4\) on each local cyclic subspace.
   The text after Corollary 166 explains that removing volume
   and cutoff together requires a finite-torus transfer bound
   uniform in time extent and the split on those tori. Proposition 168 offers an infinite-torus-family
   criterion with the sum of the suprema of the off-diagonal
   posterior covariances at most \((1-h_{b-2})/3\) in each
   column. R509's coarse-field average does not give this.
   Existence and nontriviality of the continuum state are
   separate premises.
   [v7, Theorem 66, p. 40, and Theorem 84, p. 47](https://hexagonmath.org/pdf/2610.00341v7#page=47)
   [v7, Corollaries 162 and 166, Theorem 164 and Proposition 168, pp. 87–89](https://hexagonmath.org/pdf/2610.00341v7#page=87)
   [v7, §XI A, p. 95](https://hexagonmath.org/pdf/2610.00341v7#page=95)

3. **Different induction for a coarse Hessian.** The hypotheses
   (H1)–(H3) of §XIII S are distinct from Section X's coarsest and
   split conditions. Here \(R_k=2\lambda_k S_k\) is the blocked
   quadratic reference and \(M_k\) takes the infimum under the linear
   constraint. Theorem 643 bounds the one-step value by
   \(A_1\ge\lambda Q_1/2956-4|\mathcal T|\log M\) and,
   for \(\lambda\ge100\),
   \(A_1\le4(1+\eta)\lambda Q_1+c_1(\lambda,\eta)|\mathcal T|\).
   Theorem 644 shows that replacing the blocked quadratic
   reference by the coarse plaquette form incurs a factor four
   on specific modes. These value comparisons do not supply a
   near-identity Hessian estimate. Theorem 646
   assumes a one-loop running \(\lambda_k=\lambda_0-tk\), with
   \(t=11\log 2/(12\pi^2)\) for SU(2). Relative errors of order
   \(\lambda_{k+1}^{-2}\) are summable at fixed \(\lambda_K\);
   errors bounded below by \(c/\lambda_{k+1}\) give a logarithmic
   loss. Proposition 461 shows the amplification of a possible
   absolute Euclidean error. Proposition 650 rules out the proposed
   volume-uniform inverse bound on the whole coarse form.
   Theorem 652 instead assumes (C), a relative and local estimate
   on \(D_k=H_{k+1}-(\lambda_{k+1}/\lambda_k)M_k H_k\), with
   relative error at most \(\lambda_{k+1}^{-2}\) and a weighted
   row bound \(\|D_k\|_{\alpha_{k+1}}\le\delta_k\lambda_{k+1}\).
   Its locality constants still deteriorate with \(k\).
   Corollary 663 obtains (C) if the actual \(D_k\) is the
   Hessian of a local invariant remainder with
   \(L_0=\sup_p\sum_{X:p\in P_X}h_X\rho_{r_X}\le1.027/\lambda_{k+1}\)
   and finite weighted sum
   \(\Delta=\sup_a\sum_{X:a\in L_X}h_X|L_X|e^{\alpha_{k+1}r_X}\).
   Here \(h_X\) is the Hessian norm of the term on its own
   box of side \(r_X\), \(\rho_{r_X}\) is the box coercivity
   factor, and \(L_X,P_X\) are its link and plaquette sets.
   Remark 664 leaves the representation and the needed
   large-field derivative bounds open. Neither R509's annealed
   absolute norms nor R516's classical fiber excess gives (C).
   [v7, Proposition 461, p. 251](https://hexagonmath.org/pdf/2610.00341v7#page=251)
   [v7, Theorems 643–646, pp. 351–353](https://hexagonmath.org/pdf/2610.00341v7#page=351)
   [v7, Propositions 650–651 and Theorem 652, pp. 354–357](https://hexagonmath.org/pdf/2610.00341v7#page=354)
   [v7, Corollary 663 and Remark 664, p. 361](https://hexagonmath.org/pdf/2610.00341v7#page=361)

4. **Large-field and marked spectral weights.** Section XIII also
   needs normalized large-field activities at each scale. The
   first-step estimates with sufficiently calm completion leave
   the full shell and the positive exceptional weight \(Z_\perp\)
   uncontrolled in the required comparison. The rate threshold at
   \(\lambda\le809300\) describes the limits of those sufficient
   estimates, rather than a physical phase threshold. Separately,
   R507 has \(h=2a\Lambda\) for a fixed physical band and requires
   the patch thickness to vanish, for example when \(a\beta_W\to0\).
   A multiplicative mark normalization \(Z(a)\) multiplies its
   squared spectral weight by \(|Z(a)|^2\). For
   \(\beta_W(a)\sim B\log(1/a)\) and
   \(|Z(a)|\asymp a^{-s}\), a residual bound
   \(Ce^{-b'\beta_W}\) suffices for decay when \(Bb'>2s\).
   Equality depends on finer rates. The coarse predictor's physical
   low-energy weight requires its own estimate.
   [v7, Proposition 647 and Remark 648, pp. 353–354](https://hexagonmath.org/pdf/2610.00341v7#page=353)
   [v7, Proposition 653 and Remark 654, p. 357](https://hexagonmath.org/pdf/2610.00341v7#page=357)

### References to carry into a paper

Use v7 Theorem 347 and Propositions 348 and 525(i) for the copied lift
and action identity, Lemmas 566 and 570 for filled-loop calculus,
and Proposition 144 for the exact force covariance. Use Theorems
363, 367, 498 and 518 for the chart covariance and cumulant methods,
with their respective hypotheses. Bałaban's variational and
background-propagator papers provide the corresponding methods.
His RG I–II give the small-field effective-action and cluster-expansion
setting, with a different averaging map. Cite Helffer–Sjöstrand for
the weighted covariance method used in the chart estimates.
[Bałaban, background propagators, CMP 99 (1985), 389–434](https://link.springer.com/article/10.1007/BF01240355)
[Bałaban, variational problem, CMP 102 (1985), 277–309](https://link.springer.com/article/10.1007/BF01229381)
[Bałaban, RG I, CMP 109 (1987), 249–301](https://link.springer.com/article/10.1007/BF01215223)
[Bałaban, RG II, CMP 116 (1988), 1–22](https://link.springer.com/article/10.1007/BF01239022)
[Helffer–Sjöstrand, J. Stat. Phys. 74 (1994), 349–409](https://link.springer.com/article/10.1007/BF02186817)

## Not done / not checked

This is a targeted statement and scope comparison. Independent
verification of the entire source proofs, the Lean artifacts,
and the multiscale hypotheses remains outside this audit. The
comparison with Bałaban's variational paper uses the publisher's
abstract for the regular-field scope and uniqueness up to gauge.
