# YM-PAIR1a. Actual pair odds and parallel-color exposure on the Wilson ring

## Result and dependency

A bound on maximal correlation of one actual Wilson pair gives two
different variance comparisons. The sum of the two conditional-mean
projections has norm at most \(1+r\) on centered joint functions when
the pair correlation is at most \(r\). For a score of one link alone,
observing its partner leaves at least \(1-r^2\) of its variance.
Both statements extend to the parallel colors of R552cm under their
common exterior conditioning.

**Analytic application with corrected pair provenance.**
The original variance reductions at 30d336ba0 passed independent
review b532f3c27 (tracker 2851). Here the constants are strengthened
using the earlier R133/R136 pair theorem (master pin d7ffb3e73),
also given independently in Leake and Li, arXiv:2611.05228v1,
Lemma 23. PAIR1 at ebbbac6eb, accepted in f0b0d6d50, is a
valid alternative argument with a weaker pair bound.
In the notation of R552cn (66889ec30, Sections 4–6), the
earlier theorem gives \(W_i(A)\ge(16/25)V_i(A)\)
at every exterior and color for \(0\le\beta\le12/5\).
The needed estimates of full slice exposure and its ratio to
the CL score energy are open. The added matrix comparison in
Section 5 is pending independent application review.

## 1. The pair input and its exact Wilson geometry

Write \(X,Y\) for two unit quaternions with their joint law
\[
    d\mu(x,y)\propto
       e^{b\cdot x+d\cdot y+\beta x\cdot y}\,d\sigma(x)d\sigma(y).
\]
Let \(\rho=\|E[\cdot\mid X]\|_{L^2_0(Y)\to L^2_0(X)}\), with
the actual marginals. The earlier R133 two-spin consequence
of R136 (2) gives, for all \(b,d\in\mathbb R^4\),
\[
   \rho\le r_\beta:=\min(1,\beta/4),\qquad
   \alpha_\beta:=1-r_\beta^2 .
\]
Indeed each conditional prediction of a Lipschitz function
contracts its chord Lipschitz constant by at most \(\beta/4\)
by applying R136 (2) to the two tilted fields. The centered
prediction operators are compact and smoothing with respect
to the actual positive marginals on compact spheres. For
a nonzero centered norm the composition of the two adjoint
maps has a nonconstant Lipschitz eigenfunction attaining the
squared norm. Applying both Lipschitz bounds and canceling
that function's positive Lipschitz constant gives the result.
This argument was reviewed in R133r. The same bound appears
in Leake--Li Lemma 23 for a general unit \(S^{N-1}\).

For \(0\le\beta<4\) the odds therefore obey
\[
   \frac{\rho^2}{1-\rho^2}\le\frac{\beta^2}{16-\beta^2}.
\]
For the benchmark interval, indeed for all \(\beta\le12/5\),
\(r_\beta\le3/5,\ \alpha_\beta\ge16/25\), and the odds
are at most \(9/16\). At the fixed target \(\beta=11949/5000\)
the exact odds upper bound is \(142778601/257221399\).
The PAIR1 alternate proof gives odds at most
\(Q_\beta=41\beta^2/240\le123/125\) on
\(119/50\le\beta\le12/5\), a weaker bound throughout
that interval. It is retained for its separate argument.

On the periodic four-dimensional lattice with every period at least
four, take two distinct positive link coordinates. They share at most
one elementary plaquette. For parallel links that plaquette, if present,
has the two links on opposite sides, displaced by a transverse unit
step. For different directions it has the two links incident at one
corner, whose positions and directions fix the plaquette. With these
periods there are no repeated plaquette edges or alternative wraparound
faces with the same pair. Given all other links, each face involving
one free link contributes a real linear form in its quaternion, also
when the link occurs inverted. A shared face contributes a bilinear
form of the type
\[
       \beta\,\frac12\operatorname{ReTr}(x^{\pm1}a y^{\pm1}c)
                 =\beta x\cdot O y .
\]
Here \(a,c\) are fixed unit quaternions after cyclic rotation of the
word. Quaternion inversion on unit quaternions is linear conjugation,
and unit left and right multiplications are orthogonal. Using
\(\operatorname{Re}(u\bar v)=u\cdot v\) then gives an orthogonal
\(O\), with the same conclusion for either native quaternion
convention. Replacing \(y\) by \(Oy\) preserves normalized Haar and
the two conditional prediction norms. If no shared plaquette occurs,
the two conditional laws factor and \(\rho=0\).

For the particular R552cm construction at consecutive time cuts
\(Z_i,Z_{i+1}\), the links of each pair occupy the same positive spatial
link position and direction on both cuts. They share the unique
temporal plaquette between them. Their other five faces each give
one-link fields, as in CM (2). CM writes its fields with an outside
factor of \(\beta\), so the fields in the pair-law hypothesis are those
rotated five-staple sums multiplied by \(\beta\). Their magnitudes
and directions are unrestricted by the pair input.

## 2. The projection comparison

For any joint law with maximal correlation at most \(r<1\), let
\(P_X,P_Y\) be the orthogonal projections (conditional expectations)
in the centered joint \(L^2\) onto the functions of \(X\) alone and
of \(Y\) alone. The norm of their cross inner product is at most \(r\).
For centered marginal functions \(u,v\),
\[
  \|u(X)+v(Y)\|_2^2
    \le \|u\|_2^2+\|v\|_2^2+2r\|u\|_2\|v\|_2
    \le (1+r)(\|u\|_2^2+\|v\|_2^2).
\]
The map \(T:(u,v)\mapsto u+v\) from the Hilbert direct sum
has \(TT^*=P_X+P_Y\). Hence \(P_X+P_Y\preceq(1+r)I\) on
the centered joint space. For every square-integrable joint test \(f\),
after subtracting its mean, this gives
\[
 E\operatorname{Var}(f\mid X)+E\operatorname{Var}(f\mid Y)
                  \ge (1-r)\operatorname{Var}(f).             \tag{1}
\]
The heat-bath operator which resamples one variable given the other
has the corresponding conditional expectation as transition
operator. Thus (1) is the gap bound for the sum of the two
unit-rate conditional resampling negative generators.
For a one-step random scan that chooses either variable with
probability one half, the gap bound is \((1-r)/2\).

A stronger comparison is available when \(f=f(X)\). Total variance
and maximal correlation give
\[
 E\operatorname{Var}(f(X)\mid Y)
                \ge (1-r^2)\operatorname{Var}(f(X)).            \tag{2}
\]
The symmetric statement holds for an output-only test. For
\(\beta\le12/5\) the established pair bound gives a
local gap in (1) of at least \(2/5\), and the loss coefficient
in (2) is at least \(16/25\). Equation (2) uses the actual normalized pair
law including its marginal, which is also the law required for the
CM conditional source score.

## 3. One entire color in the actual CL mixture

Recall CL (9087c4696, (2)–(4)) and CM
(00187bb1d, Sections 1–3). Use each elementary pair of time cuts
strictly after the reveal slice \(X_D\). For a fixed reveal history
\(R_j\), probe \(U_j=u\), and prior weight \(0<\theta<1\), lift
to the full field with
\[
 \mathcal M=(1-\theta)\mathbb P(\cdot\mid R_j)
       +\theta\mathbb P(\cdot\mid R_j,U_j=u).
\]
Retain the original score \(g=g_i(Z_i)\) throughout. The
brackets of CL sum reveal coordinates, average histories and
integrate the probes and mixture weights in their prescribed
measures.

Choose one CM color \(A\) of positive spatial links. Membership is
deterministic, with no two chosen links in a common spatial face.
The spatial face graph has degree at most twelve (four spatial
faces per link, with three other links each), giving a cover by
at most thirteen colors. Take the pairs indexed by \(A\), with
variables \(x_e\) on \(Z_i\) and \(y_e\) on \(Z_{i+1}\), and
let \(H_A\) be all remaining links. No spatial face meets two
free links since both cuts have the same color. A temporal face
has a spatial link at each of two consecutive cuts at the same
position and direction. Therefore a temporal face with two free
links meets one pair only.

Both probe and history concern earlier cuts and are measurable
with respect to \(H_A\), and the temporal links are all in \(H_A\).
Conditional on the entire exterior, the two components of
\(\mathcal M\) have the same Wilson specification.
This follows by first disintegrating the original field against
\(H_A\): further conditioning its exterior law on any earlier
readings preserves the kernel of the remaining links. A mixture
of exterior laws with that kernel has the same kernel, for almost
every prescribed history and probe. Consequently the free-link
law is the product of the actual two-link laws at the induced
fields. Those fields may be dependent through the exterior.

At fixed exterior let \(P_{\boldsymbol x}\) and
\(P_{\boldsymbol y}\) be conditional expectations onto the whole
input and whole output banks of \(A\). The marginal input
space is the orthogonal direct sum of components indexed by
\(S\subseteq A\), centered in each coordinate of \(S\) and
constant in the others. The output bank has the analogous
decomposition. The prediction of a component \(g_S\) lands in
the corresponding output component, and by product factorization
its squared norm is at most
\[
      \left(\prod_{e\in S}\rho_e^2\right)\|g_S\|_{H_A}^2 .
\]
This is the tensor product of the corresponding single-pair
conditional operators on their centered marginal spaces,
obtained by extending the factorization on functions of product
form to the Hilbert tensor product. Distinct output components
are orthogonal. For nonempty \(S\) the product is
at most \(r_\beta^{2|S|}\le r_\beta^2\). Thus the maximal
correlation between the two banks is at most \(r_\beta\).
Applying (1) gives the same gap \(1-r_\beta\) for the
sum of the two conditional resampling negative generators
of these banks, independent of the number of pairs.
This gap is conditional on \(H_A\), and centering is relative
to that conditional joint law. If one instead sums the
\(2|A|\) unit-rate individual link negative generators,
(1) within each pair and variance tensorization across
the independent pairs give the same lower bound for that
sum. Indeed the sum of conditional pair variances with
the other pairs fixed dominates the full conditional variance.
The uniformly averaged individual-link scan divides this
bound by \(2|A|\) when \(A\ne\varnothing\).

For the CL score with \(H_A\) fixed, all remaining score
arguments are in the input bank. The more precise mode bound
is the one used in CM (4),
\[
 E_{\mathcal M}[\operatorname{Var}_{\mathcal M}
              (g\mid H_A,Z_{i+1})\mid H_A]
 \ge \sum_{S\ne\varnothing}
          (1-r_\beta^{2|S|})\|g_S\|_{H_A}^2
 \ge \alpha_\beta\operatorname{Var}_{\mathcal M}(g\mid H_A).
                                                                  \tag{3}
\]
This pays each component of joint variance once. A constant
score or empty color gives zero on both sides.

## 4. What is exposed and what is still needed

Use CN Section 4 with local notation \(X=Z_i,Y=Z_{i+1}\), and
let \(O\) be every link other than the spatial links of \(X\).
The quantities under the original score experiment are
\[
 \begin{split}
 E_i&=\langle E_{\mathcal M}g^2\rangle,\\
 L_i&=E_i-E_{i+1}=\langle E_{\mathcal M}
                          \operatorname{Var}_{\mathcal M}(g\mid Y)\rangle,\\
 U_i&=\langle E_{\mathcal M}
                         \operatorname{Var}_{\mathcal M}(g\mid O)\rangle,\\
 W_i(A)&=\langle E_{\mathcal M}
                  \operatorname{Var}_{\mathcal M}(g\mid O,X_{A^c})\rangle,\\
 V_i(A)&=\langle E_{\mathcal M}
                       \operatorname{Var}_{\mathcal M}(g\mid H_A)\rangle .
 \end{split}
\]
The observation \((H_A,Y)\) is exactly \((O,X_{A^c})\),
since the output links of \(A\) are supplied by \(Y\).
Integrating (3) over the exterior and brackets yields
\[
 \boxed{\quad\alpha_\beta V_i(A)\le W_i(A)\le U_i\le L_i\quad}.
                                                                  \tag{4}
\]
Also \(W_i(A)\le V_i(A)\) by conditioning. Equation (4)
replaces the weak local factor in CN (6) for all actual common
exterior pins, with positive factor for \(0\le\beta<4\).

If the old CM good-staple criterion is also used, its loss
bound \(2/3\) applies to every mode meeting the good input
set \(G(H_A)\). The mode decomposition in (3) then gives
\[
 W_i(A)\ge\alpha_\beta[V_i(A)-V_i(G)]
                  +\max(\alpha_\beta,2/3)V_i(G),
\]
where \(V_i(G)\) is the CM conditional variance obtained by
leaving only the good input links free given \(H_A\).
No bad-pin exception subtraction is needed for (4).

For \(E_i>0\) the resulting fractional loss is
\[
 \frac{L_i}{E_i}\ge\frac{U_i}{E_i}
    \ge\frac{\max_A W_i(A)}{E_i}
    \ge\alpha_\beta\frac{\max_A V_i(A)}{E_i}.                 \tag{5}
\]
The maximum may be bounded by the mean over the deterministic
colors. The same loss cannot be counted for each of the colors
separately. At \(E_i=0\) the score experiment has already lost all
its energy, so no ratio is needed.

A sufficient physical exposure hypothesis, in the form of CN (9),
is an estimate
\[
     \max_A V_i(A)\ge c_D a_* E_i(E_i/P^3)^{1/d},\qquad d>3,
                                                                  \tag{6}
\]
on steps of total physical duration at least \(\lambda_D P\),
using all reveal coordinates.
Here \(a_*\) is the elementary physical mesh, \(P\) the period,
and \(c_D,\lambda_D>0\) must be independent of cutoff and period.
If the uniform coefficient \(\alpha_0=16/25\) applies on all
such steps and the estimates hold with the ordered-return
quantifiers of CM Section 5, then convexity of \(e^{-1/d}\)
gives the increment in inverse energy at least
\(\alpha_0 c_D a_* P^{-3/d}/d\). Summing and dropping the
initial inverse energy gives the conditional endpoint estimate
\[
         J_D\le[d/(\alpha_0 c_D\lambda_D)]^d P^{3-d}.
\]
This includes the case of an energy vanishing, since subsequent
energies are zero. One can instead prove the requisite physical
lower bound on \(U_i/E_i\) directly, in which case the first
inequality of (5) already gives the energy loss.
The actual CL experiments use the full periodic Wilson law,
and (4) is a statement about that experiment after exterior
conditioning.

The physical estimates are absent. CN (7) compares exposed
variance to the already incurred loss by
\(\max_A W_i(A)\ge e^{-36\beta n^2} U_i/(2m^2)\) and
\(U_i\ge e^{-4\beta m} L_i\) for \(m\) spatial links and
maximum spatial side \(n\) in lattice units. These factors
degrade with volume and neither inequality supplies a lower
bound in terms of the full score variance \(E_i\).
A size-uniform estimate between \(\max_A W_i(A)\) and
\(U_i\) would also still require a physical lower bound for
\(U_i/E_i\). In particular, (1) is centered relative to the conditional
pair law given the exterior. Functions determined by the exterior
may have arbitrary unconditioned variance while their exposed
variance vanishes. The CL scores have a particular dependence on
the earlier reveal, and exposure of those scores is a distinct
mathematical problem.

The uniform factor \(16/25\) applies for \(0\le\beta\le12/5\).
The earlier pair argument gives positive loss for \(\beta<4\),
with a uniform bound when the coupling is bounded away from
four. A continuum return along couplings outside this range
would need an appropriate loss estimate for those couplings.
The global gap, large-block shell correlation and mass gap
remain open.

## 5. Scope of the Leake--Li matrix comparison on free Wilson sets

Leake and Li, [*Beyond the Bochner Method: Optimal Spectral
Gaps for Block Dynamics of Spin Systems like the \(O(N)\)
Model*, arXiv:2611.05228v1](https://arxiv.org/html/2611.05228v1),
Theorem 3 and Lemmas 13 and 23, allow a useful local refinement
after a fixed Wilson exterior. The hypothesis concerns a
symmetric nonnegative zero-diagonal matrix of uniform conditional
pair correlation bounds, with largest eigenvalue strictly below
one. The underlying heat-bath law must be connected.

Fix a set \(S\) of free positive link coordinates, pin its
complement, and let \(G[S]\) be the induced graph in which links
are adjacent if they occur in the same plaquette. Put
\[
              k=\beta/4,\qquad B=k\,\operatorname{Adj}(G[S]).
\]
We use \(B\) for the matrix called \(A\) in the cited theorem,
since \(A\) denotes a CM spatial color in the application.
At every further pin leaving exactly two links free, each
adjacent pair has just one shared plaquette and correlation
at most \(k\) by Section 1. Nonadjacent pairs are conditionally
independent. This verifies the two-site hypothesis of Theorem 3
when \(\lambda_{\max}(B)<1\), since the random-scan gap in
Section 2, or equivalently their Lemma 13, is at least
\((1-B_{uv})/2\). The finite conditional Wilson law has a
strictly positive continuous density relative to product Haar.
If a function is unchanged by every one-link heat bath, it is
measurable after forgetting each individual link. Equivalence
to the product law makes these intersections trivial up to
constants, giving connectedness. The same argument holds after
any further pin. It needs no representation of the whole
free-link Hamiltonian as a sum of bilinear interactions.

For disjoint retained nonempty blocks \(T_1,\ldots,T_\ell\)
in \(S\), with union \(T\), define
\[
 M=I-B,\quad
 C=[(M^{-1})_{T,T}]^{-1},\quad
 D=\operatorname{blockdiag}(C_{T_1,T_1},\ldots,C_{T_\ell,T_\ell}),
 \quad H=I-D^{-1/2}CD^{-1/2}.
\]
Here the omitted free coordinates in \(S\setminus T\) are
integrated out under the actual conditional Wilson law.
The matrix \(C\) is the Schur complement with respect to
these omitted coordinates. Theorem 3 gives the uniformly
averaged block heat-bath gap at least
\((1-\lambda_{\max}(H))/\ell\) under the actual marginal on
\(T\). In the two-block case, Lemma 13 gives a maximal
correlation bound \(\lambda_{\max}(H)\), namely the norm of
\(C_{T_1,T_1}^{-1/2}C_{T_1,T_2}C_{T_2,T_2}^{-1/2}\).
For a centered score of \(T_1\) alone the remaining variance
after observing \(T_2\) is then at least the fraction
\(1-\lambda_{\max}(H)^2\). A bound outside the hypothesis
\(\lambda_{\max}(B)<1\) cannot be obtained by this theorem.

The full four-dimensional co-plaquette graph is 18-regular
on the nondegenerate periodic torus: six faces per link
times three other links per face, all distinct by the
single shared plaquette property in Section 1. The matrix
\(B\) on that whole graph has largest eigenvalue \(18k\).
At the fixed benchmark, this exceeds one and the matrix
criterion fails. It would require \(\beta<2/9\) on the
full torus using this uniform scalar entry bound. Restricting
to one spatial slice gives degree twelve, likewise too high
at the benchmark. These are limitations of the indicated
comparison matrix and do not establish lower bounds on
the actual full-system correlations.

An exact localization criterion holds for the chosen matrix
at the benchmark interval \(119/50\le\beta\le12/5\).
Here \(119/200\le k\le3/5\). If a component of \(G[S]\)
has a vertex of degree at least three, it contains a
three-leaf star, whose adjacency has largest eigenvalue
\(\sqrt3\). A component of maximum degree at most two
is a path or cycle, and a cycle has largest eigenvalue two.
A path on at least five vertices contains the five-vertex
path, whose largest eigenvalue is \(\sqrt3\). The
entrywise comparison on nonnegative matrices (or a
nonnegative Rayleigh vector supported on the subgraph)
therefore makes each of these cases inadmissible:
\(3(119/200)^2>1\).
Conversely the largest adjacency eigenvalue of a path
on \(j\) vertices is \(2\cos(\pi/(j+1))\), by the sine
eigenvectors of the tridiagonal path adjacency. For
\(j\le4\) this is at most \((1+\sqrt5)/2<5/3\).
Thus \(k\,\operatorname{Adj}(G[S])\) meets the theorem's
strict eigenvalue condition exactly when every component
is a path of at most four vertices, including isolated
vertices. Any number of these components can remain
free together. This classification concerns this uniform
comparison matrix.

For example, an open four-time spatial column with no
other free neighbors gives a four-vertex path. For
a two-vertex component its endpoint correlation bound
is \(k\). For a three-vertex path retain just its two ends
and remove its middle vertex in the Schur complement.
Then
\[
 C=\begin{pmatrix}1-k^2&-k^2\\-k^2&1-k^2\end{pmatrix},
 \qquad
 r_{\rm ends}\le\frac{k^2}{1-k^2}\le\frac9{16}.
\]
This matrix bound is weaker than the independently
reviewed three-link bound \(53/100\) in PAIR1b
(179b550f1, review 54a33838e).
For a four-vertex path, integrating its two internal
vertices gives
\[
 C=\frac{1}{1-k^2}
      \begin{pmatrix}1-2k^2&-k^3\\-k^3&1-2k^2\end{pmatrix},
 \qquad
 r_{\rm ends}\le\frac{k^3}{1-2k^2}\le\frac{27}{35}.
\]
The denominator is positive on the benchmark and the last
bound follows by \(k\le3/5\). This applies to genuinely
open paths with the actual exterior fixed, including paths
with other link directions when the co-plaquette incidence
is as stated. When all components are paths, no plaquette
can contain three free links (that would give a triangle).
Both ordinary single-site conditional fields and pair terms
therefore have the geometry of Section 1.

A two-block estimate on such a free set can be used for
a CL source score if its free input coordinates are in
the first block and the free observed-output coordinates
are in the second, after a common exterior fixing all
reveal and history variables. All other free coordinates
in \(S\) are integrated in the two-block marginal.
The actual Wilson conditional specification of the two
mixture components is the same, as in Section 3.
Conditioning the CL loss on the exterior and applying
the two-block bound gives a lower bound on the exposed
variance with precisely that exterior, including any
integrated free coordinates. It still requires a physical
estimate of this exposed variance.

The matrix theorem cannot give a bound for arbitrarily long
open columns at this coupling using the same \(k\).
For an arbitrary coupling, a path on \(j\) vertices has
matrix condition \(2k\cos(\pi/(j+1))<1\). It holds on paths
of any length uniformly away from equality for \(0\le\beta<2\).
At the larger benchmark, the two-step diameter method of
PAIR1b remains valid for unrestricted column length.
Neither taking a Schur complement nor grouping blocks
repairs failure of the original matrix hypothesis; the
application must first choose a free set with the strict
spectral bound or prove another sufficient comparison
matrix. The missing physical slice exposure is common to
both methods.

## Sources and verification scope

- R552cl, pin 9087c4696, Sections 1–3 (score identity and bridge).
- R552cm, pin 00187bb1d, Sections 1–3 and 5 (parallel pair
  geometry, conditional product, and exposure criterion).
- R552cn, pin 66889ec30, Sections 4–6 (exterior variances
  and finite reverse comparisons).
- PAIR1, pin ebbbac6eb720515635fc76a3985647b3f8a406db,
  Sections 3–4 (alternative weaker local bound). Independent
  same-family paper review ACCEPT,
  f0b0d6d5079e68652fc33e988d18f0f66737c61f, tracker 2848.
- R133, R136 and R133r, master pin
  d7ffb3e736f53d4be4593df95d4b3ca953b64973,
  two-spin consequence, chordal transport (2) and its review.
- Leake and Li, arXiv:2611.05228v1, Theorem 3 and Lemmas 13, 23.
- PAIR1b, pin 179b550f1, Sections 2 and 4–5,
  independent review 54a33838e (column alternative).

All reductions in this note are Hilbert-space and Wilson
incidence calculations. The strengthened constants and matrix
application are pending independent review. No field acquisition
or numerical experiment was used.

## Literature provenance (tracker 2857)

The single-spin round-gradient Poincare inequality, spherical tilt
moment/covariance identities and Riccati bounds used by PAIR1
are established ingredients in Bhattacharjee, Bhattacharya and
Lockwood, [*Mass Gap of Four-Dimensional Lattice Yang–Mills Theory
for Every Compact Simple Group*, v4](https://hexagonmath.org/pdf/2610.00341v4),
Lemmas 122–123 and Appendix J. These inputs were independently
rederived in the PAIR1 research notes before this literature
provenance was recorded. The earlier R133/R136 and Leake--Li pair
estimate is the stronger
local input for this application. PAIR1 provides an alternative
pair argument. The column prediction estimates and the CM/CN
exposure implications are the separate deductions considered here.
No priority claim is made for the single-spin or pair inputs.
