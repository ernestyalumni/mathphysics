# YM-PAIR1a. Actual pair odds and parallel-color exposure on the Wilson ring

## Result and dependency

A bound on maximal correlation of one actual Wilson pair gives two
different variance comparisons. The sum of the two conditional-mean
projections has norm at most \(1+r\) on centered joint functions when
the pair correlation is at most \(r\). For a score of one link alone,
observing its partner leaves at least \(1-r^2\) of its variance.
Both statements extend to the parallel colors of R552cm under their
common exterior conditioning.

**Analytic application, independent application review pending.**
The numerical constants below use the all-field bound in PAIR1
(ebbbac6eb720515635fc76a3985647b3f8a406db, Section 4), accepted
in the independent paper review f0b0d6d5079e68652fc33e988d18f0f66737c61f.
The application proves the reductions for any such pair bound.
In the notation of R552cn (66889ec30, Sections 4–6), it
gives \(W_i(A)\ge(125/248)V_i(A)\) at every exterior and color
for \(119/50\le\beta\le12/5\). The needed estimates of full
slice exposure and its ratio to the CL score energy are open.

## 1. The pair input and its exact Wilson geometry

Write \(X,Y\) for two unit quaternions with their joint law
\[
    d\mu(x,y)\propto
       e^{b\cdot x+d\cdot y+\beta x\cdot y}\,d\sigma(x)d\sigma(y).
\]
Let \(\rho=\|E[\cdot\mid X]\|_{L^2_0(Y)\to L^2_0(X)}\), with
the actual marginals. The PAIR1 input is
\[
    \frac{\rho^2}{1-\rho^2}\le Q_\beta:=\frac{41\beta^2}{240},
    \qquad 119/50\le\beta\le12/5,
\]
for every pair of fields \(b,d\in\mathbb R^4\). Set
\[
   r_\beta=\sqrt{\frac{Q_\beta}{1+Q_\beta}},\qquad
   \alpha_\beta=\frac{1}{1+Q_\beta}=1-r_\beta^2.
\]
The interval gives \(Q_\beta\le123/125\),
\(r_\beta\le\sqrt{123/248}\), and
\(\alpha_\beta\ge125/248>1/2\). At the fixed target
\(\beta=11949/5000\) the exact value of the PAIR1 bound
is \(Q_\beta=5853922641/6000000000\).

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
factor of \(\beta\), so the fields in the PAIR1 hypothesis are those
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
The symmetric statement holds for an output-only test. Under the
PAIR1 input the local gap in (1) is at least
\(1-\sqrt{123/248}\), and the loss coefficient in (2) is at least
\(125/248\). Equation (2) uses the actual normalized pair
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
replaces the weak local factor in CN (6), throughout the stated
coupling interval and for all actual common exterior pins.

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
If the uniform coefficient \(\alpha_0=125/248\) applies on all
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

The PAIR1 bound applies only in the given bare
coupling interval, including the fixed target. A continuum
return using couplings outside this interval would additionally
need an appropriate loss estimate for those couplings.
The global gap, large-block shell correlation and mass gap
remain open.

## Sources and verification scope

- R552cl, pin 9087c4696, Sections 1–3 (score identity and bridge).
- R552cm, pin 00187bb1d, Sections 1–3 and 5 (parallel pair
  geometry, conditional product, and exposure criterion).
- R552cn, pin 66889ec30, Sections 4–6 (exterior variances
  and finite reverse comparisons).
- PAIR1, pin ebbbac6eb720515635fc76a3985647b3f8a406db,
  Sections 3–4 (the only new local numerical input). Independent
  same-family paper review ACCEPT,
  f0b0d6d5079e68652fc33e988d18f0f66737c61f, tracker 2848.

All reductions in this note are Hilbert-space and Wilson
incidence calculations. Independent application review remains
pending. No field acquisition or numerical experiment was used.

## Literature provenance (tracker 2857)

The single-spin round-gradient Poincare inequality, spherical tilt
moment/covariance identities and Riccati bounds used by PAIR1
are established ingredients in Bhattacharjee, Bhattacharya and
Lockwood, [*Mass Gap of Four-Dimensional Lattice Yang–Mills Theory
for Every Compact Simple Group*, v4](https://hexagonmath.org/pdf/2610.00341v4),
Lemmas 122–123 and Appendix J. These inputs were independently
rederived in the PAIR1 research notes before this literature
provenance was recorded. The pair and column prediction estimates
and the CM/CN exposure implications are the separate mathematical
deductions considered in this research lane. No priority claim
is made for the single-spin inputs.
