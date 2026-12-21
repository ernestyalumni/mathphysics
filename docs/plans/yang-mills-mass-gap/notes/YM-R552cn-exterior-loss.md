# YM-R552cn. Loss at arbitrary Wilson pair pins and the cost of exposing a slice

## Result

For any exterior in CM, the variance lost on one
pair is at least \(1/(1+1600\pi^2\beta)\) times its
input variance. The order in the coupling is sharp.
The same price works for any number of pairs on
their jointly exposed variance. A separate comparison
bounds this exposure from below using a conditional
temporal overlap and spatial cuts. Its size dependence
still precludes the required continuum estimate.

## Labels

**Conjectured** pending review. **Source-claims** for
CM `00187bb1d` Sections 1–3, the tilt identities in CK
and the CL score experiment. We give the paper proof
including the weighted disk estimate. No priority
claim is made for the inequalities used in isolation.

## Evidence

### 1. Target and two-dimensional reduction

Take the conditional Wilson pair of CM (2),
\[
  \mu(dx,dy)\propto\exp\{\beta(b\cdot x+x\cdot y+d\cdot y)\}
                                  \,dx\,dy ,
  \qquad |b|,|d|\le5,                                          \tag{1}
\]
on two unit three-spheres with probability Haar.
Let \(\rho\) be the norm of conditional expectation
between the centered marginal spaces in \(L^2\).
We show for every \(\beta\ge0\) and all such fields
\[
                  1-\rho^2\ge\frac{1}{1+1600\pi^2\beta}.        \tag{2}
\]

Choose a two-plane containing both fields, with the
first coordinate along \(d\) when nonzero. Write
\(z=(s,t)\) for the projection of \(x\) and
\[
 w=1-|z|^2,\quad x=(z,\sqrt w\,\xi),\quad
 R=|d+x|=\sqrt{(|d|-1)^2+2|d|(1+s)},\quad \xi\in S^1 .
\]
In particular \(R\ge\sqrt w\). Haar projects to
uniform area on the disk with independent uniform
\(\xi\). The metric on the disk coordinates is
\(I+zz^T/w\) of determinant \(1/w\), while the
circle contributes \(w\) to the determinant.
Under the input marginal the circle stays uniform.
The disk density is
\[
             h(z)\propto e^{\beta b\cdot z}c(\beta R),
      \qquad c(v)=\int_{S^3}e^{v x_1}\,dx .
\]
This density is log-concave. Indeed
\((\log c)'=r_1\) and \(r_1(v)/v\) decreases by
the positive-series calculation of CK Section 3.
Thus \(\log c(\sqrt a)\) is concave for \(a\ge0\)
including zero by continuity. Here \(R^2\) is affine
in \(s\). The dimension of the projection matters
both for its exact density and for the connected
circle left over.

### 2. A weighted disk inequality

Let \(K\) be the disk or a convex truncation by a
half-plane of positive area, and \(h\) a positive
continuous log-concave probability density on \(K\).
For a bounded function \(m\) smooth in the interior,
\[
       {\rm Var}_h(m)\le 8\pi^2\int_K w|\nabla m|^2 h.           \tag{3}
\]
Use independent points \(z,z'\) and
\(z_v=(1-v)z+vz'\). For \(0<v<1\),
\(w(z_v)\ge v(1-v)|z-z'|^2\). Integration on the
segment and weighted Cauchy–Schwarz give
\[
 |m(z)-m(z')|^2\le
 \pi\int_0^1
      \frac{w(z_v)|\nabla m(z_v)|^2}{\sqrt{v(1-v)}}\,dv .
\]
For \(v\le1/2\) the density of \(z_v\) is at most
\((1-v)^{-4}h\). In fact, writing \(H=\max h\),
\[
 h(z)h(z')\le h(z_v)H^v h(z')^{1-v}.
\]
The transformation from \(z\) to \(z_v\) costs
\((1-v)^{-2}\) in area. For a maximizer \(z_*\),
integrate \(h((1-v)z'+vz_*)\ge H^v h(z')^{1-v}\)
to pay at most another \((1-v)^{-2}\). Exchange
the samples on the other half. Thus a factor of
16 suffices throughout. Average the segment bound,
divide by two and integrate the remaining weight
to obtain (3).

For our \(h\), if \(\beta\ge128\), we claim
\[
 {\rm Var}_h(m)\le(1536\pi^2+1)
                    \int wR|\nabla m|^2 h .                     \tag{4}
\]
If \(||d|-1|\ge1/32\), use \(R\ge1/32\) in
(3). Otherwise put \(\delta=1/4096\). On the core
\(s\ge-1+\delta\), \(R\ge1/64\). Let \(a\) be
the mean on the core. By (3) with the normalized
restriction, the integral of \((m-a)^2 h\) on
the core is bounded by \(512\pi^2\) times the
weighted energy there.

In the strip \(s\le-1+2\delta\), \(R<1/20\) since
\(R^2\le1/1024+4(33/32)\delta\).
The density increases along \(s\) at fixed \(t\) because
\[
       \partial_s\log h=\beta(b_1+|d|r_1(\beta R)/R)>0 .
\]
Indeed \(r_1(\beta R)/R\ge20r_1(\beta/20)>15\)
by CK monotonicity and the lower bound
\(r_1(v)>1-3/(2v)\) for \(v>3/2\) in CM Section 2.
At zero use the limiting ratio.

For a point in the cap \(s<-1+\delta\), shift to
\(s+\delta\) in the core keeping \(t\) fixed.
Along the shift write \(l=-\sqrt{1-t^2}\). Then
\(w(v,t)=(v-l)(-l-v)\ge v-l\) since both \(l\)
and \(v\) are near the left edge. In particular
\(wR\ge(v-l)^{3/2}\) there. Cauchy–Schwarz gives
\[
 h(s,t)|m(s,t)-m(s+\delta,t)|^2
   \le \frac{2}{\sqrt{s-l}}\int_s^{s+\delta}
                   wR\,|\partial_s m|^2 h\,dv ,
\]
with the integrand at \((v,t)\), using monotonicity
of \(h\). The prefactor integrates over the cap
at each fixed \(t\) to at most \(4\sqrt\delta\).
After squaring the comparison to \(a\), the cap
therefore costs at most twice the core integral of
\((m-a)^2 h\) plus \(8\sqrt\delta\) times the full
weighted energy. This proves (4).

### 3. From disk energy to pair contraction

For a smooth \(F(x)\), take \(m(z)\) to be its
circle mean. The metric in Section 1 and Jensen give
\(w|\nabla m|^2\le\mathbb E_\xi|\nabla_{S^3}F|^2\).
The variance on the circle is bounded by
\(4\pi^2 w\mathbb E_\xi|\nabla_{S^3}F|^2\), by
integrating the angular derivative over at most a
full circle and applying Cauchy–Schwarz. Since
\(w\le R\), total variance yields for \(\beta\ge128\)
\[
           {\rm Var}_\mu F(x)
               \le 1600\pi^2\,\mathbb E_\mu R|\nabla_{S^3}F|^2. \tag{5}
\]
For every \(\beta\) the same reasoning with (3)
gives \(12\pi^2\mathbb E_\mu|\nabla_{S^3}F|^2\)
without the weight.

Apply these estimates to \(F(x)=\mathbb E[f(y)\mid x]\).
This is smooth for \(L^2\) input by the compact positive
densities and differentiation of the tilt at fixed
regulator. In each unit tangent direction \(v\),
its derivative is
\(\beta\,{\rm Cov}(f(y),v\cdot y\mid x)\).
The tilt at \(y\) has radius \(\beta R\), so
\[
 |\nabla_{S^3}F|^2
       \le\beta^2\min\{1,1/(\beta R)\}
                             {\rm Var}(f(y)\mid x).
\]
Use the first bound at zero and take a supremum
over directions, with no dimension multiplier.
For \(\beta\ge128\) the factor \(R\) in (5) cancels
the denominator. For smaller \(\beta\) use
\(12\pi^2\beta^2\le1600\pi^2\beta\). In either case
\[
       {\rm Var}\,F\le1600\pi^2\beta
                             \mathbb E{\rm Var}(f(y)\mid x).
\]
Total variance and equality of the two adjoint
norms prove (2). At the realizable CM pins \(b=d=0\),
linear coordinates give
\(1-\rho^2\le1-r_1(\beta)^2\le3/\beta\).
Thus the dependence on \(\beta\) in (2) has the
right large-coupling order even though the constant
is loose. No fixed positive all-pin bound follows.

### 4. Three different variances on the original ring

Use the exact CM Section 1 lift \({\cal M}\) of
each CL score \(g=g_i(Z_i)\). It is the mixture of
the Wilson law conditioned on the reveal history
and the law conditioned also on the chosen probe,
with weights \(1-\theta,\theta\). Retain the same
brackets, including their \((1-\theta)d\theta\)
weight. Write \(X=Z_i,\ Y=Z_{i+1}\) **locally in
this section and the next** for consecutive whole
spatial slices strictly after the probe slice.
Let \(O\) be every link other than the spatial
links of \(X\), so \(Y\) is included. For a CM
color \(A\), let \(H_A\) exclude just the input
and output spatial pairs on \(A\) from the full
field. Define
\[
 \begin{split}
 L_i &= E_i-E_{i+1}
       =\langle\mathbb E_{\cal M}{\rm Var}(g\mid Y)\rangle,\\
 U_i &=\langle\mathbb E_{\cal M}{\rm Var}(g\mid O)\rangle,\\
 W_i(A)&=\langle\mathbb E_{\cal M}
                      {\rm Var}(g\mid O,X_{A^c})\rangle,\\
 V_i(A)&=\langle\mathbb E_{\cal M}{\rm Var}(g\mid H_A)\rangle .
 \end{split}
\]
The first line is CL (4). All conditional variances
use \({\cal M}\). In particular the old \(V_i(A)\)
forgets the paired output links, while \(W_i(A)\)
observes them. One has
\[
 \frac{V_i(A)}{1+1600\pi^2\beta}
       \le W_i(A)\le U_i\le L_i,\qquad W_i(A)\le V_i(A).          \tag{6}
\]
The upper bounds follow from conditioning. For the
lower bound observe that \((H_A,Y)\) gives exactly
\((O,X_{A^c})\). At fixed \(H_A\) the pairs factor
as in (1) even in the mixture since all earlier
readings are functions of \(H_A\). Apply (2) in
the orthogonal expansion of CM (4). A term depending
on any nonempty set of centered inputs transmits
at most the product of the squared norms on that
set, and hence loses at least the fraction in (2).
No good-field restriction or exception count enters
(6). One can still use the stronger CM coefficient
on terms touching good pairs.

### 5. A finite comparison in the other direction

The following also gives a positive lower bound on
the exposed variance in terms of the actual loss.
It illustrates where the size costs enter. Let \(m\)
be the number of spatial links on the slice and
\(n\) its largest side in lattice units. Then
\[
 \max_A V_i(A)\ \ge\ \max_A W_i(A)
    \ \ge\ \frac{e^{-36\beta n^2}}{2m^2} U_i,\qquad
 U_i\ \ge\ e^{-4\beta m} L_i.                                   \tag{7}
\]
Here the colors cover all spatial links.

**Temporal conditioning.** Fix a probe, history,
prior and \(Y\). Draw \(x,x'\) independently
from the conditional input slice law \(\pi\).
Let \(K_x\) be the law of the additional exterior
\(O\setminus Y\) given \(x,Y\) and let
\(\bar K=\int K_x\,d\pi(x)\). The exact expression
for \(U_i\) replaces each pair weight
\((g(x)-g(x'))^2/2\) in \(L_i\) by itself times
\[
  \int \frac{dK_x}{d\bar K}\frac{dK_{x'}}{d\bar K}\,d\bar K
  \ \ge\ \left(\int\sqrt{dK_x\,dK_{x'}}\right)^2
  \ \ge\ \exp\left[-2\beta\sum_e|x_e-x'_e|\right].               \tag{8}
\]
Average over the actual \(Y\) under the mixture
and use the original brackets. The first expression
is Bayes with two independent posterior draws
and the inequality is Cauchy–Schwarz as in CL (5).
For the last step, all dependence of the exterior
density on \(x\) comes from the incoming and outgoing
temporal faces. Each spatial link meets two. Spatial
faces on \(x\) itself cancel from normalized
exterior probabilities. To check this also for
a singular pinned probe, use the conditional law
of \(X\) **given** \(O\) first. Its Wilson density
has the same normalizer as a function of \(O\)
for all values \(x\) being compared. Thus Bayes
gives the stated \(x\)-dependence relative to one
common exterior reference, which can include
singular components. The log ratio has range
at most \(4\beta\sum_e|x_e-x'_e|\). Use the
affinity estimate of CL Section 3. Chords are
at most two, proving the last bound in (7).
The first integral in (8) retains the actual
denominator. The range bound can lose substantially
even for independent spatial spectators.

**Spatial conditioning.** Fix \(O\). The law
\(\sigma\) of \(X\) has spatial Wilson faces and
arbitrary single-link fields from the two neighboring
times. Order the links by increasing base layer in
the first spatial direction, arbitrarily within
a layer. Any prefix cut crosses at most \(9n^2\)
spatial faces, meaning faces using both parts.
Indeed a crossing face must be based in the
current layer, its predecessor or the periodic
seam layer. There are three positive face types
and at most \(n^2\) bases per layer.

Draw \(x,x'\) independently from \(\sigma\) and
form \(z_k\) by replacing the first \(k\) links of
\(x\) by those of \(x'\). Keep the complementary
configuration as well. The exchange has unit Haar
Jacobian. Relative to two fresh \(\sigma\) draws
the joint density is at most \(e^{36\beta n^2}\).
Single-link weights cancel, uncut faces cancel and
each crossing face costs at most \(4\beta\) in the
log ratio of the two-copy weights. This bound also
holds for the first marginal.

At switch \(k\), subtract the same conditional mean
of \(g\) given the other links of \(z_k,z_{k-1}\)
under \(\sigma\). The expected squared difference
is at most \(4e^{36\beta n^2}\) times the mean
one-link conditional variance under \(\sigma\).
Cauchy–Schwarz over the \(m\) differences and the
two-copy variance identity now give
\[
 {\rm Var}_\sigma(g)\le 2m e^{36\beta n^2}
      \sum_e\mathbb E_\sigma{\rm Var}_\sigma(g\mid X_{e^c}).
\]
After integrating over \(O\) and the brackets,
each term is at most \(W_i(A)\) for the color
containing \(e\), by conditioning on fewer links.
This proves (7). The construction only bounds
the cut cost on the spatial slice. It does not
charge the entire four-volume to a spatial update.

### 6. Implication and limits

With all coordinates retained and with \(J_D\)
as in CL, (6) gives an alternative to CM (9).
In the notation there it suffices that, for some
\(d>3,\ c_D,\lambda_D>0\), on steps of total
physical duration at least \(\lambda_D P\),
\[
 \max_A W_i(A)\ge c_D a_* E_i (E_i/P^3)^{1/d}.                  \tag{9}
\]
One can replace the left side by
\(\max_A V_i(A)/(1+1600\pi^2\beta)\) at all pins.
Then the inverse power increment in CM Section 5
gives \(J_D\le[d/(c_D\lambda_D)]^d P^{3-d}\).
For (9) require every sufficiently late issued period
and then all sufficiently late cutoffs at that
period. Take the cutoff first and the same outer
return next. Fit each sufficiently large fixed \(D\)
to the full support and delays as in CJ Section 3
before those limits, increasing the translation
only afterward.

Equation (7) is a comparison with \(L_i\), itself
unknown. Its finite constants and the comparison
alone do **not** prove (9). In particular one cannot
plug (7) into (6) to create loss out of an upper
bound on the same loss. A positive fraction of
an unknown quantity is still missing a lower bound
in terms of \(E_i\).

### Source checks

Displayed in the terminal from the worktree using the
indicated CM, CK and CL note paths.

```sh
git merge-base --is-ancestor 00187bb1d HEAD
sed -n '37,75p;134,164p;189,211p' "$FCM"
sed -n '91,119p;302,355p' "$FCM"
sed -n '60,75p;209,224p' "$FCK"
sed -n '214,249p' "$FCL"
```

## Not done / not checked

**GAP:** No size-uniform reverse comparison in (7)
or physical lower bound in (9). No proof of the
signed CI premise, measurement or gap conclusion.

## Resume here

Keep the pair bound (2) separate from the cost of
freezing temporal and spatial neighbors. In (8)
test cancellation with the conditional mixture
denominator retained on spatially separated
regions. For the spatial part compare the true
two-copy cut density against the variation of
the score across that cut.
