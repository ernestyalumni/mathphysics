# YM-CM4. Flat posterior coercivity for the actual native predictor

## Result and scope

This is a paper deduction following CM3 at `2ce3c9dfd\), using
the same November source pin
`c1bb5a5566b2bad9d593980d470439f815895317`. It derives the
actual flat Min/Best prediction derivative directly from the
quaternion stationarity equation, and gives a volume-independent
finite-lattice coercivity estimate for its combined observation
and curvature form in a residual root-tree gauge. The actual
preceding representative's flat Hessian satisfies an explicit
conditional lower bound. The additional numerical inequality
needed for positivity is stated below.

The observed output is exactly the flat identity field, the
preceding field is expanded at the flat identity, and every
perturbation is considered in the finite-regulator smooth
neighborhood of that reference only. This result does not
control the full nonflat conditioned posterior, large-field
states, or a weak Poincare defect on the actual coarse law.
No measurement or Lean verification. New paper proof pending
independent-family review.

## 1. Exact first derivative of the native prediction

Work with fundamental SU(2) and identify its normalized tangent
color space with the imaginary quaternions. For a fine tangent
one-cochain \(A\), use the line integrals on oriented routes in
the ordinary Abelian sense, with the prescribed signs. Denote its
plaquette coboundary by \(dA\), the straight coarse-root
line-integral map by \(R A\), and the derivative of the actual
stochastic prediction at flat by \(P A\). In a neighborhood of
flat, all Min and Best branches used in the relevant finite region
are strict, as in CM3 §3. In particular no tags are used in the
derivative of the actual kernel.

For one patch let \(T'_{uv,\ell}\) be the line integral of
\(A\) along the axis-order route from \(u\) to \(v\);
\(A'_u\) in this paragraph denotes the line integral on the
fixed canonical root-to-\(u\) route, not a derivative of the
one-cochain. Write
\(E'_{uv,\ell}=A'_u+T'_{uv,\ell}-A'_v\) for the derivative
of the triangular loop holonomy. Reversing both the
route and the order of its axes negates this derivative.
All orders have the same averaging measure in
`RG/Patch.lean:106–109`.

The unanchored mean-rotated Min solution \(g_u\) satisfies
the stationarity equation CM3 (9). At flat all \(g_u=1\),
the real mean has first derivative zero, and the linear
response \(B_u\) itself vanishes. Its data derivative is
\[
 B'_u=(2MO)^{-1}\sum_{v\ne u,\ell}
                        (-E'_{uv,\ell}+E'_{vu,\ell})
      =-\mathop{\mathrm{avg}}_{v,\ell} E'_{uv,\ell}.
\]
Here \(M\) is the number of patch points and \(O\) the
number of axis orders. The second equality uses the reversal
permutation of those orders, including the zero self-loop.
The derivative of normalize at 1 fixes the imaginary tangent.
Consequently \(g'_u=B'_u\). Anchor by subtracting \(g'_0\)
as in CM3, and multiply by the canonical route frame. This
gives the exact selected frame derivative
\[
        h'_u
       =\mathop{\mathrm{avg}}_{v,\ell}
                      (T'_{0v,\ell}-T'_{uv,\ell}).              \tag{1}
\]
The choice of canonical \(A'_u\) has canceled. The formula
also respects the anchored gauge convention: for a pure
gradient, each line integral is the difference of its
endpoint scalars, so the frame derivative is the corresponding
root-to-site difference.

The connector `RG/Block.lean:34–37` has derivative
\[
 Y'_e(u)=h'_{x}(u)
       +\sum_{j=0}^{L-1} A_{\mathrm{embed}\,x+u+j\hat a,a}
       -h'_{x+\hat a}(u),\qquad e=(x,a).
\]
The Best predictor is the normalized weighted quaternion
connector mean. At flat its mean is 1, and its derivative is
the weighted imaginary tangent. Thus
\[
                 (P A)_e=\sum_u\omega_u Y'_e(u).               \tag{2}
\]
The weights are the source's nonnegative roll weights,
`RG/Patch.lean:79–91`, and sum to 1.
Equations (1)–(2) identify the linear map of the actual frame
objective and connector, without replacing the stochastic
construction by a root-path approximation.

## 2. A curl bound for the difference from the straight root map

Let \(L=a_k/a_{k+1}\) be the block ratio, \(J=J(k+1)\),
and \(r=(J+3)L\). All link and plaquette norms in this proof
are sums of squared Euclidean color norms with one copy per
positive link or elementary face.

The triangular route reduction of CM3 (1), differentiated
at flat, gives
\[
     |E'_{uv,\ell}|\le 128r^2\delta_x,\qquad
 \delta_x=\max_{p\text{ internal to patch }x}|(dA)_p|.
\]
The difference between \(h'_u\) and the canonical frame
derivative is \(B'_u-B'_0\), so its norm is at most
\(2\cdot128r^2\delta_x\). At the two endpoints of a coarse
bond this costs at most \(4\cdot128r^2\delta_e\), where
\(\delta_e\) is the maximum plaquette curl in the union of
their patches. Commuting the connector steps through its
canonical axial route costs another \(4rL\delta_e\) as in
CM3 §3. Finally the Best weights in (2) sum to one. Therefore
\[
              |(PA)_e-(RA)_e|
                \le (512r^2+4rL)\delta_e
                \le 516r^2\delta_e .                            \tag{3}
\]
This is sharper than differentiating the global nonlinear
bound (7) of CM3, because the exact flat derivative is a
linear weighted mean.

For each fine plaquette base site there are at most
\((2J+7)^4\) embedded coarse roots in sup-distance at most
\(r=(J+3)L\): in each coordinate the interval of length \(2r\)
contains at most \(2(J+3)+1\) coarse grid positions. Each root
is incident to eight positive coarse bonds (counting incoming
and outgoing incidences). Hence a fine plaquette can belong
to the union of endpoint patches of at most \(8(2J+7)^4\)
coarse bonds. Periodization can only reduce this count.
Squaring (3), replacing the maximum square by the sum over
that local union and interchanging finite sums gives
\[
     \|PA-RA\|^2\le C_P\|dA\|^2,\qquad
       C_P=8(2J+7)^4(516r^2)^2.                                \tag{4}
\]
This bound includes all fine link variables, not just
coordinates of an averaged gauge or a selected active tree.

## 3. Local block tree gauge and uniform quadratic coercivity

The odd ratio \(L\) makes the fine spatial cubes of integer
offsets \(-(L-1)/2,\ldots,(L-1)/2\) about the embedded coarse
roots a partition of the four-dimensional fine torus.
Choose the canonical coordinate-order tree in each block.
For a fine vertex \(v\) let \(\phi(v)\) be the line integral
of \(A\) along its canonical path from its block root.
This is zero at each root. Define the gauge representative
\[
            A^g_{v,w}=A_{v,w}+\phi(v)-\phi(w).
\]
It sets the canonical tree links to zero. Every fine link
inside a block is now an integral around a closed path of
length less than \(4L\). Every positive fine link crossing
to the adjacent block in the coordinate direction \(a\) is
\(RA(x,a)\) plus a closed loop of length less than \(5L\),
inside the rectangular union of those two blocks.
This follows by adding the two endpoint canonical tree paths
and subtracting the root-to-root straight coarse path.
All routes are interpreted on the cover and then periodized,
including blocks meeting the seam. The same axis swap
argument of CM3 §1 reduces these closed paths using at most
\(13L^2\) elementary plaquettes, all within the indicated
rectangle. The bound also covers cancellation or repeated
plaquettes.

Let \(\widetilde{RA}\) assign \(RA(x,a)\) to the \(L^3\)
positive fine links crossing the corresponding coarse block
face and zero to each internal fine link. Thus
\(\|\widetilde{RA}\|^2=L^3\|RA\|^2\).
The residual \(|A_e^g-\widetilde{RA}_e|\) at every fine link
is bounded by \(13L^2\) times the max curl magnitude in
its respective rectangle. Squaring bounds it by
\(169L^4\) times the sum of squared curls there.

For internal links a block has at most \(4L^4\) positive
links and an internal plaquette belongs to only its own
block. For crossing links each positive coarse face has
\(L^3\) crossings, and a fine plaquette belongs to at most
eight such pair-block rectangles: its base site lies in
one block, and for each axis an adjacent pair containing
that block has only the outgoing or incoming choice.
Consequently
\[
 \|A^g-\widetilde{RA}\|^2
    \le169L^4(4L^4+8L^3)\|dA\|^2
    \le2028L^8\|dA\|^2 .
\]
Combining the squared triangle estimate with (4) gives
\[
 \boxed{\quad
     \|A^g\|^2\le 4L^3\|PA\|^2+C_D\|dA\|^2,\qquad
        C_D=4056L^8+4L^3 C_P .
          \quad}                                               \tag{5}
\]
The tree gauge gradient is zero at every embedded root.
Both \(RA\) and \(PA\) are invariant under such a residual
gradient. For \(RA\) this follows by telescoping endpoints;
for \(PA\) it follows from (1)–(2), or by differentiating
the exact native gauge covariance with the coarse gauge
values equal to the identity. The curl is also unchanged.
Thus (5) is a coercivity inequality on the residual gauge
quotient. It controls the harmonic fields: if \(dA=0\) and
\(PA=0\), the tree representative \(A^g\) vanishes.
There is no translation-zero-mode exception at fixed coarse
output in this quadratic statement. The constants are
independent of the fine or coarse torus side (at fixed
\(L,J\)).

## 4. Flat Hessian of the actual preceding representative

For the actual preceding \(U=Y_{k+1}\) representative
\(R_{k+1}\), use its \(\beta\), clip direct coefficient
\(c_{\mathrm{dir}}>0\), path loop bound \(\Lambda\), regular
allowance \(\delta_{\mathrm{reg}}\), threshold \(t_0>0\),
and support parameters \((B,\kappa)>0\) at level \(k+1\).
At every fixed finite regulator there is an open all-good
neighborhood of identity in which every plaquette chord is
strictly smaller than the threshold. There all masks are
inactive, every row gate `kept` is true, and the forced
gas is exactly 1 by `RG/Activities.lean:135–146\).
Therefore the gas contributes no derivatives in this
neighborhood.

For the direct clipped plaquette term the flat Hessian is
\(\beta c_{\mathrm{dir}}\|dA\|^2\). The transported row-square
term contributes a nonnegative quadratic form. Cubic and
quartic atoms contribute zero to the second derivative since
every curvature slot vanishes at flat. For a degree-two
loop atom of magnitude \(\sum|\mathrm{coeff}|\), its
Hessian is twice the corresponding bilinear product of
the two first curvature slots. Each first slot equals the
translated rotated plaquette curl:
`Gauge/Curvature.lean:75–94` gives the normalized first
curvature variation; the transported slot definition is
`RG/PathActions.lean:24–43`, and the derivative of
transport multiplying a zero curvature contributes nothing.
For each translated loop product, Cauchy–Schwarz in the
anchor sum bounds the absolute form by \(\|dA\|^2\)
times its coefficient magnitude. Summing and using the
absolute \(\Lambda\) budget in
`RG/PathActions.lean:160–165` gives loop Hessian absolute
value at most \(2\Lambda\|dA\|^2\). The same estimates hold
after every signed orientation and its average
(`PathActions.lean:223–229\)). Term-wise differentiation
is valid in the fixed finite all-good neighborhood:
the path/atom length moments needed for derivatives of
order up to two are absolutely summable by the exponential
length weights. The resulting principal lower bound is
\[
                  (\beta c_{\mathrm{dir}}-2\Lambda)\|dA\|^2.   \tag{6}
\]
The nonnegative row form was discarded, making (6)
conservative.

For the regular derivative budget write \(b_i\ge0\) for the
coefficients supplied by
`RG/Activities.lean:98–101`, anchored at \(x_i\) with
support \(X_i\). The actual masked payload is the unmasked
regular function in this neighborhood. Restrict the varying
fine cochain to links with both endpoints in \(X_i\);
the other links do not affect the value, since the regular
function is pointwise local on \(X_i\). If the maximum
tangent norm over those internal links is \(m_i>0\),
the scaled direction \(t_0 A^g/m_i\) satisfies the
source's `dirBound`. The second derivative estimate at
`RG/Masks.lean:142–167` gives
\[
        |E_i''(A^g,A^g)|
           \le (b_i/t_0^2)\sum_{e\text{ internal to }X_i}
                                            |A^g_e|^2 .
\]
If there are no varying internal links the derivative is
zero and the bound remains valid. The second derivative
on a single left angular direction is exactly the ordinary
second derivative along its one-parameter group curve.
The bound applies throughout the small all-good interval
with the same direction, so absolute summation also
justifies taking these derivatives in the additive series.

If \(e\) is internal to \(X_i\), its base \(v\) and the
anchor \(x_i\) both belong to \(X_i\). The connected cover
diameter bound from CM1 gives
\(\mathrm{coverNumber}(B,X_i)\ge d(v,x_i)/(2B+1)\).
Thus the weighted regular budget gives, for each fixed
anchor \(x\), a bound
\(\delta_{\mathrm{reg}} e^{-\gamma d(v,x)}\) on the total
\(b_i\) of its terms reading \(e\), with
\(\gamma=\kappa/(2B+1)\).
Summing over anchors, using the lattice shell count
\((2m+1)^4-(2m-1)^4=64m^3+16m\) for \(m\ge1\),
\[
 \begin{split}
 |\mathrm{additive}''(A^g,A^g)|
       &\le \epsilon_R \|A^g\|^2,\\
 \epsilon_R&=\frac{\delta_{\mathrm{reg}}}{t_0^2} W(\gamma),
 \quad W(\gamma)=1+\sum_{m\ge1}(64m^3+16m)e^{-\gamma m}.
                                                               \tag{7}
 \end{split}
\]
Again periodization does not increase the lattice shell
counts. The function \(W(\gamma)\) is finite for
\(\gamma>0\) and bounded by a constant times \(1+\gamma^{-4}\)
(by bounding the two geometric moment series).

All these prior action terms are gauge invariant. At flat
they have zero first derivative: invariance under common
global SU(2) conjugation forces every linear derivative in
the three-color adjoint directions to vanish. Equivalently
one can already work along the gauge representative \(A^g\)
and then use gauge covariance and the vanishing first
derivative to transfer its quadratic form to the residual
gauge quotient. The forced gas is locally constant and
has no chart term at identity.

## 5. Flat full-posterior Hessian and a sufficient numerical test

Now condition on the full observed \(V=1\) at level \(k\).
At \(U=1\), every coarse prediction equals 1 and the strict
Min/Best branches have unused normalized tags. The log likelihood
near this point is exactly the sum of its ordinary independent
one-bond noise log densities at the deterministic prediction.
Its negative Hessian contribution to the conditional action is
\[
                           \rho\|P A\|^2,\qquad
               \rho=\beta\,\mathrm{kernel.penalty}>0.            \tag{8}
\]
Indeed for a unit quaternion path \(q(t)\) with \(q(0)=1\),
\((1-\Re q)''(0)=|q'(0)|^2\). No perturbation of a tag
weight occurs within this strict deterministic chart.
The conditional action is the prior action plus negative
log likelihood, up to a constant depending only on \(V\).

If \(c_0=\beta c_{\mathrm{dir}}-2\Lambda>0\), (5)–(8) give
the volume-uniform flat quadratic bound on the root-tree
representative
\[
 \begin{split}
 \mathrm{Hess}_{U=1}\big(-\log p(U\mid V=1)\big)[A^g,A^g]
       &\ge \lambda_{\rm flat}\|A^g\|^2,\\
 \lambda_{\rm flat}
       &=\min\{c_0/C_D,\ \rho/(4L^3)\}-\epsilon_R .
                                                               \tag{9}
 \end{split}
\]
A positive right-side coefficient is an explicit sufficient
condition for positive definiteness of the actual aligned
flat conditional Hessian on the residual gauge quotient.
It uses the exact Min prediction derivative (1)–(2) and the
actual clipped prior including its regular and loop terms.
It does not use a surrogate projected factor-two map or
drop the regular terms at nonzero coupling.

As one possible sufficient stage regime, if
\(L,J,c_{\mathrm{dir}}^{-1},B,\kappa^{-1}\) are
\(\widehat\beta_{k+1}^{o(1)}\) along weak stages, and the
coupling band and usual schedule allowances of
`RG/History.lean:70–77,209` hold, then \(C_D\) is
\(\widehat\beta_{k+1}^{o(1)}\),
\(\Lambda=\widehat\beta_{k+1}^{o(1)}\),
\(c_0=\widehat\beta_{k+1}^{1-o(1)}\) from below, and
\(\rho\) has order \(\widehat\beta_{k+1}\) for the fixed
positive kernel penalty. The regular error is at most
\(\widehat\beta_{k+1}^{-1/10+o(1)}\), since
\(\delta_{\mathrm{reg}}=\widehat\beta^{-11/10}\),
\(t_0=\widehat\beta^{-1/2}\mathrm{monitor}\), and \(W\) has
the polynomial bound above. Hence (9) is strictly positive
eventually in that regime. This paragraph is conditional
on the listed stage sizes; it makes no assertion that a
particular producer has already supplied all those
subpower relations. In particular the small direct coefficient
and all-address budgets must remain the actual ones above.

This is a positive flat Hessian, not a uniform convexity or
local reset theorem in the compact full conditioned law.
At nonflat observed values the likelihood Hessian has an
additional mismatch term
\[
 \rho |Q'_e|^2-\rho\langle V_e-Q_e,Q''_e\rangle
\]
in each deterministic chart, which can be indefinite.
At arbitrary full outputs the chosen reference need not be
near aligned flat, and the chart may have fallback tags or
nonempty forced-gas inventories. To establish CM2's
conditional covariance or curvature-tail estimates a
uniform comparison to these conditional forms and control
of compact chart exits are still required.
