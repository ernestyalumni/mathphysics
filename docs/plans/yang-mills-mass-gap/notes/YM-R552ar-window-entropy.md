# YM-R552ar. Finite windows and a specific entropy test

## Result

The two physical inputs of R552aq can be restricted to ordinary
output marginals on windows of physical side of order
\(\log^2(1/a_k)\). The influence input follows from a small
specific relative entropy to any positive reference of bounded
physical interaction range. This comparison loses one window
volume and requires no control of a global likelihood ratio.
It leaves the variance input on the actual windows separate.

## Labels

**Conjectured** for this conditional reduction using R552aq
at `8017ae9af` and its source assumptions. **Source-claims**
for the native push and OS setup. No physical estimate of
either input.

## Evidence

### 1. Windows and local premises

Use the same opening \(k<N\), schedule, law \(\nu\), translated
cubes \(V_x\) of side \(n\), fixed \(H\), collars \(C_x\)
of thickness \(Hn\), and oscillation conventions as in R552aq.
The output law is translation invariant by the ordinary fine
start and the aligned translations at each step.
Let \(s_k=\log(1/a_k)\), \(R=\lceil s_k^2\rceil+H+10\).
Use periodic distance with all indicated windows eventually
fitting. Write \(V_x^{+b}\) for the enlargement by \(bn\) cells
in all directions. Use the two window sizes
\[
 \Lambda=V_0^{+R},\qquad W_x=V_x^{+2R},\qquad
                   w=(4R+1)n
\]
where \(w\) is the side of \(W_x\). All cells contain the four
positive bonds based at that site. We may translate \(\Lambda\).
Write \(\nu_\Lambda\) for its ordinary marginal with **no**
external pins. On it use the projections \(P_x^\Lambda\)
that resample \(V_x\cap\Lambda\) given the rest of \(\Lambda\).
Empty intersections contribute zero to the energy.

Assume for continuous real invariant \(u\) on this marginal
\[
 \omega\,{\rm Var}_{\nu_\Lambda} u
 \le n^{-4}\sum_x\left(\|(I-P_x^\Lambda)u\|_2^2+
                      \epsilon\,o_x(u)^2\right)                 \tag{1}
\]
with common \(\omega>0\) and nonnegative defect. Here oscillations
vary only \(V_x\cap\Lambda\). The full R552aq (7) implies this
by extending \(u\) without exterior dependence and conditioning
on less information, which increases mean residual variance.
We need only (1).

For \(D_x=W_x\setminus(V_x\cup C_x)\) put
\[
 \delta_W=\mathbb E_\nu{\rm TV}
    \left(\nu(V_x\mid C_x,D_x),\nu(V_x\mid C_x)\right).          \tag{2}
\]
This does not depend on \(x\). For every \(x\) with
\(V_x^{+H}\subseteq\Lambda\), one has \(\Lambda\subseteq W_x\)
by the side lengths. The analogous average error inside
\(\Lambda\) is at most (2) by conditional Jensen. With
\(\mathcal L=\limsup_h\limsup_N\) as in R552aq and along a
sequence of openings, require
\[
         \mathcal L(\epsilon+\delta_W)=o(a_k^b)
                         \quad\text{for every fixed }b>0.         \tag{3}
\]
The fitting periods and return thresholds can depend on \(k\).
R552aq (4)–(5) works unchanged for (2), conditioning only on
the specified prefixes within \(W_x\). The number of pairs
is at most \(16n^4 w^4\) by direct counting. The posterior
integrates over the rest of the torus.

### 2. Boundary charge and conclusion

Start the real test \(f\) in a box of fixed physical size near
the center of \(\Lambda\), so its support lies in \(V_0^{+R/4}\)
for all large \(k\), rounding distances to whole cells.
Only run collar updates \(K_x\) for active bases
\(\mathcal A=\{x:V_x^{+H}\subseteq\Lambda\}\), with
\(B=n^{-4}\sum_{x\in\mathcal A}(I-K_x)\).
Set \(A=n^{-4}\sum_x(I-P_x^\Lambda)\).
The weighted propagation bound R552aq (8) is unchanged for
\(u_v=e^{-vB}f\). Restrict the columns to active bases in the
Poisson average, using the number of active bases also in
its rate. The indicator and the bound \(Q=(2H+5)^4 e^{H+2}\)
still apply for all rows, including boundary intersections.

An inactive cube meeting \(\Lambda\) has base distance at
least \(R/2\) from \(Z_f\) in units of \(n\) for large \(R\).
Indeed some coordinate of its base lies outside
\([-(R-H)n,(R-H)n]\), whereas the corresponding coordinate
for a cube meeting the initial support lies within
\((R/4+2)n\) of zero. In the fitting regime these distances
use the same lifts. Thus for any bounded \(g\)
\[
 |\langle g,(B-A)u_v\rangle_{\nu_\Lambda}|
 \le\|g\|_\infty\,s_f O_f e^{Qv}
                  (\delta_W+e^{-R/2}).                          \tag{4}
\]
For active bases use (2) and R552aq (2). For the omitted
ones bound each projection residual by \(o_x(u_v)\) and
apply the weighted propagation estimate restricted to those
rows. In particular no conditional regularity is needed for
the artificial boundary of the marginal.

Use (4) with the centered \(u_v\) and then with the centered
second test, exactly as in R552aq (9)–(10). The same inequalities
hold with \(\delta_W+e^{-R/2}\) in place of \(\delta\).
The full projection term still vanishes for cubes missing the
second test. The approximation by gauge averaged continuous
functions works also on the marginal, using all site gauges
incident to the selected bonds. For the matched output words
take the first box to be the reflected one. Put
\(\eta_k=\mathcal L(\epsilon+\delta_W)+e^{-R/2}\).
Choose for large \(k\)
\[
       j_k=\left\lceil\sqrt{s_k\min(s_k^2,\log(1/\eta_k))}
                                                  \right\rceil .
\]
By (3), \(s_k=o(j_k)\), \(j_k=o(\log(1/\eta_k))\)
and \(j_k=o(R)\). The partner at delay \(2j_k\) still lies
inside \(\Lambda\) since \(na_k\ge\ell_->0\). Its pairing
is unchanged by marginalization. Now R552aq (12)–(14) give
the same centered spectral exclusion below
\[
             \omega/(2\max(1,Q,\omega)\ell_+)
\]
in schedule units. In particular the long moment is taken
at fixed \(k,j_k\) through both returns before increasing \(k\).
All grades in the determining grid family are still required.

### 3. Specific relative entropy is sufficient for (2)

Let \(M=L^4\) be the torus site count. Let \(\gamma\) be any
positive probability density relative to product Haar with
a finite real interaction of max-diameter at most \(Hn\)
in base cells. It may depend on the regulator. Write
\(d=M^{-1}{\rm KL}(\nu\Vert\gamma)\), using natural logarithms.
For \(L\ge2w\),
\[
  2\delta_W^2\le I_\nu(V_x;D_x\mid C_x)\le(2w)^4 d.               \tag{5}
\]
For the lower bound, conditional mutual information is the
average KL of the two conditionals in (2). KL dominates twice
TV squared by reduction to the event of positive density
difference and convexity of binary KL, whose second derivative
in its first probability is at least four. Apply Jensen.

For the upper bound put \(\lfloor L/w\rfloor^4\) disjoint
windows on the torus using consecutive intervals of length \(w\)
along each axis. Leave any unused space in the complement.
Retain their central cubes \(V_i\), and write \(U\) for **all**
cells outside the retained cubes. The collars and the remainder
of each window are observed in \(U\). No reference interaction
touches two retained cubes. Thus
\(\gamma((V_i)_i\mid U)=\prod_i\gamma_i(V_i\mid C_i)\).
By the chain rule and nonnegativity of KL,
\[
 \begin{split}
 M d &\ge
  \mathbb E_{\nu_U}{\rm KL}\left(\nu((V_i)_i\mid U)
                        \,\Big\Vert\,\prod_i\gamma_i(\cdot\mid C_i)\right)\\
 &\ge\sum_i\mathbb E_{\nu_U}{\rm KL}
                (\nu(V_i\mid U)\Vert\gamma_i(\cdot\mid C_i))\\
 &\ge\sum_i I_\nu(V_i;D_i\mid C_i).
 \end{split}                                                     \tag{6}
\]
The second inequality discards the conditional KL to the product
of the actual marginals. For the third one average over the
additional observations given \(C_i,D_i\), using convexity.
The remaining cost equals the indicated information plus the
mean KL from the actual collar kernel to the reference kernel.
Every information term is equal by **actual** translation
invariance. The count is at least \(M/(2w)^4\). This proves
(5) without requiring reference translation invariance or
taking any infinite-volume conditional distributions.

Since \(w=O((1+s_k)^2/a_k)\), an upper return of \(d\) smaller
than every power of \(a_k\) suffices for the influence part
of (3). There is also an exact marked test for the middle
quantity in (5). For the orders of R552aq (4), expand mutual
information first in \(V\), then in \(D\). This gives
\[
 I_\nu(V;D\mid C)=
 \sum_{e,f}\mathbb E_\nu\int r(u,v)
                 \log\!\frac{r(u,v)}{t(u,v)}\,du\,dv,             \tag{7}
\]
using precisely the partially observed posterior densities in
that formula. Each integral is at least \(2J_{ef}\) by Jensen
applied to the square root likelihood ratio and
\(-\log x\ge1-x\). Thus (6) also controls the entire local
marked sum. Equivalently the information is the four marginal
entropy combination \({\sf H}(V,C)+{\sf H}(D,C)-{\sf H}(C)-
{\sf H}(V,D,C)\), relative to the respective Haar products.
Strict positive continuous densities on finite compact spaces
justify all finite entropy subtractions for the actual law.

### 4. Free energy and a control for the window restriction

Use any unnormalized densities \(q,\tilde q\) for \(\nu,\gamma\)
and partitions \(Z,\tilde Z\). Then
\[
 M d=\nu\log(q/\tilde q)+\log(\tilde Z/Z).
\]
The actual \(q\) can be `Rep.eval`, by `History.Selected`,
`Transfer` and the normalized push, with \(Z\) the original
Wilson partition. Both terms matter, including all vacuum
constants in the same convention. In particular if a positive
finite-range **majorant** of the actual density satisfies
\(q\le\tilde q\), an upper bound on
\(M^{-1}\log(\tilde Z/Z)\) alone suffices. For a general trial
one may instead use
\[
 M d\le \log\left[\frac{\tilde Z}{Z^2}
                \int q^2/\tilde q\right]
\]
by Jensen. Matching pressures after an arbitrary additive
shift in the energy has no such implication.

Full exterior conditioning cannot be substituted into (5)
without a further argument. For \(M\) binary cells with fair
product reference, take density \(1+b\prod_{i=1}^M X_i\),
where \(X_i\) are signs and \(0<b<1\). Every proper marginal
is fair product by summing one omitted sign. Specific KL is
\(((1+b)\log(1+b)+(1-b)\log(1-b))/(2M)\). Yet the conditional
density on any nonempty cube given its full exterior is one
plus \(b\) times the cube parity times the exterior parity.
If the collar omits at least one exterior sign, the mean
TV to the collar law is \(b/2\). In every proper window it
is zero. This control concerns an inference about conditioning,
with no identification as a native law.

### 5. Source checks

The following commands displayed R552aq and the pinned
November history in the session. `FAQ` is the relative
path of `YM-R552aq-marked-influence.md` under the notes
directory, `S` the local source repository and `V` its pin
`c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show 8017ae9af:$FAQ |sed -n '21,41p;191,215p;248,282p'
git show 8017ae9af:$FAQ |sed -n '155,191p;222,247p'
git show 8017ae9af:$FAQ |sed -n '98,146p'
git show 8017ae9af:$FAQ |sed -n '52,62p;282,297p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/History '203,218p'
so YM/RG/History '219,242p'
```

## Not done / not checked

**GAP:** No physical bound on (1), (2), (7) or the specific
KL comparison. The comparison addresses the propagation error.
It does not imply a variance bound, phase selection or an
unconditional continuum gap. No measurements.

## Resume here

Audit the omitted boundary updates and the information direction
in (6). Try to majorize the signed exact-cover gas by a positive
finite-range approximation with controlled excess pressure.
Alternatively transfer an independent variance estimate from
a reference box while retaining the law of its exterior pins.
