# YM-R552y. A cumulative sign test on two observed cuts of the issued ring

## Result

For a filtered ordinary word, the Gaussian cuts give one response
vector per delay, with the exact reflected Gram up to one mesh step.
If its returned heat edge exceeds \(b\), the **sum over delays** of
the response shares exhibiting a local norm ratio at most \(b\)
stays bounded, even up to a fixed fraction of the issued period.
Thus a divergent sum on any adaptive subset suffices for exclusion.
A harmonic lower bound would do. The test with all responses is
equivalent to a common spectral bound when run at every \(b>q\)
below one. No auxiliary thermal ratios enter. The Wilson lower
bound on the favorable shares remains open.

## Labels

**Conjectured** for the paper theorem and controls pending independent
review. **Source-claims** for the native separated returns, the
physical interpretation in R105–106 and the Wilson crossing convention.
No numerical or formal verification.

## Evidence

### 1. Two antipodal observations

Use the ordinary all-sector \(SU(2)\) Wilson ring at the issued mesh
\(a\), period \(P=2H\), fixed spatial section and coupling \(\beta\).
Use the reflection, word lifts, coefficient maps and common rounding
of R552r Section 1. In particular the grade-four stress trace as a
first test uses the unselected reflection-fixed lift with both maps.
The argument applies separately to each fixed complex combination
of strictly future words. Require separated points, full stencil
support strictly inside the marked band and fixed positive physical
margins. Let \(t>0\) be a physical delay aligned to the common mesh
schedule. Include any fixed initial delay in the base \(f\). Put
\[
                 g=(1-\tau_t)f,\qquad g_n=\tau_{nt}g .
\]
Use a common band \((0,w)\) containing \(g\), including its second
copy. Every \(g_n\) has mean zero by translation invariance at the
cutoff. For a band kernel \(A=A_g\) with near slice the row, let
\(K_l\) be the physical transfer through \(l\), normalized by the
leading value as in R552r. Write \(B=P-2w\), \(Z=\operatorname{Tr}K_P\),
\[
 C(r)=Z^{-1}\operatorname{Tr}(A^*K_r A K_{B-r}),\qquad 0\le r\le B .
                                                                    \tag{1}
\]
Only mesh-aligned arguments need a path interpretation. The adjoint
includes the conjugate reflection of the actual insertions.

Place the two crossings at \(-a\to0\) and \(H-a\to H\). Require
\(w+nt\le H-a\) for each translate used. At each crossing with
temporal transport \(U\), choose a fresh Haar site frame \(h\) and
use \(h'=hU\). The signal per spatial link is the quaternion
\(J_e=(hX)_e+(h'Y)_e\) in the notation of R552v (3).
Include both crossings in \(J\), with \(6(P/a)^3\) blocks on the
issued cube. Under this single ordinary law observe
\[
       Y_u=\sqrt u\,J+G,\qquad 0\le u\le\beta ,
\]
with independent standard real Gaussian coordinates. Define
\[
 p_n(u,y)=\mathbb E[g_n\mid Y_u=y],\qquad
 c_{n,e}(u,y)=\mathbb E[(g_n-p_n(u,y))J_e\mid Y_u=y].
\]
These are complex coefficients with real signal coordinates. The
posterior uses **all** blocks, including both crossings. Let
\(\langle c,d\rangle=\int_0^\beta\mathbb E\sum_e c_e^* d_e\,du\),
evaluating at the same \(Y_u\). The exact Gram is
\[
 \boxed{\qquad\langle c_n,c_m\rangle=
    \mathbb E[\overline{p_n(\beta,Y_\beta)}p_m(\beta,Y_\beta)]
                      =C(a+(n+m)t).\qquad}                       \tag{2}
\]

For the first equality put \(l=\sqrt u\), let \(p\) be the output
density, \(M=\mathbb E[J\mid y]\) and suppress the indices of the
concatenated signal. Differentiating the Gaussian kernel gives
\[
 \partial_l p=-\operatorname{div}(pM),\quad
 \partial_l(pp_n)=-\operatorname{div}(p(p_nM+c_n)),\quad
 \nabla_y p_n=l c_n .
\]
Differentiate \(\int p|p_n|^2\). Integration by parts cancels the
transport by \(M\), leaving \(2l\int p|c_n|^2\). All signals and
marks are bounded at the individual cutoff and Gaussian tails
justify the operations. The initial mean is zero. Integration and
polarization prove the assertion. One may also increase the block
precisions separately along a common monotone piecewise smooth
schedule from zero to \(\beta\) in every block, using its own
precision differential for each block. This follows by the same
derivative in just that block. Keep the schedule identical for
the marks being compared.

For the second equality use the R552v (3) factorization of each
electric crossing. With the full observation held fixed, the
Gaussian factor splits the interaction into one linear source at
each end. Equivalently the factor
\(\exp(\beta(hX)\cdot(h'Y))\) times the likelihood relative to
Gaussian measure has zero mixed term since
\(|hX+h'Y|^2=2d+2(hX)\cdot(h'Y)\) for \(d\) spatial links.
The old frame and transport have product Haar reference measure,
which becomes product Haar in the two frames. Thus the two open
halves are conditionally independent and related by reflection
about time \(-a/2\), leaving the observations fixed. No mark
uses the cut time links. The product of predictions therefore
integrates to the reflected reading with the first word reflected
about \(-a/2\). This reflection is the original one followed by
shift \(-a\). Translating the entire reading gives exactly the
argument in (2), including the **plus** sign of \(a\).
This uses no assumed native limit on half-integer time slices.

### 2. Fixed entries in the issued order

Use \(N\to\infty\) first at fixed issued period index \(m\), then
the same outer indices
\(p((\mathrm{run.refine}\ p\ hp).\mathrm{indices}\ k)\)
for all tests. Write \(\overline{\lim}_{\rm ret}\) and
\(\underline{\lim}_{\rm ret}\) for iterated upper and lower limits
in this order. No choice of different returns entry by entry is
allowed. In particular a fixed translated base and its reversed
conjugate have bounded separated readings. At each fixed \(j\),
\[
 C(a+jt)\ \longrightarrow\ M_j=\langle v,X^j v\rangle,\qquad
 X=e^{-tH_{\rm OS}},\quad v=(1-X)v_f .                           \tag{3}
\]
Here and below \(t\) on the right is the limiting physical length.

To check the one-step error, expand (1) in the complete energy basis,
including degeneracies,
\[
 C(r)=Z^{-1}\sum_{i,j}|A_{ij}|^2 e^{-B E_j}e^{-r(E_i-E_j)} .      \tag{4}
\]
This positive exponential sum is convex and log convex. It includes
backward terms and zero differences. A fixed short negative argument
\(-d\) is available by trimming the initial empty margin of \(g\)
by \(d/2\), with \(d>0\) small and mesh aligned. In fact
\(A=K_{d/2}A'\), where the shifted and shortened band ends at
\(w-d/2\). Then (4) at \(-d\) is the ordinary zero-delay reading
for \(A'\). At each fixed \(jt\), bound the chord slope to \(jt+a\)
between the slopes to \(jt-d\) and \(jt+d\). The denominators stay
positive in physical units and all three readings are bounded by
the fixed separated returns, using the trimmed band when needed.
This pays an \(O(a)\) error in the ordered limits. The endpoint
\(C(B)\) is also bounded, by the zero-delay reading for \(A^*\)
reflected within its band, including the original margins. In (3)
the reading without the mesh correction is just the second forward
difference of the base readings. This finite filter suppresses the
whole fixed space while preserving support at every finite positive
energy. No bound on coincident field products is needed.

### 3. Local drops and a finite budget for backward paths

Write \(D_n=C(a+2nt)\) and \(r_n=C(a+(2n+1)t)/D_n\).
Assume the mark has nonzero norm. If one \(D_n=0\), (4) makes all
the fitted readings zero and this cutoff supplies no evidence.
Use a common measure \(d\sigma=du\,d\Pr(Y_u)\) with counting over
blocks as in (2). For \(0<b<1\) set
\[
 \begin{split}
 E_n(b)&=\{(u,y,e): |c_{n+1,e}|\le b|c_{n,e}|\},\\
 h_n(b)&=D_n^{-1}\int_{E_n(b)} |c_{n,e}|^2\,d\sigma .
 \end{split}                                                     \tag{5}
\]
Use zero for the share in a zero denominator case. The norm is that
of the complex four-vector. The same proof works for any common
partition of the coordinates into blocks, including scalar ones.
One can restrict the integral to **any** measurable subset of the
event for the sufficient test, retaining the full denominator.

Here is a finite inequality. Choose \(j<K\) with the readings
through \(r_K\) defined, \(L=B-a-2Kt>0\), and all marks fitting.
If \(r_j\ge z>b\), then
\[
 \boxed{\qquad
 \sum_{n=j}^{K-1}h_n(b)
 \le \frac{1}{(1-b/z)^2}
 \left[\frac tL\log\frac{C(B)}{D_j}
          -\left(1+\frac{2(K-j)t}{L}\right)\log z\right].
 \qquad}                                                       \tag{6}
\]
For the proof tilt (4) by \(r=a+2nt\), normalize and use
\(x=\exp(-t(E_i-E_j))\), with the summation index \(j\) here
independent of the starting depth. In this probability
\(r_n=\mathbb E_n x>0\) and \(D_{n+1}/D_n=\mathbb E_n x^2\).
There is no upper cutoff at one on \(x\). By moment log convexity
\[
 r_{n+1}=\frac{\mathbb E_n x^3}{\mathbb E_n x^2}
       \ge \frac{\mathbb E_n x^2}{r_n}\ge r_n .
\]
Project the **earlier** response onto the later.
Put \(\alpha_n=r_n/\mathbb E_n x^2\le1/r_n\). By (2)
\[
 \begin{aligned}
 (1-b/z)^2 h_n(b)
 &\le D_n^{-1}\|c_n-\alpha_n c_{n+1}\|^2\\
 &=1-\frac{r_n^2}{\mathbb E_n x^2}
 \le 1-\frac{r_n}{r_{n+1}}\le\log(r_{n+1}/r_n).
 \end{aligned}                                                   \tag{7}
\]
The first step uses the reverse triangle inequality on the event
and drops the nonnegative residual elsewhere. Projecting in this
order avoids a large-ratio factor. Sum to get the log telescope.
Finally \(D_K\ge D_j z^{2(K-j)}\) and
\(r_K\le(C(B)/D_K)^{t/L}\) by log convexity from \(a+2Kt\)
to \(B\), provided \(L\ge t\) as required for \(r_K\).
This proves (6). No folding approximation at growing depths has
been made.

### 4. The returned sign

Take \(K=\lfloor B/(4t)\rfloor\) at each cutoff, so every index
in (6) fits eventually, \(L\) grows proportionally to \(P\) and
\(2Kt/L\) stays bounded. Fix a test with \(v\ne0\), and let
\(\rho=\sup\operatorname{supp}\mu_v\) for the spectral measure
of \(X\). Then \(0<\rho\le1\). The returned ratios
\(R_n=M_{2n+1}/M_{2n}\) increase to \(\rho\) by concentration
under \(x^{2n}d\mu_v\). Indeed the mass below any \(d<\rho\)
relative to the mass above a fixed \(d'\in(d,\rho)\) decays at
least as fast as a constant times \((d/d')^{2n}\).
For \(0<q<1\) the exact criterion is
\[
 \boxed{\quad
 \rho\le q\quad\Longleftrightarrow\quad
 \overline{\lim}_{\rm ret}\sum_{n=0}^{K-1}h_n(b)=\infty
                      \quad\text{for every }q<b<1 .
 \quad}                                                         \tag{8}
\]
One can replace the upper limit by the lower one or take only a
sequence of thresholds decreasing to \(q\).

* If \(\rho>b\), choose \(\rho>z>b\) and a fixed \(j\) with
  \(R_j>z\). Eventually \(r_j\ge z\) and \(D_j\) is bounded below
  by a positive constant by (3). Use \(C(B)\) bounded above in
  (6), paying at most \(j\) for the omitted initial terms.
  This uniformly bounds the growing sum. It also bounds the sum
  of any fixed finite collection of returned shares in the sense
  of a common upper limit of their sum. No moving-depth entry is
  identified with a native limit.
* If \(\rho<b\), the complementary share satisfies
  \[
   (b-\rho)^2(1-h_n(b))
      \le D_n^{-1}\|c_{n+1}-\rho c_n\|^2.
  \]
  For fixed \(n\) the right side tends by (2)–(3) to
  \(\int(x-\rho)^2 x^{2n}d\mu_v/M_{2n}\), which tends to zero
  with \(n\). Hence any prescribed number of sufficiently late
  **fixed** indices contributes at least half that number in
  the lower return. They eventually fall inside the growing
  window. This proves divergence.

For a sufficient check even a single \(b<1\) with divergence
implies \(\rho\le b\). In particular, a lower bound
\(\gamma_f/(1+n)\) for the lower returned favorable share on any
chosen subsets for all sufficiently large fixed \(n\) suffices,
with arbitrary \(\gamma_f>0\). No estimate of the complement is
required. Equivalently one may directly prove a divergent lower
bound on the **pooled sum** along the prescribed return. Individual
upper limits taken along mutually different subsequences cannot
be summed this way. At a cutoff each term can also use the lower
bound \((1-|c_{n+1,e}|^2/(b^2|c_{n,e}|^2))_+\) in place of the
indicator, with zero contribution where \(c_{n,e}=0\).

Use a common \(q\) on every nonzero filtered member of a determining
list. The projection on \((q,1)\) then annihilates each base word,
since the filter \(1-x\) is nonzero there. By closure this excludes
\(0<E<-\log(q)/t\) on the generated positive-energy space, including
continuous spectrum. Conversely that exclusion gives (8) on the
list. In particular it implies the R105 three-delay sign with
multiplier \(x-q\) against \((1-x)d\mu\) for all finite mixtures.
The physical-character conclusion requires the actual R106 support
transfer. One grade-four word sees only its own cyclic support.
The proof allows atoms and dispenses with the thermal bounds
in R552u (3).

### 5. Two positive transfer controls

These examples use binary spins with transfer proportional to
\(\exp(\beta xy)\), \(x,y=\pm1\), normalized to eigenvalues
\(1,\rho_a=\tanh\beta\). They have the same Gaussian crossing
factor with signal \(x+y\) and no gauge frames. For different
couplings \(\beta_i\le\beta_*\) use a common precision \(\beta_*\)
and signals \(\sqrt{\beta_i/\beta_*}(x_i+y_i)\).
All statements follow from finite sums or Gaussian estimates.

**Seeing a drop with positive weight at every fixed depth can fail.**
Take two independent spins with \(\rho_{i,a}=e^{-aE_i}\),
\(0<E_1<E_2\). Mark their sum at a fixed positive delay \(d\)
and apply the filter. For a single spin the two-point function
at separation \(l\) is
\((e^{-lE_i}+e^{-(P-l)E_i})/(1+e^{-P E_i})\) by diagonalizing
the transfer. Hence after the two returns each spin has filtered
norm squared \(W_i=e^{-2dE_i}(1-e^{-tE_i})^2\) and heat value
\(x_i=e^{-tE_i}\). Independent observations make the responses
disjoint by spin, since a mark on one has zero conditional
covariance with the other signal. For \(x_2<b<x_1\), on spin 2
the residual with coefficient \(x_2\) vanishes in the return at
each fixed \(n\), by (2) on that spin. Its favorable contribution
to (5) therefore tends to
\[
 \frac{W_2 x_2^{2n}}{W_1x_1^{2n}+W_2x_2^{2n}}.
\]
This is always positive and summable. Spin 1 has zero limiting
favorable contribution by the residual at \(x_1\). The true edge
is \(x_1\). Counting successful locations without their share
would miss the slow spin.

**A fixed initial fraction of the precision integral can lose all
the signal.** Take \(a=1/N\), one spin of energy \(E>0\) and
\(k=N^3\) independent spectator spins with
\(\rho_{0,a}=e^{-a^3}\). Use integer \(P,d,t\) with \(P\) even
and large enough. Mark the product of **all** spins at \(d\)
and filter as above. At fixed \(P\) the spectators contribute a
factor
\[
 \left[\frac{\cosh((P/2-l)a^2)}{\cosh(P a^2/2)}\right]^k
 \longrightarrow 1
\]
to every fixed two-point function, by \(ka^4\to0\). Thus the
returned filtered norm and edge are exactly those of the first
spin. Even the spectator contribution to each log thermal ratio
of R552u (3) tends to zero, since the second derivative of
\(k\log(1+e^{-P a^2})\) is bounded by \(ka^4/4\).

Let \(\beta_*=\operatorname{arctanh}(e^{-a^3})\), eventually the
largest coupling. Stop both observations at \(u=\theta\beta_*\)
with \(0<\theta<1/2\). Enlarge the information by the first
spin's trajectory and each spectator trajectory modulo its
overall sign. The remaining signs are independent fair bits
before the observations. The filtered mark is a known factor
of modulus at most two times their product. Each sign now has
an independent Gaussian observation with mean vector of length
at most \(\sqrt{8u}\) times that sign, since the two crossing
sums have magnitude at most two. For a fair bit observed with
opposite Gaussian means of length \(l\), the least classification
error is \(\Phi(-l)\) by the separating hyperplane, with \(\Phi\)
the standard normal distribution function. Its expected posterior
variance is at least twice this error by
\(4p(1-p)\ge2\min(p,1-p)\). Independence and projection onto
the enlarged information give
\[
  \mathbb E|p_n(u,Y_u)|^2
       \le 4(1-2\Phi(-\sqrt{8u}))^k \longrightarrow 0 .
\]
Indeed integrating the normal density from \(x\) to
\(x+1/(1+x)\) gives a lower tail bound of order
\(e^{-x^2/2}/(1+x)\) for \(x\ge0\), and
\(\beta_*=(3/2)\log N+O(1)\). Thus \(k e^{-4u}/(1+\sqrt u)\)
diverges. By the derivative proof of (2) the whole response energy
up to this precision vanishes in the inner limit. At full precision
it survives. Omitting both observations of even one spectator
instead gives zero prediction exactly by its sign symmetry.
This tests information loss in an abstract growing product, with
no assertion of such a spectator sector for Wilson words.

### Source record

The relevant readings are R552r (1), R552v (3)–(4), the order
in R552u Section 1, R552s (3) and the following paragraph,
R105 (2), and the R106 result. Source output was read from Git
at the repository root.

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show 56a87a9aa:$N/YM-R552r-two-cut.md | head -105
git show 56a87a9aa:$N/YM-R552v-seam-response.md | sed -n '69,149p'
git show 66c232cfc:$N/YM-R552u-weighted-return.md | sed -n '65,83p'
git show 56a87a9aa:$N/YM-R552s-continuous-edge.md | sed -n '140,166p'
git show 56a87a9aa:$N/YM-R105-bounded-local-gap-tests.md | head -26
git show 56a87a9aa:$N/YM-R106-undecorated-phase-spectrum.md | head -18
```

## Not done / not checked

**GAP:** No divergent favorable-share bound at running Wilson
coupling has been proved. R552x controls unmarked sensitivity at
small fixed coupling. It does not pay the normalized response
shares of (5). A finite violation cannot exclude a returned rate
without a return error. No evidence for a gap from either control
and no independent audit yet.

## Resume here

Cross-review the reflection sign of the mesh offset, the negative
margin in (3), projection order in (7), log endpoint in (6) and
the use of common upper limits in (8). For a local sufficient
condition look for a lower bound on the favorable share from
a subset of observed blocks and precisions, allowing the subset
to change with depth. A useful test must account for the full
energy denominator. The second control rules out a general
shortcut using only low precision.
