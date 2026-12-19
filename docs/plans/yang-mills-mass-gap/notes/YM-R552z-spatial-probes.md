# YM-R552z. A separated Wilson certificate and the cost of spatial probes

## Result

Ordinary reflected Grams with probes chosen separately at each
delay give a sufficient test for the cumulative sign in R552y.
A threshold slack pays for phases, projection loss and the mesh
offset together, with bounded total error before the return.
In an explicit scalar spectral model a fixed physical grid needs
radius of order \(n^{1/6}\) for harmonic overlap at a massive pole.
A sufficiently thin continuum defeats even unbounded spatial
averaging at a single fixed probe time. A sublinear time shift
restores harmonic overlap in the power-law examples.

## Labels

**Conjectured** for these paper deductions pending independent
review. **Source-claims** for the Wilson cut and native dictionary
inputs of R552r and R552y. The scalar model below is an explicit
control, with no claim that a Wilson word satisfies its hypotheses.

## Evidence

### 1. A check with just ordinary insertions

Use one filtered mark \(g=(1-\tau_t)f\), its translations
\(g_n=\tau_{nt}g\), and \(C,B,P=2H,a,t,w\) from R552y (1)–(4).
Keep that note's unselected Wilson prescription, full stencil and
word maps, conjugate reflection \(\Theta\), and fitting margins.
Let \(K=\lfloor B/(4t)\rfloor\), \(K\ge1\), and take \(a\le t\)
and periods large enough for the readings through \(a+(2K+1)t\).
For \(n<K\) choose any future probe \(p_n\) inside the open half
with its reflection separated. Record just the ordinary readings
\[
 \begin{aligned}
 D_n&=\mathbb E(\Theta g_n)g_n=C(2nt),&
 G_n&=\mathbb E(\Theta p_n)p_n,\\
 U_n&=\mathbb E(\Theta p_n)g_n,&
 V_n&=\mathbb E(\Theta p_n)g_{n+1}.
 \end{aligned}                                                   \tag{1}
\]
Here the expectation covers each full product. Given \(0<b<1\) define
\[
 J_n(b)=\frac{|U_n|^2}{G_n D_n}\,
                   \mathbf1_{\{|V_n|\le b |U_n|\}} .             \tag{2}
\]
Use zero at a zero denominator. One can replace the numerator
including indicator by \((|U_n|-|V_n|/b)_+^2\) as a lower bound.
The **same probe** must be used in both overlaps. In particular
one may use an arbitrary finite linear combination of spatial
translates of one or more test bands, with a common additional
time shift. For coefficients \(d\), (1) uses the quadratic Gram
\(d^*Gd\) and the two overlaps \(d^*U,d^*V\). Selecting \(d\)
after computing exact entries is allowed. A selection based on
estimated entries needs simultaneous errors on the claimed
inequalities. No inversion of a nearly singular Gram is required.

For example, certified bounds \(G_n\le G^+,\ D_n\le D^+\),
\(|U_n|\ge u^->0,\ |V_n|\le b u^-\) pay
\((u^-)^2/(G^+D^+)\). For a fixed grid sum one may bound the two
overlaps **after** summation. Summing lower bounds on magnitudes
alone does not pay the first overlap. A common phase with lower
bounds on real parts in that phase suffices. There is no general
positivity assumption on spatial correlations.

### 2. Cumulative transfer to the actual Gaussian responses

Write \(h_n\) for the full share in R552y (5), with both crossings.
For \(s=0,a\) put
\[
 D_n^s=C(s+2nt),\qquad
 r_n^s=\frac{C(s+(2n+1)t)}{D_n^s},\qquad
 W_n^s=\frac{D_{n+1}^s}{D_n^s}-(r_n^s)^2 .
\]
We use nonzero marks. For zero norm (4) of R552y makes every
reading of that mark vanish. By R552r (1) the ordinary antipodal
predictions \(v_n^0=\mathbb E[g_n\mid X_0,X_H]\) have Gram
\(C((n+m)t)\). By R552y (2) the full Gaussian covariance vectors
\(v_n^a\) have Gram \(C(a+(n+m)t)\). Thus for each representation
\[
 \|v_{n+1}^s-r_n^s v_n^s\|^2/D_n^s=W_n^s
       \le r_n^s(r_{n+1}^s-r_n^s).
                                                                    \tag{3}
\]
The inequality follows from moment log convexity as in R552y (7)
and retains the backward paths. Also
\(r_n^0\le r_n^a\le r_{n+1}^0\), by monotonicity of the ratio
\(C(u+t)/C(u)\). For \(b+3\epsilon<1,\ \epsilon>0\),
\[
 \boxed{\quad
 \sum_{n<K}(J_n(b)-h_n(b+3\epsilon))_+
 \le \frac{r_K^0-r_0^0}{\epsilon}
     +\sum_{s=0,a}\frac{(r_K^s)^2-(r_0^s)^2}{2\epsilon^2}.
 \quad}                                                         \tag{4}
\]

Indeed, \(J_n\le1\) by the ordinary Gram. When
\(r_{n+1}^0-r_n^0\ge\epsilon\), charge one to the first telescope.
Otherwise there are two cases.

* If \(r_n^0>b+\epsilon\), test (3) on the normalized ordinary
  prediction of \(p_n\). The event in (2) forces
  \(\epsilon|U_n|\le|V_n-r_n^0 U_n|\), hence
  \(\epsilon^2 J_n\le W_n^0\).
* If \(r_n^0\le b+\epsilon\), then \(r_n^a\le b+2\epsilon\).
  On the complement of the Gaussian event at \(b+3\epsilon\)
  the pointwise residual dominates \(\epsilon|v_n^a|\) in the
  block norm. Thus
  \(\epsilon^2(1-h_n(b+3\epsilon))\le W_n^a\).

Sum (3) using \(2x(y-x)\le y^2-x^2\). This proves (4). Projection
onto a probe can show a drop by cancellation alone at one depth.
The cumulative inequality is what permits the transfer. The proof
also permits a contraction to a Hilbert space in place of the probe
functional, using norms of the two contracted vectors in (2) and
\(G_n=1\). Summing over nonorthogonal probes without a Bessel bound
would be unjustified.

The right side of (4) is eventually bounded for a fixed nonzero
returned test. Indeed for \(L_s=B-s-2Kt\ge t\),
\[
 r_K^s\le\left(\frac{C(B)}{D_0^s(r_0^s)^{2K}}\right)^{t/L_s}.
\]
This uses log convexity, \(D_K^s\ge D_0^s(r_0^s)^{2K}\), and
no approximation at growing depth. Both initial ratios have the
same strictly positive return, both initial norms have a positive
return, and \(C(B)\) is bounded by the opposite reading as in
R552y Section 2. The ratios \(Kt/L_s\) stay bounded.

Consequently the single sufficient condition
\[
                  \overline{\lim}_{\rm ret}
                      \sum_{n<K} J_n(b)=\infty                   \tag{5}
\]
implies returned heat edge at most \(b\), by (4) and R552y (6)
with arbitrarily small fixed slack. Here cutoff comes first at
each issued period, followed by the same outer indices for every
entry. There is no limit requirement for the probes themselves
in (5). Alternatively choose each finite probe at fixed \(n\)
and pass its separated entries in the prescribed order. Strict
drop below \(b\) on those returned entries and a nonsummable lower
bound for the shares suffice by finite intersection. For instance
it suffices that for every sufficiently large dyadic interval
\([2^j,2^{j+1})\) the sum of these lower bounds is at least a
fixed positive constant, allowed to depend on the word. Use a
common \(b<1\) on a determining list for the physical sign as
in R552y Section 4. No single-box bound replaces (5).

### 3. A scalar control with variable spectral thickness

The following is a model of **returned** Grams only. It tests the
cost of the proposal, including whether just increasing the spatial
radius must work. Assume \(0<m_0<m_1<\infty\), \(d>0\) and a
finite positive mass measure \(\lambda\) on \([m_0,m_1]\) satisfying
\[
       \lambda([m_0,m_0+u])\asymp u^\alpha
                   \quad(0<u\le u_0),\qquad \alpha\ge0.          \tag{6}
\]
The symbol \(\asymp\) means upper and lower bounds by fixed positive
multiples. A bottom atom has \(\alpha=0\). A density proportional
to \((m-m_0)^{\alpha-1}\) near the edge realizes \(\alpha>0\).
On three-dimensional momentum space take
\[
 E_m(p)=\sqrt{m^2+|p|^2},\quad
 w_m(p)=\frac{e^{-2d E_m(p)}(1-e^{-t E_m(p)})^2}{2 E_m(p)},\quad
 F_j(p)=\int w_m(p)e^{-jt E_m(p)}d\lambda(m).
\]
Use \(L^2(w_m(p)\,dp\,d\lambda)\) with initial filtered vector
one, spatial translations \(e^{ip\cdot x}\), heat step
\(e^{-t E_m(p)}\). The filter and positive initial delay are
already included in the weight. This defines positive Grams
directly. The heat edge is \(\rho=e^{-tm_0}\).
Write
\[
       I_j(x)=\int e^{ip\cdot x}F_j(p)\,dp,\qquad D_n=I_{2n}(0).
\]
Here \(D_n\) denotes the returned norm in this example. A probe
at extra time \(\ell t\), made from spatial translates with
multiplier \(A(p)\), gives
\[
 G=\int |A|^2 F_{2\ell}\,dp,\quad
 U=\int\overline A F_{n+\ell}\,dp,\quad
 V=\int\overline A F_{n+\ell+1}\,dp .                            \tag{7}
\]
The time \(\ell\) here counts extra probe steps, independent of
the word translation \(n\).

We give the estimates behind the spatial exponents. Write
\(E_0(p)=E_{m_0}(p)\) in the rest of the note. Uniformly for \(j\ge0\),
\[
 \begin{aligned}
 F_0(p)&\asymp e^{-2dE_0(p)}/(1+|p|),\\
 c(1+j)^{-\alpha}
 &\le \frac{F_j(p)}{F_0(p)e^{-jt E_0(p)}}
 \le C (1+|p|)^\alpha (1+j)^{-\alpha},\\
 I_j(0)&\asymp \rho^j (1+j)^{-\alpha-3/2}.                       \tag{8}
 \end{aligned}
\]
Indeed \(w_m(p)\) is uniformly comparable to the first line by
the bounded mass interval and \(m_0>0\). Rationalizing the energy
difference bounds it between \(c(m-m_0)/(1+|p|)\) and \(m-m_0\).
The Laplace integral of \(e^{-s(m-m_0)}\) is comparable to
\((1+s)^{-\alpha}\) by (6). Restrict to width \(1/s\) for the
large-\(s\) lower bound, and sum on consecutive intervals of that
width for the upper bound, using the exponential factor against
the polynomial cumulative bound extended to all widths. Finally
\(E_0(p)-m_0\asymp\min(|p|^2,|p|)\), giving the last line by
integration on the scale \((1+j)^{-1/2}\) and exponential tails.

For some fixed \(\delta>0\), uniformly on
\(|x|\le\delta\sqrt j\) as \(j\to\infty\),
\[
           I_j(x)\ge I_j(0)/2,\qquad
           I_{j+1}(x)/I_j(x)\longrightarrow\rho.                 \tag{9}
\]
Parity gives reality. Insert \(|p|^2\) in the last estimate of
(8) to gain a factor \(O(1/j)\) in the upper bound. Use
\(1-\cos(p\cdot x)\le |p|^2|x|^2/2\) for the first assertion.
For the second,
\(|I_{j+1}(x)-\rho I_j(x)|\le\rho I_j(0)-I_{j+1}(0)=o(I_j(0))\)
by concentration at the spectral edge as in R552y. This proves
the needed sign and ratio in the model without assuming positivity
of the Fourier transform at all separations.

### 4. Radius versus extra time

Use a grid of **fixed positive physical spacing** \(h\), and a
cube around zero of radius \(R\ge1\) in sup norm with \(M\asymp R^3\)
grid points, constants allowed to depend on \(h\).
At \(\ell=0\) every complex linear combination on this grid obeys
\[
                 |U|^2/(GD_n)\le C M n^{-\alpha-3/2}.           \tag{10}
\]
Indeed \(F_0\) has a positive lower bound on a reciprocal cell.
Integrating \(|A|^2\) there gives its cell volume times the squared
coefficient norm by orthogonality, and
\(|U|\le\sqrt M\|\mathrm{coeff}\|_2 I_n(0)\). Use (8).
Thus fixed-radius shares are summable even for a pole.

For the equal-weight sum, allow \(0\le\ell=o(n)\) and
\(\sqrt3 R\le\delta\sqrt n\). Then
\[
 \frac{|V|}{|U|}\longrightarrow\rho,\qquad
 \frac{|U|^2}{G D_n}\ge
       c M (1+\ell)^\alpha n^{-\alpha-3/2}.                     \tag{11}
\]
Indeed (9) gives the first conclusion and \(U\ge M I_{n+\ell}(0)/2\).
The sum of translates of \(F_{2\ell}\) over the reciprocal lattice
is uniformly at most \(C\rho^{2\ell}(1+\ell)^{-\alpha}\) on a
cell, by exponential decay in (8). Integrate the periodic
\(|A|^2\) on one cell against this sum to obtain
\(G\le C M\rho^{2\ell}(1+\ell)^{-\alpha}\). This proves (11).
When \(\ell=0\), (10) matches the power exactly.

Even with **unrestricted** spatial resolution, at a single extra
time \(0\le\ell\le n\) every multiplier in (7) satisfies
\[
                 \frac{|U|^2}{G D_n}\le
                           C\left(\frac{1+\ell}{n}\right)^\alpha .
                                                                    \tag{12}
\]
By Cauchy–Schwarz it suffices to bound
\(\int F_{n+\ell}^2/F_{2\ell}\,dp\). By (8) its integrand is at most
\[
 C(1+\ell)^\alpha n^{-2\alpha}(1+|p|)^{2\alpha}
               F_0(p)e^{-2nt E_0(p)}.
\]
Integration gains the factor \(\rho^{2n} n^{-3/2}\). Divide by
\(D_n\) from (8). This proves (12) for the entire common-time
spatial span, including its closure.

Consequences for a fixed threshold \(b\in(\rho,1)\) are as follows.

* For \(0\le\alpha\le1\), take \(\ell=0\) and
  \(R=c_0 n^{1/6+\alpha/3}\) for small fixed \(c_0>0\), increasing
  to at least one if necessary. Then (11) gives harmonic shares
  and the drop eventually holds. Any strictly smaller power gives
  summable shares by (10). At a pole the borderline **power**
  is \(1/6\). Logarithmic factors must still be tested by summation.
* For \(\alpha>1\) even all spatial translates at fixed time have
  summable shares by (12). This is a gapped example in which that
  restricted probe test cannot establish the true bound. Allowing
  \(\ell=\lfloor n^{1-1/\alpha}\rfloor\) and
  \(R=c_0\sqrt n\) restores harmonic shares by (11). Any strictly
  smaller time power remains insufficient by (12), regardless of
  spatial radius. This restriction concerns one common time per
  probe. Multiple distinct time shifts in one probe are a different
  class.

The lower bounds in (11) are claims in the model. For any fixed
\(n\) the sum has finitely many translates and a fixed displacement,
so if such bounds and the strict drop were established on returned
Wilson entries, the fixed-depth argument following (5) would apply.
This does not identify moving physical supports with fixed-word
native returns.

### 5. Why physical radius alone is insufficient

At a single massive pole take \(\lambda=\delta_{m_0}\). Allow
arbitrary complex coefficients and arbitrarily fine positions
within any open spatial ball, keeping \(\ell=0\). The span of the
exponentials \(e^{ip\cdot x}\) from this ball is dense in
\(L^2(F_0\,dp)\). Indeed an orthogonal function gives a Fourier
transform of its conjugate times \(F_0\) vanishing in the ball.
By Cauchy–Schwarz and the exponential tail that transform extends
analytically to a tube of positive width. It vanishes everywhere
by real analyticity, and Fourier uniqueness gives the zero function.
Consequently one can approximate the normalized late vector at
each depth to arbitrary accuracy from that one ball. Its own
overlap share is one and its next-to-current ratio tends to \(\rho\),
so favorable probes of share tending to one exist there.

This does not contradict (10). One sufficient replacement for the
fixed grid at \(\ell=0\) is the stability condition
\(\sum_x |d_x|\le C(1+R)^{3/2}\sqrt G\). It gives (10) with
\(M\) replaced by \((1+R)^3\) directly. For nonnegative spatial
weights this condition follows in the model without a fixed spacing.
On \(|p|\le c/(1+R)\) the real part of the multiplier is at least
half the sum of the coefficients for sufficiently small \(c\),
and \(F_0\) is bounded below there. Integrating proves the estimate.
Thus shrinking the grid spacing with signed coefficients and no
stability budget changes the problem. Compare R552s (4), which
uses a common finite rank across selected depths.

### Source record

Source output was read at the repository root. The ordinary
prediction Gram is R552r (1), the concentration and rank comparisons
are R552s (3)–(4), and the Gaussian Gram, endpoint and finite
telescope are R552y (2)–(8).

```sh
N=docs/plans/yang-mills-mass-gap/notes
git show f80446c98:$N/YM-R552r-two-cut.md | sed -n '54,84p'
git show f80446c98:$N/YM-R552s-continuous-edge.md | sed -n '166,210p'
git show f80446c98:$N/YM-R552y-marked-cuts.md | sed -n '113,152p'
git show f80446c98:$N/YM-R552y-marked-cuts.md | sed -n '149,230p'
```

## Not done / not checked

**GAP:** No proof of (5) on an actual Wilson determining list.
The examples stipulate a positive mass edge to test a proposed
method. They cannot be used as evidence that the physical edge
is positive. No assumption on a Wilson spectral density, spatial
sign, uniform cutoff error or cost of unstable coefficients.
No measurement or independent review.

## Resume here

Check the offset interlacing and variance sum in (4), then the
uniformity of the momentum bounds in (8) and the denominator in
(12). For actual Wilson estimates one may seek dyadic lower
bounds from a small set of separated sums with certified phases,
including delayed probes. The thin-edge example suggests allowing
different probe times. Test whether a bounded number of distinct
times with signed coefficients changes (12) before imposing a
common time on a computational design.
