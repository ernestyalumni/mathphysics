# YM-R552cb. Power costs and conditional trace tails on the original Wilson bridge

## Result

A covering argument on the first Wilson crossing cuts the
large-coupling exponent in R552ca to \(3R\log(\beta)/2+O(R)\)
for \(R\) spatial links outside a spanning tree. A second
estimate uses a trace at a physical duration below three
sample spacings. Under a cap there, the mean power error
is \(O_P(\log r/r)\) uniformly through cutoff at fixed period.
It uses paid inner deletions. Neither estimate gives the
retained sign or proves the thermal cap.

## Labels

**Conjectured** for the proofs pending review.
**Source-claims** for the original transfer, native return
and R552ca `f27c8784b` (CA), R552by `09a7513f0` (BY)
and R552bz `52516334d` (BZ). The subscript \(P\) denotes
dependence on the fixed physical period and its hypotheses.

## Evidence

### 1. Target

Use CA Sections 1–3 with outer pins \(x,y\), middle
slices \(u,v\), spacings \(a,b,c\) and complementary
duration \(d=P-a-b-c\). Keep the original fine Wilson
ring and the actual joint distribution of the pins.
The prediction \(T\) uses the two true conditional
marginals. For the restriction \(S=1_U T1_V\), with
conditional marginal loss \(\ell\), set \(L=S^*S\).
Use the same sets at both powers and no renormalization.
Write
\[
 X_r=\left(\frac{({\rm Tr}\,L^r)^2-{\rm Tr}\,L^{2r}}2
        \right)^{1/(2r)},\quad
 X_\infty=\sigma_1(S)\sigma_2(S),\quad
 \Psi_r=\inf_{U,V}\{\ell+(X_r-\rho)_+\}
\]
also for \(r=\infty\), with \(0<\rho<1/2\).
For integers \(r>p\ge1\), CA's exterior sum gives
\[
 X_\infty\le X_r\le X_\infty^{1-p/r}({\rm Tr}\,L^p)^{1/r}.
                                                               \tag{1}
\]
In particular \(0\le\Psi_\infty\le\Psi_r\le1\).
The question is the cost of replacing the infinite
power at fixed period by one integer chosen before cutoff.

### 2. First crossing at any finite Wilson regulator

Let the connected spatial slice have \(M_s\) links and
\(V_s\) vertices. Put \(R=M_s-V_s+1\). At every pair
of pins and \(\beta>0\), define
\[
 n_\beta=\max(1,\lceil16\sqrt\beta\rceil),\qquad
 J_\beta=R(\log 8+3\log n_\beta+3/4).
\]
Then
\[
 {\rm Tr}(T^*T)\le e^{J_\beta},\qquad
 0\le\Psi_r-\Psi_\infty
        \le e^{\min(J_\beta,4\beta M_s)/r}-1+1/r,\qquad r\ge2 .   \tag{2}
\]
At zero coupling use the constant prediction.
This replaces the extensive factor linear in \(\beta\)
in CA (5) at large coupling. The link count remains.

To prove this, let \(p_u(v)\) be the conditional density
of \(v\) given \(u,x,y\) against Haar and \(n(v)\) its
mixture over the true marginal \(\mu(du)\) of \(u\).
Then
\[
 {\rm Tr}(T^*T)=\int \frac{\int p_u(v)^2\,d\mu(u)}{n(v)}\,dv
                  \le\int\sup_u p_u(v)\,dv .                   \tag{3}
\]
The integral on the right can only increase if the
intermediate fields and temporal transports from \(u\)
to \(v\) are kept as additional observations. We explain
the parameterization of that upper bound.

The row \(p_u(v)\) is proportional in \(v\) to
\(K_b(u,v)K_c(v,y)\) by the arc law. Initial spatial
half weights cancel. Since the middle power integrates
temporal links, the row is unchanged by a spatial gauge
at \(u\) alone. As in R552bk Section 3's tree argument,
fix the initial links on a rooted spanning tree to
identity. For each representative take the same space
of additional observations \(w\), including \(v\).
The first elementary crossing of CA Section 3 gives
a density relative to a common finite positive measure
\(\lambda(dw)\) of the form
\[
 p_\theta(w)=
 \frac{\exp(\beta\sum_{i=1}^{R}\theta_i\cdot t_i(w))}
      {\int\exp(\beta\sum_{i=1}^{R}\theta_i\cdot t_i(w'))d\lambda(w')},
 \qquad \theta_i,t_i\in S^3 .                                   \tag{4}
\]
The \(t_i\) are the opposite links with temporal
transports, using the unit-quaternion convention. Tree
terms, all later factors and the terminal weight are
absorbed in \(\lambda\). This works also for one
elementary crossing. The extension only has to reproduce
each gauge-fixed row after integration. Hence (3) is
at most \(\int\sup_\theta p_\theta(w)d\lambda(w)\).
The argument requires no independence of the \(t_i\).

Here is the covering estimate including the moving
normalizer. Cover \(S^3\) by eight charts from
\([-1,1]^3\), normalizing \((\pm1,z)\) after choosing
the coordinate of largest absolute value. In the product
of charts put \(f_w(z)=\sum_i\theta_i(z_i)\cdot t_i(w)\)
and
\[
 A(z)=\beta^{-1}\log\int e^{\beta f_w(z)}\,d\lambda(w),
 \qquad G(z)=A(z)+3\|z\|^2,\qquad Y(z)=z+\nabla G(z).
\]
Each coordinate derivative of \(f_w\) is at most one
in absolute value and its Hessian is bounded below by
\(-6I\). Indeed normalization at a vector of length
at least one has derivative a projection divided by
the length. Differentiating again in a unit direction
gives terms bounded by \(2+1+3\) from differentiating
\(x/\|x\|\) twice, and different blocks do not mix.
The Hessian of \(A\) is the tilted average of the
Hessians plus \(\beta\) times a covariance. Thus
\(G\) is convex and \(|Y_j|\le8\).

In each product chart divide each coordinate of the
image box \([-8,8]^{3R}\) into \(n_\beta\) intervals.
Choose one preimage representative \(z'\) per occupied
box. For any \(w\) take a global maximizing parameter
and a chart containing it at \(z\). Even at a chart
boundary \(\nabla f_w(z)=\nabla A(z)\), since this
is a maximum on the full product of spheres and the
charts extend smoothly. For the representative in its
image box, with \(v_0=z'-z\),
\[
 \begin{split}
  \beta^{-1}\log\frac{p_{\theta(z)}(w)}{p_{\theta(z')}(w)}
   &\le G(z')-G(z)-\nabla G(z)\cdot v_0\\
   &\le(\nabla G(z')-\nabla G(z))\cdot v_0\\
   &\le \tfrac14\|Y(z')-Y(z)\|^2
    \le \frac{3R}{4\beta}.
 \end{split}
\]
The first step uses the lower Hessian bound on \(f_w\),
the second convexity and the third the squared norm of
the difference of the two summands. Summing the densities
of at most \(8^R n_\beta^{3R}\) representatives pays
the envelope in (3). This proves the trace estimate.
Apply (1) with \(p=1\), singular value contraction and
CA (5) for the other option in (2).

### 3. Physical time and the diagonal reference

Fix a sufficiently late issued \(P\) and let
\(a,b,c\to h_P=:h_0\), with at least eight spacings.
Assume aligned durations \(\tau=\tau_N\to\tau_*\)
with \(0<\tau_*<3h_0\). Write \(s=S_N(\tau)\ge1\)
for the trace of the **ground-normalized** power,
suppressing \(N\) below. We first keep \(s\) explicit.
Take an integer \(p\ge1\) satisfying
\[
                 (p-1)(3h_0-\tau_*)>\tau_*-2h_0 .              \tag{6}
\]
For example \(p=1\) works below two spacings and \(p=2\)
below five halves of a spacing. We will prove for
\(r>p,\ 0<\delta\le1\), eventually through cutoff,
\[
 0\le\mathbb E_{\rm pins}(\Psi_r-\Psi_\infty)
 \le 3\delta+\frac p r+
    \left[C_*\,s^{(5p+3)/2}\delta^{-2p}\right]^{1/r}-1 .         \tag{7}
\]
The constant is independent of cutoff, \(r,\delta,s\).
It may depend on the chosen durations' eventual bounds,
the strict margins in (6), \(p\) and the fixed period.

Use BY Section 1 and R552br Section 2. Write \(\xi\)
for the reference with density \(K_\tau(x,x)/s\)
against Haar. Divide each kernel by the two square
roots of the reference densities and call it \(k_t\).
Products compose against \(\xi\) and the operators
are contractions. Use CA Section 1 in these coordinates,
writing
\[
 A_x(u)=k_a(x,u),\quad B=k_b,\quad C_y(v)=k_c(v,y),
 \quad D_y=k_{b+c}(\cdot,y),\quad F_x=k_{a+b}(x,\cdot),
\]
\[
 Z(x,y)=k_{a+b+c}(x,y),\quad H(y,x)=k_d(y,x),\qquad
 w(x,y)= Z(x,y)H(y,x)/S_N(P).
\]
Here \(w\) is the actual pin density against
\(\xi^{\otimes2}\). The true marginal densities against
\(\xi\) are \(A_x D_y/Z,\ F_x C_y/Z\). In these coordinates
the conditional prediction on the common reference is
\[
             T=\sqrt{A_x/D_y}\ B\ \sqrt{C_y/F_x} .              \tag{8}
\]
This follows by multiplying the conditional density
relative to the product marginals by the square roots
of their densities. No diagonal reference factors remain
in the physical law. We use
\[
    H\le s,\qquad \|w\|_{L^2(\xi^{\otimes2})}^2\le s^3 .         \tag{9}
\]
Indeed \(d\ge\tau\) eventually, and
\(\|Z\|_{L^2}^2=S_N(2(a+b+c))\le s\).
Below \(\mathbb E_0\) uses the two independent reference
pins, and Schatten norms are written \(\|\cdot\|_j\).

### 4. A row estimate for each band

Let \(B_j\) be the part of \(B\) with energies
\([j,j+1)\) in fixed physical units, \(j=0,1,\ldots\).
Write \(U_{t,j}\) for that band of \(k_t\).
The band bound in BY Section 4 gives, for \(m\ge2\),
\[
 \|U_{t,j}\|_{L^m(\xi^{\otimes2})}
 \le (s e^\tau)^{1-1/m}e^{-[t-(1-1/m)\tau]j}.                  \tag{10}
\]
This interpolates the kernel supremum from the diagonal
identity with the Hilbert–Schmidt norm from the energy
count. In particular \(B_j^*B_j=U_{2b,j}\).

Choose finite \(q>2\) so that
\[
  2h_0>(1-1/q)\tau_*,\qquad
  g=2h_0-\tfrac12(1+1/q)\tau_*>0,\qquad
  (p-1)g>\tau_*-2h_0 .
\]
For \(\tau_*<2h_0\) any sufficiently large \(q\) works.
Otherwise approach \(1/q=1-2h_0/\tau_*\) from above,
using (6). Choose \(0<g_1<g_2<g\) preserving the last
strict inequality with \(g_1\). These choices use the
limiting spacings only.

Define the positive semidefinite kernel \(Y_{j,y}\)
and the nonnegative row function
\[
 Y_{j,y}= B_j\,{\rm diag}(C_y)\,B_j^*,\qquad
 R_j(x,y,u)=\int A_x(u')|Y_{j,y}(u,u')|\,d\xi(u').
\]
We claim
\[
 I_j:=\mathbb E_0\int A_x(u) R_j(x,y,u)\,d\xi(u)
             \le C_1 s^{3/2}e^{-g_2 j}.                         \tag{11}
\]
Integrating \(x\) first gives \(k_{2a}(u,u')\).
Cauchy–Schwarz with the absolute kernel still inside
the \(y\) integral, as in BY (4), gives
\[
 \begin{split}
 I_j&\le S_N(4a)^{1/2}
           \left(\int\|Y_{j,y}\|_2^2 d\xi(y)\right)^{1/2}\\
    &\le S_N(4a)^{1/2}\|k_{2c}\|_{L^q}^{1/2}
                           \|U_{2b,j}\|_{L^{2q/(q-1)}} .
 \end{split}
\]
For the last line expand the squared norm, compose the
two \(C_y\)'s and apply Hölder to the integral of
\(k_{2c} U_{2b,j}^2\). The square is entrywise.
By (10) summing the \(2c\) bands gives at most
\((s e^\tau)^{1-1/q}/(1-e^{-[2c-(1-1/q)\tau]})\)
for that \(L^q\) norm. Also \(4a\ge\tau\) eventually.
The powers of \(s\) sum to
\(1/2+(1-1/q)/2+(1+1/q)/2=3/2\).
This proves (11), for example with \(C_1\) the eventual
upper bound on \(e^\tau(1-e^{-[2c-(1-1/q)\tau]})^{-1/2}\).

### 5. One deletion for all bands and all further restrictions

Retain \(D_y(u)\ge\delta,\ F_x(v)\ge\delta\). This loses
at most \(2\delta\) in summed actual mean marginal mass.
For instance the first loss is at most
\(\delta\int H(y,x) A_x(u)d\xi(y)d\xi(x)d\xi(u)\le\delta\)
by contraction after the \(Z\) cancellation.
Additionally retain only those \(u\) satisfying
\[
 R_j(x,y,u)\le l_j D_y(u)\quad\text{for every }j,\qquad
 l_j=C_2 s^{5/2}\delta^{-1}e^{-g_1j},\qquad
 C_2=C_1/(1-e^{-(g_2-g_1)}).
\]
The loss for the \(j\)-th test under the true pin law
is at most \(s I_j/l_j\), by multiplying by
\(H A_x D_y/S_N(P)\) and using (9).
Their sum is at most \(\delta\). Thus these two
measurable sets cost at most \(3\delta\) in mean.
All tests here are made with both pins available.

Write \(T_j\) for the restriction of (8) to these sets
with \(B_j\) in place of \(B\). Then
\[
 \|T_j\|_{\rm op}^2\le l_j/\delta,\qquad
 \mathbb E_0\|T_j\|_2^2\le
         \delta^{-2}s e^\tau e^{(\tau-2b)j}.                    \tag{12}
\]
For the first inequality, in \(T_jT_j^*\) dominate
the right diagonal factor in positive operator order
by \(C_y/\delta\). This leaves
\(\delta^{-1}\sqrt{A_x/D_y}\,Y_{j,y}\sqrt{A_x/D_y}\)
compressed to the retained rows. The absolute kernel
without \(\delta^{-1}\), applied to the positive weight
\(\sqrt{A_xD_y}\) there, is bounded by
\(\sqrt{A_x/D_y}R_j\le l_j\sqrt{A_xD_y}\).
The symmetric Schur bound follows by applying
\(2|ff'|\le f^2 w'/w+(f')^2 w/w'\) with this weight
at the two arguments. This is why the row test uses
\(D_y\) in its threshold. Empty sets give zero.

For the second inequality drop the indicators after
bounding the two inverses by \(\delta^{-1}\).
The remaining integrated kernel is
\(\int (k_a1)(u) B_j(u,v)^2 (k_c1)(v)d\xi(u)d\xi(v)\).
The two functions have \(L^2\) norm at most one.
The nonnegative symmetric kernel \(B_j(u,v)^2\)
has row sum \(U_{2b,j}(u,u)\le s e^\tau e^{(\tau-2b)j}\)
by the diagonal identity. Apply Schur again.

Let \(S_0\) denote the actual restricted prediction with
these deletions. Combining (12) and the Schatten triangle
inequality in \(L^{2p}\) of the reference pins gives
\[
 \begin{split}
 (\mathbb E_0{\rm Tr}[(S_0^*S_0)^p])^{1/(2p)}
 &\le\sum_j
  \left[(l_j/\delta)^{p-1}\delta^{-2}s e^\tau
                               e^{(\tau-2b)j}\right]^{1/(2p)},\\
 \mathbb E_0{\rm Tr}[(S_0^*S_0)^p]
 &\le C_3\,s^{(5p-3)/2}\delta^{-2p}.                           \tag{13}
 \end{split}
\]
The ratio in the first sum is
\(\exp(-[(p-1)g_1+2b-\tau]/(2p))\), eventually bounded
by some \(\lambda<1\). One can take
\(C_3=C_2^{p-1}\sup e^\tau/(1-\lambda)^{2p}\)
over the eventual range. At fixed cutoff the series
represents \(S_0\) by Hilbert–Schmidt convergence of
the middle kernel and bounded multipliers.
Any further restrictions only decrease each singular
value. No assumption of independence between the
deletions and the tests is needed.

### 6. Power comparison and returns

Intersect each candidate pair for \(\Psi_\infty\) with
the preceding sets. The extra loss is at most the loss
\(\ell_0\) of those sets, and \(X_\infty\) does not
increase. Put \(M=\max(1,{\rm Tr}[(S_0^*S_0)^p])\).
Equation (1) and
\(x^{1-p/r}-x\le p/r\) for \(0\le x\le1\) give
\[
       \Psi_r-\Psi_\infty\le\ell_0+p/r+M^{1/r}-1 .
\]
We use the **actual** pin expectation at this step.
By Jensen with \(2/r\le1\), then Cauchy–Schwarz,
\[
  \mathbb E_{\rm pins} M^{1/r}
      \le(\mathbb E_0 w\sqrt M)^{2/r}
      \le [s^3(1+C_3 s^{(5p-3)/2}\delta^{-2p})]^{1/r}.
\]
This proves (7) with \(C_*=1+C_3\).

There are two consequences at each sufficiently late
fixed \(P\), applied to its finitely many positions.

* With no cap, \(r_N\to\infty\) and
  \(\log S_N(\tau_N)=o(r_N)\) suffice for the power
  error to vanish. Take \(\delta=1/r_N\). A sufficient
  observable upper bound on \(s\) is
  \(S_N(\tau_N)^2/S_N(2\tau_N)\), by monotonicity.
  The ground scalar cancels in this ratio at the same
  spatial geometry and coupling.
* With an eventual cap, \(\delta=1/r\) gives a uniform
  \(O_P(\log r/r)\) mean error. In particular, for the
  CA weak defect \(e\),
  \[
     \lim_N\mathbb E_{\rm pins}e=0
       \quad\Longleftrightarrow\quad
        \lim_{r\to\infty}\limsup_N\mathbb E_{\rm pins}\Psi_r=0 . \tag{14}
  \]
  This follows from CA (2) and (7). The moment (13)
  is obtained after paid deletions. It does not assert
  tightness of the entire untrimmed trace.

The auxiliary power may now be chosen for a tolerance
before cutoff in (14). A single fixed power need not
be necessary, as in CA Section 5. The common sign
coefficient \(\rho<1/2\) must work on the actual issued
family. The persistence input remains separate in the
uncapped case. In the capped case the same short cap
also qualifies for R552bx Section 2. With the remaining
native assumptions and the sign in (14), take the
same outer return after the cutoff statements at fixed
period, then the early-pin and delay limits of R552bs.
The resulting conditional exclusion is
\((0,\operatorname{arcosh}(1/(2\rho))/h)\).

### 7. A clipped extension

With \(0<\tau_*<4h_0\), an eventual cap and the
additional clipped wing hypothesis of BZ Section 2,
(14) still holds. Here is the change to the proof.
At any fixed small tolerance, take \(0\le C_0\le C\)
as in BZ, with \(C(v,y)=C_y(v)\) and
\(\|C_0 C_0^*\|_{L^q}\) eventually bounded for some
\(q>\max(1,\tau_* /(4h_0-\tau_*))\). In addition to
the denominator cuts, retain only the points \(v\)
where \(C_0(v,y)\ge C(v,y)/2\). By BZ (2) the
reference loss \(\int(C-C_0)\,d\xi^{\otimes2}\) can
be chosen small enough that
\[
 2s\|(C-C_0)1\|_{L^2(\xi)}\le\delta .
\]
This pays the actual extra mean loss since its integral
is bounded by pairing \(2(C-C_0)1\) with \(k_{a+b}1\)
and multiplying by \(s\), using (9).

Use \(2C_0\) in the definition of \(Y_{j,y}\).
It dominates the retained \(C\) there in the positive
operator comparison. In (11) replace \(k_{2c}\) by
\(4 C_0 C_0^*\). The factor from this kernel is now
bounded at the chosen tolerance. Equation (10) for
the middle band still gives positive limiting exponent
\(g=2h_0-(1+1/q)\tau_*/2\). Choose \(p\) large enough
that \((p-1)g>\tau_*-2h_0\), then choose \(g_1,g_2\)
as before. The Hilbert–Schmidt part of (12) continues
to use the original \(C\) as an upper bound. Thus at
fixed \(\delta\) we obtain some finite uniform right
side of (13) and total mean loss at most \(4\delta\).
First take the cutoff upper limit, then \(r\to\infty\)
at fixed \(\delta\), then \(\delta\downarrow0\).
No logarithmic rate is asserted when the BZ constants
can deteriorate arbitrarily with tolerance.

### Checks and limitations of the power comparison

For the duplicate fair-bit control of CA Section 5, a
strict excess of \(X_r\) over \(1/2\) at a prescribed
power is compatible with (7). In that example the
uncut singular values are \(1,\gamma,\gamma,\gamma^2\).
The exterior sum is
\(2\gamma^{2r}+2\gamma^{4r}+2\gamma^{6r}\),
so \(X_r\to\gamma\) from above. In the other fair-bit
control, using only the untrimmed exterior limit would
still miss the weak angle. These comparisons explain
the infimum over sets and the order of the two limits.

The following commands displayed the cited definitions,
previous estimates and conventions in the local terminal.
Use the program notes directory in `N` and the relative
paths of the BY, BZ and CA notes in `FBY`, `FBZ`, `FCA`.

```sh
sed -n '159,181p' "$N/YM-R552bk-pin-information.md"
sed -n '84,106p' "$N/YM-R552br-thermal-compaction.md"
sed -n '101,146p;214,240p' "$FBY"
sed -n '57,107p' "$FBZ"
sed -n '20,84p;188,289p' "$FCA"
sed -n '341,403p' "$FCA"
```

## Not done / not checked

**GAP:** no running Wilson bound on the short trace,
the BZ overlap, or the signed quantity in (14).
The finite-regulator bounds control only the approximation
cost. No contraction or measurement was run.

## Resume here

Audit the chart maximizer, the order of absolute values
in (11), cancellation of the marginal factor in the
row cuts and the passage from reference to actual pins.
A useful next step would be to obtain bounds on the
retained low bands directly from signed conditional
Wilson integrals.
