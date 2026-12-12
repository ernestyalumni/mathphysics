# YM-R165 | Spatial cost density at the actual bare parameter

## Result

Write \(Z_t\) for the periodic isotropic Wilson integral and set
\[
  K(h;n,t)=2\log Z_t(h,2n,2n,2n)-\log Z_t(2h,2n,2n,2n),\qquad
  K_n(t)=K(n;n,t).
\]
For every nonnegative coupling \(t\), arbitrary positive integers \(m\le n\) and \(h\ge m\),
\[
 0\le K(h;n,t)\le (2n/m-1)^3 K_m(t),\qquad
 \frac{K_n(t)}{(2n)^3}\le 8\frac{K_m(t)}{(2m)^3}.                  \tag{1}
\]
No small input cost is required. These inequalities apply to the compact matrix groups of YM-R134L.

On paper, assuming the very cold comparison of YM-R162 for fundamental \(SU(2)\), this gives for \(t\) large and **all** \(h,n\ge\lfloor t^{1/48}\rfloor\)
\[
      \frac{K(h;n,t)}{(2n)^3}\le C\,\frac{\log t}{t^{1/16}}.         \tag{2}
\]
In particular the bound on this spatial density tends to zero even at the physical tuning \(t\sim a\log M,\ n=LM\) for \(a,L>0\) fixed and admissible integer sizes. The total bound there is of order \(M^3\log\log M/(\log M)^{1/16}\). It grows without bound.

## Labels

**kernel-checked** for (1) and the abstract filter implication of section 2. **conjectured** for the analytic consequences in sections 3 and 4, which have separate paper inputs. Neither a small absolute cost nor a uniform physical spectral gap has been established. The finite comparison does not require YM-R162. Sections 3 and 4 are paper derivations conditional on the uniform estimates stated there. This packet does not instantiate fundamental \(SU(2)\) as a Lean Gauge. Negative coupling is outside the theorem.

## Evidence

### 1. One axis without a cost ceiling

Use one fixed coupling. Put \(g=\log Z_t\), with \(Z_t\) defined by product probability Haar and face price one minus the real part of the representation trace divided by the dimension. For fixed positive transverse sides let \(f(k)\) be \(g\) with time length \(k\), and write \(k_f(h)=2 f(h)-f(2h)\). Two facts hold for positive lengths.

* The increments \(f(j+1)-f(j)\) are nondecreasing. For finite nonnegative spectral weights, Cauchy–Schwarz gives \((\sum w_i^{j+1})^2\le(\sum w_i^j)(\sum w_i^{j+2})\). Pass to the moment limits of YM-R134L. In Lean, Matrix.lean uses strict positivity of the genuine partition to identify the limit with the exponential of its logarithm. The finite Cauchy–Schwarz step needs only nonnegative weights. This implies \(k_f(h+1)\le k_f(h)\) by comparing the two increments at \(2h,2h+1\) with that at \(h\).
* The ratio \(f(2j)/j\) is nonincreasing. This is the nonnegative dilation inequality from the same limit theorem. In particular \(m f(2n)\le n f(2m)\).

Fix \(c,d>0\). Set \(F(u)=g(u,m,c,d)\) and \(G(u)=g(u,2m,c,d)\). By interchange of axes \(F(2m)=G(m)\). By discrete convexity
\[
 m[G(2n)-G(2m)]\ge2(n-m)[G(2m)-G(m)].
\]
Indeed the increments between \(m\) and \(2m\) are bounded above by the one at \(2m\), and the later ones are bounded below by it. Hence
\[
 \begin{aligned}
  m[2F(2n)-G(2n)]
    &\le 2n G(m)-m G(2m)-2(n-m)[G(2m)-G(m)]\\
    &=(2n-m)[2G(m)-G(2m)].
 \end{aligned}
\]
The two costs compare time \(m\) with \(2m\) at spatial sides \(2n,c,d\) and \(2m,c,d\), respectively. Rotate the three spatial axes and repeat twice, at the same parameter. The multiplier is nonnegative. Only now increase time to \(h\). This proves (1) by time monotonicity and the nonnegativity of the moment cost. The last division uses \(2n/m-1\le2n/m\).

### 2. Formal scope

ConvexAxis.lean proves the positive-time inequalities, including cost_time, even_ratio and secant. Spatial.lean uses only axis symmetry and the moment hypotheses, including the bound on the intermediate rectangle with unequal time length. Density.lean instantiates these hypotheses using wilson_positive, wilson_transfers and wilson_symmetry. In particular wilson_rectangle and wilson_diagonal use the actual integral realBox. The density denominator in density_le is the number of spatial sites. There is no assumption on how the coupling is chosen across different comparisons.

For any filter, suppose \(0\le t_i,\ 0<m_i\le n_i\) eventually and \(K_{m_i}(t_i)/(2m_i)^3\to0\). Then \(K_{n_i}(t_i)/(2n_i)^3\to0\), by density_limit. Both costs at index \(i\) use \(t_i\). This implication contains no premise about the physical tuning beyond the explicitly required limit.

### 3. A conditional classification of joint limits

Let \(m=\lfloor t^{1/48}\rfloor\). For \(t\) large, YM-R162 (2) on the **smaller** torus gives \(K_m(t)\le C\log t\), using the uniform remainder and the bound \(0<c\le\Phi_k(2k)\le1\) of YM-R162 section 7 for every \(k\ge2\). Indeed at a nonzero centered spatial index \(v\), \(k\omega_v\ge c'|v|\). Then \(-\log\tanh^2(k\omega_v/2)\le C e^{-c'|v|}\) by the logarithm formula for \(\tanh\), summable on \(\mathbb Z^3\setminus\{0\}\). Boundedness of \(\gamma_N\) alone would not control the aspect product. Substitution in (1) proves (2). The argument never uses the cold expansion directly on the physical box.

There is a converse range statement for the density. Put
\(C_n=\log(2^{9/2}/\sqrt\pi)-3\log\Phi_n(2n)\), with \(\Phi\) from YM-R162 section 7. For all \(n\ge2\), \(t\) sufficiently large, the same paper inputs give
\[
 \left|K_n(t)-\tfrac32\log t-\log\log t-C_n\right|
 \le C\left(\frac1{\log t}+\frac{n^3\log t}{t^{1/16}}\right).         \tag{3}
\]
For \(n\le m\) use the first error term alone. For \(n>m\) the second term dominates \(\log t\), so (2) and boundedness of \(C_n\) suffice. This second regime gives an inequality with a potentially large error. In the joint limit \(n,t\to\infty\), division by \((2n)^3\) yields
\[
        \frac{K_n(t)}{(2n)^3}-\frac{\tfrac32\log t+\log\log t}{(2n)^3}\longrightarrow0. \tag{4}
\]
Here the \(\log\log t\) term must be retained in an additive approximation when \(t\) grows arbitrarily fast relative to \(n\).
Thus vanishing spatial cost density is equivalent to \(\log t=o(n^3)\). This criterion permits much faster running than logarithmic and is far weaker than the desired seed.

### 4. Thermal entropy and the count of low levels

For this paragraph use the positive compact Wilson transfer on spatial side \(2n\). Its kernel is continuous, positive semidefinite and trace class as in the transfer construction. For example, for a continuous positive kernel on the compact slice one can use its feature vectors \(v(x)\) with \(\langle v(x),v(y)\rangle=T(x,y)\). Their span is separable by continuity and \(\int\|v(x)\|^2\,dx<\infty\). The integral of \(f(x)v(x)\) defines a Hilbert–Schmidt operator whose Gram operator is \(T\). Positive integer trace powers have the periodic normalization, up to a scalar per step that cancels.

Write \(r_i\in(0,1]\) for positive levels divided by the largest one, counted with multiplicities, \(d_i=-\log r_i\) and \(L_s=\sum_i r_i^s\) for \(s\ge1\). Then
\[
      \log L_m\le 2\log L_m-\log L_{2m}=K(m;n,t)
\]
since \(L_{2m}\le L_m\). For \(E\ge0\) this gives
\[
 \log\#\{i:d_i\le E\}\le m E+K(m;n,t).                              \tag{5}
\]
The count includes the ground level. Indeed each counted term contributes at least \(e^{-mE}\). If \(n\ge2m\), the thermal distribution \(p_i=r_i^n/L_n\) satisfies
\[
 H(p)\le2\log\sum_i\sqrt{p_i}
       =2\log L_{n/2}-\log L_n\le K(m;n,t).
\]
Jensen's inequality for \(\log\) gives the first bound, with a finite square-root sum. For the last inequality, \(g(s)=\log L_s\) is convex for real \(s\ge1\) by Hölder. It is differentiable for \(s>1\) by domination using \(\sum r_i<\infty\) and locally bounded \(r^{s-1}|\log r|\). Thus \(2g(s)-g(2s)\) is nonincreasing, with continuity at one by domination. Apply this at \(m\) and \(n/2\), covering odd \(n\) as well.

For \(n=LM,\ E=E_0/M,\ t\sim a\log M\) and fixed \(L,E_0,a>0\), (2) and (5) bound both the log count and the entropy divided by the spatial site count by \(O(\log\log M/(\log M)^{1/16})\). A bounded number of states arbitrarily close to the ground level would already evade this density test. Even the count itself could be exponentially large in a subextensive quantity. These statements use lattice transfer energies with the indicated threshold and impose no identification of their limits with continuum states.

### 5. Replay

The design was committed at f8034abf, and the three additions, driver and verifier were frozen at 943ed700. Use the evidence directory including YM-R134L and YM-R134Lr at 2518c008. Stage the dependencies with YM-R134L/stage.py from October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. In the pinned offline Lean 4.35.0 image run YM-R165/check.sh with the evidence and staging directories, in that order, and fresh temporary modules. Supply both directories and the transcript to YM-R165/verify.py.

The investigator's release run accepted 32 sources and 85 axiom reports, with an exact match to the 29-source, 71-report prefix of YM-R134Lr after restoring its original footer. The 14 new reports name only propext, Classical.choice and Quot.sound. The complete transcript in ledger/evidence/YM-R165/lean-audit.txt has SHA-256 711fa8d91f4ab2b231568861c4132b4d0f089050688a8e75f1882d9d1289adb3. The verifier rejected a changed baseline source hash, a replacement axiom on wilson_rectangle, a missing last line and an appended extra line. See YM-R165r for the independent disposition when available.

## Not done / not checked

GAP: absolute smallness at a fixed physical length requires a bound on the **total** cost. No estimate here proves the requisite six-percent ratio, establishes uniqueness, or supplies a continuum construction. No small-cost or moment premise is inferred from a finite simulation.

## Resume here

Determine how much of the cubic growth is forced by the abstract moment and symmetry hypotheses, and which additional property of Wilson link geometry could exclude such growth at logarithmic tuning.
