# YM-R551-period. Thermal corrections to the native three-delay test

## Result

For a common padded prefix, the ordinary Wilson defect equals a forward
difference-spectrum integral minus a positive reverse term. The latter is
bounded by the opposite endpoint Gram matrix times \(t/(eL)\), where
\(L\) is the unused arc. This vanishes in the issued order without a gap.
A shifted fold gives the desired finite sign on each absolute energy
difference and returns to the original defect. A five-delay alternative
uses only fixed local placements. One calibrated relative test
propagates to earlier delays of the same fold. Excited pairs still contribute.
A finite witness requires a separate, signed native return estimate.
The main bounds are (5) for the original readings, (8) for the trace,
(9) for complex prefixes, (12) for late tests and (15) for a witness.

## Labels

**Conjectured** for the paper arguments and their application, pending
independent review. **Source-claims** for the issued construction and
the inputs identified below. All rational controls are hand calculations.

## Evidence

### 1. Reading fixed before taking limits

Use one November hierarchy and its ordinary, unselected table.
Source paths in this note are relative to
`OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/`.
Let `Y` denote `YangMills/` and `I` denote
`YangMills/WilsonProof/NativeSupport/IssuedBridge/`.

* Start with the class \(\tau=\sum_\mu T_{\mu\mu}\) in grade four
  and the fixed reference lift \(v=S.\mathrm{representative}(4,\tau)\).
  Read `correlation none`. Both the subtraction in `centeredTrace`
  and the table in `traceTwo` use the selected character
  (`Y/CorrelationHierarchy.lean:145–158`). The representative and
  quotient conventions occur in `I/OriginalTraceTest.lean:34–53`.
* Write \(a=a_N=1/\mathrm{denominator}(N)\), \(P=P_m=\mathrm{period}(m)\),
  \(M=P/a\). For each slot of grade \(g\), with reference token \(v\),
  the mark is
  \[
   O(v,y)=a^{-g}\,\mathrm{places}
      [\mathrm{scaled}(\vartheta_N^{-1})\,\mathcal T_{N,m}^{-1}v](y)
  \]
  where \(\mathcal T\) is the **terminal coefficient map**.
  See `YM/Source/Insertion.lean:73–87`, `YM/Source/Construction.lean:40–61`
  and `YM/Source/Local.lean:85–106`. At the fitting cutoff these are
  bounded finite-stencil functions. A slot can use links across time slices.
* Use the native time axis (last coordinate, `YM/Space/Configurations.lean:24–33`).
  A time-first implementation must permute the labels and stencils too.
  Reflection means reverse the word, reflect its points and use
  \(Jv=\mathrm{mirrorGroup}(\mathrm{time\ reflection})\,\overline v\).
  This is conjugate linear, involutive and descends to the quotient
  (`YM/Euclid/Register.lean:67–95`, `Null.lean:165–171` and
  `Words.lean:56–82` in that directory). At cutoff this gives exactly
  the conjugate pulled-back insertion, by `reality`, `rotated` and
  `translation` in `YM/Source/Construction.lean:69–126`. That file also
  gives the literal unit, gauge invariance, locality and linearity.
  Thus use **the reflected lift** on the left, even if a different
  section would give the same limiting label.
* `I/OriginalPhaseContours.lean:23–38` reduces adjoint invariance of
  the trace to reality and invariance of the contracted tensor under
  the turn on the quotient. This does not give \(Jv=v\) for an arbitrary
  section. For an optional symmetric one-word experiment declare
  \(v_+=(v+Jv)/2\) from the start. Its projection is \(\tau\) and
  \(Jv_+=v_+\). The finite readings for these two choices can differ.

For the general case fix a finite prefix of distinct-site future words
(distinct within each word), a common width \(W\), and a margin
\(\delta>0\) with all times in \((\delta,W-\delta)\). Include fixed
positive margins between distinct sites in spacetime. Choose lattice
\(W_N,d_N,t_N\) tending to \(W,d,t\) with \(d_N\ge0,\ t_N>0\).
Use the same rounded word at every reading and reflect exactly. Below
\(W,d,t\) also denote these mesh values in finite formulas. Use even
mesh shifts when preserving an auxiliary coarse origin. For the first
gate put the trace at time \(h>0\), \(W=2h\) exactly on each mesh.
Its two-point separations are \(2h+d+jt\), including both pads.
The temporal half-width of each fine stencil, including link endpoints,
is at most \(a b_i\) for a fixed integer \(b_i\). Require these widths
and rounding errors to fit inside the margins. Write
\[
 w=W/a,\qquad U=P-2W,\qquad L=U-d-2t .
\]
Take \(L>0\). The reflected word lies in \((-W,0)\) and the right word
in \((s,s+W)\), \(s=d+jt\). Fixed configurations must fit strictly
in the period patch with distinct sites also modulo the period. This
holds eventually, including \(d=0\). The opposite endpoint below will
be placed near the origin by translation.

### 2. Literal ordinary trace and reflection

By `Y/WilsonLattice.lean:25–57` and `Y/WilsonProof/WilsonBridge.lean:24–36`,
the numerator integrates the product of all slots against
\(e^{-\beta\sum_f(1-\operatorname{ReTr}U_f/2)}\) in product probability
Haar for fundamental SU(2). The denominator is the same integral with
no slots. Use all ordinary physical states, with no flux selection.

For clarity, slice the integral at integer times. Write \(V(X)\) for
the spatial Boltzmann factor of slice \(X\). The kernel from \(X\) to
\(Y\) has factors \(V(X)^{1/2}V(Y)^{1/2}\) and the temporal plaquettes
integrated over joining time links. The latter average is the product
of single-link convolutions with \(e^{-\beta(1-\operatorname{ReTr}g/2)}\)
and the boundary gauge projection. Indeed the time links gauge-transform
the upper spatial links, and their Haar integral averages that transform.
On the gauge-invariant space the electric convolution \(D\) is positive
and injective at \(\beta>0\). Expand the exponential in tensor powers of
the fundamental character, with positive coefficients, and each SU(2)
irrep occurs in some power. The operator
\(T_* = V^{1/2} D V^{1/2}\) there is positive and compact (bounded
continuous kernel on a compact space). This is the spatially symmetric
convention of R515. A change to an electric-symmetric representation
must also transport the marks.

Set \(\lambda_*=\|T_*\|\), \(T=T_*/\lambda_*\), \(Z=\operatorname{Tr} T^M\).
Build \(A_i\) by the **same** path integral on the width-\(w\) band with
word \(i\) inserted, retaining half spatial weights at its ends and
dividing by \(\lambda_*^w\). The near boundary is the row, the far one
the column. The empty band gives \(T^w\). Change variables by boundary
gauge transformations extended through the band to see invariance at
both ends. Absolute kernels are bounded by the unmarked band kernel
times the finite sup norm of the word, so the band operators are
Hilbert–Schmidt. Reversing time interchanges the ends and inverts
temporal links with unchanged Haar and Wilson weights. The reflected
word therefore gives \(A_i^*\). Gluing restores all slice weights
once, and the common normalization cancels because the exponents sum
to \(M\). In particular
\[
 C_{ij}(s)=Z^{-1}\operatorname{Tr}
      (A_i^*T^{s/a}A_j T^{(U-s)/a}),\qquad 0\le s\le U .             \tag{1}
\]
Every arm uses the same \(Z\). No vacuum normalization of the state
and no transfer assumption for the coarse marginal enter (1).

Take \(T e_\alpha=e^{-aE_\alpha}e_\alpha\), \(E_\alpha\ge0\), including
multiplicities. For \(G_{\alpha\gamma,ij}=
\overline{(A_i)_{\alpha\gamma}}(A_j)_{\alpha\gamma}\), each \(G\)
is positive semidefinite. The full sum is
\[
 C(s)=Z^{-1}\sum_{\alpha,\gamma}
  e^{-sE_\alpha-(U-s)E_\gamma} G_{\alpha\gamma}.                     \tag{2}
\]
For a complex column \(z\) the coefficient uses
\(|\sum_i z_i(A_i)_{\alpha\gamma}|^2\).
Absolute convergence follows by Hilbert–Schmidt Cauchy–Schwarz.
For the singleton a literal unit subtraction changes \(A\) by a
multiple of \(T^w\), affecting only constant-in-\(s\) contributions.
Replacing one slot by the unit inside a longer word can change its
positive-energy amplitudes.

Let \(K\) collect **all** \(E_\alpha=E_\gamma\) terms, including distinct
degenerate excited states, with weights \(e^{-U E_\alpha}/Z\).
On positive differences define matrix measures
\[
 \begin{aligned}
 F&=Z^{-1}\sum_{E_\alpha>E_\gamma}e^{-UE_\gamma}G_{\alpha\gamma}
             \delta_{E_\alpha-E_\gamma},\\
 R&=Z^{-1}\sum_{E_\gamma>E_\alpha}e^{-UE_\alpha}G_{\alpha\gamma}
             \delta_{E_\gamma-E_\alpha}.
 \end{aligned}
\]
Both include transitions between excited states. Thus
\[
 C(s)=K+\int e^{-s\omega}\,dF+\int e^{-(U-s)\omega}\,dR,\qquad
 F_{\rm tot}\preceq C(0),\quad R_{\rm tot}\preceq C(U).               \tag{3}
\]
The opposite band \(A_i^*\) is itself a future word, with times
\(W-\tau_i\) for original slot times \(\tau_i\) and reflected tokens
in reverse order. Cyclicity gives \(C_{A^*}(s)^T=C_A(U-s)\).
Use coefficients \(\bar z\) for that partner. In particular \(C(U)\)
is the transpose of a fixed-geometry endpoint Gram matrix. For the
symmetric midpoint singleton \(A=A^*\), so \(F=R\) and \(C(U)=C(0)\).
Even if each \(A_i=A_i^*\), in general only \(R=F^T\) follows.

### 3. A reverse penalty with no spectral-gap premise

Use R551's sign \(B_q[C]=-qC(d)+(1+q)C(d+t)-C(d+2t)\).
For \(x=e^{-t\omega}\), (3) gives exactly
\[
 \begin{aligned}
 B_q[C]&=B^+_q-B^-_q,\\
 B^+_q&=\int e^{-d\omega}(1-x)(x-q)\,dF,\\
 B^-_q&=\int e^{-L\omega}(1-x)(1-qx)\,dR.
 \end{aligned} \tag{4}
\]
The superscript \(+\) denotes forward orientation. The constant
cancels. For \(0<q<1\) and \(L>0\),
\[
 0\preceq B^-_q\preceq b_q(L/t) C(U),\qquad
 b_q(r)=\max_{0\le x\le1}x^r(1-x)(1-qx)
 \le \min\{1,1/(er),(1-q)/(er)+4q/(er)^2\}.                      \tag{5}
\]
Indeed \(1-x\le t\omega\), \(1-qx=(1-q)+q(1-x)\), and
\(\sup_{\omega\ge0}\omega^j e^{-L\omega}=(j/(eL))^j\) for \(j=1,2\).
One can replace \(L,C(U)\) by \(\ell,C(d+2t+\ell)\) for any mesh
\(0<\ell\le L\), using the remaining exponential in (3).
At \(L=0\) use the bound \(C(U)\). For fixed \(q<1\) a reverse atom
at \(t\omega=1/r\) gives multiplier asymptotic to \((1-q)/(er)\).
The order of the bound is sharp with only endpoint control.

R105's thermal counterexample computes **minus** this defect.
At the midpoint the reverse term can hide a forward violation. If only
\(B_q^+\) is available then subtract (5) for a lower bound on the
ordinary defect. For an upper bound \(B_q^+\) suffices. A calculation
of the full ordinary defect already includes both terms.

### 4. Symmetrization and its limits

A fixed linear combination with mesh offsets \(jt\), \(0\le j\le k\),
has forward polynomial \(p(x)=\sum c_jx^j\) and reverse polynomial
\(x^kp(1/x)\) after factoring the two endpoint exponentials.
Vanishing of the latter on all \(0<x<1\) forces every \(c_j=0\).
The same obstruction for arbitrary distinct real delays follows
by linear independence of the exponentials (differentiate at zero
to obtain a Vandermonde system). This argument concerns universal
linear stencils with unrestricted spectra. Symmetry can **align the
signs** without isolating the forward amplitudes.

#### 4a. Fold with a calibrated threshold

Take a mesh length \(2d+3t<V\le U\) and form
\[
 D_V(s)= C(s)+C(V-s)
 =2K+\int [e^{-s\omega}+e^{-(V-s)\omega}]\,d\rho_V,\qquad
 d\rho_V=dF+e^{-(U-V)\omega}dR.                                \tag{6}
\]
For \(V=U\) this is the R500 and R525 Section 3 folding convention
with the transpose from (3). R528b Section 1 retains the reversed
polynomial in the error of a damped, correlated time window and
suppresses low differences with an endpoint zero. Here the goal is a
threshold sign at one physical \(t\). Our \(q\) is independent of the
fine mesh, unlike an individual damping \(e^{-a\kappa_0}\).

Set \(n=(V-2d-2t)/t>1\), which need not be integral, and
\[
 r_n(x)=\frac{x-x^n}{1-x^{n+1}},\qquad
 u=r_n(q),\qquad q-u=\frac{q^n(1-q^2)}{1-q^{n+1}}.
\]
Then \(0<u<q\). Substituting in the **same three offsets** gives
\[
 B_u[D_V]=\int e^{-d\omega}(1-x)(1-x^{n+1})
                     [r_n(x)-r_n(q)]\,d\rho_V .                 \tag{7}
\]
Indeed the bracket before factorization is \(x-u-x^n(1-ux)\).
For \(y=-\log x>0\), \(r_n(x)=\sinh((n-1)y/2)/\sinh((n+1)y/2)\).
Its log derivative in \(y\) is negative since \(z\coth z\) strictly
increases for \(z>0\) by \(\sinh(2z)>2z\). Thus (7) is positive
precisely for \(q<x<1\) at the scalar-kernel level and negative
for \(0<x<q\). Use zero at equal energies by continuity. With
\(n=1\) the uncalibrated first numerator \(x-x^n\) vanishes
identically, so this threshold construction needs the stated room.

For the declared midpoint \(v_+\), use \(V=U\) and \(D_U/2=C\).
Only the three original values are needed. The exact correction is
\[
 B_u[C]-B_q[C]=(q-u)[C(d)-C(d+t)]\ \succeq 0,                  \tag{8}
\]
by (6) and \(U>2d+3t\). The multiplier change is exponentially
small in \(n\) for fixed \(q\). This changes the finite decision
threshold on differences. It supplies no exponential bound on
convergence to the returned state.

For a general complex prefix, \(V=U\) adds another local experiment.
Its limiting form can contain an independent partner contribution.
To recover exactly R551 use \(V\) rounded near \(U/2\), so both \(V\)
and \(U-V\) diverge. This costs three extra readings, with no
assumption about the return at moving middle points. Specifically,
\[
 -E_-\preceq B_u[D_V]-B_q[C]\preceq E_+,\qquad
 \begin{aligned}
 E_-&=(q-u)C(d+t)+\frac{t}{e(V-d-2t)}C(0)+\frac{ut}{e(U-V+d)}C(U),\\
 E_+&=(q-u)C(d)+\frac{(1-u)t}{e(U-V+d)}C(U).
 \end{aligned} \tag{9}
\]
Here \(U-V+d>0\). In the added stencil the \(F\) integral has
the negative reversed kernel with remaining distance \(V-d-2t\).
The \(R\) integral has the forward kernel with initial distance
\(U-V+d\), which can have **either** sign. Use \(-u\le x-u\le1-u\),
the first-power estimate in (5) and the coefficient change (8)
without its sign. For finite lower bounds on \(B_q[C]\) computed
from (7) subtract \(E_+\). No unknown moving-point normalization
is used. If \(n\) is nonintegral a finite certificate must enclose
\(u\) using the actual lattice lengths.

#### 4b. A local symmetric polynomial

A second choice keeps the span \(2t\), inserting two half-step
readings. Take \(t/2\) lattice aligned, \(r=\sqrt q\),
\(y=e^{-t\omega/2}\), and
\[
 p(y)=(1-y)^2(y-r)(1-ry)=y^4p(1/y).
\]
Weight \(C(d+jt/2)\) by its coefficients in increasing order,
\((-r,(1+r)^2,-2(1+r+r^2),(1+r)^2,-r)\). Equations (2)–(3)
give the exact finite defect
\[
 \int p(y)\,[e^{-d\omega}dF+e^{-L\omega}dR].                  \tag{10}
\]
Each nonconstant path has the threshold sign of \(x-q\). The
reverse part in absolute quadratic form is bounded by
\(4(t/(2eL))^2 C(U)\), since \(|y-r|,|1-ry|\le1\).
In a universal equally spaced stencil with both orientations
required to change sign at \(r\), there must be roots at \(r\)
and \(1/r\). If constants cancel and both orientations are
positive just below \(1\), the root at \(1\) has even multiplicity.
Thus degree four is minimal **under those requirements**.

The returned operator in (10) is a different form, with
\(Y=e^{-tH/2}\) and filter \(S'=e^{-dH/2}(1-Y)(1-rY)^{1/2}\),
namely \(S'(Y-r)S'\). Its range argument uses the same determining
dictionary as R105 because \(\ker S'=\ker H\). This tests the same
proposed rate. The finite value in (10) cannot be substituted for
the value of R551's original defect.

### 5. What returns and in which order

Fix a strictly increasing period-index sequence \(p\) and a **single**
issued refinement. Write \(m_k=p((\mathrm{run.refine}\ p\ hp).\mathrm{indices}\ k)\).
For each \(k\) sufficiently large, first send \(N\to\infty\) with
\(m=m_k\) fixed, then \(k\to\infty\). For fixed tokens use compact
separated configurations in the strict patch \((-P_m/2,P_m/2)^4\)
at the inner step. The node comparison allows rounding. The outer
step uses a **fixed** separated compact set and the same refinement
for every entry, partner, prefix and delay. This is the content used
from `Y/FiniteVolume.lean:15–42` and
`Y/WilsonProof/NativeSupport/OriginalPointReturns.lean:22–29`,
implemented via `I/OriginalPointReturns.lean:19–62` and
`Y/WilsonProof/NativeSupport/ContinuumConstruction/ElectedPublicCorrelation.lean:31–43`.

Consequently \(C(0),C(U),C(d),C(d+t)\) have eventually bounded norms
in this order for each fixed prefix. For \(C(U)\) use the translated
partner at zero delay in (3), including its fixed outer margins.
In particular the bound for \(C(U)\) uses no outer return on a
configuration escaping to the seam. The fixed width \(W\) may depend
on the prefix. It follows that the norms of (5) and (9) tend to zero
in iterated limsup. The ordinary \(B_q[C]\) has the returned limit
\(B_\infty\) by entrywise convergence. Thus both \(B_q^+\) in (4)
and \(B_u[D_V]\) with the middle fold have
\[
 \limsup_k\limsup_N \|\text{form}_{N,m_k}-B_\infty\|=0.         \tag{11}
\]
The same holds for (8) on its symmetric singleton. No separate
inner limit for an orientation is needed. Taking \(P/a\to\infty\)
with fixed physical \(P\) alone cannot dispose of the reverse arc.

A useful stronger identification concerns the **weighted** forward
measure pushed to \([0,1]\) under \(x=e^{-t_N\omega}\),
\(d\nu=e^{-d_N\omega}(1-x)dF\). Its \(j\)-th moment differs from
\(C(d+jt)-C(d+(j+1)t)\) by a positive reverse term bounded above by
\(t C(U)/(e[U-d-(j+1)t])\) for each fixed \(j\ge0\) with positive
denominator. By (3) the masses are bounded eventually. Polynomial
approximation and polarization therefore give (11) for integrals
of every fixed continuous test against \(\nu\), with target the
pushforward of \(e^{-dE}(1-e^{-tE})d\sigma(E)\) for the returned
matrix spectral measure \(\sigma\). This avoids resolving possible
accumulation of transitions at zero. It says nothing about which
lower levels supplied those moments. R471 treats the bilateral
measure with a different uniqueness argument.

For the original criterion set \(X=e^{-tH}\) in the returned
unselected chamber. For \(v_z=\sum z_i v_i\), \(S=e^{-dH/2}(1-X)^{1/2}\),
\[
 z^* B_\infty z=\langle S v_z,(X-q)S v_z\rangle.
\]
If the limsup of the maximum eigenvalue is nonpositive on **every**
prefix of a dictionary dense in this chamber, with common physical
\(t,d,q\), then continuity and
\(\overline{\operatorname{ran}S}=(\ker H)^\perp\) imply \(X\le q\)
there. Use R105, equations (2)–(3), and R106's unselected support
comparison to pass the exclusion to every actual character of this
hierarchy. The weighted moment statement and the sign implication
allow prefix-dependent cutoff thresholds. A single trace direction
cannot establish this hypothesis.

### 6. Propagating a calibrated late sign to earlier delays

Here is a relative test that uses (7) without a moving-point
return. It parallels R91 Section 4, which uses log convexity of
**second** differences. The first differences of the fold are
strictly log concave for a single nonzero frequency, so that proof
cannot be applied to these data directly.

Fix the same \(V,U,A_i\) and the same direction \(z\) throughout this comparison.
Write \(s_j=d+jt\),
\[
 L_j=z^*[D_V(s_j)-D_V(s_j+t)]z,\qquad
 n_j=(V-2s_j-2t)/t .
\]
For \(n_J>1\), the following finite implication holds.
\[
 L_{J+1}\le r_{n_J}(q)L_J
 \quad\Longrightarrow\quad
 L_{j+1}\le r_{n_j}(q)L_j\quad(0\le j\le J).                 \tag{12}
\]
It also holds as a matrix implication by testing all \(z\).

To see this, put \(y=t\omega,\ y_*=-\log q,\ a_j=(n_j+1)/2\).
Subtract the hyperbolic cosines in (6). Then \(L_j=f(a_j)\), with
\[
 f(v)=4\int e^{-V\omega/2}\sinh(y/2)\sinh(vy)\,d(z^*\rho_V z),
 \qquad \phi(v)=\sinh(vy_*).
\]
The threshold is \(\phi(a_j-1)/\phi(a_j)\). When the positive
measure vanishes all the inequalities hold. Otherwise \(f>0\)
on \(0<v\le a_0\), and \(f''/f\) is nondecreasing on the open
interval. Indeed, it is the average of \(y^2\) under weights
proportional to the integrand. Passing from \(v_1\) to \(v_2>v_1\)
tilts those weights by the increasing function
\(\sinh(v_2 y)/\sinh(v_1 y)\), by the same \(z\coth z\) calculation
as in (7). The covariance of two increasing functions is
nonnegative by averaging the product of their pairwise differences.
Derivatives are justified on the interior by exponential damping.
At \(a_0\) use continuity from below and (3).

For \(W_f=f'\phi-f\phi'\), one has \(W_f(0)=0\) and
\(W_f'=f\phi(f''/f-y_*^2)\). The derivative can switch sign only
from negative to positive. Hence once \(W_f(v)\ge0\) at a positive
interior point, it remains nonnegative thereafter. In fact a later
negative derivative would force strict decrease all the way from
zero to that point. The hypothesis of (12) gives
\((f/\phi)(a_J-1)\le(f/\phi)(a_J)\), so at some interior point
of that interval \(W_f\ge0\) by the mean value theorem.
Thus \(f/\phi\) is nondecreasing from \(a_J\) on. Since
\(a_{j-1}=a_j+1\), this proves (12) without dividing by a
measured difference.

For an application use \(V\) near \(U/2\), or \(V=U\) for a
symmetric singleton. For **each** member of a family with dense
complex span, suppose that for some \(J=J(N,k,w)\) tending to
infinity in the issued order one certifies the left side of (12)
with \(n_J>1\) and the same \(q\). For each fixed \(j\) the right
side eventually applies and \(r_{n_j}(q)\to q\). Equations (9)
and (11), used at the fixed \(s_j\), give \(m_{j+1}\le q m_j\)
for the returned moments \(m_j=\int x^j d\nu_\infty\) of Section 5.
Then \(m_j\le q^j m_0\) excludes positive mass on every
\([q+\epsilon,1]\). The weight is strictly positive at positive
energy. The spectral projection on the open low band consequently
kills the entire generating family and its closed span. The same
conclusion follows with the eventual premise for every fixed
\(q'\in(q,1)\) in place of \(q\), by letting \(q'\downarrow q\).
This route needs unbounded delays for **each** generator.
The mixed-prefix criterion uses three fixed delays.
A vanishing absolute error at the late index is insufficient.
A lone subgap atom has exponentially small late differences.

A sharp failure of the uncalibrated version occurs for a symmetric
swap with \(x=3/4,\ q=1/2,\ d=0,\ t=1,\ V=U=2J+4\).
At index \(J\), \(n_J=2\) and \(L_{J+1}/L_J=12/37<1/2\)
for every \(J\). The calibrated threshold \(2/7\) correctly
rejects it. At fixed early indices the ratio tends to \(3/4\).
Thus proximity to the midpoint matters even for a relative test.

For a mixed sign check with the same \(q,d,t\), take \(M=10,\ W=2,\ V=U=6\). Use a
single ground label and 21 eigenvalues \(x=3/4\) and five
\(x=1/4\). Couple the ground label symmetrically to each excited
label by a midpoint mark of amplitude \(1/x\), with no other
entries. Two one-step pads cancel that amplitude in the band.
Directly \(Z C(s)=\sum_x m_x(x^s+x^{6-s})\) with multiplicities
\(m_x=21,5\). For \(s=0,1,2,3\) the numerators in units of
\(1/4096\) are \(121810,90064,76960,73216\). Hence the late ratio
is \(3744/13104=2/7\), exactly the calibrated bound. The earlier
ratio is \(13104/31746<14/31=r_4(1/2)\). Equivalently, at the
late threshold the two kernel brackets below in Section 9 have
weighted sum \(21(5/224)+5(-21/224)=0\), since the prefactor
\(x(1-x)=3/16\) agrees. This illustrates (12) even when a single
word mixes frequencies on both sides of the target.

### 7. Optional finite-state comparison for a contraction

The following applies the same-period variance method of R24
(also R42 and R46) to the **whole signed defect**. It can pay for
discarded outer labels without bounding the sup norm of a grade-four
cylinder in the continuum. This is an alternative to retaining the
full thermal double sum.

Fix \(z,\ A=\sum_i z_i A_i,\ s_j=d+jt,\ c=(-q,1+q,-1)\).
Write \(T[l]=T^{l/a}\) and take \(\ell=2W+s_2\). Use an even
mesh step \(t/a\) for symmetric pads, which can be arranged before
rounding. Form the self-adjoint width-\(\ell\) block
\[
 H_z=\sum_{j=0}^2 c_j T[(s_2-s_j)/2] A^* T[s_j] A T[(s_2-s_j)/2].
\]
Set \(B=z^*B_q[C]z=\operatorname{Tr}(H_z T[P-\ell])/Z\).
For a fixed mesh-rounded physical \(\rho>0\) and \(P>2\ell+\rho\),
\[
 Q=\operatorname{Tr}(H_z T[\rho] H_z^* T[P-2\ell-\rho])/Z.
\]
This is a sum of ordinary four-word readings on a fixed region of
duration \(2\ell+\rho\) with the two copies disjoint. Each of the
nine terms, expanded in the prefix, has a fixed separated return.
In particular \(Q\) is eventually bounded in the stated order.

Let \(\pi_i=e^{-PE_i}/Z,\ h_i=e^{\ell E_i}(H_z)_{ii}\).
Then \(B=\sum_i\pi_i h_i\) and \(Q\ge\sum_i\pi_i h_i^2\) by
retaining the diagonal of the nonnegative spectral double sum.
For any retained set \(I\) of outer labels, define
\(p=\sum_{i\in I}\pi_i>0,\ B_I=\sum_{i\in I}\pi_i h_i/p\).
Two useful bounds are
\[
 |B-p B_I|\le\sqrt{(1-p)Q},\qquad
 |B-B_I|^2\le \frac{1-p}{p}(Q-B^2).                         \tag{13}
\]
Apply Cauchy–Schwarz first on the complement and then to
\((1_I-p)(h-B)\) under \(\pi\). For a single top label the second
factor \((1-p)/p=Z-1\) is the complete excited trace in R24.
Here \(B_I\) for that label is the **finite spatial vacuum** defect.
If \(B_I\le0\), then \(B\le\sqrt{(1-p)Q}\) even if signs cancel
among the retained labels. Restricting the outer label still leaves
the full intermediate sum inside \(H_z\). An intermediate truncation
or a noncommuting compression needs its own estimate.

For example, the following directional error budget suffices for a
limiting upper sign. Bound the retained contribution \(p B_I\)
from above by a quantity with nonpositive iterated limsup and
make \((1-p)Q\) vanish in that order for every fixed combination.
This does not require a vacuum interpretation. Conversely a bound
on \(Z-1\) alone at one regulator compares two states on that
regulator. It supplies no rate for the spatial, cutoff or hierarchy
return of either state.

### 8. Paying for an actual finite witness

#### Native normalization and the optional coarse replacement

Recheck R545 and R549 at the source. For a grade \(g\) reference
level \(r\), put \(x_j=(\mathrm{entries}\ j\ (\mathcal T^{-1}v)).x\).
The fields `reads` and `bare_coord` give \(x_r=v\) and
\(x_N=\mathcal T^{-1}v\). The forward-in-level estimate `back` gives
\(\|x_{j+1}\|_1\le c_{j+1}\|x_j\|_1\) with the stage columns
\(c_{j+1}\). This includes the unit coordinate. Check
`YM/Source/Insertion.lean:89–114` and `YM/Labels/Reference.lean:123–128`
where `core` removes index zero but `coeffSize` sums all indices.
From `YM/RG/History.lean:68–74,94–109,220–231` and
`YM/Lattice/Scale.lean:69,96–108`,
\[
 \log c_{j+1}\le J(j+1)^{-2}\log b_j,\qquad
 a_{j+1}=a_j/b_j,\qquad J(j)\longrightarrow\infty .
\]
Here \(b_j\) is the scale factor. Splitting off the finite head
gives \(\prod_{j=r}^{N-1} c_{j+1}\le C_\eta a_N^{-\eta}\) for every
\(\eta>0\). In the fixed frame the inverse threshold weights cost
at most powers of \(\sqrt{\widehat\beta_N}\) since the monitor is
at least one. The hatted coupling parameter \(\widehat\beta_N\)
grows logarithmically in \(1/a_N\). Taking the absolute polynomial
coefficient sums in `YM/Source/Local.lean:85–106` therefore gives
\(\|O(v)\|_\infty\le C_{v,\epsilon}a^{-g-\epsilon}\).
The finite head and polynomial constants depend on the tokens.
These estimates alone would give a divergent allowance in (5).
The endpoint **correlations** in Section 5 avoid that loss.

For the auxiliary straight factor-two observations use R546 (1)
conditionally, on all its ordinary curvature, fit and annular
hypotheses. With total slot grade \(G\), \(l\) slots, a common
box radius \(R_0\) in coarse cells beyond the fixed stencils,
and the specified observation enlargement, the telescoped replacement
cost per product is at most
\[
 l C\,C_{\mathrm{words},\epsilon}\,
 a^{-G-\epsilon}\exp[-g_0(R_0-C_0\beta)_+].                    \tag{14}
\]
Here \(C,g_0,C_0,\theta>0\) are the R546 constants, with
\(\log(1+R_0)\le\theta\beta\). Each replacement conditions on the
coarse data and free exterior in the error estimate. Other fine
marks lie outside that box and replaced predictors are coarse
measurable with no larger sup norm. Allocate the exponent
\(\epsilon/l\) to each nonempty slot. For
\(R_0=\lceil A_0\beta+D_0\log(1/a)\rceil\), take \(A_0\ge C_0\)
and \(g_0D_0>G+\epsilon\). The physical extra support
\(2a(R_0+O(1))\) shrinks at logarithmic tuning. Require disjoint
boxes including enlargements and translated or reflected placements
consistent with the chosen coarse grid. A grade-four pair has
\(G=8\), its four-word control \(G=16\). Increase the constants
for the entire finite list. A numerical use requires actual constants
and onset thresholds. R545's earlier full transverse bound has extra
hypotheses. R550's zero-coupling spatial plaquette with mean-zero
prediction and second moment \(1/4\) is a calibration only.

Derive the thermal identities on the exact **fine** law. Transfer
each required reading by (14) plus its own computational error.
Approximate ratios need certified denominators. If using middle
points in (6), verify the additional boxes there too. No separate
native return at moving middle points is inferred. A conditional
mean with a different footprint, parity or time origin is not
automatically the translated band operator of (1).

#### Signed error ledger

Fix the direction \(z\) and write \(b_{N,k}=z^*B_q[C_{N,m_k}]z\),
\(b_k=\lim_N b_{N,k}\), \(b_\infty=\lim_k b_k\). For a Hermitianized
finite estimate \(\widehat b\) let \(\epsilon_{j,il}\) enclose
the absolute entry error against the exact fine reading, including
any replacement. Set
\[
 D_{il}=q\epsilon_{0,il}+(1+q)\epsilon_{1,il}+\epsilon_{2,il},
 \quad D_s=(D+D^T)/2,\qquad E_{\rm read}=|z|^T D_s|z|.
\]
For a matrix comparison use the maximum row sum of \(D_s\).
For other stencils use the absolute values of their actual
coefficients on each reading, including any scalar evaluation
errors. For a lower bound write
\[
 b_\infty\ \ge\ \widehat b-E_{\rm read}-E_{\rm convert}
                                  -e_{\rm cut}-e_{\rm out}.    \tag{15}
\]
Use **one** conversion to the ordinary finite \(b_{N,k}\).

* For the literal three readings take \(E_{\rm convert}=0\).
* Starting from the forward integral use the upper bound in (5).
  Starting from the middle fold use \(z^*E_+z\) in (9). For (8)
  subtract the correction, bounded above by \((q-u)C(d)\) in
  the singleton. Enclose the endpoints used in any such bound.
* For a retained comparison use the appropriate side of (13),
  including the error in the retained calculation. Equation (10)
  instead needs its **own** return ledger.

The remaining inputs are upper bounds on \(b_{N,k}-b_k\) and
\(b_k-b_\infty\). The weakest directional input for a positive
witness is just a certified upper bound on their **sum** smaller
than the paid finite margin. Neither two-sided entrywise rates nor
a uniform estimate in the dictionary size are necessary. For
example, a sufficient two-stage certificate uses cofinal increasing
\(N_0=N,N_1,\ldots\) and \(k_0=k,k_1,\ldots\) with
\[
 b_{N_i,k}-b_{N_{i+1},k}\le a_i,\qquad
 \limsup_{n\to\infty}(b_{n,k_i}-b_{n,k_{i+1}})\le f_i .
\]
Certified nonnegative summable majorants give
\(e_{\rm cut}=\sum_i a_i,\ e_{\rm out}=\sum_i f_i\) by telescoping.
The common \(n\) in the second comparison tends to infinity for
**each fixed pair** of periods. This does not permit a coupled
diagonal limit. A finite series of observed increments leaves its
tail unpaid. An upper certificate uses the reverse inequalities.

**GAP**. The inspected fixed-period and outer point-return statements
give eventual closeness for each tolerance. In particular
`I/PhysicalPeriodUniform.lean:14–56` argues by contradiction and
subsequence compactness, and `I/OriginalPointReturns.lean:41–62`
uses an eventual outer comparison. Neither gives the signed tail at
a specified \((N,k)\). The growing-volume change of state, including
the excited forward weights in (4), is still present after (5).
No assumed exchange with a fixed-spatial-volume zero-temperature
limit can supply this input.

If the right side of (15) is \(b>0\), R105 (3) gives
\(\sigma_{v_z}((0,-\log(q)/t))\ge4b/(1-q)^2\) for the returned
unselected vector, since the positive kernel is at most
\((1-q)^2/4\). This rules out the proposed common rate. It need
not identify the distinguished character. A nonpositive finite
outcome on that direction does not establish the rate.

### 9. Independent algebraic checks and failure cases

These are exact toy transfers. Set \(a=t=1,\ d=0,\ q=1/2\),
\(h=1,\ W=2\) and \(A=T O T\), so that a direct cyclic trace
uses \(O^* T^{2+s} O T^{M-2-s}\). The tests use the unscaled
\(Z=\operatorname{Tr}T^M\) of the top-normalized transfer. Reset
\(M\) as indicated.

**Midpoint and complex phases.** For \(T=\operatorname{diag}(1,x)\),
\(x=3/4\), let \(O=X=|0\rangle\langle1|+|1\rangle\langle0|\).
Direct multiplication gives \(Z C(s)=x^{2+s}+x^{M-2-s}\).
At \(M=6\) the numerators at the three delays in units of \(1/256\)
are \(225,216,225\), hence \(Z B_q=-27/512\).
The vacuum defect is \(x^2(1-x)(x-q)=9/256>0\).
In (4) the forward and reverse numerators are \(18/512\) and
\(45/512\), reproducing R105 with its sign reversed. Here \(L=0\).

Append \(Y=i(|0\rangle\langle1|-|1\rangle\langle0|)\).
Both marks are Hermitian. In units of \(1/(512 Z)\) the defect
matrix is
\[
 \begin{pmatrix}-27&-63i\\63i&-27\end{pmatrix}.
\]
The off-diagonal follows by weighting the two paths by \(-i,+i\).
For \(z=(1,i)\) the value is \(72/(512Z)>0\). Independently,
\(X+iY=2|1\rangle\langle0|\) keeps just four times the forward
numerator. Using only real mixtures or averaging with the transpose
loses the violation.

For a direct test of the shifted fold, take the same two complex
directions \(X\pm iY\) at \(M=14,\ U=10,\ V=4\). Divide each
reading by \(4x^2/Z\). The two series are \(x^s\) and \(x^{10-s}\).
Their folds are \(x^s+x^{4-s}\) and \(x^6(x^s+x^{4-s})\).
The normalized calibrated defects are \(5/896\) and \(x^6(5/896)\)
by direct substitution with \(u=2/7\). The ordinary second
defect is negative, \(-5x^8/32\). The factor \(x^6\) tests the
extra \(U-V\) in (6).

**Calibrated midpoint away from the seam.** Set \(M=8\) with
the same \(T,X\). Now \(U=4,\ n=2,\ u=2/7\). Direct numerators
in units of \(1/4096\) are \(3033,2700,2592\). The raw and
calibrated numerators are
\[
 Z B_q=(108-333/2)/4096=-117/8192,\qquad
 Z B_u=(108-666/7)/4096=45/14336>0.
\]
From the kernel, \(x-u-x^2(1-ux)=5/224\) times the positive
prefactor \(x^2(1-x)=9/64\) gives the latter value. At \(x=q\)
the bracket vanishes and at \(x=1/4\) it is \(-21/224\).
This is a threshold discriminator, including a false negative
for the raw thermal stencil at strictly positive \(L\).

As a separate polynomial check take any step \(h_0\), threshold
\(r\) and \(V=2d+4h_0\). With offsets \(0,h_0,2h_0\) from \(d\)
the folded weights in (7) are
\((-u,1+u,-2,1+u,-u)\), \(u=r/(1+r+r^2)\).
Multiplication by \(1+r+r^2\) gives (10) at \(h_0=t/2,r=\sqrt q\).

**Vacuum normalization in (13).** For the same swap take \(M=16\),
so \(\ell=6,\ \rho=1\) fit. The signed block is diagonal.
Its two rescaled diagonal entries are \(h_0=9/256\) and
\(h_1=x^{-2}(1-1/x)(1/x-q)=-40/81\). Direct cyclic summation
gives \(B=(h_0+x^{16}h_1)/(1+x^{16})\). Multiplying the two
diagonal blocks gives \(Q-B^2=p(1-p)(h_0-h_1)^2\) with
\(p=1/(1+x^{16})\). Thus the second bound in (13) is attained
for \(I=\{0\}\). Replacing its prefactor by \(1-p\) would fail.

**Excited transitions with a gapped vacuum.** Let
\(T=\operatorname{diag}(1,1/4,3/16)\), \(M=12\), and let \(O\)
exchange labels 1 and 2 and kill label 0. The vacuum has no
response. Every nonvacuum eigenvalue is below \(q\).
Nevertheless the direct two-path trace is
\[
 Z C(s)=4^{-12}(x^{2+s}+x^{10-s}),\qquad x=3/4.
\]
Thus \(Z B_q=4^{-12}(9/64)[1/4-(5/8)(3/4)^6]>0\),
since \((3/4)^6=729/4096<2/5\). Equivalently the bracket is
\(4547/32768\). Both (7) and (10) also detect a positive
difference in this example. For a literal integer half-step in
(10), subdivide each step by replacing \(T\) with its positive
square root, or take the five integer readings with threshold
\(r=1/2\) and total step two. Increasing \(M\) sends this response
to zero. Appending a fourth label with eigenvalue \(1/4\) and
adding a swap between it and label 1 adds exactly \(2\,4^{-12}\)
to every numerator and \(4^{-12}\) to \(Z\). The distinct
equal-energy transitions cancel from the defect numerator. The
changed denominator must still be used.

**What a finite table cannot decide from these hypotheses alone.**
Take increasing integer physical periods \(P_m\) and mesh \(1/b_N\)
with \(b_N=2^{N+2}\). Use the first swap example with one-step
ratio \(\lfloor b_N^2 x_m^{1/b_N}\rfloor/b_N^2\), all rational.
Its \(b_N\)-step ratio tends to \(x_m\) by the power difference
bound \(b_N/b_N^2\). Choose the same \(x_m\) through any finite
list of periods and then continue with \(1/4\) or \(3/4\).
All early readings agree even through their cutoff limits.
Both tails have compact separated point returns by finite matrix
multiplication, but their returned defects
\(x^2(1-x)(x-1/2)\) have opposite signs. One may likewise delay
the change past any finite list of cutoffs. This abstract control concerns only the inference from transfer
positivity and qualitative returns. Its transfers have no asserted
Wilson realization.

### 10. Source and review record

The source inspections used `git show`, with the line ranges above
from numbered output. From the mathphysics repository, with `N` set
to `docs/plans/yang-mills-mass-gap/notes`, the public comparisons include

```sh
git show 8b263c21:$N/YM-R105-bounded-local-gap-tests.md
git show 8b263c21:$N/YM-R106-undecorated-phase-spectrum.md
git show 8b263c21:$N/YM-R91-four-time-gap.md
git show 8b263c21:$N/YM-R24-same-period-vacuum.md
git show 8b263c21:$N/YM-R42-original-matrix-variance.md
git show 8b263c21:$N/YM-R46-original-periodic-errors.md
```

For example, with `S` the November repository and `V` the full
November pin in Section 1, the source inspection takes this form.

```sh
git -C "$S" show "$V:lean/YM/Source/Insertion.lean" | cat -n
git -C "$S" show "$V:lean/YM/Source/Construction.lean" | cat -n
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/IssuedBridge/OriginalPointReturns.lean" | cat -n
```

The local tracker item 13 records the separate working pins for
R545, R546, R549, R550, R551 and the folded comparisons. R515 and R471 are also tracked there. The
computed formulas and exact control outputs are inline. R91
Section 2 already treats the asymmetric four-time reverse kernel.
Sections 2–4 here specialize the native band geometry, the
single-zero R551 sign and the calibrated folding.

## Not done / not checked

No finite native data, Lean replay, hardware run, external call,
independent family audit or numerical modulus. The contraction,
the R546 hypotheses and a uniform physical sign remain open.
These are conditional tests for one hierarchy. They do not
establish a four-dimensional continuum mass gap.

## Resume here

For the first gate, predeclare the lift and pads. Test the three
values in the \(M=8\) control and the excited-only swap before
using (8) on native data. To certify a finite counterexample, bound
the two signed tails in (15) for that same lift and refinement.
For an asymptotic sign proof the PI can instead work directly
with (4), or use (13) with a bound on discarded thermal weight.
Do not require a separate thermal-vacuum approximation if the
full matched ordinary sign is available.
