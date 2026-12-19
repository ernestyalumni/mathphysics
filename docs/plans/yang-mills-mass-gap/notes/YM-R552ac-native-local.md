# YM-R552ac. A local marginal test for the weak block inequality

## Result

Under W5's local block hypothesis, every compact soft energy
band of a native filtered mark is invisible to bounded observations
in **each fixed past box**, even when the observation changes
with cutoff and period. A qualitative converse to this invisibility
on a determining list would suffice for the full W5 rate.
For single native marks the actual source transfer gives an exact
marginal test on a coarser lattice, including a uniform bound on
the physical support of the pulled-back test. The necessary lower
estimate for a nonzero band is open.

## Labels

**Conjectured** for these paper deductions. **Source-claims** for
W5 Sections 3–5, the November Wilson realization and the native
separated returns. No assumed bound on raw point powers. No
measurement, Lean run or independent review.

## Evidence

### 1. A common bound on moving local observations

Use the ordinary all-sector fundamental \(SU(2)\) Wilson ring.
Take the cutoff \(N\to\infty\) at fixed issued period index \(p\)
and then the same outer subsequence as R552y Section 2 for every
reading. Write \(\mathcal L\) for this iterated **upper** limit.
Assume W5 (4) at the actual fine law, with cube side \(n\)
in lattice units, \(0<\ell_-\le n a_N\le\ell_+\), common
\(0<\omega\le4\) and \(\mathcal L\epsilon=0\). In W5 notation
\[
 \omega\operatorname{Var}(h)\le
 n^{-4}\sum_x\big(\mathbb E\operatorname{Var}(h\mid V_x^c)
                              +\epsilon\operatorname{osc}_x(h)^2\big)
\]
for all bounded continuous real gauge-invariant functions.
Put \(m=16\omega/(625e^2\ell_+)\), \(q=e^{-mt}\) for a fixed
physical step \(t>0\) with common rounding.

Let \(B\) be a fixed compact physical box strictly in the future.
Consider **all** continuous invariant marks \(b\) supported there
with \(|b|\le1\). Write \(b_c=b-\mathbb E b\) and
\(C_b(j)=\mathbb E[(\Theta b_c)\tau_{jt} b_c]\) with conjugate
reflection. W5 Sections 3–5 imply
\[
    \mathcal L\sup_b C_b(j)\le C_B(1+j)q^j
                   \qquad(j\ge0),\qquad C_b(0)\le1 .             \tag{1}
\]
Indeed the two support counts are uniformly bounded using
\(\ell_-\). At each fixed \(j\) the defect contribution in W5
(6) tends to zero uniformly, since the resampling time stays
bounded in the returns. The remaining bound is the W5 distance
estimate with physical separation at least \(jt-O_B(1)\)
eventually in the period. The common \(\omega\le4\) suffices
for the factorial tail there. Real and imaginary parts cost a
constant factor. At small \(j\) use Cauchy–Schwarz. Centered
variance is at most one. This step uses the quantitative estimates
before W5's proposed density assumption. It does not require that
any sequence of these observations has an identified continuum
representative.

For each fixed box and each fitting \(j\), the same uniform bound
applies to bounded measurable invariant marks by approximation.
At each regulator approximate on the local marginal in ordinary
\(L^2\) by continuous functions in the unit disk, using regularity
on the compact product and radial projection. Average over gauge
transformations. They act on each link without changing its label,
so no support expansion is required. Invariance preserves the error
bound. The finite readings are continuous in this norm by
Cauchy–Schwarz and invariance under shifts and reflection.
The approximations can depend on the regulator.

There is a useful polynomial form of (1). Write \(\|u\|_{\rm ref}^2
=\mathbb E[(\Theta u)u]\) on each fitting future half. For every
fixed complex polynomial \(P\),
\[
     \mathcal L\sup_b\|P(\tau_t)b_c\|_{\rm ref}^2
                        \le \max_{0\le x\le q}|P(x)|^2.           \tag{2}
\]
Indeed (4) of R552y applied to the **centered bounded probe** gives
a positive measure on \(x=e^{-t(E_i-E_j)}\in(0,\infty)\), of
mass \(C_b(0)\) and moments \(C_b(k)\) through any fixed order
once the period fits. Opposite shifts in the reflected word give
the integral of \(|P(x)|^2\). For \(q<z<1\), on \(x>z\) use
\(|P(x)|^2\le C_{P,z}x^{2d}\) with \(d=\deg P\). The tail integral
is bounded by \(C_{P,z} z^{2d-k} C_b(k)\) for \(k>2d\). First
take the returns at fixed \(k\). Use (1) and let \(k\to\infty\),
then \(z\downarrow q\). This pays the backward and degenerate
thermal contributions. It does not place the finite spectrum
inside \([0,1]\).

### 2. A qualitative test on the native words

Take a strictly future ordinary native word combination \(f\) with
the fitting margins, conjugate lift and full stencil of R552y.
Set \(g=(1-\tau_t)f\), \(v=(1-X)v_f\), \(X=e^{-tH_{\rm OS}}\).
Every polynomial in translates of \(g\) has zero ordinary mean at
every fitting cutoff. On the **past** box \(\Theta B\) use the
sigma field of the underlying links and define
\[
 T_B(P)=\mathcal L\left\|
     \mathbb E[P(\tau_t)g\mid\Theta B]\right\|_{L^1}.
\]
The convention for reflection of a box includes reversal of the
oriented time links. Its fixed positive margins absorb mesh rounding.
Here \(L^1\) is under the actual ordinary probability. Duality
identifies the norm at each cutoff with the supremum of
\(|\mathbb E[(\Theta b)P(\tau_t)g]|\) over the unit disk of local
probes. Gauge averaging leaves the pairing unchanged. Moving all
delays to the reflected side by translation, then using the
reflection Gram, gives
\[
 \begin{aligned}
 |\mathbb E[(\Theta b)P(\tau_t)g]|
  &=|\mathbb E[(\Theta\overline P(\tau_t)b_c)g]|\\
  &\le\|\overline P(\tau_t)b_c\|_{\rm ref}\,\|g\|_{\rm ref},
 \end{aligned}
\]
where the bar conjugates the coefficients before reflection.
All translates fit for fixed degree at large period. Consequently
\[
 T_B(P)\le\|v\|\max_{[0,q]}|P|,\qquad
 |T_B(P)-T_B(Q)|\le\|(P-Q)(X)v\| .                              \tag{3}
\]
The first inequality uses W5 through (2). The second uses only the
original probe norm bound at time zero, putting \(P-Q\) on the
word side, followed by the fixed separated returns. In particular
it holds without W5. No ordinary \(L^2\) norm of the native
insertion, or mixed higher moment with a clipped insertion, was
used.

Take continuous \(\varphi\) supported in a compact subinterval of
\((q,1)\) and polynomial approximations uniform on \([0,1]\).
Define \(T_B(\varphi)\) by taking the approximation limit **after**
both returns at each polynomial. The second inequality in (3) makes
it independent of the approximation. The first now proves
\[
                    T_B(\varphi)=0\quad\text{for every }B.        \tag{4}
\]
In particular the following is a sufficient additional input on a
determining list. If a filtered word has mass in \((q,1)\), there
is at least one such \(\varphi\) and one fixed box \(B\) for which
\(T_B(\varphi)>0\). Equivalently it suffices to establish that
annihilation by all these local marginal tests implies zero mass
in the band. This qualitative implication alone, with W5, excludes
\(0<E<m\) by the support argument of R552y Section 4 and R106.
It asks for no common overlap constant, cutoff representative of
a bounded continuum word, or rate of polynomial approximation.
The tests need only detect soft components. The filter kills
the full fixed space. No uniqueness of a vacuum is inferred.

### 3. The actual one-mark coarse density

Let \(Y_i\) be the native random gauge field at level \(i\) obtained
from the original field \(Y_N\) by descending through the issued
kernels. This uses the actual November history, with no straight
factor-two replacement. Let \(Z_{N,p}\) denote the original
partition function against probability Haar. Use the source
notations \(C,T,R_i\) for the family, its transfer data at grade
\(d\), and the unmarked representation at level \(i\). Fix a
reference label \(v_0\) and set \(u=T.\mathrm{terminal}^{-1}v_0\).
For \(\mathrm{ref}(d)\le i\le N\), let \(D_i(u)\) be the exact
`Coefficient.density` at the origin for `T.entries i u` and
\(R_i\). This includes the forced sum, all masked terms and the
scalar coordinate. Then for every bounded measurable coarse test
\(b\),
\[
 \mathbb E[ O_{N,p}(v_0,0)\, b(Y_i)]
       =\frac{1}{a_i^d Z_{N,p}}
                         \int b(V) D_i(u)(V)\,d\mu_i(V),           \tag{5}
\]
where \(\mu_i\) is product probability Haar. The expectation
includes the kernel randomness.

To verify the normalization, at the starting level `encode` gives
\(D_N=a_N^d R_N.\mathrm{eval}\,O_{N,p}\), including the threshold
scaling before placement. The unmarked density is the bare one
by `starts`. For each downward step the source `unnormalized`
gives \(D_i=L_i^d\,\mathrm{push}_i D_{i+1}\), with
\(L_i=\mathrm{block}(i)\) and \(a_{i+1}=a_i/L_i\).
Consequently \(a_i^{-d}D_i\) pushes exactly, and
\(R_i.\mathrm{eval}\) pushes without any multiplier by
`History.Transfer`. Fubini is legitimate by the probability
kernel and inserted-density integrability. The resulting equality
against every \(b\) proves (5). In particular the density of the
unmarked coarse law is \(R_i.\mathrm{eval}/Z_{N,p}\). There is
no need to divide by this fluctuating density or control its inverse
for the following test.

For a grade-four trial take the ordinary unselected stress trace
with the full reflection-fixed representative of R545. A literal
unit term drops out of \(1-\tau_t\) by `Family.constant`. For
convenience choose an aligned origin and a positive integer
physical step and initial placement time. All levels contain
these sites by the integral denominator schedule. More generally
use positions in a fixed level grid, then test only levels at
least that fine. The exact coarse shifts use `BlockControl.symmetric`
with identity linear part, `cylinder_shift` and Haar invariance.
An initial common translation of the grid is also possible by
translation of the entire law. For
\(P(\tau_t)g=\sum_j c_j O_{N,p}(v_0,x_j)\) write \(D_i^{x_j}\)
for the corresponding translated density. In the presence of
several single tokens use their own \(a_i^{-d}\) and terminal
inputs. For a set \(S\) of coarse observed bonds, the exact
variation of the signed marginal is
\[
     \frac1{Z_{N,p}}\int
       \left|\int\sum_j c_j a_i^{-d}D_i^{x_j}(u)(V)
                      \,d\mu_{i,S^c}(V)\right| d\mu_{i,S}(V).
                                                                    \tag{6}
\]
This is the total variation **norm** of a complex measure, with
no factor \(1/2\). It equals the supremum of the pairing with
unit-disk measurable functions of \(Y_i|_S\), by the complex
sign of the marginal density. For products of several tokens
one can push their actual joint marked prior directly through
the probability kernels. Multiplying individual densities in
(5) would generally give a different answer. In particular
`TransferData.Based` for a single inserted density is not a
multisource factorization.

### 4. Physical support of these probes

For a coarse bond based at \(y\), a single native step from \(i+1\)
to \(i\) reads at most the two endpoint patches of radius
\((J(i+1)+3)L_i\) in fine units and the length \(L_i\) connectors
starting in the first patch. To see locality of the marginal on
several bonds, integrate away every other bond noise and sum its
predictor tag. Only site tags of observed endpoints remain, with
their product frame masses. This follows from `likelihood`,
`noise_mass` and the normalized tags in `chosen`. Frames use
axis-ordered paths between points of the patch. Each leg remains
inside its coordinate rectangle. The minimum branch is determined
by the same paths since the minimizer is unique there by
`Patch.Branches`. The other branch uses internal faces, axial
costs and paths. Connector predictions use only these frames
and the indicated straight segments. In particular a cut through
a patch does not permit just deleting its frame dependence.

A conservative physical expansion in sup distance per step is
\((J(i+1)+6)a_i\), allowing the other endpoint and unit boundary
links. Thus the total expansion back to the fine variables from
level \(r\) is bounded by
\[
            R_r=\sum_{i\ge r}(J(i+1)+6)a_i<\infty,
                       \qquad R_r\longrightarrow0 .              \tag{7}
\]
Indeed \(J(i+1)\le J(0)+i+1\) by `stepSlow` and
\(a_i\le3^{-i}\) by `block_large`. The conditional average of
a unit-disk test in (6) given the original configuration is
therefore a measurable unit-disk test in this enlarged physical
region. Gauge averaging it preserves the pairing with the native
invariant mark. For any fixed past box \(\Theta B\) take only
coarse sets whose expansions fit inside with margin. The same
argument works for levels varying between the reference and
the cutoff at each return.

Consequently the upper return of (6), even maximized over these
fitting choices, is bounded by \(T_B(P)\). For a soft multiplier
take the polynomials of Section 2 and then their approximation
limit. A strictly positive upper limit of these marginal norms
would witness the desired visibility for that vector. Equation
(4) forbids this under W5. At \(i=N\) the construction reduces to
the original marginal. Retaining a genuinely coarser \(i\) may
make the expression more tractable, at the price of discarding
possible evidence. Neither the normalization of the reference
coefficient nor a fixed-period envelope for \(D_i\) is a lower
bound on (6). The absolute value is taken **after** integrating
all unobserved coordinates and combining the shifted densities.

### 5. Source record

The November checkout in the commands is `OpenAI-YM-20261104`
at `c1bb5a5566b2bad9d593980d470439f815895317`. Paths and line
numbers below refer to that pin. The local W5 and R545 comparison
pins are recorded on item 13. W5 Sections 3–5 are used only
conditional on the weak estimate and its decay proof. R552y
Sections 1–2 provide the band convention, the complete thermal
sum and the native return order.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
git -C "$S" show "$V:lean/YangMills/FiniteVolume.lean" | cat -n | sed -n '14,54p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean" | cat -n | sed -n '10,55p'
git -C "$S" show "$V:lean/YangMills/WilsonLattice.lean" | cat -n | sed -n '23,75p'
git -C "$S" show "$V:lean/YangMills/WilsonProof/WilsonBridge.lean" | cat -n | sed -n '17,57p'
git -C "$S" show "$V:lean/YM/Source/Construction.lean" | cat -n | sed -n '35,61p;88,122p'
git -C "$S" show "$V:lean/YM/Source/Insertion.lean" | cat -n | head -210
git -C "$S" show "$V:lean/YM/Source/Preservation.lean" | cat -n | sed -n '60,134p'
git -C "$S" show "$V:lean/YM/RG/History.lean" | cat -n | sed -n '79,122p;204,233p'
git -C "$S" show "$V:lean/YM/RG/History.lean" | cat -n | sed -n '146,152p;225,241p'
git -C "$S" show "$V:lean/YM/RG/Block.lean" | cat -n | sed -n '24,100p'
git -C "$S" show "$V:lean/YM/RG/Block.lean" | cat -n | sed -n '117,133p;148,161p'
git -C "$S" show "$V:lean/YM/RG/Patch.lean" | cat -n | sed -n '30,187p'
git -C "$S" show "$V:lean/YM/Lattice/Scale.lean" | cat -n | sed -n '16,47p;61,131p'
git -C "$S" show "$V:lean/YM/Lattice/Box.lean" | cat -n | sed -n '24,56p'
```

In particular `FiniteVolume.lean:33–42` and
`OriginalPointReturns.lean:22–29` specify compact **separated**
returns. These do not directly include repeated-point absolute
powers, cutoff-dependent bounded probes or the marginal norm in
(6). `Construction.lean:99–117` gives constant, gauge, locality,
continuity and linearity statements. `Insertion.lean:87–114`
and `Preservation.lean:94–115` fix the normalization used here.
The source's unnormalized push is against probability Haar by
`Block.lean:63–74`, with the kernel property at lines 153–158
and `History.lean:149–150`. No claim about all possible consequences
of the full November construction is made.

## Not done / not checked

**GAP:** W5's local defect estimate at the running couplings and
the qualitative soft-band visibility implication are both open.
The one-mark identity alone gives neither. No claim of complete
coverage from the trace token. No clipping theorem or estimate
of the absolute powers of a renormalized word was used.

## Resume here

Audit the uniformity over probes in (1)–(3), the unnormalized
one-mark factors and the dependence radius (7). A control should
test whether all separated moments can coexist with a vanishing
bounded local marginal for a nonzero soft component. For a positive
Wilson input one needs a noncancellation estimate in (6), or a
different local observable detecting that component.
