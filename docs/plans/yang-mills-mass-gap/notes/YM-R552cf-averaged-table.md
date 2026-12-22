# YM-R552cf. One four-slice Wilson table for the averaged comparison

## Result

A single positive table approximates the optimal bounded
defect in R552bp (1). One doubled-time trace deficit
bounds the error, including the short steps. No conditional
density floor or separate persistence estimate is needed.
At each fixed period a heat bound strictly before twice
the shorter outer arc permits bounded table sizes through
cutoff. The needed Wilson sign and heat control are open.

## Labels

**Conjectured** for this reduction pending review.
**Source-claims** for the ordinary transfer and R552bo–bp
native implication. This takes up the suggestion in the
Opus CC review `be24b097` Section 9, checked in R552ce
`7331a3339`. It tests the bounded comparison directly.
N35 Section 3 instead bounds a conditional operator norm
using terminal tags and a Hilbert–Schmidt residual.

## Evidence

### 1. Target and a finite certificate

At one regulator take R552bp's aligned physical stride
\(h>0\), offset \(a\ge1\), total issued period \(P\),
\(l=ah,\ r=P-l-2h\). Require \(r\ge h\), automatic
eventually for each fixed offset. Use the original
spatial torus, bare coupling and Wilson kernels, including
the endpoint spatial half weights and integration of
temporal links. The four slices in order are
\[
 b=B,\qquad x=X_a,\qquad u=X_{a+1},\qquad y=X_{a+2}.
\]
Write \(K_d\) for the self-adjoint nonnegative transfer
power at duration \(d\). Fix any aligned
\(h\le L\le\min(l,r)\). Rescale by a single common
factor per elementary step so that
\(\operatorname{Tr} K_L^2=1\), and put \(Z=\operatorname{Tr}K_P\).
Then \(\|K_d\|_{\rm op}\le1\) at every positive time and
\(\|K_d\|_{\rm HS}\le1\) at \(d\ge L\). This normalization
does not require knowing the vacuum energy. The only
auxiliary trace is at \(2L\) on this same slice.
The physical measure uses product probability Haar and
density
\[
             K_l(b,x)K_h(x,u)K_h(u,y)K_r(y,b)/Z.                 \tag{1}
\]

Fix \(0<q<1\). Let \(\epsilon\) be the supremum of
\(D_2(f)-(1+q)D_1(f)\) over invariant complex
\(|f(b,y)|\le1\) as in R552bp. Here \(D_j\) is the
mean squared loss of the best predictor given \(b\)
and respectively \(x\) for \(j=2\), \(u\) for \(j=1\).
It is the smallest nonnegative bounded-test defect.
In particular the terminal test cannot depend on \(x\).

Take any finite real orthonormal list of nonnegative
gauge-invariant functions on a slice, disjointly supported
up to null sets. Write \(Q\) for the projection and
\(G_d\) for the matrix of \(QK_d Q\) on this list.
Use the following nonnegative weights with indices
for the four slices, in order.
\[
 w_{ijkn}=(G_{ah})_{ij}(G_h)_{jk}(G_h)_{kn}(G_r)_{ni},
 \qquad m=\sum_{ijkn}w_{ijkn}.
\]
For \(m>0\) let \(\epsilon_0\) be the identical comparison on
\(w/m\), with arbitrary disk-valued \(f_{in}\) and
predictors depending on \(i,j\) or \(i,k\). Use
\(m\epsilon_0=0\) if the table vanishes. Define
\[
 \delta=\sqrt{1-\operatorname{Tr}G_L^2},\qquad
 B_*=4\delta+4\delta^{h/L},\qquad C_q=6+4q .
\]
Then
\[
 |Z-m|\le B_*,\qquad
 |Z\epsilon-m\epsilon_0|\le C_q B_* .                            \tag{2}
\]
For example, if \(m>B_*\) then
\[
 |\epsilon-\epsilon_0|\le
             (C_q+1)B_*/(m-B_*).                                \tag{3}
\]
Both defects lie in \([0,1]\). Alternatively bound the
true defect above by \((m\epsilon_0+C_q B_*)/Z\)
using any positive lower enclosure of \(Z\).
All matrices are compressions of the **individual full
powers**. In general \(G_{ah}\ne(G_h)^a\).

### 2. From one omitted trace to four legs

The Hilbert–Schmidt projection of \(K_L\) onto its
retained block is \(QK_LQ\). Its squared error is
exactly \(\delta^2\). In particular for \(U=1-Q\)
one has \(\|UK_L\|_{\rm HS}\le\delta\). If \(d\ge L\),
composition with the remaining contraction and adjoint
symmetry yield
\[
 \|K_d-QK_dQ\|_{\rm HS}\le 2\|UK_d\|_{\rm HS}\le2\delta .
\]
For any unit vector \(v\) in the range of \(U\), the
spectral probability measure of \(K_L^2\) at \(v\)
and concavity of \(s^{h/L}\) give
\[
 \|K_h v\|^2\le\|K_L v\|^{2h/L}\le\delta^{2h/L}.
\]
This also covers the gauge nullspace at positive times.
Thus \(\|K_h-QK_hQ\|_{\rm op}\le2\delta^{h/L}\).
One can replace either of these bounds by a sharper
independent enclosure of the corresponding norm.

For any product of three disk-valued multipliers
\(p(b,x)s(b,u)t(b,y)\), changing all four kernels
in the **unnormalized** integral (1) to their compressed
kernels costs at most \(B_*\). Indeed fix \(b\).
The outside rows are vectors in \(L^2\) of one slice.
Between them put the three bounded multiplication operators
with the two short transfers between successive multipliers.
For this fixed \(b\), ordinary operator norms bound the
interior, and the product of the two row norms bounds
the exterior. Integrate in \(b\) by Cauchy–Schwarz to
obtain the product of Hilbert–Schmidt norms. This argument
also works for complex bilinear integrals by conjugation.
Telescope four replacements, charging the changed factor
its error from above and every other factor at most one.
The bound holds even when all three functions adapt to
the early cut. Unit multipliers give the first bound in (2).

### 3. Signed losses and the exact finite optimization

For either gauge-invariant finite measure here,
the unnormalized defect is
\[
 \sup_{f,g_1}\ \inf_{g_2}
 \int \left[
  |f(b,y)-g_2(b,x)|^2
    -(1+q)|f(b,y)-g_1(b,u)|^2
 \right].                                                       \tag{4}
\]
All choices take values in the closed unit disk.
Use invariant functions on the field space. Conditional
means are admissible by gauge invariance, or by averaging
the predictors in each observed slice. For each \(f\)
the two optimizations are separate and the positive
loss is minimized. This proves (4) without interchanging
a supremum with an infimum.

In the integrand the coefficient of \(|f|^2\) is
\(-q\). The two predictor squares have absolute
coefficients summing to \(2+q\), the mixed terms to
\(4+2q\). Each is a product as in Section 2.
Thus (4) changes by at most \(C_q B_*\), uniformly
before either optimization.

It remains to identify the second optimized value.
Expand each compressed kernel in the disjoint basis.
Given the four labels, the continuous variables are
independent with the corresponding squared basis
densities, even when labels repeat. Each variable
determines its own label almost surely under that
measure. Condition on the **actual** \(b\) with label
\(i\). The other labels have the table distribution
given \(i\), independent of the remaining details of
\(b\). The extra within-label detail of \(x\) or \(u\)
does not improve prediction. Replacing \(f(b,y)\)
by its mean at each terminal label removes the same
mean within-label variance from both optimized losses,
so the signed objective increases by \(q\) times that
variance. After this replacement the best possible
value at every such \(b\) is at most the optimum for
row \(i\), attained by using that row's optimizer for
every \(b\) of label \(i\). This proves the reverse
attainability as well. Null rows cost zero.
The compressed value is exactly \(m\epsilon_0\),
proving (2). Dividing and using \(\epsilon_0\le1\)
gives (3).

In practice form the conditional means in each nonzero
table row for a common \(f\), weighting both losses with
the same \(w\). A disk grid of covering radius \(\zeta\)
for each entry of \(f\) costs at most \(4(2+q)\zeta\)
in \(\epsilon_0\), since at any fixed bounded predictor
one squared loss changes by at most \(4\zeta\), also
after taking its infimum. Optimize independently for
each early label. The zero-defect test is negative
semidefiniteness of each signed Hermitian form, by
homogeneity. For nonzero errors one must keep the
bounded-test optimization or pay a valid upper bound.
An \(\ell^1\) error \(e\) in unnormalized table weights
costs at most \(4(1+q)e\) in (4) by the range of the
signed integrand, provided the candidate weights are
nonnegative. Trace and normalization errors require
their own enclosures.

### 4. Bounded size at each fixed period and tolerance

For this section denote the ground-normalized powers
by \(T_d\) and their traces by \(S(d)\). Section 1
uses \(K_d=T_d S(2L)^{-d/(2L)}\).
Fix \(P,a\) through cutoff. Suppose there are aligned
times \(\tau_N\) such that
\[
 \sup_{N\ {\rm late}} S(\tau_N)\le C_P,\qquad
      0<\lim \tau_N<2\lim L .                                    \tag{5}
\]
Here \(h,L\) have finite positive physical limits.
Then \(Z=S(P)S(2L)^{-P/(2L)}\ge C_P^{-P/(2L)}\)
eventually. At any fixed tolerance the right side
of (3) can be made smaller than that tolerance using
a list whose length is bounded through cutoff.
Its entries and the underlying functions may vary with
the regulator.

To see this, retain the real orthonormal eigenfunctions
\(\psi_i\) of \(T\) of energies \(E_i\le H\).
The count \(k\le C_P e^{\tau_N H}\) includes the vacuum.
Positive eigenvalues give gauge-invariant representatives.
Let \(v(x)=(\psi_i(x))_{i=1}^k\). Off its zero set,
partition by a Euclidean \(d\)-net of the direction
\(v(x)/|v(x)|\) on the unit sphere, with \(0<d<1\).
A maximal separated set has at most \((1+2/d)^k\)
points by disjoint ball volumes. Use on each nonnull
cell the normalized function \(|v|1_{\rm cell}\).
Comparing to the vector equal to \(|v|\) times the
assigned direction on each cell gives
\(\sum_{i\le k}\|(1-Q)\psi_i\|_2^2\le k d^2\).
The omitted trace then satisfies
\[
 \begin{split}
 \delta^2
 &\le 2\|(1-Q)K_L\|_{\rm HS}^2\\
 &\le 2k d^2 + 2C_P e^{-(2L-\tau_N)H}.                          \tag{6}
 \end{split}
\]
The first inequality counts the off-diagonal block
twice and the discarded diagonal block at most twice.
The second uses \(S(2L)\ge1\) and the exponential
tail. First choose \(H\) large with the strict margin
in (5), then \(d\) small. Since \(h/L\) stays bounded
away from zero at this fixed offset, \(B_*\) becomes
arbitrarily small and \(m\ge Z-B_*\) stays positive.
The size bound is for existence. It is potentially
enormous and assumes access to the low subspace for
this construction. Equations (2)–(3) can instead be
used with any trial list having a certified deficit.

### 5. The two returns

Choose a physical stride as in R552bo, and one
\(0<q<1\) for all periods and offsets. Let
\(\mathcal L=\limsup_{p}\limsup_N\) mean cutoff
first at fixed issued period \(P_p\), then the same
outer return. For a sufficient test take \(U_a\) to be
\(\min\{1,\epsilon_0+(C_q+1)B_* /(m-B_*)\}\)
when \(m>B_*\), and one otherwise. Include any
numerical upper errors. It suffices that for every
\(n\ge1\) and every \(\eta>0\) some fixed \(A\ge1\)
has
\[
      \max_{0\le i<n}\mathcal L U_{A+i}\le\eta .                 \tag{7}
\]
This version needs no heat assumption. It is a direct
upper bound on the original BP defects, including
arbitrary regulator-dependent tests of \(b,y\).
R552bp then uses the martingale marks and its subsequent
limits with the other native hypotheses unchanged.
The conditional excluded open interval is
\((0,-\log(q)/(2h))\). This conclusion does not
control zero multiplicity.

For a converse at the level of the **BP input**, suppose
the cap in (5) is available at each sufficiently late
fixed period with limiting times bounded above by a
common finite \(\tau_{\max}\). The constants \(C_P\)
can grow arbitrarily. Use sufficiently late offsets
\(a\) that \(2ah>\tau_{\max}\) and take \(L=ah\)
once \(r\ge ah\). Accurate runs can begin arbitrarily
late by requesting a longer run and dropping an initial
segment. For any requested error choose the compression
at each fixed period and offset before the cutoff limit,
with size bounded there by Section 4. The difference
between \(U_a\) and \(\epsilon_a\) is bounded by twice
the error in (3) for exact table optimization. Use,
for example, error below \(\eta/4\) on a run whose
true returned defects are at most \(\eta/2\).
Thus the existence of certificates (7), allowing new
lists for each tolerance, is equivalent to the bounded
BP run condition under this cap. No common rank in
the outer period or offset is asserted. In particular
a heat bound at one fixed finite time can serve here
even if that time exceeds many strides.

### 6. A check on the exponent loss

A tiny long-arc trace deficit alone can hide a nonzero
one-stride defect. Take one stationary fair bit with
stride transition \(T_h=\Pi+z(I-\Pi)\), where
\(\Pi\) redraws and \(\sqrt q<z<1\). Let
\(l=r=L=ah\), \(P=(2a+2)h\), and \(Q=\Pi\).
The one-label defect vanishes and
\[
        \delta^2=\frac{z^{2a}}{1+z^{2a}},\qquad
        m=(1+z^{2a})^{-(1+1/a)} .
\]
But for the signed bit on the terminal slice the
actual signed comparison tends to
\((1-z^2)(z^2-q)>0\). Indeed both outside transitions
tend to redraw, so the finite law tends to an independent
early bit and a stationary two-step chain. Bounded
prediction losses pass to this limit, and the two
conditional means there are \(z\) and \(z^2\) times
the corresponding ancestor signs. Here
\(\delta^{h/L}\to z\). This rules out replacing
the short-leg charge by a function of \(\delta\)
alone tending to zero uniformly in \(a\).
It does not assert optimality of the exponent.

The source checks used the notes directory `N` and
the path `FBY` to R552by in this worktree.

```sh
sed -n '27,67p' "$N"/YM-R552bo-*.md
sed -n '17,58p;104,149p' "$N"/YM-R552bp-*.md
rg -n "Hilbert|compress|tag|cell" "$N/YM-N35-conditional-angle-tensor-certificate.md" | head -20
sed -n '188,229p' "$FBY"
```

## Not done / not checked

**GAP:** no Wilson proof of (7), of (5), or of an
efficient list with small certified errors. A positive
gap need not enforce the two-pin angle. This note
does not assume that angle or infer the averaged sign
from the mere existence of a small table. No measurement
or computer proof was run.

## Resume here

Audit the dependence on the exact early cut in Section 3
and the exponent in Section 2. For a Wilson bound, seek
a direct estimate of the signed loss on a common table.
Pay particular attention to the ratio of the error to
the retained mass when the spatial volume grows.
