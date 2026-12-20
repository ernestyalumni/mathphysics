# YM-R552by. The physical Wilson bridge angle from positive finite tables

## Result

A weighted integral of three doubled kernels controls all bounded tests on the
two middle slices, even after the tests see both outer pins.
With a thermal cap at a duration strictly below three sample
spacings the weak angle reduces to positive finite tables.
For fixed period and tolerance their sizes can be bounded
independently of cutoff. There is a two-sided error budget.
The Wilson sign of the retained tables and the trace cap
are open.

## Labels

**Conjectured** for the estimates below pending review.
**Source-claims** for the actual finite Wilson transfer,
the R552bx persistence implication and its native dependencies.
All references here use the integrated tree `365c97ce9`.

## Evidence

### 1. Actual law and a balanced defect

Use R552bs Section 1 on the original fine Wilson ring. Keep
one issued period \(P\) fixed through cutoff, with at least
eight sample spacings, and three successive durations \(a,b,c\)
tending to \(h_P\). The remainder is \(d=P-a-b-c\).
Use the positive, self-adjoint ground-normalized kernel powers
and trace \(S(t)\) of R552br Section 1 on that spatial slice.
The cutoff index is suppressed. For any aligned \(0<\tau\le d\)
use the R552br Section 2 probability reference and kernels
\[
 s=S(\tau),\qquad D(x)=K_\tau(x,x)/s,\qquad
 d\mu=D\,dx,\qquad k_t(x,y)=K_t(x,y)/\sqrt{D(x)D(y)} .
\]
Here \(dx\) is probability Haar. These kernels compose against
\(\mu\) and give contractions on \(L^2(\mu)\) by unitary
equivalence. Write \(A=k_a,B=k_b,C=k_c,H=k_d\).
In particular \(0\le H\le s\) by diagonal Cauchy–Schwarz
and the spectral comparison at \(d\ge\tau\). Write
\(\|\cdot\|_p\) for Schatten norms of operators, including
\(p=\infty\) for operator norm. Thus \(\|A\|_4^4=S(4a)\).

At pins \(x,y\) put
\[
 J_{xy}(du\,dv)= A(x,u) B(u,v) C(v,y)\,d\mu(u)d\mu(v).
\]
The law of all four slices equals
\(H(y,x)J_{xy}\,d\mu(x)d\mu(y)/S(P)\).
Every diagonal reference factor cancels. This keeps the
complementary arc and all spatial half weights. We use no
conditioning on a flux label or a selected family of pins.

For a nonnegative finite measure \(J\) use mass times
the variance and covariance under its normalization, denoted
by \(V_J\) and \(C_J\), both zero at mass zero. For
\(0<\rho<1/2\) put
\[
 L(J)=\sup_{|f|,|g|\le1}\{2C_J(f,g)-\rho[V_J(f)+V_J(g)]\},
 \qquad
 {\cal L}=\frac1{S(P)}\int H(y,x)L(J_{xy})\,d\mu(x)d\mu(y).
                                                               \tag{1}
\]
Tests are real on their respective inner slices. Each supremum
is taken **inside** the pin integral. Measurability follows
using the countable simple tests in R552bs, also for bounded
signed-kernel bilinear suprema below by approximation against
total variation marginals.

Let \(\bar e\) be the actual mean of the R552bs (2) defect.
Then
\[
                         2\bar e^2\le {\cal L}\le2\bar e .       \tag{2}
\]
For the upper bound use arithmetic-geometric mean. At unit
mass, orient the covariance positively. For a positive
excess \(z=C_J(f,g)-\rho\sigma_f\sigma_g\), scale the
larger standard deviation down to the smaller. This gives
balanced gain \(2z\min(\sigma_f,\sigma_g)/\max(\sigma_f,\sigma_g)
\ge2z^2\), since \(z\le\sigma_f\sigma_g\) and both deviations
are at most one. Take suprema, weight by actual pin mass
and apply Jensen.

For signed \(M\) let
\(b(M)=\sup_{|f|,|g|\le1}|\int f(u)g(v)\,dM|\).
For nonnegative \(J,J'\), even of different masses,
\[
                      |L(J)-L(J')|\le16 b(J-J').                \tag{3}
\]
Indeed the objective equals
\((1-\rho)V_J(f+g)/2-(1+\rho)V_J(f-g)/2\).
Each variance is the infimum of the integral of
\((f\pm g-z)^2\) over \(|z|\le2\). Expanding costs
at most \(1+1+4+2+4+4=16\) times \(b\), uniformly in
the center. The absolute coefficients of the two variances
sum to one. This removes any inverse lower bound on a
conditional normalizer.

### 2. A bound for tests chosen after seeing both pins

Let \(Q\) denote conditional expectation on a finite cell
partition of the slice under \(\mu\). Replace the middle
kernel \(B\) by \(QBQ\), retaining positivity of the density.
Put \(R=B-QBQ\), and write \(M_{xy}\) for the measure
\(J_{xy}\) with \(R\) in place of \(B\). Define
\[
 \Theta=\int k_{2c}(v,v') [(R^*R)(v,v')]^2\,d\mu(v)d\mu(v').
\]
The square here is pointwise on the kernel of the operator
product \(R^*R\). The estimate is
\[
             \int b(M_{xy})\,d\mu(x)d\mu(y)
                    \le S(4a)^{1/4}\Theta^{1/4}.                \tag{4}
\]
Reversal interchanges the wings. No assumption on the
limiting heat trace enters this finite inequality.

Indeed, at fixed pins put \(p(u)=A(x,u)f(u)\). Cauchy–Schwarz
against the positive measure \(C(v,y)d\mu(v)\) bounds the
squared test integral by
\[
 \left(\int C(v,y)d\mu(v)\right)
                  \langle p,T_y p\rangle,\qquad
 T_y=R\,{\rm diag}(C(\cdot,y))\,R^* .
\]
Bound the second factor by integrating \(A(x,u)A(x,u')\)
against the absolute kernel of \(T_y\). This removes the
test even if it depends on both pins. Integrate the square
root and apply Cauchy–Schwarz in \(x,y\). The integral of
the first factor is at most one. Integrating out \(x\)
in the bound on the second factor gives
\[
 \left(\int b(M_{xy})\,d\mu(x)d\mu(y)\right)^2
 \le\int k_{2a}(u,u')|T_y(u,u')|\,d\mu(u)d\mu(u')d\mu(y)
 \le S(4a)^{1/2}\left(\int\|T_y\|_2^2d\mu(y)\right)^{1/2}.
\]
Expanding this last square integrates the two \(C\)'s to
\(k_{2c}\) and each pair of \(R\)'s to \(R^*R\), giving (4).
All factors are bounded at fixed regulator. Averaging
\(T_y\) before taking its absolute kernel would lose the
dependence of the chosen tests on \(y\).

### 3. The finite table and its error

Take a possibly finer pin partition with projection \(W\).
Write \(\widehat A=WAQ,\widehat B=QBQ,\widehat C=QCW\)
and \(\widehat H=WHW\). All four are nonnegative kernels
constant on rectangles. For two pin cells \(p,q\) define
the nonnegative inner array
\[
 J^{pq}_{ij}=\mu(i)\mu(j)\,
       \widehat A(p,i)\widehat B(i,j)\widehat C(j,q),
\quad
 L_{\rm tab}=\frac{\sum_{p,q}\mu(p)\mu(q)\widehat H(q,p)
                                   L(J^{pq})}{S(P)} .
\]
Use kernel values relative to the cell probabilities, omitting
null cells. Keep the **original** normalizer \(S(P)\).
The table and its mass need no inverse marginal weights.
Define
\[
 d_A=\|(1-W)AQ\|_2,\qquad d_C=\|QC(1-W)\|_2 .
\]
For example \(d_A^2={\rm Tr}(Q k_{2a} Q)-\|WAQ\|_2^2\).
Then
\[
 |{\cal L}-L_{\rm tab}|
 \le \frac{16s}{S(P)}
        \left[S(4a)^{1/4}\Theta^{1/4}+d_A+d_C\right].            \tag{5}
\]

First apply (3)–(4) and \(H\le s\). With the middle
kernel now constant on cells, all tests can be restricted
to cell functions without changing the supremum. Indeed,
given the two cell labels the inner points are independent
with respective densities proportional to \(A(x,u)\) and
\(C(v,y)\) on their cells. Replacing the tests by their
separate cell means keeps covariance and decreases the
variance penalty. This allows replacing the wings by
\(AQ,QC\) exactly, since only their cell integrals remain.

Next change \(AQ\) to \(WAQ\). Integrated over the
reference pins, the absolute mass change in this product
is bounded by
\[
  \int |((1-W)AQ)(x,u)|\,(\widehat B QC1)(u)\,d\mu(x)d\mu(u)
  \le d_A
\]
by Cauchy–Schwarz and contraction. Reversing with the new
wing gives \(d_C\). Apply (3) to each change. Finally
\(L\) is constant on pin rectangles so averaging \(H\)
there costs nothing. This proves (5). In particular no
equality of fine and coarse conditional distributions
given only the coarse pins was assumed.

For a table of mass \(m_0>0\), let \(p_0,q_0\) denote
its normalized row and column marginals and \(Z\) its
normalized array minus \(p_0q_0^\top\). Then \(L\) is
\(m_0\) times the supremum over the unit coordinate box
of the quadratic form with diagonal blocks
\(-\rho({\rm diag}(p_0)-p_0p_0^\top)\) and its column
analog, and off-diagonal block \(Z\). A nonpositive
matrix gives zero. More generally a finite grid within
coordinate error \(\xi\) gives a lower bound with additive
upper error \(16m_0\xi\), since the centered square
integrands in (3) change by at most \(16\xi\) with the
same center. No eigenvalue inference from a restricted
trial in the wrong direction is needed.

### 4. Why a trace strictly below three strides suffices

Assume at this fixed \(P\) an eventual cap \(s\le C_0\)
at aligned \(\tau=\tau_N\) tending to \(\tau_* \in(0,3h_P)\).
Then \(\tau\le d\) eventually. We show that (5) can
be made arbitrarily small with both partition sizes
bounded through cutoff. The partitions themselves can
vary with the regulator. There is no uniformity in \(P\).

**Doubled kernel tail.** Use the real normalized eigenfunctions
\(b_i=\psi_i/\sqrt D\) in \(L^2(\mu)\) with energies \(E_i\).
The diagonal identity gives
\(\sum_i e^{-\tau E_i}b_i(x)^2=s\).
For \(t=2b,2c\) take the contribution \(U_{t,j}\) to
\(k_t\) from \(j\le E_i<j+1\), \(j\ge0\) integer, in
fixed physical units. Pointwise Cauchy–Schwarz and the
squared Hilbert–Schmidt sum give
\[
 \|U_{t,j}\|_{L^\infty}\le s e^\tau e^{(\tau-t)j},
 \qquad
 \|U_{t,j}\|_{L^2}^2\le s e^\tau e^{(\tau-2t)j}.
\]
Here the norms are kernel norms on \(\mu^{\otimes2}\).
Consequently
\[
 \Big\|\sum_{j\ge J}U_{t,j}\Big\|_{L^3}
 \le M_t(J):=(s e^\tau)^{2/3}
       \frac{e^{-(t-2\tau/3)J}}{1-e^{-(t-2\tau/3)}} .           \tag{6}
\]
Indeed bound each integral of an absolute cube by the
supremum times the squared integral, then sum the norms.
The strict thermal inequality gives a positive lower
bound on both geometric exponents at this fixed period.

**The projected square.** We have
\[
 \|R^*R\|_{L^3}\le4\|k_{2b}\|_{L^3}.
\]
To see this, \(U=BQB\) is pointwise nonnegative and
\(0\preceq U\preceq B^2\) in operator order. Its pointwise
cube integral is at most that of \(B^2\). Indeed the
difference of cubes factors into the kernel difference
times the sum of three pointwise products of positive
semidefinite kernels. Each product is positive semidefinite
by tensoring Gram vectors. The integral of its pointwise
product with the difference is nonnegative, being the
Hilbert–Schmidt inner product of positive operators.
One can take Gram vectors directly from the rows of \(B\)
and their \(Q\) and \(1-Q\) projections, bounded at this
regulator. Now
\(R^*R=B^2-UQ-QU+QUQ\), and one-sided averaging is
contractive in the kernel \(L^3\) norm.

Split \(k_{2c}\) at energy \(J\). Its low part has
supremum at most \(s e^{\tau J}\) by the diagonal
identity. Hölder on the high part gives the uniform
estimate
\[
 \Theta\le s e^{\tau J}\|R\|_4^4+
                       16 M_{2c}(J) M_{2b}(0)^2 .                \tag{7}
\]
In particular the mixed weight in (4) has been paid.
Take \(J\) large **before** requiring a small fourth-power
error. At finite cutoff one may also use
\[
 \|R\|_4^4\le 16\big[S(4b)-{\rm Tr}((QBQ)^4)\big].
\]
Indeed \(R=(1-Q)B+QB(1-Q)\), so its fourth norm is
at most twice that of \((1-Q)B\). The fourth power
of the latter is the squared Hilbert–Schmidt norm of the
complementary diagonal block of \(B^2\). The other
diagonal block \(QB^2Q\succeq(QBQ)^2\) has squared
norm at least the displayed subtracted trace.

**Uniform cell counts.** For integer \(T>0\) there
are at most \(s e^{\tau T}\) energies below \(T\),
counted with multiplicities. Each corresponding eigenfunction
is bounded by \(\sqrt{s}e^{\tau T/2}\). Partition their
joint range into coordinate intervals of length at most
\(\eta>0\) and take preimages. The cell count is at most
\[
       (1+\lceil 2\sqrt{s}e^{\tau T/2}/\eta\rceil)^{\lceil s e^{\tau T}\rceil}.
\]
Every such eigenfunction has projection residual at most
\(\eta\) in \(L^2(\mu)\). With this projection \(Q\),
\[
 \|B-QBQ\|_4
 \le 2\left(\eta\sqrt{s e^{\tau T}}+
                 [s e^{-(4b-\tau)T}]^{1/4}\right).
\]
Use the Hilbert–Schmidt bound on the projected low part
and sum the fourth powers on the high part. This suffices
in (7) by increasing \(T\), then decreasing \(\eta\).
All choices can use fixed eventual bounds at this \(P\).

With \(r={\rm rank}(Q)\) fixed or bounded, take a second
partition \(W\) by the same recipe with \(T',\eta'\).
It may refine the first by intersection. Then
\[
 d_A\le\sqrt r\left(\eta'\sqrt{s e^{\tau T'}}+e^{-aT'}\right)
\]
by operator norm on the low and high parts of \((1-W)A\)
and the rank on the right. The transpose gives the same
estimate for \(d_C\) with duration \(c\). Thus both can
be made small with a further bounded number of cells.
Finally \(S(4a)\le s\) eventually and \(S(P)\ge1\).
This proves the stated uniform approximation. The spectral
functions are gauge invariant for nonzero transfer eigenvalues
by the gauge projection, so the cells can be taken invariant.

### 5. A sharp obstruction for the mixed estimate

A fourth-power tail alone need not make \(\Theta\) small.
On \(n\) equiprobable points use the strictly positive
transfer semigroup
\[
   K_t=\Pi+e^{-tE_n}(I-\Pi),\qquad
   E_n=(\log n)/\tau_* ,
\]
with constant projection \(\Pi\), equal spacing \(h_0\),
and \(3h_0\le\tau_*<4h_0\). Use mesh \(h_0/n\) and
aligned trace duration rounded up. The diagonal reference
is uniform and the trace there is at most two. Write
\(z=e^{-h_0 E_n}\). For every partition with at most
\(r_0\) cells,
\(R=z(I-Q)\) and \(\|R\|_4^4\le n z^4\to0\).
Yet keeping only the \(z^2 I\) part of \(k_{2h_0}\) gives
\[
              \Theta\ge z^6(n-{\rm rank}(Q))^2 .
\]
Indeed the kernel of \(I\) on the diagonal equals \(n\),
and the diagonal mean of \(I-Q\) equals its trace.
Apply Jensen to that diagonal. For bounded \(r_0\) this
lower bound tends to one at equality and diverges above it.

The actual bounded-test defect goes to zero in this control.
For fixed \(m\ge8\) the full cyclic density relative to
independent uniform points is at least
\((1-z)^m/[1+(n-1)z^m]\to1\). Its \(L^1\) distance from
one therefore goes to zero. Apply (3) to the four-coordinate
density at each pin pair, including the pin weights by
homogeneity. The independent law has zero defect, so (2)
applies. This example obstructs the particular mixed-moment
budget, without contradicting R552bx persistence or ruling
out a different weak-angle estimate. It is an abstract
positive transfer control, not a Wilson counterexample.

### 6. Decision rule on the issued family

At each sufficiently late **fixed** issued period and
each of the finitely many positions choose the partitions
above so that the right side of (5) is at most \(\epsilon\)
eventually through cutoff. Then for that common
\(0<\rho<1/2\) the short-angle input of R552bs is
equivalent to
\[
       \lim_{\epsilon\downarrow0}\limsup_{N\to\infty}
                         L_{{\rm tab},N,\epsilon}=0 .
\]
This follows in both directions from (2) and (5).
For example, a lower witness exceeding the paid error
by a fixed positive amount along a cutoff subsequence
contradicts the angle at that period. A single finite
witness cannot do this, and failure at finitely many
early periods need not affect the eventual hypothesis.

Under the remaining R552bs native assumptions and this
thermal and table condition, R552bx Section 2 supplies
persistence. The returned exclusion would be
\((0,\operatorname{arcosh}(1/(2\rho))/h)\). Keep the
cutoff return at fixed issued period before the same
outer return, and then the early-pin and delay limits
there. The thermal cap and cell count need not be
uniform in period. The angle coefficient must be common.
This weak bounded-test estimate has a different target
from the full unit-\(L^2\) dictionary in R552bw Section 3.
It does not establish simplicity of the vacuum.

### Source checks

The following local paper-session commands displayed the
transfer normalization, angle, earlier endpoint dictionary
and persistence assumptions in the terminal. Run in the
worktree with the program notes directory in `N`.

```sh
sed -n '27,54p;86,109p' "$N/YM-R552br-thermal-compaction.md"
sed -n '28,68p' "$N/YM-R552bs-short-angle.md"
sed -n '181,218p' "$N/YM-R552bw-certified-current.md"
sed -n '21,62p' "$N/YM-R552bx-thermal-overlap.md"
sed -n '167,194p' "$N/YM-R552bx-thermal-overlap.md"
```

## Not done / not checked

**GAP:** no running Wilson heat cap, sign on the retained
tables, efficient construction of the thermal cells, or
numerical certification of the Gram and mass integrals.
The size bound can be extremely large. No measurements,
no assertion of a continuum gap.

## Resume here

Check the absolute kernel inside (4), the projected square
in (7), and the repeated limit at fixed period. A sharper
argument should discard rare high-density coincidences
before squaring the kernel in the reset control.
