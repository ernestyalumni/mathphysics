# YM-R428c K3b. An all-sector estimate for finite Wilson time steps

## Result

Fix an **even periodic spatial cube of side \(L\ge4\)** in
lattice units. Let \(t>0\) be the temporal Wilson coupling,
\(s\in\mathbb R\) the spatial coupling and
\(N=3L^3\). Write
\[
 T_{s,t}=e^{sM/2}D(t)e^{sM/2},\qquad
 M=\tfrac12\sum_P\chi_1(U_P),\qquad
 D(t)=e^{-\mathcal L}.
\]
This is the physical SU(2) transfer of R96, with the
positive temporal normalization divided out. The link costs
of \(\mathcal L\) are \(L_i=-\log(I_{i+1}(t)/I_1(t))\).
Set \(\kappa=L_1\) and \(\theta=8-3L_2/\kappa\).
Let \(\lambda_0>\lambda_1\) be the first two eigenvalues
across **all** physical flux sectors, and write
\(\Delta_{s,t,L}=-\log(\lambda_1/\lambda_0)\).

**Proposed theorem, using K3a at `92d59987`.** At fixed spatial
mesh, uniformly in the stated spatial sides,
\[
 \begin{array}{ll}
 |s|(t+6)\le1/4 &\Longrightarrow\quad
                \Delta_{s,t,L}\ge0.28\,\kappa,\\[2pt]
 |s|(t+6)\le1/5 &\Longrightarrow\quad
                \Delta_{s,t,L}\ge1.64\,\kappa .
 \end{array}                                                    \tag{1}
\]
A sharper test below gives, for example,
\[
 \Delta_{0.01,2.3898,L}\ge2.5742860405995054,\qquad
 \Delta_{0.04,2.3898,L}\ge1.2765871652151542 .
\]
These are lower bounds in temporal lattice units for
the indicated anisotropic parameters. The side-two
winding modes of C5b are excluded by the geometry here.

For the more precise test define
\[
 \begin{aligned}
 d&=1-e^{-4\kappa},& w&=8|s|/d,&
 p&=5/64+15\theta/128,\\
 F(R)&=\frac{R^2}{2}+\sqrt{2\theta}\frac{R^3}{6}
    +\frac{\theta}{16}\left(e^{2R}-1-2R-2R^2-\tfrac43R^3\right),\\
 \delta(R)&=F'(R)=R+\sqrt{2\theta}\frac{R^2}{2}
    +\frac{\theta}{8}\left(e^{2R}-1-2R-2R^2\right).
 \end{aligned}
\]
If a radius \(R\ge w\) satisfies
\[
     w-pw^2+F(R)\le R,\qquad \delta(R)<1,                        \tag{2}
\]
then
\[
           \boxed{\Delta_{s,t,L}\ge4\kappa(1-\delta(R)).}        \tag{3}
\]
An upper on \(\theta\) can be used in F and its derivative,
and a lower on p in (2). In particular p may be set to
zero, and \(\theta\) in F and its derivative to two.
At \(s=0\), taking \(R=0\) recovers the free physical gap.

This is a strong electric coupling result with an explicit
vacuum construction in discrete time. It reaches arbitrarily
large temporal coupling with sufficiently small spatial
coupling. It leaves the isotropic weak-coupling regime open.

## Labels

**Conjectured** for the analytic argument and its K3a
inputs, pending independent source review. **Reproduced**
for two exact readers on 18,139 records. **Inconclusive**
for spatial continuum Yang–Mills.

## Evidence

### 1. A periodic logarithm with a jump

On a finite bipartite spatial torus use K1's orientation
of all bonds from black to white. Work throughout on the
physical subspace of product Haar measure. In the Fourier
norm \(\mathcal A\), sum the trace norms of the coefficient
matrices in
\(f=\sum_\alpha\operatorname{Tr}(C_\alpha\pi_\alpha)\).
Define the graph domain by \(\|\mathcal L f\|_{\mathcal A}
<\infty\) in this algebra. K3a gives the graph algebra,
the semigroup, and the identity
\[
 \mathcal N(g)=-e^{-g}\mathcal L e^g+\mathcal L g
                =\sum_{n\ge2}\frac{D_n(g,\ldots,g)}{n!}
\]
with its absolutely convergent multilinear bounds. Let
\(\Pi\) remove the Haar constant.

Use a phase \(\tau\in[0,1]\) with **distinct** boundary
values \(0+\) and \(1-\). The time step, starting just
before the kick, is \(D e^{sM}\), similar to \(T_{s,t}\)
through multiplication by \(e^{sM/2}\). We seek a
zero-mean logarithm g satisfying
\[
 \begin{split}
    g(0+)-g(1-)&=sM,\\
    g'&=-\mathcal Lg+\Pi\mathcal N(g),\qquad 0<\tau<1.
 \end{split}                                                     \tag{4}
\]
The mean of M is zero. Define \(\mathcal J A\) blockwise
for nonconstant labels by
\[
 (\mathcal J A)_\alpha(\tau)=
   \int_0^1\frac{e^{-v L_\alpha}}{1-e^{-L_\alpha}}\,
                 A_\alpha((\tau-v)\bmod 1)\,dv .
\]
Here \(L_\alpha=\sum_e L_{\alpha_e}\). The choice of values
at a single seam inside an integral does not matter.
This inverse has coincident endpoint values and solves
\(y'+\mathcal L y=A\) off the seam. The integral of
its scalar kernel is \(1/L_\alpha\). The fixed point form
of (4) is therefore
\[
 g=\frac{s}{d}\,e^{-4\kappa\tau} M+
                 \mathcal J\Pi\mathcal N(g).                    \tag{5}
\]
Each plaquette has four distinct fundamental edges, hence
the factor \(4\kappa\) in the first term.

### 2. Tracking time dependence in the Fourier norm

The time norm matters here. The supremum of a sum of
output block norms need not dominate the sum of their
individual suprema. We use a strengthening of the
blockwise supremum in the design, with the **same scalar
majorants**. For each physical coefficient matrix function
C on the closed phase interval with distinct endpoint
values allowed, put
\[
 \|C\|_\pi=\inf\left\{\sum_j\|b_j\|_\infty\|Y_j\|_1:
                  C(\tau)=\sum_j b_j(\tau)Y_j\right\}.
\]
Use continuous scalar functions \(b_j\) and frozen physical
matrices \(Y_j\) in this one label. This is the projective
tensor norm of the continuous scalar functions and the
physical coefficient space with its trace norm. The latter
is finite dimensional at each label, so this norm is complete.
Indeed it dominates the ordinary matrix supremum norm, and
expanding in any fixed basis bounds it by a label-dependent
multiple of that norm. No such equivalence constant will
enter the estimates. On a single product \(bY\) it equals
\(\|b\|_\infty\|Y\|_1\).

On spatially symmetric, physical, centered functions define
\[
 \mathfrak r(g)=\frac1{\kappa N}
     \sum_{\alpha\ne0}L_\alpha\|C_\alpha(g)\|_\pi .               \tag{6}
\]
This Banach norm controls continuous dependence on phase in
the graph algebra at fixed volume. The spatial symmetries
act by permutations and unitary basis changes, sometimes
with simultaneous inversion on every bond. The last action
is a full transpose up to unitaries on each block, as in K1.
These actions preserve the projective norm. By transitivity
the per-edge sum with \(L_{\alpha_e}\) in (6), before division
by \(\kappa N\), is the same at every edge and equals
\(\kappa\mathfrak r(g)\). No assertion of invariance under a
partial transpose is needed.

K3a equation (9) holds with this new norm on each coefficient.
To see this, choose a decomposition of each input block.
For each tuple of frozen matrices the same scalar product
of the associated \(b_j\)'s multiplies **every output
block** in \(D_n\). Charge its supremum by the product of
the individual suprema, then sum the output trace norms of
the frozen result by K3a. Sum the tuples and take the infima.
The argument also works when some output labels have higher
intertwiner multiplicity. Moreover \(L_\alpha\mathcal J\)
has norm at most one on the corresponding coefficient
space. Apply the normalized kernel to each scalar \(b_j\)
in a decomposition. The result is continuous and periodic
even if \(b_j\) had a jump at the seam. This proves
\[
 \mathfrak r(\mathcal J\Pi D_n(g_1,\ldots,g_n))
           \le c_n\prod_j\mathfrak r(g_j),                       \tag{7}
\]
where \(c_2=1,\ c_3=\sqrt{2\theta}\) and
\(c_n=2^{n-4}\theta\) for \(n\ge4\). This step uses the
sum over N edges in the product estimate, canceling exactly
the N in the target norm. In particular \(F(R)=\sum_{n\ge2}
c_n R^n/n!\).

### 3. The quadratic improvement and convergence

Write \(\xi=8s/d\) with sign, so \(w=|\xi|\). Construct
the coefficients in \(g=\sum_{n\ge1}\xi^n g_n\) by (5).
Each is a finite sum of time functions times physical
Fourier polynomials. By K1's norm of a square,
\(\|\chi_1(U_P)\|_{\mathcal A}=4\), and there are N
squares. Thus \(g_1=e^{-4\kappa\tau}M/8\) has
\(\mathfrak r(g_1)=1\).

For \(g_2\), one unscaled fundamental character in \(g_1\)
carries \(e^{-4\kappa\tau}/16\). On a repeated square
the quadratic defect before this coefficient is
\[
 D_2(\chi_P,\chi_P)=8\kappa+(8\kappa-4L_2)\chi_{2,P}.
\]
The constant drops out. The adjoint character has norm nine.
Applying the time inverse and allowing the squared scalar
exponential its full supremum one gives a contribution to
\(\mathfrak r(g_2)\) at most
\(9(4L_2/\kappa-8)/512\), including the factor \(1/2\).
Two distinct squares contribute only if sharing a link.
Each square has twelve neighbors and a pair shares just
one edge on this geometry. For each of the \(6N\)
unordered pairs use the exact one-edge bound
\(A_{11}=3L_2/4-\kappa\) of K3a times \(4^2\).
The two orders cancel the factor \(1/2\).
Consequently
\[
 \mathfrak r(g_2)\le
 \frac{9(4L_2/\kappa-8)}{512}
 +\frac{6\cdot16}{256}\left(\frac{3L_2}{4\kappa}-1\right)
 =\frac{27}{64}-\frac{15\theta}{128}
 =\frac12-p.                                                     \tag{8}
\]

For \(n\ge3\), bound the coefficient of order n by
composition with F using (7). More precisely let
\(R_1=1,\ R_2=1/2-p\) and let \(R_n\) be the coefficient
of order n in \(F(\sum_{j<n}R_j w^j)\) for \(n\ge3\).
These coefficients are nonnegative and dominate
\(\mathfrak r(g_n)\) term by term. Under (2) each partial
sum at w is at most R. The first is w, and from the
second on it is bounded by \(w-pw^2+F\) of the preceding
partial sum, with F applied only to that sum. This proves
convergence without requiring the uncorrected fixed point
map to take the ball to itself. The same proof works with
a smaller nonnegative p or larger coefficients in F.
In particular the operation of summing (5) is justified,
with \(\mathfrak r(g)\le R\). At a smaller argument
\(0\le w'<w\), truncation through degree m costs at most
\(R(w'/w)^{m+1}\) in (6). If (2) holds at a single positive
w the majorant converges absolutely on its closed disk.
The series preserves all spatial and gauge symmetries.
For real s it gives a real function.

The differentiated nonlinear term has a separate
fixed-phase bound for **any** physical graph-domain f,
with no spatial symmetry assumed of f. By the per-edge
budget of g and K3a equation (9),
\[
 \|\Pi\mathcal N'(g(\tau)) f\|_{\mathcal A}
   \le\sum_{n\ge2}\frac{c_n R^{n-1}}{(n-1)!}
                          \|\mathcal Lf\|_{\mathcal A}
   =\delta(R)\|\mathcal L f\|_{\mathcal A}.                     \tag{9}
\]
It is also a coefficientwise estimate. In the variable
\(\xi\), the norms of the coefficients after composing
on the input with \(\mathcal L^{-1}\Pi\) are majorized by
\(F'(\sum_{n\ge1}R_n w^n)\). The estimates are uniform
in the phase.

### 4. Identification with the physical spectrum

The convergence in (6) and (7) implies that
\(\mathcal Lg\) and \(\mathcal N(g)\) are continuous
in \(\mathcal A\) on the phase interval with one-sided
values. The block equations can thus be integrated and
summed. This gives (4) with a continuous derivative in
\(\mathcal A\) in the interior. Restore the missing
constant by setting
\[
 c(0)=0,\qquad c'(\tau)=\int\mathcal N(g(\tau))\,dU,\qquad
 \Psi(\tau)=\exp(c(\tau)+g(\tau)).
\]
By the graph-domain exponential identity of K3a, this
satisfies \(\Psi'=-\mathcal L\Psi\) between the kicks.
The scalar multiplication is legitimate since the graph
space is an algebra at every fixed L. The solution is
unique by its block equations. With \(v=e^{g(1-)}\)
we obtain
\[
             D e^{sM}v=e^{c(1)}v .
\]
For real s the vector v is everywhere strictly positive.
The Wilson one-step kernel is strictly positive and smooth,
and multiplication by the bounded strictly positive
magnetic factor preserves this property. The strictly
positive eigenvector therefore corresponds to the simple
top eigenvalue \(\lambda_0=e^{c(1)}\). Equivalently one
can conjugate to \(T_{s,t}\) and use positivity and
simplicity from R96. A simultaneous gauge projection
does not change this eigenvalue. The physical vacuum is
also center neutral by positivity and uniqueness.

At fixed L every nonzero eigenfunction of \(D e^{sM}\) is
smooth, by applying its smooth kernel. Smooth functions
belong to the graph domain. As in K1, the trace norm of a
block is at most its representation dimension times its
Hilbert norm, and \(L_i=O_t(i\log(2+i))\) by K3a. A
sufficiently high fixed-volume Sobolev norm suffices
by Cauchy-Schwarz. The argument introduces no Sobolev
constant in (3).

Evolve an eigenvector h of eigenvalue
\(0<\lambda<\lambda_0\) by \(e^{-\tau\mathcal L} e^{sM}h\).
Divide by \(\Psi(\tau)\) and denote the ratio by f.
The inverse \(\Psi^{-1}\) is a graph-domain exponential.
The ratio belongs to the graph space and is differentiable
in \(\mathcal A\) between the kicks. The generator equation
for numerator and denominator gives
\[
     f'=-\mathcal L f+\mathcal N'(g)f .
\]
Indeed differentiating \(-e^{-g}\mathcal L e^g\) in
direction f gives precisely the quotient derivative.
The kick cancels and the two boundary values of f are
\(h/v\) and \((\lambda/\lambda_0)h/v\). Constants are
annihilated on the right, so \(y=\Pi f\) obeys the
projected equation with the estimate (9).

On a nonzero physical block the active edge graph has no
vertex of degree one, by gauge averaging. It contains a
cycle, with length at least four in the geometry here.
Thus \(L_\alpha\ge4\kappa\). In the sum norm the free
right derivative of \(\|e^{-v\mathcal L}y\|_{\mathcal A}\)
at \(v=0\) equals \(-\|\mathcal L y\|_{\mathcal A}\)
by dominated convergence on blocks. Applying the triangle
inequality to the perturbation in the right derivative gives
\[
 \begin{aligned}
 \partial_\tau^+\|y\|_{\mathcal A}
 &\le -(1-\delta(R))\|\mathcal L y\|_{\mathcal A}\\
 &\le -4\kappa(1-\delta(R))\|y\|_{\mathcal A}.
 \end{aligned}
\]
Here \(\partial^+\) denotes the upper right Dini
derivative. Integration is valid also at zeros by the
same estimate, or by absolute continuity on the interval.
The projected initial value is nonzero since h is
linearly independent of v. Comparing the boundary norms proves
(3) for every such eigenfunction. The actual physical
transfer is compact, self-adjoint and positive with
strictly positive eigenvalues on its nonzero spectrum.
There is no missing sign or complex eigenvalue in the
ordering, and no separate flux projection in the estimate.

### 5. Explicit windows and the time limit

By K3a's first increment bound and
\(\operatorname{asinh}(x)\ge\log(1+x)\) for \(x\ge0\),
\(e^{4\kappa}\ge(1+3/(2t))^4\ge1+6/t\). Hence
\(d\ge6/(t+6)\) and \(w\le(4/3)|s|(t+6)\).
Use the coarse \(p=0,\theta=2\) in the test.
The following are upward bounds.

| w at most | R | \(F(R)\) | \(\delta(R)\) |
|---:|---:|---:|---:|
| \(1/3\) | \(11/20\) | 0.216375 | 0.927292 |
| \(4/15\) | \(2/5\) | 0.103860 | 0.586386 |

In each row \(w+F(R)<R\). Taking the derivative bounds
0.93 and 0.59 proves (1). In the overlapping geometry
the first spatial window contains R98's
\(1/(64\lceil6(1+t)\rceil)\) with a ratio at least
\(96(1+t)/(t+6)\ge16\). R98 covers odd sides too, and
has a separate partition function estimate. On the
**isotropic** line \(s=t\), R96 already provides a wider
sufficient window than (1).

For the Hamiltonian scaling \(t=B/h,\ s=bh,\ u=bB\)
of R98 and K1, take \(h\downarrow0\) at fixed \(B>0\).
Then \(t\kappa\to3/2,\ td\to6,\ w\to4|u|/3\),
\(\theta\to0,\ p\to5/64\). The smaller limiting solution
of equality in (2) is
\[
  R_*=1-\sqrt{1-\tfrac83|u|+\tfrac5{18}u^2}.
\]
For \(0<|u|<(24-9\sqrt6)/5\) this has
\(4|u|/3<R_*<1\). Choose R strictly between \(R_*\)
and one. Both tests are strict in the limit and hence
hold for all sufficiently small h. Multiply (3) by t,
then let R decrease to \(R_*\). The limiting lower bound
is \(6\sqrt{1-8|u|/3+5u^2/18}\). At zero coupling the
free equality holds directly. This is K1's result for
the dimensionless Hamiltonian gap, with the same radius.

For the identification with the actual Hamiltonian one
can use the fixed-volume norm-resolvent argument of R98
Section 3. Briefly,
\(t(I-D)\) converges on each finite set of Fourier labels
to K of K1, whose edge costs are \(i(i+2)/2\). If an
edge has twice-spin at least m, the corresponding costs
of \(t(I-D)\) are at least \(t(1-e^{-m\kappa})\) with
limit \(3m/2\). At fixed L, the remaining set with all
spins below m is finite. This proves norm convergence
of the free resolvents at any negative spectral parameter.
The operators \(t(T_{s,t}-D)\) are uniformly bounded at
fixed L and converge strongly to \(uM\) by the magnetic
exponential series. Composing on the right with the
converging free resolvents yields norm convergence of
the products, since the limit resolvent is compact.
The resolvent identity at a sufficiently negative parameter
gives norm convergence of the resolvent of
\(t(I-T_{s,t})\) to the resolvent of \(K-uM\), on the physical space throughout.
The first two isolated resolvent eigenvalues converge by
the variational principle. Thus
\(t[-\log(\lambda_1/\lambda_0)]\) tends to the first
excitation energy difference of \(K-uM\). The limiting
argument holds at each finite L. It does not exchange
the limits of infinite volume and vanishing time step.

### 6. Independent scalar calculations

The design at `a243fda2` uses the two matching radial
tables from K3a. The two implementations at `93b0025f`
use the same conservative endpoints. In the first
implementation an extra R98 input was initially passed
as a Python float. The arithmetic stopped on that type,
and `d896ffab` required rational input for the entire grid
before replay. The incomplete file was excluded.
The second reader was unchanged.

For a given t the ratio upper and \(\kappa\) lower come
from the first radial row at \(10^{-24}\) resolution.
Use the resulting lower d, upper \(\theta\) in F,
and lower \(\theta\) in p. Using an upper w is valid for
accepted rows since \(w\le R<1\) and \(p<1/2\), so
\(w-pw^2\) is increasing there. For each radius
\(j/10000,\ 0\le j<10000\), bound \(e^{2R}\) from
above by the Taylor terms through degree 28 plus the
degree-29 term divided by \(1-2R/30\). Each successive
tail ratio is at most \(2R/30\). Round F and its
derivative upward separately at \(10^{-18}\). Round
the resulting gap lower downward at \(10^{-16}\).

The producer uses a nested tail, frozen local character
coefficients and an increasing search through the input
couplings. The independent Claude Sonnet calculation uses
factorials, the simplified scalar expression (8) and
a checked monotone table with binary search. All 18,139
records agree bytewise. All five registered predictions
held. Negative fixtures check the kick denominator, free
cost, admissible radius, adjoint coefficient, cubic term
and rounding direction.

The table reports the largest accepted \(t|s|\) on
the **thousandth** grid up to 0.450. Additional absolute
coupling inputs do not participate in those maxima.

| t | Coarse | Using \(\theta\) | With (8) |
|---:|---:|---:|---:|
| 0.25 | 0.010 | 0.010 | 0.011 |
| 0.545 | 0.022 | 0.023 | 0.026 |
| 1 | 0.041 | 0.044 | 0.048 |
| 2 | 0.080 | 0.090 | 0.096 |
| 2.3898 | 0.094 | 0.107 | 0.114 |
| 4 | 0.135 | 0.165 | 0.174 |
| 8 | 0.183 | 0.246 | 0.256 |
| 16 | 0.214 | 0.303 | 0.316 |
| 32 | 0.232 | 0.337 | 0.351 |
| 64 | 0.241 | 0.355 | 0.370 |
| 128 | 0.246 | 0.365 | 0.380 |
| 256 | 0.248 | 0.370 | 0.385 |
| Hamiltonian limit | 0.250 | 0.374 | 0.390 |

At \(t=2.3898\) the sharper test uses \(R=0.0879\) for
\(s=0.01\) and \(R=0.4318\) for \(s=0.04\). It is
unresolved at \(s=0.05\). At \(t=256,\ t|s|=0.38\)
it gives a per-step gap of at least 0.0028180180665741.
The Hamiltonian grid uses \(t\kappa=3/2,\ td=6\)
directly. Its outputs are for the dimensionless limiting
gap and can be slightly smaller than K1's analytical
bound because the radius is gridded. No tested finite
isotropic input passed. Failure of (2) does not imply
failure of a mass gap.

Replay from `ledger/evidence/YM-R428c/kicks` using an existing absolute OUT
directory with the K3a outputs in a sibling `radial`
directory, Python 3.10 or later and assertions enabled.

```sh
python3 -I -B kicks.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py < "$OUT/contract.txt" > "$OUT/independent.txt"
python3 -I -B kicks.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

### 7. Background and a large-t control on K3a

The existence of probability roots of the normalized
electric kernel is known. J. T. Kent proved infinite
divisibility of the von Mises–Fisher law in all dimensions
in [Proc. London Math. Soc. 35 (1977), 359–384](https://doi.org/10.1112/plms/s3-35.2.359).
See also Baringhaus and Grübel, [Discrete mixture
representations of spherical distributions](https://link.springer.com/article/10.1007/s00362-023-01393-5),
Remark 17, for the representation of roots by mixtures
of spherical Brownian motion. In this setting SU(2) is
the unit quaternion sphere. For two independent central
variables with first coordinates x and y, the real part
of their product is
\(xy-\sqrt{1-x^2}\sqrt{1-y^2}\,Z\) with Z the inner
product of two independent uniform directions on the
two-sphere, whose distribution is symmetric. This is
exactly the spherical convolution. The roots with heat
mixtures have nonnegative multipliers and therefore
give the positive spectral roots. K3a gives a direct
radial construction and separate physical product
bounds. No priority claim is made for the roots or the
representation by radial multipliers.

For a check on the small coefficient in K3a, put
\(x=1/t,\ A_\nu=(4\nu^2-1)/8\).
The [NIST DLMF expansion 10.40.1](https://dlmf.nist.gov/10.40.E1)
with [coefficients 10.17.1](https://dlmf.nist.gov/10.17.E1)
gives, at fixed order \(\nu\),
\[
 \log(\sqrt{2\pi t}\,e^{-t}I_\nu(t))
 =-A_\nu x-\tfrac12 A_\nu x^2
                +\tfrac16 A_\nu(A_\nu-3)x^3+O_\nu(x^4).
\]
Indeed the series before taking the logarithm has
coefficients \(-A_\nu,A_\nu(A_\nu-1)/2\) and
\(-A_\nu(A_\nu-1)(A_\nu-3)/6\) at degrees one to three.
Subtracting at \(\nu=1\) gives
\[
 L_i=k_i\left[x+\tfrac12 x^2+
                     \tfrac16(9/4-k_i)x^3\right]+O_i(x^4),
 \qquad k_i=i(i+2)/2.
\]
Thus \(\theta=(10/3)t^{-2}+O(t^{-3})\).
Only the fixed indices one and two are needed for this
check. It supplies no estimate uniform in a growing spin
cutoff. All finite controls above use directed K3a
intervals independently of this asymptotic formula.

## Not done / not checked

Sol reviewed the time norm repair and the analytic steps
on paper. The two exact readers test the scalar criteria.
They do not establish the functional analysis. Independent
source review remains necessary. This work does not give
a thermal trace estimate or identify a lowest nonzero
momentum at nonzero coupling. It does not establish an
isotropic spatial continuum limit.
