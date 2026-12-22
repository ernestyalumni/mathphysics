# YM-R552cx. Dense patch errors for repeated Wilson predictions

## Result

At fixed prediction depth the full-slice and patch sums of CW
differ by a quadratic form in local prediction residuals. The
comparison allows successively larger dense patches. Each
residual admits a bound by a conditional Wilson boundary
variance in the original measure. A neutral Wilson plaquette
beside a patch boundary has strictly positive missing signal
at small coupling, uniformly in the number of predictions.
Decay of the boundary cost at physical scales remains open.

## Labels

**Conjectured** pending independent review. **Source-claims**
for CW `579395d4a` and CV's native implication. The shell
argument is related to R552bc Sections 1–2. Here the dense
part of the central slice is pinned throughout the shell
comparison. All transfers and all exterior distributions
belong to the same original unselected Wilson ring.

## Evidence

### 1. The finite comparison

Use CW Sections 1–2, including \(P>2(L+k)+4h\), all alignments
and margins, and the complex future disk \(w\) of width \(L\).
Let \(X=X_0\) be the full slice, \(W=w_k-w_{k+2h}\), and set
\[
 u=\mathbb E[W\mid X],\qquad Tf(X)=\mathbb E[f(X_{2h})\mid X].
\]
Only the two-slice conditional operator is iterated. Denote
orthogonal projection given a spatial link patch \(Z\subset X\)
by \(P_Z\). The actual marginal is used for every projection.
On the invariant slice space write \(\Pi=P_Z,\ B=\Pi T\Pi\).
Both \(T,B\) are positive self-adjoint contractions. The sums
\(A_m\) of CW are
\[
 A_m(X)=\sum_{j<m}\langle u,T^j u\rangle,\qquad
 A_m(Z)=\sum_{j<m}\langle u,B^j\Pi u\rangle .
\]
At \(j=0\) keep the projection in the second sum. Define
\(R_j=T^j-B^j\Pi\) for \(j\ge0\). Then \(-I\le R_j\le I\)
by positivity of both terms. Neither their commutation
nor an order between them is needed.

Choose any \(z_0,\ldots,z_{m-1}\) in the range of \(\Pi\),
and put \(d_0=u-z_0,\ d_a=Tz_{a-1}-z_a\) for \(1\le a<m\).
Then
\[
 A_m(X)-A_m(Z)=
  \sum_{\substack{a,b,l\ge0\\a+b+l<m}}\langle d_a,R_l d_b\rangle .
                                                                  \tag{1}
\]
Indeed
\[
 T^j u=z_j+\sum_{a=0}^j T^{j-a}d_a,\qquad
 B^j\Pi u=z_j+\sum_{a=0}^j B^{j-a}\Pi d_a .
\]
Both telescope since \(\Pi Tz_i=Bz_i\). Subtract to
obtain \(R_j u=\sum_{a=0}^j R_{j-a}d_a\). Pair with \(u\),
use self-adjointness and expand a second time. In particular
for \(\epsilon_a\ge\|d_a\|_2\),
\[
 |A_m(X)-A_m(Z)|\le
 \sum_{a+b<m}(m-a-b)\epsilon_a\epsilon_b
 \le {m+2\choose3}\max_{a<m}\epsilon_a^2.                       \tag{2}
\]
For \(m=1,\ z_0=\Pi u\) equality holds with the exact
residual. At higher orders this is an absolute comparison.
Monotonicity of optimized disk visibility under enlarging
a patch does not supply monotonicity of each finite sum.

### 2. Leave room for a spatial buffer at every step

Take \(Z_0\subseteq\cdots\subseteq Z_{m-1}\subseteq Z\),
dense spatial link patches at time zero. Use
\[
 Y_0=W,\qquad Y_a=z_{a-1}(X_{2h})\quad(a\ge1),\qquad
 z_a=\mathbb E[Y_a\mid Z_a].
\]
Here \(z_{a-1}(X_{2h})\) means the same function of the
translated patch. It is supported on those links even when
the kernel defining the function was obtained by integrating
the entire torus. All readings have modulus at most two and
are invariant by gauge equivariance. We get exactly
\[
 \|d_a\|^2=\mathbb E\,{\rm Var}(\mathbb E[Y_a\mid X]\mid Z_a).
                                                                  \tag{3}
\]
This is the spread of predictions as the unobserved part
of \(X\) varies under its conditional law. The joint law
of two full slices at lag \(2h\) used at every positive step
has Haar density \(K_{2h}(x,y)K_{P-2h}(y,x)/S(P)\).

Here is a boundary estimate with all pins specified. For
one step write \(Y=Y_a,\ Z_*=Z_a\). In the graph whose
vertices are fine links and whose adjacencies mean membership
in a common plaquette, remove the spatial links \(X\).
Choose interior links \(I\) in the remaining graph containing
the support of \(Y\) and adjacent to no link of \(X\setminus Z_*\)
in the original graph. Let \(S\) include the external neighbors
of \(I\) in the remaining graph and be disjoint from \(I,X\).
For instance one may take all links off \(X\) in a spatial
column extending around periodic time, with its footprint
strictly inside \(Z_*\). Leave at least two mesh spacings
of spatial margin on every side, including both endpoints
of each supported link. Alternatively take graph neighborhoods
of the support until just before they meet a neighbor of
\(X\setminus Z_*\). A fixed positive physical buffer gives
room for such choices at fine cutoff.

With the spatial pins and collar fixed let
\[
 H_I(z,s)=
 \frac{\displaystyle\int Y\,
  \exp\!\left(\beta\sum_{p:\,p\cap I\ne\varnothing}
                      \tfrac12\operatorname{ReTr}U_p\right)dU_I}
 {\displaystyle\int
  \exp\!\left(\beta\sum_{p:\,p\cap I\ne\varnothing}
                      \tfrac12\operatorname{ReTr}U_p\right)dU_I}.
\]
Every plaquette in the sum reads only \(I,S,Z_*\).
Conditional on the entire exterior this is the exact mean.
The remaining plaquette factors cancel only in that
conditional ratio. In averaging over the collar they are
retained. In particular
\[
 \|d_a\|^2\le
 \mathbb E\,{\rm Var}(H_I(Z_*,S)\mid Z_*)
 =\tfrac12\mathbb E|H_I(Z_*,S)-H_I(Z_*,\widetilde S)|^2,       \tag{4}
\]
where \(S,\widetilde S\) are independent draws given the
**same** \(Z_*\) from the actual conditional collar marginal.
Indeed \(\mathbb E[H_I\mid X]=\mathbb E[Y\mid X]\).
Equation (4) follows by contraction after subtracting the
common prediction given \(Z_*\). Gauge transformations of
the pins act also on the integration variables, so this
bound does not require a chosen frame.

### 3. A test for a persistently large boundary cost

For nested interiors \(I_1,\ldots,I_n\) as above with
\(I_j\cup S_j\subseteq I_{j+1}\), let \(H_j=H_{I_j}(Z_*,S_j)\),
\(v_j=\mathbb E|H_j-z_a|^2\). The exterior sigma fields
decrease and still contain \(X\). Consequently
\[
 4\ge v_1\ge\cdots\ge v_n\ge\|d_a\|^2,\qquad
 v_j-v_{j+1}=\mathbb E|H_j-H_{j+1}|^2 .                         \tag{5}
\]
For example it suffices to prove, just for these readings,
\(\gamma_j v_j\le\mathbb E|H_j-H_{j+1}|^2+\xi_j\) with
\(0\le\gamma_j\le1,\ \xi_j\ge0\). Then
\[
 \|d_a\|^2\le 4\prod_{j=1}^{n-1}(1-\gamma_j)
   +\sum_{j=1}^{n-1}\xi_j\prod_{i=j+1}^{n-1}(1-\gamma_i).         \tag{6}
\]
No such contraction is assumed as a fact.

Conversely if \(\|d_a\|\ge c>0\), at least half of the
\(n-1\) adjacent pairs for \(n\ge2\) have squared discrepancy
at most \(8/(n-1)\), while both conditional variances averaged
over pins are at least \(c^2\). For each such pair there are
events on the two shells with the shared \(Z_*\) satisfying
\[
 \mathbb E\,{\rm Var}({\bf1}_E\mid Z_*)\ge c^2/64,\qquad
 \Pr(E\triangle F)\le 16\sqrt{8/(n-1)}/c^2 .                    \tag{7}
\]
To see this choose the real or imaginary component of \(H_j\)
with mean conditional variance at least \(c^2/2\). Call it
\(U\), with corresponding component \(U'\) on the next shell.
For a common threshold in \([-2,2]\) take the strict upper
events. Integrating the first event's mean conditional variance
in the threshold gives half the mean absolute difference of
two copies of \(U\) independent given \(Z_*\), at least
\(c^2/8\) since differences are bounded by four. Thresholds
with variance below \(c^2/64\) contribute at most \(c^2/16\).
The remaining thresholds thus have length at least \(c^2/4\)
since Bernoulli variance is at most \(1/4\). Integrated
disagreement is \(\mathbb E|U-U'|\le\sqrt{8/(n-1)}\),
which gives (7) with slack. This tests agreements that still
carry information after the common patch is given.

### 4. Return order

For each fixed \(k,m\) and future template fitting CV, one
may increase physical buffer sizes after the cutoff and
then the same issued outer return. For each fixed size let
the patches include all spatial links in the chosen regions
on each mesh. If the upper returns of the right sides of
(4) can be made arbitrarily small simultaneously for the
\(m\) steps, (2) transfers \(A_m(X)\) to the final patch
with arbitrarily small absolute error. An explicit sufficient
input is small right sides in (6). Another is exclusion of
(7) for a sufficient fraction of shell pairs for each \(c>0\).
For example, if the number of available pairs grows unboundedly,
it suffices that strictly more than half have no pair of events
as in (7) eventually at both returns for each fixed \(c\).

For bounded \(B_*\) independent of the observations and \(m\),
let \(\mathcal I=\liminf_p\liminf_N\) as in CW. Under the
simultaneous smallness just stated,
\[
 \lim_{\delta\downarrow0}\mathcal I[V_\delta(X)-B_*]
 =\sup_Z\lim_{\delta\downarrow0}\mathcal I[V_\delta(Z)-B_*].
                                                                  \tag{8}
\]
Here \(Z\) ranges over the allowed fixed physical patch
families, with eventual fit. Indeed by CW (3) the left side
is the supremum over fixed \(m\) of the corresponding
\(\mathcal I[A_m(X)-B_*]\). For each such \(m\) use (2)
and select a large enough fixed patch before invoking CW (3)
on that patch. The reverse inequality is inclusion of disk
classes. No common patch for all \(m\) or uniform inverse
bound is used. Setting \(B_*=(\theta-\eta)G_k\) as in CV
does not prove a positive fraction by itself. In using a
supremum over patches one may approximate zero from below.

### 5. A neutral failure of exact patch localization

Use the actual isotropic Wilson law on a fixed \(12^4\)
periodic lattice, in units of its mesh, \(k=h=1\).
Write \(\tau(U)=\operatorname{ReTr}(U)/2\).
Take neighboring coplanar spatial unit plaquettes \(p,q\)
sharing one edge and let \(R\) be the six-edge outer
rectangle. The mark is \(w=\tau(U_p)\) at time zero before
translation, so \(L=0\). Use a dense patch \(Z\) containing
all links of \(p\) and missing at least one outer edge of
\(q\). For example take all spatial links internal to the
vertex cube \([0,4]^3\), with \(p\) spanning coordinates
\([3,4]\times[1,2]\) at third coordinate 2, and extend to
\([4,5]\times[1,2]\) for \(q\). All marks here are ordinary
gauge-invariant neutral observables. For sufficiently small
positive \(\beta\) there exists \(c_0>0\) independent of
\(m\) such that
\[
              A_m(X)-A_m(Z)\ge c_0\beta^{14},\qquad m\ge1.      \tag{9}
\]
This example lacks an additional buffer beyond the measured
plaquette. It tests the tempting replacement by the footprint
of the mark alone.

**Both temporal arcs.** Against spatial product probability
Haar \(\lambda\), put \(F(x)=\exp(\beta\sum_f\tau(U_f(x)))\)
over spatial faces. Let \(D\) now denote the normalized
electric kernel, obtained by product convolution with the
one-link density proportional to \(\exp(\beta\tau)\) and
the site gauge average. It is symmetric and preserves one.
This is R551-period Section 2 with elementary scalar normalizers
canceled. Put \(L_s=D(FD)^{s-1}\) for integer \(s\ge1\)
with \(F\) acting by multiplication. The joint density of
\(X_0=x,X_s=y\) is proportional to
\[
         F(x)F(y)L_s(x,y)L_{12-s}(y,x).                         \tag{10}
\]
The factors \(F\) at the two ends come from joining half
weights. Every expansion below is uniform in the fields on
this fixed compact box. Denominators are bounded away from
zero near \(\beta=0\).

In sup norm \(D(x,y)=1+O(\beta^4)\). Indeed expand the
product of normalized densities as one plus terms on
nonempty sets of edges. Each active factor has zero Haar
mean and is \(O(\beta)\). The gauge average kills a leaf,
and the shortest spatial cycle has length four. Thus every
two-by-two evaluation minor of \(D\) is \(O(\beta^4)\).
A minor of a kernel product is the integral of the product
of the two minors over both intermediate variables divided
by two, by expanding and exchanging the variables.
Multiplication by \(F\) inserts its two bounded values.
All minors of \(L_s\) are therefore \(O(\beta^{4s})\).

In particular for \(s\ge2\) through 11,
\[
 L_s(x,y)=c_s a_s(x)a_s(y)+O(\beta^8),\qquad
                 a_s=1+O(\beta^4),                              \tag{11}
\]
where \(c_s=L_s(x_*,x_*)\) at one reference slice and
\(a_s(x)=L_s(x,x_*)/c_s\). Use the minor with that reference
and the first \(D\) factor for the row variation. Equation
(10) for \(s=2,3\) consequently gives the product of the
true marginals up to a uniform \(O(\beta^8)\) density
error. Indeed the separated product in (11) gives an
identical factor on both slices, and integrating the uniform
error gives the same precision on each normalized marginal.
The slice density relative to \(\lambda\) is \(1+O(\beta)\).
It follows that on the centered space the norm of \(T\)
at lag two is \(O(\beta^8)\) by Cauchy–Schwarz, and the
lag-three prediction of \(w\) is constant up to \(O(\beta^8)\).

**The missing rectangle.** At lag one apply (11) only to
the length-eleven return in (10). With \(H=F a_{11}\),
the conditional mean is \(D(Hw)/D(H)+O(\beta^8)\)
uniformly. Write \(Jf=\int f\,d\lambda\),
\(c=J(Hw)/JH\). We have \(c=O(\beta)\),
\((D-J)H=O(\beta^5)\) and \((D-J)(H(w-c))=O(\beta^4)\).
Hence, with a spatially constant term \(C\) accounting
also for lag three, the full score satisfies
\[
 u=C+(JH)^{-1}(D-J)(H(w-c))+O(\beta^8).
\]
In particular \(\|u\|_2=O(\beta^4)\) since its actual
mean is zero.

Let \(r(x)=\tau(U_R(x))\). Then \(Jr=0\),
\(Jr^2=1/4\), and \(D r=\alpha^6 r\) with
\(\alpha=\beta/4+O(\beta^2)\). The path uses six
distinct edges. The single-link mean matrix is scalar
by conjugation symmetry, with scalar derivative
\(\int\tau^2=1/4\) at zero by quaternion symmetry.
Inversion gives the same scalar. The site projection
fixes \(r\). Thus
\[
 \begin{split}
 J(ru)&=(JH)^{-1}\alpha^6 J(rH(w-c))+O(\beta^8)\\
      &=\frac{\beta^7}{16\cdot4^6}+O(\beta^8).                 \tag{12}
 \end{split}
\]
In fact \(H=1+\beta\sum_f\tau(U_f)+O(\beta^2)\).
The constant term with \(w\) vanishes by an unused edge,
and \(cJ(rH)=O(\beta^2)\). Of the individual faces only
\(q\) covers all three edges of the rectangle absent from
\(p\). Integrating the shared edge in
\(\tau(U_p)\tau(U_q)\) gives \(r/4\), by the second
moments of a uniform quaternion with opposite edge
orientations. The remaining integral is \(Jr^2/4=1/16\).

Every patch test \(f\) satisfies \(J(r f)=0\) by integrating
the missing edge under product Haar. This supplies a separating
linear functional regardless of dependence under Wilson.
The actual marginal density is at least \(1/2\) for small
enough \(\beta\). Thus
\[
 \|u-\Pi u\|_2^2\ge \tfrac12 |J(ru)|^2/Jr^2 .
\]
At \(m=1\) this proves (9). On the centered space both
\(T\) and its compression have norm at most \(C'\beta^8\).
The total absolute size of all terms after the first,
on both sides combined, is at most
\(2\|u\|_2^2 C'\beta^8/(1-C'\beta^8)=O(\beta^{16})\).
This proves (9) uniformly. It also separates the two
unregularized visibility limits on this fixed box by
(2) of CW, sending \(\delta\) down after taking the
upper comparison at arbitrarily large \(m\) for each
fixed \(\delta\). This last assertion concerns an ordinary
finite box only.

### Source checks

Read from the paper worktree

```sh
git merge-base --is-ancestor 579395d4a HEAD
N=docs/plans/yang-mills-mass-gap/notes
sed -n '25,112p' "$N/YM-R552cw-local-slice.md"
sed -n '95,146p' "$N/YM-R552cv-opposite-cut.md"
sed -n '35,109p' "$N/YM-R552bc-annular-agreement.md"
sed -n '89,132p' "$N/YM-R551-period-correction.md"
sed -n '218,260p' "$N/YM-R552ci-open-return.md"
```

## Not done / not checked

**GAP:** The conditional shell contractions and the required
physical visibility lower bound are open, as is the CI sign.
The fixed-volume series argument proves existence for small
positive coupling without a numerical window. It does not
address a growing buffer at running coupling. No device run,
formal verification or continuum conclusion.

## Resume here

Estimate (4) for centered time differences at each step.
The conditional boundary sees the dense patch already, so a
useful comparison would control variation under the remaining
collar conditional on those same links. Test any proposed
exact localization first against (12).
