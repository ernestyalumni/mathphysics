# YM-R428c C7c. A Wilson plaquette band down to the isotropic strong-coupling corner

## Proposed result

Take the periodic physical SU(2) Wilson model of
C7b at `aa026faa`, even spatial side \(L\ge6\).
Use temporal t, spatial s, \(x=I_2(t)/I_1(t)\)
and \(\kappa=-\log x\). The dimension of the first
excited group is \(N=3L^3\). Use the true vacuum
and the entire physical space.

For real t positive and \(|s|,t\) sufficiently small,
there is a matrix \(\mathcal E_L\) with the first
N excitation energies shifted by \(-4\kappa\)
as its eigenvalues. It is jointly analytic and even
in s and t on a complex bidisk about zero with
a **volume-independent** radius and column bound.
The leading splitting there is
\[
 \boxed{\displaystyle
 \mathcal E_L=
  \left(\frac{s^2}{8}-\frac{3s^2t^2}{64}
                      -\frac{s^4}{192}\right)\mathbf1
       -\frac{s^2}{256}(t^2 G+s^2 C)
       +O\big(|s|^2(|s|^2+|t|^2)^2\big) .}                    \tag{1}
\]
Here G connects **distinct** spatial plaquettes sharing
a link and C connects distinct plaquettes on a common
elementary spatial cube. Both count all unordered
adjacencies, with 12 and 10 neighbors respectively.
Some pairs contribute to both matrices.

* At nonzero s the lowest excitation is simple and
  occurs at zero momentum in the invariant orientation
  line. Its energy approaches a spatial limit
  exponentially in L. The limiting lowest branch has
  Hessian at zero
  \[
       \frac{s^2}{128}
       \left(\frac43 t^2+s^2+O((s^2+t^2)^2)\right)\mathbf1 .
                                                                    \tag{2}
  \]
  In particular the curvature is strictly positive.
  Together with K8a, the simple minimum now holds
  for **every** \(t>0\) if \(0<|\xi|\) is sufficiently
  small, with one common window in
  \(\xi=8s/(1-x^4)\). The curvature need not be
  uniformly positive in the unscaled variables.
* On the isotropic line \(s=t=\beta\downarrow0\)
  the whole band has matrix
  \[
    (-4\log x+2x^2)\mathbf1
        -x^4\left(\tfrac{32}3\mathbf1+G+C\right)+O(x^6).
                                                                    \tag{3}
  \]
  The two zero-momentum log energies, with multiplicities
  one and two, have quartic coefficients \(-98/3\)
  and \(-26/3\). The coefficient of \(|k|^2\)
  in the lower branch is \(7x^4/3+O(x^6)\).

## Labels and priority

**Conjectured** under the review convention.
This uses the K1 Fourier algebra, K3a/K3b log and
ratio formulation, the second coefficient in K6
at `eca8fe87`, K7's termwise bounds at `4fa8db0e`,
and the local symbol argument in K8a at `d2a05af0`.
No measured data enter the proof.

The **isotropic coefficients and effective matrix
are known**. In particular G. Münster,
[Effective transfer matrix for low-lying glueball states in lattice gauge theory](https://www-library.desy.de/preparch/desy/postpr/1985/desy85-007.pdf),
Nucl. Phys. B 256 (1985) 67–76, eqs. (26)–(28),
reports the momentum matrix through \(x^8\).
The comparison through \(x^4\) is given below.
See also [Langelage, Münster and Philipsen, eq. (29)](https://arxiv.org/abs/0805.1163)
for both zero-momentum masses. Our purpose is to
control the two-variable remainder, the whole first
group and the volume limit in the ground transform.
No priority claim on strong-coupling mass expansions
or on the existence of strong-coupling excitations
is intended.

## Evidence

### 1. A uniform bidisk for the reduced band

Let \(D_t\) be the free convolution with edge
multipliers \(d_i=I_{i+1}(t)/I_1(t)\), \(d_0=1\).
The kick is \(e^{sM}\), \(M=\sum_P\chi_P/2\)
with the full fundamental trace \(\chi_P\).
At fixed positive t the step \(D_t e^{sM}\)
is the pre-kick form of the symmetric step.
Write v for its right vacuum and \(\Lambda\)
for the top eigenvalue. Scalars multiplying v cancel.
On the quotient by constants use the representative
of zero Haar mean and projection \(\Pi\). Put
\[
        S_{s,t} f=x^{-4}\,\Pi
                \frac{D_t(e^{sM}v f)}{\Lambda v}.
                                                                    \tag{4}
\]
The analytic operator norm in what follows is that
of the physical Fourier sum algebra. At \(s=0\)
this is diagonal, one on the face subspace P
and uniformly small elsewhere for small t.

We supply a complex-t version of the estimate
of C7b §1. This will allow Cauchy in both variables
including at \(t=0\). For small nonzero complex t
work on sectors with a choice of argument bounded
by \(2\pi\) and write
\[
 F_j(t)=\sum_{n\ge0}\frac{(t^2/4)^n}
                            {n!(j+1)\cdots(j+n)},\qquad
 d_i=\frac{(t/2)^i}{(i+1)!}\frac{F_{i+1}}{F_1}.
\]
Here \(F_j=1+O(|t|^2/(j+1))\) by the exponential
series. They are simultaneously nonzero. Take
\(L_i=-\log d_i\) by this factorization, using the
branches of \(\log F_j\) at zero. Set
\(k_i=\Re L_i,\ a=k_1=-\log|x|\). The following
bounds are uniform on the sectors for all \(i\ge1\),
\[
 \begin{split}
       k_i&\ge i a,\qquad a\ge1,\\
       k_i&\asymp i(a+\log(i+1)),\qquad |L_i|\le C_0 k_i .
 \end{split}                                                       \tag{5}
\]
Indeed at \(i\ge2\),
\(|d_i/x^i|\le (2/3)^{i-1}e^{C i|t|^2}<1\)
on a smaller disk. For the rest use the factorial
and \(|\arg t|\le2\pi\).
For a label \(\gamma\) write \(k_\gamma=\sum_e
k_{\gamma_e}\) and likewise for \(L_\gamma\).

Use the algebraic inclusion-exclusion defect in
C7b §2. At arity m on a common link its output
norm on one block per input is at most
\[
                C_1^m a^{1-m}
                      \prod_{j=1}^m k_{i_j}\|f_j\|_{\mathcal A}.
                                                                    \tag{6}
\]
It is zero if any input is inactive there. Otherwise
for \(i_*=\max_j i_j\) any partial product carries
label at most \(m i_*\). Its multiplier costs at
most \(C m(1+\log m) k_{i_*}\) by (5).
All other costs are at least a. Apply the physical
product inequality and absorb the \(2^m\) terms
in \(C_1^m\). These estimates also hold for the
projective phase norm of K3b §2 by expanding
each input into scalar phase functions and frozen
matrices. The scalar periodic inverse has absolute
kernel integral at most \(1/k_\gamma\), since
\(|1-e^{-L_\gamma}|\ge1-e^{-k_\gamma}\).

Consequently the K7 §1 absolute lists of log terms
with costs \(k_i\) and per-edge divisor a have a
uniform majorant r, the small branch of
\[
       r=C_2|s|+F(r),\qquad F(r)=\sum_{m\ge2}C_1^m r^m/m! .
\]
The free log source on a face uses
\(s e^{-4L_1\tau}M/(1-x^4)\). The common link
budget from all sources at phase \(\tau\) is
bounded by \(C_2|s|e^{-4a\tau}\). Let \(R(\tau)\)
be the absolute lists evaluated in block norms at
this phase, weighted per link as above. In particular
\(R(\tau)\le r\). As in C7b, integrating on the output
phase before summing, using the scalar kernel bound,
gives
\[
    \int_0^1 R\le\frac{C_2 |s|}{4a}+\int_0^1 F(R),\qquad
            a\int_0^1 F'(R)\le C_3 |s| .                         \tag{7}
\]
Here \(F(r)/r\to0\), so the first bound absorbs
its nonlinear term. The drift on the quotient
costs at most \(F'(R(\tau))\) times the diagonal
**real-part** graph norm. Shrink the s disk to
keep \(F'(r)<1/2\). For a block the free flow
differentiates its norm at rate \(-k_\gamma\)
regardless of the imaginary part. Every nonconstant
physical block has \(k_\gamma\ge4a\). The ratio
Dini estimate gives
\[
      \|S_{s,t}\|\le
       |x|^{-4}\exp\left(-4a+4a\int_0^1 F'(R)\right)
                 \le e^{4 C_3 |s|}.                              \tag{8}
\]
One may first work on polynomial inputs in the graph
domain and then extend in the sum norm as in K3b.
At fixed finite volume, (5) also gives a graph
algebra by the product rule and (6) at arity two.
The series, exponentiation, differentiation and
ratio identities of K3b thus apply for these complex
multipliers. In particular the constructed pre-kick
v is an exponential, its step multiplier is nonzero,
and the ratio flow gives (4). Alternatively the
ratio identities follow by comparing the finite
polynomial coefficients order by order in s.

On a sector the log terms at fixed order are analytic
in t and converge normally on compact subsets by
the estimates just given. The same applies to (4)
at each finite volume, where \(D_t\) is analytic
as a bounded diagonal. The sectors glue. For fixed
nonzero t and finite volume they agree near \(s=0\)
since the eigenvalue one of \(D_t\) is simple,
the vacuum continues it, and (4) is independent of
the vacuum scalar. Continue in s on the common disk.
The uniform bound (8) makes the puncture in t
removable, jointly in s by a Cauchy integral on
a fixed small t circle.

On an even periodic cube every physical label
has even total degree. Indeed sum the incident
labels at the black vertices and use the invariant
condition. Thus \(D_{-t}=D_t\) on this space
and the same uniqueness gives evenness in t.
By Cauchy in s and (8),
\(\|S_{s,t}-S_{0,t}\|\le C|s|\) uniformly.
At zero s, all other diagonal entries off P on
the quotient have modulus at most \(|x|^2\)
by (5) and the physical cost separation.
Use the Riesz projection \(R_1\) about one
and \(J=R_1|_P(P R_1|_P)^{-1}\), so \(P J=1\)
on the face subspace. Take the negative logarithm
on this circle only. Then
\[
         \mathcal E_L=P(-\log S_{s,t})R_1 J
\]
is analytic and bounded with constants independent
of L. The all-faces sign acts as \(-1\) on P,
so \(\mathcal E_L\) is even in s as well.
At real physical parameters the first group and
the vacuum are those of C7b. Shifting by \(4\kappa\)
only reintroduces the removed scale.

### 2. A spatial covariance at the collapsed temporal end

Here we evaluate coefficients at **fixed** finite
volume. Bounds on their remainders will come from §1.
Write \(W=e^{sM}\), and use angle brackets for
product Haar integration. Normalize v by
\(\langle v\rangle=1\). At \(t=0\), \(D_t\)
becomes the Haar projection \(P_0\). For small s
at this fixed size,
\[
 \begin{aligned}
      D_t&=P_0+x^4P+O(t^6),\\
      \Lambda&=\langle Wv\rangle,\qquad
      v=1+x^4 PW/\langle W\rangle+O(t^6).
 \end{aligned}
\]
The expansion uses (5) and the pre-kick eigen-equation.
The vacuum is analytic near the origin at fixed volume
by the simple eigenvalue at \((s,t)=(0,0)\).
Substitute in (4), retaining the term from \(1/v\)
on the Haar constant. The limit maps into P and
on P acts as the matrix
\[
   V_{AB}(s)=\frac{\langle W\chi_A\chi_B\rangle}{\langle W\rangle}
     -\frac{\langle W\chi_A\rangle\langle W\chi_B\rangle}
                               {\langle W\rangle^2}.
                                                                    \tag{9}
\]
A face label has one invariant at each corner, so P
uses exactly the orthonormal characters \(\chi_A\).
The range of the first Riesz projection at \(t=0\)
is P, since the restriction there is near identity
and the complement has only zero spectrum.
Thus \(J\) is the ordinary inclusion at \(t=0\),
and \(\mathcal E_L(s,0)=-\log V(s)\).
This identity concerns the **scaled** restriction.
The unscaled step at \(t=0\) has no nonzero
excited eigenvalues.

The entries through degree four require Haar moments
of at most six face traces. Flipping the sign of
one link forces the faces of odd multiplicity to
form a closed mod-two surface. A nonempty such
set of at most six distinct faces is exactly one
elementary cube boundary. Here is a direct proof.
Start with a face. Its four edges require four
different neighbor faces since two distinct squares
share at most one edge. The total must be even by
the all-faces center sign, so it is six. Each of
the four neighbors needs three more incident edges
paired. Neighbors on opposite edges cannot share
a link. Each therefore has to share an edge with
both adjacent neighbors and with the last square.
Neighbors on adjacent edges can meet along a link
only if they turn normally to the same side of
the starting plane. Consequently all four turn
that way. The last face caps the cube. All of
these local incidences hold on every stipulated
torus. The integral of the six traces is \(1/16\).
Orient them consistently, using reality under
inversion, and pair matrix entries by fundamental
Schur orthogonality on each link. This gives
\(2^{-12}\) from the links and two choices at
each of eight vertices.

When all multiplicities are even, at most three
different faces occur. Each has an exclusive Haar
link. Integration on that link gives the ordinary
one-face moment independently of other faces,
so these moments factor. The even Haar moments
at degrees two, four and six are \(1,2,5\) from
successive spin-half fusion. Thus through total
degree six the multivariate moment series agrees
with the independent one except for a monomial on
the six members of each cube. In the logarithm
the same corrections occur at that order.
Differentiate twice in independent face fields
multiplying the traces, then set all fields to
\(s/2\). A cube contributes \(s^4/256\) on each
distinct pair in it, zero on the diagonal.
The diagonal from a single face is the second
field derivative of
\[
       \log(1+y^2/2+y^4/12+y^6/144+O(y^8))
                   \quad\text{at } y=s/2 .
\]
This gives
\[
 V=\left(1-\frac{s^2}{8}+\frac{5s^4}{384}\right)\mathbf1
        +\frac{s^4}{256}C+O(s^6),\qquad
 -\log V=\left(\frac{s^2}{8}-\frac{s^4}{192}\right)\mathbf1
        -\frac{s^4}{256}C+O(s^6).
\]

The coefficient of \(s^2\) at \(t>0\) in these
coordinates is \(a_{\rm diag}\mathbf1+bG\)
from C7a at `89e91e3d` and C7b (2). Using
\(x=t/4+O(t^3)\) and \(I_3/I_2=t/6+O(t^3)\)
gives \(a_{\rm diag}=1/8-3t^2/64+O(t^4)\)
and \(b=-t^2/256+O(t^4)\).
There are no pure t terms. Evenness and the
bidisk Cauchy estimate now prove (1) in the
induced column norm uniformly in L.

### 3. Momentum, ordering and curvature

Use face normals \(i=1,2,3\) for the three
unoriented planes and center the Fourier phases
on the faces. Put \(v_i(k)=2\cos(k_i/2)\) here,
unrelated to the ground function. The real
leading symbols are
\[
 \begin{split}
 G_{ii}&=2\sum_{j\ne i}\cos k_j,\qquad
 C_{ii}=2\cos k_i,\\
 G_{ij}&=C_{ij}=v_i v_j\quad(i\ne j).
 \end{split}
\]
For G count neighbors sharing a link, as in
K8a. For C use \(C=vv^*-2\mathbf1\)
from incidence of a face with its two cubes.
The grid includes both zero and \((\pi,\pi,\pi)\).

For real nonzero s and \(t\ge0\), write
\(d=t^2+s^2,\ \rho=s^2/d\). After removal
of the scalar terms in (1) and division by
\(s^2d/256\), the leading symbol is
\(-A_\rho=-[(1-\rho)G+\rho C]\).
At zero \(A_\rho\) has simple top \(12-2\rho\)
on the constant vector. Both G and C have
strictly smaller maxima at any other momentum.
For G use K8a's absolute-value Rayleigh test,
and for C use \(\sum |v_i|^2-2\).
By compactness this gives a uniform strict
separation outside any fixed ball, also after
maximizing over \(\rho\in[0,1]\) the difference
from the corresponding value at zero.
Near zero both centered symbols have vanishing
first derivatives. Evaluate the quadratic term
on the common normalized constant vector to get
\[
      \lambda_{\max}(A_\rho(k))
       =12-2\rho-\left(\tfrac43(1-\rho)+\rho\right)|k|^2
                +O(|k|^4).
\]
The leading lower energy is simple uniformly in
\(\rho\) on a small ball.

For clarity on uniformity as \(s,t\to0\), apply
K8a §1 to the coefficients in s of
\(\mathcal E_L\). At real t each order n column has
support at distance \(O(n+1)\), and stabilizes
on tori of side larger than \(C_4(n+1)\).
It uses at most n ancestral faces attached to
the input. Quotient projection and scalar rescaling
do not change this statement. The same properties
hold on the complex t disk by the identity theorem.
The s Cauchy bounds turn the stabilized kernels
into an analytic Fourier symbol on a fixed momentum
strip on smaller disks. Cauchy in t applies there
as well. After the indicated subtraction and division
the remainder is \(O(d)\) on a smaller strip,
and so are its first two momentum derivatives.
Indeed for degree two in s use the extra \(t^4\)
in the error, for degree four the extra \(t^2\),
and for higher terms sum the geometric tail.
At finite grid momenta the divided matrices differ
from the limiting symbol by \(O(e^{-cL})\)
uniformly for sufficiently large L. In the tail
of order \(n\ge6\), division by \(s^2 d\) costs
at most four powers of \(|s|\). No inverse power
of a small physical scale remains.

True finite-grid spectra are real. The grid limit
is real as in K8a §2, where the three-root comparison
permits decreasing c in the exponential error.
On the ball, the simple branch of the limiting
symbol is close with two derivatives to the leading
one by a simple-eigenvalue contour. Invariance under
inversion sets its first derivative at zero to zero.
Cubic symmetry makes the Hessian scalar.
It thus has a uniform positive quadratic rise
in the divided variables. Outside the ball the
leading strict separation persists by compactness
and the \(O(d)\) matrix bound. This argument does
not assume Hermiticity of the exact Riesz chart.
The first squared distance on the finite grid,
\(4\pi^2/L^2\), dominates the exponential error
for large L. On the remaining finitely many sides
the leading separations are uniform by compactness
in \(\rho\), so decrease the small disk once.
At zero momentum the invariant line stays invariant
by the cubic symmetry. This proves the minimum
claims and (2). The band is neutral by continuation
from the elementary faces. K8a starting at any
fixed positive t inside this window covers the
rest of the temporal half-line after shrinking
the common \(\xi\) window.

### 4. The isotropic comparison

Use \(\beta=4x+8x^3/3+O(x^5)\), obtained by
inverting the Bessel ratio, to get (3).
With \(\widehat k_j=2\sin(k_j/2)\) the matrix
in the quartic term is
\[
  \left(\tfrac{50}3-|\widehat k|^2\right)\mathbf1
               +2\left(v_i v_j-v_i^2\delta_{ij}\right)_{ij}.
\]
This is precisely the SU(2) matrix at that order
in Münster (28). At zero, \(G+C\) has eigenvalues
\(22,-2,-2\). The transverse value is **not**
the maximum energy over momentum. In fact
\(G+C\ge-6\mathbf1\) since G is incidence squared
minus four and C is incidence squared minus two.
At \((\pi,\pi,\pi)\) equality holds on all three
directions. Thus the **upper** band-edge quartic
coefficient is \(-14/3\). The true extremum has
that coefficient up to the \(O(x^6)\) energy error
by comparison to the Hermitian leading matrix,
using the root-count argument of C7b §1 if
multiplicities are needed. We do not infer the
exact maximizing momentum at nonzero coupling.

## Checks and limitations

An independent Sol paper pass obtained the same
spatial covariance, the lower curvature, the
distinction at the upper edge and the small-t
sector construction. The printed scan of Münster
(28), not its machine transcription, is the
reference for higher-order work. The present
calculation ends at (3). It gives no usable lower
bound on the joint radius at a typical crossover
coupling. The spatial lattice spacing remains
fixed, and the isotropic large-\(\beta\) continuum
problem is open.
