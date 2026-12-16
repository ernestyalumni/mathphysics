# YM-R428c K8a. The minimum and curvature of the physical one-square band

## Proposed result

Use the SU(2) conventions of K6 at `37670cf0`, on
an even periodic cubic spatial lattice of side \(L\ge6\),
\(N=3L^3\). Use the entire physical Hilbert space and
normalize excitation energies by the free cost \(\kappa\)
of a fundamental link. Fix any \(t_0>0\). The parameter
t ranges over \([t_0,\infty]\). At infinity use the
rotor with \(u=3\xi/4\) and \(\kappa=3/2\). At finite t
use the symmetric Wilson step with
\[
  \kappa=-\log(I_2(t)/I_1(t)),\quad
  s=\xi(1-e^{-4\kappa})/8 .
\]
In particular \(\xi\) is the same perturbation coordinate
on both sides. Write \(\Delta_1(L,\xi,t)\) for the gap
in rotor energy units or Wilson log-ratio units,
respectively.

There is \(r_0=r_0(t_0)>0\) such that for
\(0<|\xi|\le r_0\) the following claims hold uniformly.

* The lowest excitation is **simple**, neutral, at
  zero spatial momentum and invariant under cubic
  symmetries. Its normalized energy tends to a
  function \(g(\xi,t)\) exponentially in L.
* There is a three by three translation symbol
  \(W(k,\xi,t)\) for the split first band in the spatial
  volume limit. Its ordered eigenvalues \(w_i\) are real
  for real k and coupling. At every momentum in the
  finite lattice the three normalized energies are
  \[
       4+\xi^2\big(w_i(k,\xi,t)+O(e^{-cL})\big),
                      \qquad i=1,2,3 .                          \tag{1}
  \]
  Here \(g=4+\xi^2 w_1(0,\xi,t)\). On a fixed
  neighborhood of zero the branch \(w_1\) is analytic
  in momentum, with a strictly positive Hessian
  \(\mathcal M(\xi,t)=\nabla_k^2 w_1(0,\xi,t)\)
  bounded uniformly away from degeneracy. The symbol
  and the Hessian are continuous through \(t=\infty\).
* The time-step comparison on this whole window obeys
  \[
       |g(\xi,t)-g(\xi,\infty)|
                    \le C(1+\log t)^6/t
                              \quad(t\text{ sufficiently large}). \tag{2}
  \]
  This comparison concerns **limiting gaps** at a
  fixed spatial mesh. A finite-volume error proportional
  to a power of the full target volume would not give
  (2) when time and space grow together.

In particular
\[
 \begin{split}
     g(\xi,\infty)&=4-\frac{71}{2240}\xi^2+O(\xi^4),\\
     \mathcal M(\xi,\infty)&=\frac1{168}\mathbf1+O(\xi^2).
 \end{split}                                                     \tag{3}
\]
The existence radius can be chosen below \(3/20\).
No assertion that the minimum and curvature statements
hold all the way to that explicit endpoint is made.

## Labels and inputs

**Conjectured** pending independent review. This
uses K6 §§1–4 for the normalized first-band matrix,
the ground transforms in K1 and K3b, the link estimates
in K3a and the ancestry of the drift as in K5 §1.
R100, K2 and R439 at `e5fbbf41` give the rotor
second-order antecedents. K7's thermal estimate is
not needed for this spectral argument. There is no
assertion on removal of the spatial regulator.

## Evidence

### 1. Locality of the normalized energy matrix

Use the **full** Fourier space and the Riesz coordinates
of K6 (9) for the group at normalized energy four.
The free space P consists solely of fundamental faces
for all the stated sides. In the A plane the free
eigenvalue is \(f_\kappa(4)\), where \(f_\kappa(x)=x\)
for the rotor and \(f_\kappa(x)=(1-e^{-\kappa x})/\kappa\)
for Wilson. All other values are zero or at least
\(f_\kappa(6)\). In particular one can center contours
at the current \(f_\kappa(4)\) with a fixed positive
radius for all \(t\ge t_0\), including the limit.
Indeed the separation and the distance to the
logarithm cut have positive infima on this range,
using the continuous limit of \(f_\kappa\) at
\(\kappa=0\) for the Wilson family.

It follows from K6 (8)–(10) that the first-band
energy matrix \(B_L(\xi,t)\) and its Riesz embedding
are analytic and uniformly bounded on a fixed small
complex disk. The norm on the face coefficients is
the sum norm multiplied by four. In particular
\[
       B_L=4\mathbf1+\sum_{n\ge1}\xi^n B_{L,n},\qquad
                   \|B_{L,n}\|_1\le C v^{-n}                   \tag{4}
\]
for constants independent of L and t in the above range.
Translation acts on the anchored characters as ordinary
translation. The all-faces center sign on the even
torus negates M and acts as \(-1\) on P. Ground
coordinates, free projection, Riesz frame and the
functional calculus are covariant. Thus \(B_L\) is
translation invariant, and every odd coefficient in
(4) vanishes. In particular one may divide by \(\xi^2\)
after subtracting four.

We record the precise locality needed here. Each
column of \(B_{L,n}\) is supported at anchored
separations at most \(C_0(n+1)\) from its input face.
The entries, expressed at these displacements, are
independent of L once \(L>C_1(n+1)\). The constants
are absolute. The fact that the initial magnetic
potential has norm growing with volume makes it
important to justify this statement **after**
division by the vacuum.

In the ratio evolution, each insertion at order r
is built from r ancestral elementary faces. The
logarithm merges inputs via a product defect on a
common active link. The time inverse, constant removal
and diagonal electric multipliers do not enlarge the
support. The ancestry of a single log term is thus
connected. A drift insertion must use a link active
in its input, so its ancestors attach there. The
constant input has no outgoing drift. This describes
the full ratio formula, before quotienting constants.
The rotor generator has these insertions directly.
In Wilson time each coefficient of the one-period
map has a finite Duhamel expansion at fixed order
on a finite label input. The drift insertions are
interspersed with diagonal free evolutions. The
scalar factors in \((1-U)/\kappa\) do not change
the support. This argument uses the ratio equation,
where the scalar vacuum energy and the extensive
ground multipliers in the raw formula have canceled.

At each fixed order the resolvent expansion at
zero inserts these same terms between diagonal
multipliers. A product of resolvent integrals and
projections introduces only concatenations of such
paths, since P selects whole face blocks. The
inverse in the Riesz frame has a geometric expansion
about the identity on P and has the same property.
All contributions to an order-n column starting from
one square therefore use a connected union of that
square and at most n further faces, with repetitions
allowed. The total number of links in the union is
at most \(4(n+1)\). The Haar projections, orientations,
fusion rules and electric multipliers on such a lifted
union are identical on sufficiently large even tori.
Indeed the ball of radius \(4(n+1)+2\) about the
anchor embeds once L exceeds twice this radius plus
two. No winding or other identifications occur in
the calculation. The black and white convention can
be fixed at the anchor, with odd translations acting
by whole transposition as in K1. This proves locality
and stabilization. No division by a volume-dependent
number of face placements occurs in these coefficients.

Define \(W(k,\xi,t)\) from the stabilized kernels of
(4), taking the translation Fourier series after
subtracting four and dividing by \(\xi^2\). For
sufficiently small \(|\xi|\) it converges on a fixed
complex strip in k. Indeed the phase cost at order
n is at most \(e^{C_0(n+1)|\Im k|_\infty}\) after
enlarging \(C_0\), which is absorbed in (4).
All fixed numbers of derivatives on a smaller strip
are bounded. At grid momenta, the finite symbol
\((B_L(k)-4)/\xi^2\) differs by \(O(e^{-cL})\)
in matrix norm. The stabilized orders agree, and
the remaining tails are geometric in both symbols
by (4). Matrix norms can here be changed by absolute
factors in dimension three. The finite symbols need
only be evaluated on their grids.

The stabilized coefficients are continuous through
\(t=\infty\). One proof at each fixed order uses
the fixed spatial size in the preceding lifting
argument. In the normalized ratio generator the
link costs \(L_i/\kappa\) tend to \(i(i+2)/3\) for
each of the finitely many labels involved. The first
log coefficient \(e^{-4\kappa\tau}M/8\) tends uniformly
to \(M/8\). In higher coefficients divide each
multilinear generator defect by \(\kappa\) and
multiply the K3b periodic inverse by \(\kappa\).
For the latter on any nonconstant finite label of
limiting normalized cost x the scalar convolution
kernel tends uniformly to \(1/x\) on one period.
The limiting quadratic defect is the rotor defect
divided by \(3/2\). Higher ones tend to zero by
K3a (7), since \(\theta\to0\). The blocks of
the defect depend on the electric multipliers by
finite product formulas. Induction gives the
phase-independent normalized rotor log and drift
coefficients. In \((1-U)/\kappa\) each Duhamel
insertion contains one factor \(\kappa\), so after
division only single insertions persist, with the
sign of the normalized rotor generator. The free
term and the logarithm in the contour calculus also
have their continuous limits. This proves convergence
at fixed order, and (4) gives it for the symbol and
its derivatives on the smaller disk.

### 2. The spectral minimum

All finite-grid eigenvalues at real coupling are real
by the physical correspondence. Translation decomposes
the exact first band into three dimensions per momentum
via the Riesz frame, including the vacuum normalization.
The infinite symbol at real k has real spectrum as
well by taking a sequence of grid momenta approaching k.
For precision, a perturbation of norm d between
two bounded three by three matrices with real spectra
changes the ordered eigenvalues by \(O(d^{1/3})\).
For one proof, their monic characteristic polynomials
differ on a common bounded disk by at most \(C d\).
Surround the first roots by the union of disks of
radius \((2Cd)^{1/3}\), enlarged slightly to avoid
tangencies. The product of distances on the boundary
dominates \(Cd\). The scalar argument principle
preserves the number of zeros in each component
with multiplicity, and each component has diameter
at most six times the radius. Compactness or the
same polynomial argument gives real spectrum for
the limit. This proves (1), reducing c if necessary.
No normality of the Riesz coordinates is asserted.

At \(\xi=0\) use K6 (2),
\[
 W(k,0,t)=\frac{\alpha^2}{\kappa}(a\mathbf 1+bG(k)).
\]
Here \(G\) is shared-link adjacency,
\(\alpha=3/4\) for the rotor or
\((1-e^{-4\kappa})/8\) for Wilson. The coefficient
\[
   b=\frac14\phi(4\kappa)
     -\frac1{16}\{\phi(2\kappa)+3\phi(2\kappa+l)\}
\]
uses \(l=k_2\), and \(\phi(y)=1/y\) or
\(\frac12\coth(y/2)\), respectively. It is strictly
negative. Indeed \(\phi\) is decreasing and strictly
convex on positive arguments and the mean of the four
arguments in braces is \(2\kappa+3l/4\le4\kappa\).
The normalized coefficient \(\alpha^2 b/\kappa\)
stays strictly below zero uniformly by continuity,
compactness and its rotor limit.

In centered face phases the real form of G has
diagonal \(2\cos k_a+2\cos k_b\) for the ab plane
and off-diagonal
\(4\cos(k_b/2)\cos(k_c/2)\) between ab and ac.
This is the incidence symbol of K6 after diagonal
phases. At zero it is the matrix with all entries
four, with simple largest eigenvalue twelve.
At any other momentum the largest eigenvalue is
strictly smaller. Indeed the absolute-value vector
in a unit-vector Rayleigh test gives an upper by
the quadratic form at zero since diagonals are
at most four and off-diagonal magnitudes at most
four. Equality requires constant positive magnitudes
and every diagonal equal to four, forcing zero
momentum modulo \(2\pi\).

All first derivatives of the centered matrix vanish
at zero. Testing the quadratic term on the normalized
constant vector gives
\[
        \lambda_{\max}(G(k))
              =12-\tfrac43 |k|^2+O(|k|^4).
\]
In the sum of all matrix entries the diagonal and
off-diagonal quadratic losses each equal \(2|k|^2\).
Divide by three. This proves a uniform positive
Hessian for the lowest branch of W at zero coupling.
In particular at \(t=\infty\), \(W(k,0,\infty)=
(3/8)(-11\mathbf1/840-G(k)/168)\), giving (3).

On a fixed small ball about zero the lowest branch
is simple, uniformly separated from the other two.
It stays simple with a positive definite Hessian
on a smaller ball for sufficiently small \(|\xi|\)
by the analytic symbol bounds and the contour for
a simple matrix eigenvalue. Spatial inversion carries
k to \(-k\), with the usual change of anchor and
orientation on the characters. The finite characteristic
polynomials are invariant under this correspondence,
hence so are the limiting ones. The simple lower
branch has zero derivative at zero. Outside the ball
compactness and the strict free minimum give a uniform
positive separation, which persists by continuity.
Thus the splitting above the minimum is bounded below
by \(c_2 |k|^2\) for the lower branch on the Brillouin
cube, and by a positive constant for the other two.

On the finite momentum grid the first nonzero squared
distance to zero is \((2\pi/L)^2\). This dominates
the exponential error in (1) for large L. For the
finitely many smaller sides the same strict ordering
follows at small enough coupling by the finite
second coefficient and the common bound (4).
At zero momentum the constant orientation line is
fixed by cubic symmetry, and the other two modes
are separated from it by the leading split. This
identifies the simple eigenvalue and its symmetry.
Above the whole first group the uniform free
separation persists by the K4b comparison. This
proves the minimum assertions.

### 3. A finite-volume time comparison for all electric labels

To get (2) the fixed-order continuity of §1 is
insufficient by itself. We first compare the physical
operators on a finite graph. Write \(X=K_{\rm rot}/(3/2)\)
with edge values \(x_i=i(i+2)/3\). For the free
Wilson step D and \(\kappa_H=3/(2t)\),
\[
 \frac{\kappa_H}{\kappa}\frac{X}{1+\kappa_H X}
                 \ \le\ A_t^0:=\frac{1-D}{\kappa}
                 \ \le\ X.                                    \tag{5}
\]
The upper follows from K3a (2) integrated against
the radial measures, giving \(L_i\le\kappa x_i\),
and \(1-e^{-y}\le y\). Alternatively average the
same character inequality against the one-link
Wilson probability to obtain
\(1-I_{i+1}/I_1\le x_i(1-e^{-\kappa})\)
and apply \(1-\prod a_i\le\sum(1-a_i)\).

For the lower on a single link use
\(I_{j-1}-I_{j+1}=2j I_j/t\). The Bessel values
decrease in the positive integer label by K3a.
When i is even telescope from \(I_1\) down to
\(I_{i+1}\), replacing each \(I_j\) on the right
by \(I_{i+1}\). This gives
\[
              I_1/I_{i+1}-1\ge i(i+2)/(2t).
\]
For odd i telescope first from \(I_2\) to \(I_{i+1}\),
giving \((i(i+2)-3)/(2t)\) there. Also
\(I_1-I_2=(e^\kappa-1)I_2\ge 3I_2/(2t)\)
by the K3a lower increment. Adding recovers the
same inequality. Products of the link estimates
give \(D^{-1}\ge1+\kappa_H X\) as a diagonal
inequality, proving (5).

We use \(\kappa=\kappa_H+O(t^{-2})\) from K3b.
For \(\nu\ge1\) the free inverses therefore satisfy,
uniformly in \(\nu,N\) and all spins,
\[
             \|(A_t^0+\nu)^{-1}-(X+\nu)^{-1}\|
                         \le C\kappa .                          \tag{6}
\]
Indeed, writing \(\rho=\kappa_H/\kappa\) and x
for a total eigenvalue of X, the upper on the
nonnegative difference of the inverses is
\[
 \frac{(1-\rho)x+\kappa_H x^2}
      {(\nu(1+\kappa_H x)+\rho x)(\nu+x)} .
\]
Use \(\rho=1+O(\kappa)\) bounded away from zero
and the lower bound on \(\nu\). This proof needs
no large-label asymptotic of the Bessel ratio.

Let
\[
    h=e^{sM/2},\qquad A_t=(1-hDh)/\kappa,\qquad
    A_\infty=X-\xi M/2.
\]
The last expression is the rotor divided by \(3/2\).
Use the Hilbert operator norm throughout this section.
Take \(\nu=C_0N\) with \(C_0\) a large fixed constant,
and take \(\kappa N\) sufficiently small depending
on \(C_0\) and a fixed bound on \(|\xi|\). Then
\[
 \begin{split}
   A_t+\nu &= h(A_t^0+\nu+V_t)h,\qquad
   V_t=(1+\nu\kappa)(h^{-2}-1)/\kappa,\\
   \|V_t+\xi M/2\|&\le C\kappa N^2,\qquad
   \|h^{-1}-1\|\le C\kappa N .
 \end{split}
\]
Indeed \(s/\kappa=\xi/2+O(\kappa|\xi|)\) and
\(\|M\|_\infty\le N\). The estimates follow from
the exponential series. Choose \(C_0\) first so
that both potentials have norm at most \(\nu/2\)
once \(\kappa N\) is small. For example the rotor
bound is \(|\xi|N/2\) and the difference divided
by N goes to zero with \(\kappa N\) at fixed \(C_0\).

For free inverses \(R_t,R_\infty\) as in (6),
the new inverses before the h factors are
\((1+R_t V_t)^{-1}R_t\) and the corresponding
rotor expression. Their difference is bounded by
\(4\|R_t-R_\infty\|+4\|V_t+\xi M/2\|/\nu^2\),
by factoring the two geometric inverses on the
outside of the difference. The outer multipliers
\(h^{-1}\) cost \(O(\kappa N/\nu)\) more. Thus
\[
             \|(A_t+\nu)^{-1}-(A_\infty+\nu)^{-1}\|
                              \le C\kappa .                     \tag{7}
\]
The two lowest rotor levels are bounded in absolute
value by \(4+|\xi|N/2\) by the vacuum and square
test. The two largest values of its positive shifted
inverse are consequently at least \(c/N\).
For small enough \(\kappa N\), (7) puts the two
largest values of the other inverse above \(c/(2N)\).
They lie above its essential point
\(1/(\nu+1/\kappa)\), since the Wilson transfer is
compact. Min–max and inversion now give an
\(O(\kappa N^2)\) comparison of the first two
eigenvalues of \(A_t,A_\infty\). On these levels
\(|y|=O(N)\), so
\[
           -\kappa^{-1}\log(1-\kappa y)
                       = y+O(\kappa N^2).
\]
Subtracting the first levels from the second proves
\[
 \left|\frac{\Delta_1(L,\xi,t)}{\kappa}
    -\frac{\Delta_1(L,\xi,\infty)}{3/2}\right|
                       \le C\kappa N^2.                         \tag{8}
\]
The estimate is an auxiliary comparison in the regime
\(\kappa N\) small. It can be useless at the actual
large volume of a thermal experiment.

### 4. Choosing an auxiliary volume

For each sufficiently large t use (8) on an even
side of order \(A\log t\), with A fixed large enough
to make the two errors in the limiting minima from
(1) at most \(O(t^{-1})\). At this volume
\(N=O((1+\log t)^3)\) and \(\kappa N\to0\).
Equation (8) now proves (2). The order of this
argument matters. It uses convergence of the
spectral minimum with volume in the two problems,
uniformly in t, and compares the two models on an
intermediate graph. The volume factor from the
resolvent error is never evaluated at the target
spatial side.

## Context and limits

The local second coefficient and its earlier
fixed-volume sources are discussed in K6, including
the 2D calculation by Dahmen and the unrefereed
3D rStation manuscript by Claude operated by
J. Ospina. The fixed-mesh first-band estimates of
R439 and K2 do not by themselves compare the
first two momenta when \(L^{-2}\) is smaller than
a uniform remainder. The local analytic symbol
here provides derivative control for that step.

There is no claim here that \(\xi\) can be kept in
the stated disk at isotropic weak coupling. The
normalized rotor gap stays close to four in this
calculation. The spatial correlation and mass scales
on a spatial continuum trajectory require additional
input. In particular direct estimates of a continuum
mass scale from (2) would be unwarranted.
