# YM-R428c K4d. Finite SU(2) link registers for the rotor spectrum and heat trace

## Result

Consider the pure gauge SU(2) rotor on a **fixed spatial
mesh** with periodic cubic side \(L\ge3\). Use K1's
dimensionless Hamiltonian, here denoted by H,
\[
 H=K-uM,\quad K=-\tfrac12\sum_e\Delta_{S^3,e},
 \quad M=\sum_P X(U_P),\qquad X=\chi_1/2,\quad u\ge0 .
\]
Thus H here is \(BH_{\rm physical}\) in K1. In this note B
will instead denote the **inverse temperature in dimensionless
units**. There are \(N=3L^3\) links and as many plaquettes.
Use probability Haar measure, impose every vertex gauge
constraint and include all eight electric center sectors.

Keep twice-spins \(0,\ldots,J\) on every link and compress
the Hamiltonian orthogonally, retaining every allowed
intertwiner. At \(u=1/4,\ L=6,\ J=5\) the proposed bounds are

* absolute upward displacement below \(5.066\,10^{-7}\)
  for **each ordered level** in the original window up to
  8 above the true vacuum, with multiplicities,
* vacuum upward displacement below \(4.317\,10^{-11}\),
* relative loss below \(4.788\,10^{-8}\) for the **whole**
  heat trace at \(B=4\).

The original first excitation lies in this window by §6
below. Consequently the dimensionless gap of the compressed
Hamiltonian differs from the original by less than
\(5.066\,10^{-7}\), without a prior lower gap assumption.
This is a comparison, not a determination of either spectrum.
There are 91 states **per link before gauge projection**.
That number does not include the cost of contracting an
entire three-dimensional slice.

The bounds in §§1–5 hold at arbitrary coupling. They are
local in the number of links until the final union bound.
No isolation assumption is needed at the upper edge of a
spectral window. Their quality depends substantially on
coupling and time. At \(u=1,\ L=12\) the same 91-state
test does not even certify injectivity on the window to 6.

## Labels

**Reproduced** for directed arithmetic and an independent
second reduction. **Conjectured** for the proofs under the
program's review standard. Only the additional count at the
end of §6 uses K1. **Inconclusive** for spatial continuum
Yang–Mills and for feasibility of the resulting contraction.

## Evidence

### 1. Shells, sectors and predecessors

Write \(P_{e,i}\) for exact twice-spin i and
\(Q_{e,i}=\sum_{j\ge i}P_{e,j}\). These projectors commute
with each other, all local gauge actions, every center seam
and the electric operator, with
\(k_i=i(i+2)/2,\ d_i=i+1\). Suppress the marked link e
when clear. The uncut H has compact resolvent and a smooth,
strictly positive simple ground state \(\psi\), even on
the full product space. This follows from the strictly
positive free heat kernel on the connected compact product
and the bounded real potential, by Feynman–Kac and
positivity improvement. Its invariances put the ground state
in the physical neutral sector. Write \(E_0=\inf H\),
\(F_E={\bf1}_{[E_0,E_0+E]}(H)\) on physical space and
\(Z_B=\operatorname{Tr}_{\rm phys}e^{-BH}\).

Two different one-link amplitude bounds are needed. In W
we require \(\|Q_{e,i} F_E\|\le Y_i\). In T we require
\[
  \operatorname{Tr}_{\rm phys}(Q_{e,i} e^{-BH})/Z_B
       \le Y_i^2 .
\]
Use \(Y_0=1\). Each Y is uniform over e. In particular
the T estimate is relative to the complete trace, **not**
a small individual sector trace.

With other links fixed, a plaquette using e once is a
coordinate of a unit quaternion, up to a rotation. Its
multiplication operator connects shell \(i-1\) only to
\(i\) and \(i-2\). The norm for the upward step to i is
at most \(1/2\). To check the factor, parameterize the
sphere by \((x,\sqrt{1-x^2}\,\omega)\), with \(\omega\)
on the two-sphere. At transverse harmonic degree l,
a shell of degree n has radial part
\((1-x^2)^{l/2} C_{n-l}^{l+1}(x)\). This is obtained by
separating the spherical Laplacian or by orthogonalizing
polynomials against the measure
\((1-x^2)^{l+1/2}dx\). The normalized coefficient of x
between degrees \(i-1\) and i is
\[
  \frac12\sqrt{\frac{(i-l)(i+l+1)}{i(i+1)}}\le \frac12 .
\]
Use the [Gegenbauer recurrence](https://dlmf.nist.gov/18.9)
and [orthogonality constants](https://dlmf.nist.gov/18.3).
The same bound scaled by the length of the coefficient
vector holds for any real linear functional of the
quaternion, including a field depending on other links.
Integration over those other links preserves the norm bound.
Thus the four incident plaquettes together have off-diagonal
norm at most \(2u\) across any one shell boundary.

The window recursion and the use of adjacent amplitudes
for Ritz energies adapt the compact U(1) arguments of
[Liang and Qian](https://arxiv.org/abs/2611.14188). See
also [Fang and Tong](https://arxiv.org/abs/2611.26720) on
semiclassical digitization and [Tong et al.](https://arxiv.org/abs/2110.06942)
on local quantum-number truncation and isolated eigenstates.
No positivity of spin-network coefficients, matching
asymptotic lower bound or non-Abelian extension of the
U(1) return-flow identity is presumed here.

### 2. Window recursion with an SU(2) return constraint

Delete a set of links with their kinetics and **all**
incident plaquettes. The Hamiltonian on the remaining
product has infimum at least \(E_0\). Extend any trial vector
by the normalized constant on the deleted links. Every
removed potential term has zero Haar mean in at least one
such link. This comparison uses the ground energy on the
full product, which agrees with the physical one.

Deleting e alone costs four potentials in a lower form
bound. Alternatively delete both endpoint stars. They
contain eleven distinct links. Twelve faces meet each
endpoint and precisely four meet both, so at most twenty
terms have been removed. At each endpoint of a spin j/2
link the other five twice-spins must sum to at least j
by SU(2) fusion to an invariant. Their kinetic cost is
at least \(j^2/10+j\) by Cauchy–Schwarz. The two sets of
five are disjoint. These counts require \(L\ge3\).
Consequently the Dirichlet compression to \(Q_i\), with
its natural kinetic domain, obeys
\[
 H_{Q_i}\ge E_0+E+g_i,\qquad
 g_i=\max(k_i-4u,\ k_i+i^2/5+2i-20u)-E.                \tag{1}
\]
For \(g_i>0\), put \(X_i=Q_i F_E\) as a map from the
window into the discarded space. It satisfies
\[
 H_{Q_i}X_i-X_i H|_{F_E}=-Q_i H P_{i-1}F_E .
\]
The right side has norm at most \(2u\,Y_{i-1}\).
Multiplying it on the left by \(e^{-rH_{Q_i}}\), on the
right by \(e^{rH|_{F_E}}\) and integrating over \(r\ge0\)
inverts this equation with norm at most \(1/g_i\).
The window is finite dimensional and its vectors are
in the kinetic domain, which every shell projector
preserves. Therefore
\[
                   \|Q_iF_E\|\le
                  \min(1,2uY_{i-1}/g_i) .             \tag{2}
\]
Here and below a valid upper bound can be chosen as the
right side, and can be decreased using any independent
upper bound. When \(g_i\le0\) omit this recursion.
The basic comparator omits the two-star option.

### 3. Thermal recursion without counting all the states in a window

For T suppose first \(B\ge1\). Let \(H_{\rm rest}\) be
the operator after deleting just e and use the original
vertices for its physical projection. Filling e with the
constant embeds the resting physical space isometrically.
Scalar Jensen on each resting eigenvector then gives
\(Z_B\ge Z_{\rm rest,phys}\). In the other direction, on
shell j the free marked-link trace times the resting
trace with the common gauge constraint is at most
\[
 d_j^2 e^{-B k_j} Z_{\rm rest,phys}.
\]
Indeed insert one vertex Haar average into the tensor
product trace. The link contributes the product of the
two endpoint characters times \(e^{-B k_j}\). The twisted
resting trace is the integral of a positive heat kernel
evaluated at a configuration and its gauge transform.
It is nonnegative pointwise in the gauges. Bound the
characters by \(d_j\) before performing their integral.

Dropping the four magnetic terms on e with a \(4u\)
penalty and using min–max on \(Q_i\) gives
\[
 \operatorname{Tr}e^{-B H_{Q_i}}\le Z_B e^{-B D_i},
 \qquad D_i=k_i-4u-(i+1)/B,\quad i\ge1 .               \tag{3}
\]
To verify the entropy allowance, put
\(x=\exp[-B(i+3/2)]\le e^{-5/2}<1/12\).
Then
\[
 \sum_{j\ge i}d_j^2 e^{-B(k_j-k_i)}
 \le d_i^2\frac{1+x}{(1-x)^3}
 \le \tfrac32 d_i^2\le e^{i+1}.
\]
The last step follows from the maximum of \(y^2e^{-y}\)
at 2. All these trace comparisons use spectra of compressions.

Define \(f_i(r)=\|Q_i e^{-rH}\|_{B/r}/Z_B^{r/B}\)
for \(0<r\le B/2\), with Schatten norms on the physical
space. The trivial bound is one, also at zero using the
operator norm. At \(r=B/2\), \(f_i(r)^2\) is exactly the
thermal probability in question. Variation of constants
on the high space gives
\[
 Q_i e^{-rH}=e^{-rH_{Q_i}}Q_i
 -\int_0^r e^{-vH_{Q_i}}Q_i H P_{i-1} e^{-(r-v)H}\,dv .
\]
The off-diagonal operator is bounded, so this is the
ordinary bounded-perturbation formula with the two
diagonal compressions. Use Hölder with indices \(B/v\)
and \(B/(r-v)\), (3), and \(P_{i-1}\le Q_{i-1}\).
The normalization powers add exactly. This proves
\[
 f_i(r)\le e^{-rD_i}
       +2u\int_0^r e^{-vD_i} f_{i-1}(r-v)\,dv .        \tag{4}
\]
In particular there is no ratio of partition functions
at two different temperatures.

Let n be the last nonpositive \(D_i\), or zero if none.
For this paragraph alone set \(g_n=0,\ g_j=D_j\) for
\(j>n\). These numbers increase strictly. Start at
\(f_n\le1\). Convolution of \(e^{-r g_j}\) with
\(e^{-r g_i}\) for \(j<i\) is at most
\(e^{-r g_j}/(g_i-g_j)\). Induction in (4) yields
\[
 f_i(B/2)\le \sum_{j=n}^i e^{-B g_j/2}
             \prod_{\ell=j+1}^i\frac{2u}{g_\ell-g_j}.
                                                               \tag{5}
\]
Take the minimum with one. At large u the starting
index is costly, which motivates the next estimate.

### 4. One-link complex translation for both tests

This is an imaginary rotation estimate in the spirit of
[McBryan and Spencer](https://haltasaki.github.io/OL/ATSP/pdf/ATSP_2DXY_4.pdf).
Here the translation acts on a single SU(2) link during
a time interval. Let D generate its unit-speed left
circle action, with the convention \(D=-i\partial_\theta\)
on that circle. The eigenvalues within shell j are
\(j,j-2,\ldots,-j\), each repeated \(d_j\) times. For any
physical vector the reduced density on the link commutes
with separate left and right translations, by applying
independent gauges at its endpoints and tracing out
the other links. This holds also for a physical mixture.
Consequently its moment of \(e^{2aD}\) is the average,
weighted by its spin probabilities, of
\[
 \Phi_j(2a)=\frac{\sinh(2a d_j)}{d_j\sinh(2a)} .
\]
At \(a>0\) this increases with j since \(\sinh x/x\)
increases on positive arguments. The uniform average
of \(e^{-4ak}\) over integers \(0\le k\le i\) is at
least its average over the real interval \([0,i]\) by
convexity (use the trapezoid rule and endpoint average).
Using \(1-e^{-v}\ge v/(1+v)\) gives
\(\Phi_i(2a)\ge e^{2ia}/(1+4ia)\).

For \(b>0\) choose a continuous piecewise smooth real
h on \([0,b]\) from zero to a. Put
\[
 {\cal I}(h)=\int_0^b\left(\tfrac12\dot h^2
                     +4u(\cosh h-1)\right)ds .
\]
On the full product the translated heat kernel satisfies
the domination
\[
       |e^{aD} e^{-bH}|\ \preceq\
                    e^{{\cal I}(h)}e^{-bH}.                    \tag{6}
\]
Here domination means absolute value of the output is
bounded by applying the positive right kernel to the
absolute value of the input. It is not an operator order.

For details, use a time partition and a product of free
heat steps with multiplication by \(e^{\Delta s\,uM}\).
Carry the weight \(e^{hD}\) at the successive time faces.
The free step commutes with D and becomes
\(e^{-\Delta s(K-vD)}\), \(v=\Delta h/\Delta s\).
The translating Killing field has unit length and zero
divergence. Completing the magnetic square gives a
connection Laplacian divided by two minus \(v^2/2\).
The [diamagnetic heat bound of Hess, Schrader and Uhlenbrock](https://doi.org/10.4310/jdg/1214435380)
therefore costs \(e^{\Delta s\,v^2/2}\) relative to the
free kernel. On the multiplication step the conjugated
function is evaluated at a left translate by
\(\operatorname{diag}(e^{\pm h},e^{\mp h})\), up to
the choice of sign. In every affected real trace the
real part becomes \(\cosh(h)X\), by the quaternion
matrix form and cyclicity. Thus the extra cost is at
most \(e^{4u\Delta s(\cosh h-1)}\).

One can justify these operations first on finite Fourier
input. Free heat smoothing and the entire translated
multiplier preserve analyticity in the circle variable
on every compact complex strip. The finite-product
identities follow by continuation from unitary translations.
Alternatively take a dense set of analytic vectors and
use closedness of \(e^{aD}\) with the finite-product
bound. As the partition is refined the positive unweighted
products converge strongly by the bounded-potential
product formula. For each input the weighted outputs
are bounded in \(L^2\). Every weak subsequential limit
belongs to the graph of the closed weight over the
unweighted limit, by weak closedness of that graph.
Absolute domination passes to this weak limit by testing
against arbitrary \(L^2\) functions and taking their
moduli on the positive side. This proves (6) without
assuming an exponential moment beforehand.

For W apply (6) to \(e^{bH}f\) for a unit window vector
f. The norm bound on the unweighted full heat operator
is \(e^{-bE_0}\), giving the moment bound
\(\exp(2{\cal I}+2bE)\). For T use \(b=B/2\) and put
the physical gauge average on the **right** of both
kernels of (6). It is positivity preserving. The
squared Hilbert–Schmidt norm on the right is
\(e^{2{\cal I}}Z_B\), since the gauge average commutes
with H and is an orthogonal projection. The same upper
bound holds on the left. For example, take matrix
entries between normalized indicators of cells of
refining finite partitions. Domination bounds their
absolute values by the corresponding positive entries,
and the sums of their squares increase to the squared
Hilbert–Schmidt norms. The resulting left norm squared
is the unnormalized thermal moment, including all
center sectors. This avoids any positivity requirement
on the kernel of a spin cutoff.

For a simple trial h put \(c=a/b,\ w(h)=4\sqrt u\sinh(h/2)\).
Move with \(\dot h=c+w(h)\), padding the unused time at
zero. The moving time is at most b. In the variable h,
the integrand of \(2{\cal I}\) is
\(c+w+w^2/(c+w)\le c+2w\). A linear profile gives an
additional option. Thus the following exponents suffice
for the respective moments.
\[
 \begin{split}
 P_W(a)&=2a\sqrt{2E}+16\sqrt u\,(\cosh(a/2)-1),\\
 P_T(a)&=2a^2/B+
   \min\{16\sqrt u\,(\cosh(a/2)-1),\
                4Bu(\sinh(a)/a-1)\}.
 \end{split}                                                   \tag{7}
\]
The W expression minimizes \(a^2/b+2bE\), taking
\(b\to\infty\) at \(E=0\). At \(a=0\) take zero cost.
For either test we may now use
\[
        Y_i=\min(1,\sqrt{1+4ia}\ e^{P(a)/2-ia}) .              \tag{8}
\]
The notation \(ia\) in (8) means the **integer label i
times the real tilt a**. A slightly better squared bound
is \((e^{P(a)}-1)/(\Phi_i(2a)-1)\) at positive tilt.
The registered computation uses (8).

For fixed \(u>0\) and fixed E or B, setting
\(a=2\log i\) for large i gives amplitude bounded by
\(\exp[-2i\log i+O(i)]\). At large u instead take
\(a=c u^{-1/4}\) with \(c>0\) fixed. At fixed E or B
the exponent cost stays bounded, so \(i=C u^{1/4}\)
suffices for a fixed one-link probability target with C
large enough. The energy and trace errors in §5 also
contain u and the volume. The same order for those
errors at fixed absolute tolerance does not follow just
from this one-link statement. The comparison includes
no claim that a smaller cutoff is impossible.

### 5. From one link to ordered energies and thermal sums

Fix \(i=J+1\), \(P=\prod_e(1-Q_{e,i})\), \(Q=1-P\).
Let \(H_J=PHP\) on the retained physical subspace and
\(v=NY_i^2\). Union gives \(\|QF_E\|^2\le v\) in W
and \(\operatorname{Tr}(Qe^{-BH})/Z_B\le v\) in T.
For the cross term write Q as the disjoint sum
\[
            Q=\sum_e Q_{e,i}\prod_{e'<e}(1-Q_{e',i}) .
\]
A term coupled across this split to P can only change
the first offending link from i to \(i-1\). All other
labels on the right satisfy a partial set of orthogonal
constraints, which can only decrease the vector norm.
By §1 this yields for every vector x in the kinetic domain
\[
 |\langle Px,H Qx\rangle|
     \le 2u\sum_e\|Q_{e,i-1}x\|\ \|Q_{e,i}x\| .             \tag{9}
\]

For W, assume \(v<1\). Take any unit vector x in the
span of the first \(j+1\) levels, starting at zero, with
\(E_j-E_0\le E\). Projection by P is injective on the
span. In
\[
 \langle Px,(H-E_j)Px\rangle
 =\langle x,(H-E_j)x\rangle
  -\langle Qx,Q(H-E_j)x\rangle-\langle Px,HQx\rangle
\]
the first term is nonpositive. The second has modulus
at most \(vE\), since \((H-E_j)x\) remains in the window
and has norm at most E. For the last term apply (9).
Divide by \(\|Px\|^2\ge1-v\) and use min–max. The
same proof works for a sector list if the window is
measured from the **full** ground energy. In either case
\[
      0\le E_j(H_J)-E_j(H)
        \le \frac{Ev+2uN Y_{i-1}Y_i}{1-v}.                    \tag{10}
\]
Differences of two such upward errors lie between minus
the first error bound and plus the second. One need not
sum them to compare gaps.

For T let x run over a full physical eigenbasis of H
with energies \(\lambda\). On the compressed space apply
the scalar exponential tangent at \(\lambda\) to the
spectral measure of Px. This gives
\[
 \langle Px,e^{-BH_J}Px\rangle
 \ge e^{-B\lambda}
       \big(\|Px\|^2+B\operatorname{Re}\langle Px,HQx\rangle\big).
\]
On summing, the left side is the compressed trace. Apply
(9) and Cauchy–Schwarz in the Gibbs weights on the right.
The other sign follows from ordered eigenvalue comparison.
We obtain
\[
 0\le 1-\frac{\operatorname{Tr}e^{-BH_J}}{Z_B}
       \le v+2uBNY_{i-1}Y_i.                                  \tag{11}
\]
Each individual sector loses nonnegative absolute trace.
Thus the full relative loss bounds their total variation
distance after normalization. It need not bound the
relative error of a rare sector. If (11) yields
\(\epsilon_B,\epsilon_{2B}<1\), the full cost
\(2\log Z_B-\log Z_{2B}\) lies between the corresponding
compressed cost plus \(\log(1-\epsilon_{2B})\) and that
cost minus \(2\log(1-\epsilon_B)\).

### 6. A window containing the first excitation

Here specialize to \(u=1/4\). Use the vacuum expectations
\(m=\langle\chi_1(U_P)\rangle\),
\(b_2=\langle\chi_2(U_P)\rangle\) and
\(q=\langle Q_{e,1}\rangle\). Translations and cubic
symmetry make these independent of the choices. The
constant trial vector has energy zero. Since \(k_1=3/2\)
and the numbers of links and squares agree,
\[
   q\le um/3,\qquad
   |m|\le 2\sum_j\|P_{e,j}\psi\|\ \|P_{e,j+1}\psi\|
            \le 2\sqrt q .
\]
The middle inequality uses the coordinate bound in §1
for a link of the square. Hence \(m\le1/3,\ q\le1/36\).

We need \(b_2\ge0\). In a finite thermal trace use the
product formula for the heat kernel with time increment
\(\delta=B/n\) and spatial weights \(e^{\delta u X}\).
Insert the gauge projection at every time step. In the
Haar integral this gives independent temporal gauge links.
The temporal faces carry the group heat kernel and spatial
faces the exponential. Mark one spatial square by
multiplying its weight by \(\chi_2\). Choose a spatial
axis in this square as the transfer direction. All
unmarked face weights are pointwise positive with
nonnegative character coefficients. For the heat kernel
these are \(d_j e^{-\delta k_j}\), and for the exponential
this follows by expanding the exponential in powers of
\(\chi_1\) and fusing. The marked crossing weight also
has nonnegative coefficients, by multiplication with
\(\chi_2\). Thus the marked transfer step, after splitting
the positive within-slice weights symmetrically and
averaging the vertex gauges, is positive semidefinite.
The remaining identical steps have a positive power.
The trace of their product with the marked step is
nonnegative. Only the crossing coefficients need this
sign at the mark. No positivity of \(\chi_2\) as a
function was assumed.

For clarity, the finite-temperature product integrals
converge at fixed spatial size by conditioning free
Brownian paths on the closing gauge transform. The
bounded continuous potential has convergent Riemann
sums on these paths. The integrand is bounded by
\(3e^{BuN}\) times the free measure, whose total mass
is finite at \(B>0\). Repeated gauge insertions collapse
to one by invariance, so the Brownian argument applies
before any axis permutation. Taking the product limit
and then \(B\to\infty\) proves the sign in the unique
vacuum.

For each plaquette use
\(f_P=(\chi_1(U_P)-m)\psi\). Its squared norm is
\(1+b_2-m^2\) by fusion. The ground-state transform
or integration by parts gives
\[
 \langle f_P,(H-E_0)f_P\rangle
 =\tfrac12\sum_{e\in P}\langle|\nabla_e\chi_1(U_P)|^2\rangle
 =6-2b_2 .
\]
Indeed each summand before the half is
\(4-\chi_1^2\) for a coordinate on the unit sphere.
These neutral vectors are orthogonal to the vacuum.
The variational upper bound on the **full** gap is
therefore \(6/(1-1/9)=27/4<8\), independently of K1.

Here is an additional state count conditional on K1
at commit `4b15012d`, for even \(L\ge4\). At this coupling
the K1 lower gap is \(g=\sqrt{101/8}\).
Let \(V:\mathbb C^N\to{\cal H}_{\rm phys}\) have
columns \(f_P\) and put \(D=V^*(H-E_0)V\). Distinct
plaquettes share at most one link. By the same gradient
identity a nonzero off-diagonal entry is the expectation
of half a shared-link gradient product. This is linear
in an exclusive link of one square and has supremum
norm at most two. The shell calculation above therefore
bounds its expectation in modulus by \(2\sqrt q\le1/3\).
There are twelve neighbors per square. Thus
\(\|D\|\le6+12/3=10\), implying \(\|V\|^2\le10/g\).
If R projects onto the **neutral** excitations in
\((0,8]\), then
\[
 (8-g)\operatorname{Tr}(V^* R V)
 \ \ge\ 8\operatorname{Tr}(V^*V)-\operatorname{Tr}D
 \ \ge\ (8\cdot8/9-6)N .
\]
All f are neutral. The first inequality compares energies
on R and its orthogonal complement within the neutral
excited space. Since \(\operatorname{Tr}(V^*RV)\le
10\operatorname{rank}(R)/g\), we conclude
\[
        \operatorname{rank}(R)\ \ge\
                   \frac{Ng}{9(8-g)} .                          \tag{12}
\]
Using \(g>3553/1000\) gives at least 58 such states at
\(L=6\) and 461 at \(L=12\). This count concerns the
original rotor. A state near the window edge could
cross that edge after compression.

### 7. Directed comparisons

The design is at `4a862d04` and both readers at `d94ba456`,
before execution. The second reader is by Claude Sonnet
using a scalar specification without outcomes. I omitted
the first paragraph giving \(k_i,N\) when passing that
specification. The reader flagged two assumptions. Before
either calculation I supplied the two values from the
registration as recorded in `reader.md`.

The producer uses integer enclosures for positive exp
through degree 80 at argument divided by 128, followed
by seven directed squarings. At argument at most 100
before division, the subsequent positive tail at the
scaled argument is below the last kept term by the
successive ratio test. Reciprocation bounds the negative
exponentials. Integer square roots give enclosures for
the remaining elementary operations. Both endpoints must
give the same registered rounded value. Each final decision
uses a rational comparison. The independent implementation
uses 160 decimal digits for elementary evaluations and
updates the terms of (5) incrementally. The directed
reader recomputes each product from its starting level.

All 42,112 one-link rows, 2,520 cutoff decisions and
2,800 additional error records matched. All five mutations
were detected. The first passing J for error \(10^{-6}\)
at \(L=12\) is shown below. For W the error is absolute
in the dimensionless energy, for T it is relative in
the trace. Each triple gives the rotation, the basic
recursion and the combined test, in that order. For
T the recursion alone was disabled above \(u=4\).
A dash means no registered pass, including a disabled
test.

| u | W, E=0 | W, E=6 | W, E=8 | T, B=4 |
|---:|---:|---:|---:|---:|
| 1/256 | 3,2,1 | 6,4,2 | 7,4,3 | 4,3,3 |
| 1/16 | 4,3,3 | 8,5,4 | 9,6,4 | 5,4,4 |
| 1/4 | 6,5,5 | 10,7,5 | 10,7,6 | 7,5,5 |
| .39 | 7,6,5 | 10,7,6 | 11,7,7 | 8,6,6 |
| 1 | 8,8,8 | 12,9,9 | 12,9,9 | 9,8,8 |
| 4 | 11,13,11 | 15,14,14 | 16,14,14 | 12,14,12 |
| 16 | 16,23,16 | 20,23,20 | 20,23,20 | 17,–,17 |
| 256 | 33,74,33 | 37,74,37 | 37,74,37 | 34,–,34 |
| 65536 | 142,961,142 | 145,961,145 | 146,961,146 | 144,–,144 |
| \(10^8\) | 967,–,967 | 970,–,970 | 971,–,971 | 981,–,981 |

The registered predictions held. At \(u=1/4,L=6,E=6\)
the combined test first passed at 5 and 7 for errors
\(10^{-6}\) and \(10^{-12}\). At \(u=1/16,L=12,E=0\)
the \(1/360\) test passed at 2. At \(u=1,L=12,E=6,J=5\)
the bound v exceeded one. The combined thermal test improved
on the rotation in 126 cases and on (5) in 39 cases at
\(u\le4\). These are different cases, since (5) and (8)
can dominate on different inputs. At \(u\le1\) the combined
window test improved on the basic recursion in 186 cases.
The two largest window tests at \(E=8,L=12,10^{-6}\)
gave 146 and 971. A failed sufficient bound does not
establish that a chosen register is inaccurate.

For direct comparison at \(u=1/4,J=5\), the combined
errors below have been rounded **up** a second time.

| L | W, E=0 | W, E=6 | W, E=8 | T, B=4 |
|---:|---:|---:|---:|---:|
| 6 | \(4.317\,10^{-11}\) | \(7.331\,10^{-8}\) | \(5.066\,10^{-7}\) | \(4.788\,10^{-8}\) |
| 12 | \(3.454\,10^{-10}\) | \(5.865\,10^{-7}\) | \(4.053\,10^{-6}\) | \(3.830\,10^{-7}\) |

### Reproduction

From `ledger/evidence/YM-R428c/cutoffs` use a separate existing absolute directory
OUT. Keep Python assertions enabled.

```sh
python3 -I -B cutoffs.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B cutoffs.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

Sol independently considered the one-link generator,
the two-star and shell steps, the window and heat
compression inequalities and the plaquette argument.
The thermal recursion (3)–(5) uses a different summation
from its suggested Jacobi bound. The final strengthening
in (12) retains the lower energy g even on R. These
details and the complete proof still require independent
source review. The coverage argument in §6 is analytic
follow-up to the registered comparisons and was not a
prediction of the arithmetic run. Arithmetic agreement
does not validate the analytic hypotheses.

The upper errors control the spin regulator. No additional
tensor approximation, a posteriori contraction error or
spatial continuum estimate is included. The rotor is the
continuous-time Hamiltonian at a fixed spatial mesh. The
coupling u is not the isotropic four-dimensional Wilson
beta.
