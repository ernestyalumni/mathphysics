# YM-N34t. Full open-cube plaquette-span contraction and low-temperature limit

## Result

The scalar disk conditional-variance calculation of
N34b and N34s on the ordinary open 3D SU(2) unit
cube extends to the complete six-plaquette span.
At any finite real \(\beta\), the generalized
Rayleigh problem on this span reduces exactly
to two symmetric 2 by 2 matrix pencils, one on
the lower/upper constant modes and one on their
sum-zero modes (the latter has multiplicity two).
It reuses the existing scalar disk integrals
\(D_2,D_3\) and the total global face-sum variance;
one extra global character derivative series
suffices, without additional conditional disk
integrals.

At low temperature the minimum variational quotient
has the strict limit
\[
               \frac{99-\sqrt{201}}{40}\approx2.12056 ,
                                                               \tag{1}
\]
whereas the uniform all-face quotient tends to \(11/5\)
by N34s. The source geometry and block generator are
the same. This limit and its exact covariance
coefficients were independently derived by two
Codex sessions and matched before writing this note.
A different model family's review remains necessary.
This is a finite variational upper bound on an
auxiliary heat-bath gap; no lower bound on the
unrestricted non-Haar gap or continuum statement.

## 1. Global and conditional exchangeability

Use distinct coupling parameters \(\beta_p\) for the six
faces of the cube sphere. Each corresponding face
weight is a central class function. The same disk/sphere
character integration as in N34b then gives
\[
 \begin{split}
  Z(\vec\beta)&=\sum_n d_n^2\prod_{p=1}^6 a_n(\beta_p),\\
  A_M(\vec\beta,U)&=\sum_n d_n
                    \prod_{p\in M}a_n(\beta_p)\chi_n(U)
 \end{split}                                                   \tag{2}
\]
for the sphere and a boundary disk whose affected
face set is \(M\), of size \(m\). Convolution of
central SU(2) functions is commutative, so the
integrals do not depend on the ordering of the
face labels. The individual trace moment-generating
functions are obtained by changing the corresponding
couplings in (2). Therefore the joint law of the
six traces under the ordinary cube Gibbs density
is exchangeable in the face labels at equal
coupling. For each particular boundary holonomy,
the traces within that conditional disk are also
exchangeable. This statement is about the real
trace variables; it does not assert exchangeability
of the full noncommuting link fields under
arbitrary face permutations.

At equal \(\beta\), let \(Z_p,Z_{pp},Z_{pq}\) be its
first derivative, diagonal second derivative
and distinct-face mixed second derivative.
They are independent of the choice of such
indices, and explicitly
\[
 \begin{split}
       Z_p&=\sum_n d_n^2 a_n' a_n^5,\\
       Z_{pp}&=\sum_n d_n^2 a_n'' a_n^5,\\
       Z_{pq}&=\sum_n d_n^2 (a_n')^2 a_n^4\qquad(p\ne q).
 \end{split}
\]
Write \(\mu=Z_p/Z\), and
\[
     c_d=Z_{pp}/Z-\mu^2,\quad
     c_o=Z_{pq}/Z-\mu^2,\quad
     c_\Delta=c_d-c_o=(Z_{pp}-Z_{pq})/Z .
\]
The exact global covariance is
\[
                    C=c_\Delta I_6+c_o J_6,                  \tag{3}
\]
where \(J_t=\mathbf1_t\mathbf1_t^T\).
In particular the scalar all-face variance
\(V_F\) of N34b equals \(6c_\Delta+36 c_o\).
Thus \(c_o=(V_F-6c_\Delta)/36\).
Here \(c_\Delta>0\) at all finite real couplings
because the positive finite density gives a
strictly positive variance to the nonconstant
trace difference of distinct faces.
Likewise \(c_\Delta+6c_o=V_F/6>0\).

For a specified \(m\)-face disk, \(m=2,3\), write
\(k_{m,d},k_{m,o}\) for the averaged conditional
covariance of an affected face with itself and
with a distinct affected face, respectively.
The individual conditional means are the same
function of the boundary for all disk faces.
The general total covariance identity therefore
gives
\[
                 k_{m,d}-k_{m,o}=c_\Delta .                    \tag{4}
\]
Indeed the subtracted covariance of the two
conditional means is the same diagonal or
off diagonal. The scalar \(D_m\) in N34b is
the conditional variance of their sum, averaged
over the actual sphere boundary. Thus
\[
        D_m=m k_{m,d}+m(m-1)k_{m,o},\qquad
        k_{m,o}=(D_m-m c_\Delta)/m^2,\qquad
        k_{m,d}=c_\Delta+k_{m,o}.                              \tag{5}
\]
This identity determines the complete
conditional covariance matrix using the
already computed \(D_m\) and one additional
global quantity \(c_\Delta\). It retains the
exact conditional partition in the disk
calculation.

For comparison, define at equal coupling
\(b_m(U)=\sum_n d_n a_n' a_n^{m-1}\chi_n(U)\).
Then directly differentiating (2) gives
\[
 k_{m,d}=Z_{pp}/Z-B_m,\qquad
 k_{m,o}=Z_{pq}/Z-B_m,\qquad
 B_m=Z^{-1}\int A_{6-m}(U)\,b_m(U)^2/A_m(U)\,dU.
\]
The \(A_m\)-weighted integral of each second
derivative is exactly the appropriate
\(Z_{pp}\) or \(Z_{pq}\) by orthogonality.
This is an independent form of (4)--(5);
it shows where the conditional reciprocal
appears and why it cannot be omitted.

## 2. Exact two-pencil decomposition at each coupling

Index the three plaquette orientations
by their two free axes. For each orientation
call its spectator-bit-zero face lower and
its spectator-bit-one face upper. Order the
six coordinates lower first, upper second.

The weight-zero root vertex's affected
disk is the three lower faces. For each
weight-one vertex with bit \(k=1\), the
affected \(m=3\) disk contains the upper
face of the other two directions, and the
two lower faces sharing direction \(k\).
The three weight-two vertices have
two-face disks containing the two upper
faces that share their one outgoing axis.
Consequently:
- each lower face receives three diagonal
  contributions of \(k_{3,d}\);
- any distinct lower pair receives two
  off-diagonal contributions of \(k_{3,o}\),
  from the root and one weight-one vertex;
- each upper face receives one diagonal
  contribution of \(k_{3,d}\) and two
  of \(k_{2,d}\);
- a distinct upper pair receives one
  contribution of \(k_{2,o}\);
- an upper face is paired with the two
  nonparallel lower orientations in its
  weight-one update, each contributing
  \(k_{3,o}\).

These lists are disjoint over the indicated
update occurrences and cover all seven
nonempty vertex updates. The Dirichlet
matrix has exact blocks
\[
 \begin{split}
 D_{LL}&=(3k_{3,d}-2k_{3,o})I_3+2k_{3,o}J_3,\\
 D_{UU}&=(k_{3,d}+2k_{2,d}-k_{2,o})I_3+k_{2,o}J_3,\\
 D_{LU}&=k_{3,o}(J_3-I_3)=D_{UL}.
 \end{split}                                                   \tag{6}
\]
The constant two-group subspace is spanned
by the normalized lower and upper constant
vectors. On this subspace the exact pencils are
\[
 \begin{split}
 C_{\rm const}&=c_\Delta I_2+3c_o J_2,\\
 D_{\rm const}&=
 \begin{pmatrix}
  3k_{3,d}+4k_{3,o} & 2k_{3,o}\\
  2k_{3,o} & k_{3,d}+2k_{2,d}+2k_{2,o}
 \end{pmatrix}.
 \end{split}                                                   \tag{7}
\]
On the orientation sum-zero subspace in each
group, the pencils are
\[
 \begin{split}
 C_{\rm std}&=c_\Delta I_2,\\
 D_{\rm std}&=
 \begin{pmatrix}
  3k_{3,d}-2k_{3,o} & -k_{3,o}\\
  -k_{3,o} & k_{3,d}+2k_{2,d}-k_{2,o}
 \end{pmatrix}.
 \end{split}                                                   \tag{8}
\]
The latter occurs twice, one for each dimension
of the common orientation sum-zero space.
This diagonalizes the six-dimensional
generalized problem into two real symmetric
2 by 2 pencils with positive covariance.
It uses only (5) and the existing scalar
integrals. No further conditional integration
is needed for the six-face span.

At Haar, \(c_\Delta=1/4,c_o=0\);
\(k_{m,d}=1/4,k_{m,o}=0\), so both pencils
have exact Rayleigh eigenvalue three.
Inserting the small-\(\beta\) expansions
of N34r also reproduces the marked upper
face graph coefficient of N34.

A future finite-coupling directed implementation
can compute \(c_\Delta\) from the Bessel
series above, reuse the scalar \(D_2,D_3,V_F\)
and their existing directed errors, apply
(5)--(8), and enclose the smaller eigenvalue
of each pencil with positive covariance
bounds. The total of the multiplicities is
six. An unresolved covariance interval or
overlapping minimum remains an unresolved
numerical case. This is a proposed task
specification, not a measurement.

## 3. Low-temperature individual energy covariances

Use the shifted sphere representation and
global Gaussian proof of N34s. Individual
face energy \(\beta(1-\tau_p)\) has limiting
variable \(\epsilon_p=|x_p|^2/2\),
with the three-color six-vector Gaussian
subject to \(\sum_p x_p=0\).
That convergence extends jointly to the
individual trace moments: varying the
face couplings separately in (2) gives
the same individual moment law as the
ordered convolution, and each scaled
face energy is nonnegative and bounded
by their total. The total's Gaussian
moment domination in N34s therefore
supplies the same uniform integrability
for all first and second products.

For one color the covariance of the
six \(x_p\)'s is
\(P=I_6-J_6/6\). Wick's formula gives
\[
        \operatorname{Cov}(\epsilon_p,\epsilon_q)
                          =\tfrac32 P_{pq}^2 .
\]
Indeed for centered scalar Gaussian
variables the covariance of their
squares is twice the square of their
covariance; multiply by three independent
colors and the two factors of one-half.
The diagonal value is \(25/24\) and
the distinct-index value is \(1/24\).
Consequently
\[
                     \beta^2 C_\beta\longrightarrow I_6+J_6/24.
                                                               \tag{9}
\]

For an \(m\)-face affected disk and actual
rescaled boundary \(y\), the limiting
conditional Gaussian has
\[
 x_p=y/m+\xi_p,\qquad
   \operatorname{Cov}(\xi_p^\alpha,\xi_q^\alpha)
                     = (Q_m)_{pq},\quad Q_m=I_m-J_m/m ,
\]
independent over colors. This is the affine
conditioning proved in N34s. The individual
energy includes its constant term, its
quadratic term \(|\xi_p|^2/2\) and its
linear term \(\langle y/m,\xi_p\rangle\).
Centered Gaussian odd moments vanish,
so the conditional quadratic/linear
cross covariance is zero. Hence
\[
   \operatorname{Cov}(\epsilon_p,\epsilon_q\mid y)
    =\tfrac32(Q_m)_{pq}^2
                       +\frac{|y|^2}{m^2}(Q_m)_{pq}.           \tag{10}
\]
The factorized cutoff at bounded \(y\),
uniform conditional moment convergence
and positive denominator estimates in
N34s apply componentwise to (10).
For the actual boundary-tail contribution,
\(|\operatorname{Cov}(T_{\beta,p},T_{\beta,q}\mid U)|\)
is bounded by a constant times
\(\mathbb E[T_{\rm total,\beta}^2\mid U]\),
since the individual energies are
nonnegative and dominated by the total.
Thus the integrated tail is controlled
by the same vanishing Gaussian bound
in N34s. This verifies convergence of
the averaged actual conditional
covariance matrices, rather than just
a formal conditional calculation.

The actual boundary limit satisfies
\(\mathbb E|y|^2=m(6-m)/2\) from N34s (11).
Averaging (10) gives the limiting
\(m\)-face conditional matrix
\[
                K_m=\tfrac32 Q_m^{\circ2}
                                  +\frac{6-m}{2m}Q_m ,         \tag{11}
\]
where \(Q^{\circ2}\) denotes the entrywise
square. Its explicit diagonal and off
diagonal are
\[
  \tfrac32(1-1/m)^2+\tfrac{6-m}{2m}(1-1/m),\qquad
                          \frac{m-3}{2m^2},
\]
respectively. Therefore
\[
                          K_2=I_2-J_2/8,\qquad K_3=I_3.
                                                               \tag{12}
\]
The scalar sums of these matrices are
\(3/2\) and \(3\), respectively, exactly
as in N34s (2). The identity
\(k_{m,d}-k_{m,o}\to1\) after scaling
agrees with (4) and (9).

## 4. Optimized full-span limit

From (6) and (12), the limiting scaled
energy matrix has lower block \(3I_3\),
upper block
\((23/8)I_3-J_3/8\), and zero
lower-upper block. On the orientation
sum-zero subspaces the covariance
limit is the identity, so the two
limiting Rayleigh eigenvalues are
\(3\) and \(23/8\), each twice.

On the two-group constants, the
limiting pencils are
\[
        C_{\rm const}=I_2+J_2/8,\qquad
        D_{\rm const}=\operatorname{diag}(3,5/2)
\]
in lower,upper order. The determinant
equation is
\[
                   20\lambda^2-99\lambda+120=0 .
\]
Its two roots are
\((99\pm\sqrt{201})/40\), and the
smaller root is less than \(23/8\)
and 3. Positivity of the covariance
limit in (9) and continuity of
finite symmetric generalized eigenvalues
give the full-span minimum limit (1).
The corresponding limiting lower-to-upper
constant feature weight ratio is
\((\sqrt{201}-9)/12\), with both
weights positive. Thus the optimal
leading trial combines the upper
and lower groups, with the upper
weighted more strongly.

The uniform all-face trial has
energy \(16.5\) and variance \(7.5\)
after scaling, hence quotient \(11/5\).
The strict improvement by optimizing
the feature span at low temperature
illustrates that a single all-face
quotient cannot determine even the
six-dimensional spectral estimate.
The full unrestricted generator may
have smaller eigenvalues still.

All results refer to the exact finite
open 3D cube ordinary Wilson law and
its stated auxiliary vertex-block
resampling operator. The finite
coupling formulas enable a concrete
tensor/character validation but
provide no physical-block weak
variance constant or continuum
mass-gap conclusion.
