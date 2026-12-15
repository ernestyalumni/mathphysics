# YM-R428c K6. A dispersed Poisson law for the physical thermal spectrum

## Proposed theorem

Use the two SU(2) models of K5 on the **even periodic**
spatial cube, at fixed spatial mesh. Write \(N=3L^3\)
for the number of bonds, also the number of elementary
faces. All traces include every physical flux sector
and every spin. The unscaled trace of one fundamental
square is \(\chi_P\) and \(M=\sum_P\chi_P/2\).
Write K for the diagonal electric cost, \(\kappa\)
for the cost of label one on one link, and \(l\) for
the cost of label two. Use

| Model | \(\kappa\) | \(l\) | Interaction | \(\alpha\) |
|---|---:|---:|---|---:|
| Rotor \(K-uM\) | \(3/2\) | 4 | \(u=\alpha\xi\) | \(3/4\) |
| Wilson \(e^{sM/2}e^{-K}e^{sM/2}\) | \(L_1(t)\) | \(L_2(t)\) | \(s=\alpha\xi\) | \((1-e^{-4\kappa})/8\) |

Here \(L_i=-\log(I_{i+1}(t)/I_1(t))\). In Wilson time
assume \(t\to t_*\in(0,\infty]\). The dimensionless
excitation energies \(\Delta_i\) are relative to
the physical vacuum, using negative log ratios in
Wilson time. Include \(\Delta_0=0\). Put
\[
 Z_p=\sum_i e^{-p\Delta_i},\qquad
 H_p=\log(Z_p^2/Z_{2p}),\qquad q=p\kappa .
\]
Take real \(p>0\) for spectral powers. A Wilson path
integral uses integer p. Assume
\[
 L\to\infty,\qquad
 N e^{-4q}\to\lambda\in(0,\infty),\qquad
 q\xi^2\to\sigma\in[0,\infty).                                 \tag{1}
\]
In particular the magnetic parameter \(\xi\) tends to
zero. This includes a scale beyond K5 where the
splitting inside the lowest electric band matters at
leading order.

Here is the one-square input. Set
\[
 \begin{aligned}
 \phi(y)&=1/y\quad\text{(rotor)},&
 \phi(y)&=\tfrac12\coth(y/2)\quad\text{(Wilson)},\\
 C&=\phi(2\kappa)+3\phi(2\kappa+l),\\
 a&=\tfrac{14}{4}\phi(4\kappa)-\tfrac{12}{16}C
                           -\tfrac14\phi(4l-4\kappa),\\
 b&=\tfrac14\phi(4\kappa)-\tfrac1{16}C .
 \end{aligned}                                                  \tag{2}
\]
For each momentum \(k\in[-\pi,\pi]^3\) take three
rows indexed by axes and three columns by unoriented
planes. The only nonzero entries of the incidence
symbol are
\[
 I_{a,ab}(k)=1+e^{-ik_b},\qquad
 I_{b,ab}(k)=1+e^{-ik_a}.
\]
Here the axis index a is distinct from the scalar a in
(2). Put \(G(k)=I(k)^*I(k)-4\mathbf 1\) and
\[
             W_*(k)=\lim\frac{\alpha^2}{\kappa}
                                  (a\mathbf 1+bG(k)).
\]
The limit exists uniformly in k. For the rotor and
also for \(t_*=+\infty\),
\[
 W_*(k)=\tfrac38 H_2(k),\qquad
 H_2(k)=-\tfrac{11}{840}\mathbf 1-\tfrac1{168}G(k).             \tag{3}
\]
Indeed for Wilson time at this endpoint
\(l/\kappa\to8/3,\ \alpha/\kappa\to1/2\)
and \(\kappa\phi(\kappa y)\to1/y\) away from zero.
For the rotor substitute the first row directly.

Let X be one eigenvalue of \(W_*(k)\), with uniform
momentum (probability Lebesgue measure) and uniform
choice of one of the three eigenvalues counted with
multiplicity. Define
\[
  F=\mathbb E e^{-\sigma X},\qquad
  \mu=\lambda F .
\]
**Conditional on the ground and thermal estimates below,**
\[
       \boxed{\log Z_p\to\mu,\qquad Z_{2p}\to1,\qquad
                                   H_p\to2\mu.}                  \tag{4}
\]
For each fixed \(j\ge1\), let band j be the cluster
converging to normalized cost \(\Delta/\kappa=4j\)
constructed in §1. Its multiplicity is
\(m_j=N^j/j!+O_j(N^{j-1})\). Under uniform counting
within that band,
\[
  p\Delta_i-4jq\ \Longrightarrow\
           \sigma(X_1+\cdots+X_j),                              \tag{5}
\]
where the \(X_r\) are independent copies of X.
All fixed real exponential moments converge as well.
The normalized thermal probability of the band tends to
\(e^{-\mu}\mu^j/j!\). Include the vacuum as \(j=0\).
The remaining thermal probability after the first J
bands tends to zero in the successive limits
\(L\to\infty,\ J\to\infty\). In particular the total
nonneutral thermal probability tends to zero.

There is a change in the best-rank rule. For a nonnegative
integrable variable Y define
\[
      \mathcal U_c(Y)=\inf_{h\ge0}
                \{ch+\mathbb E(Y-h)_+\},\qquad 0\le c\le1.
\]
This is the mass of the top count fraction c, splitting
ties as needed. If \(R/(N^j/j!)\to r\in(0,\infty)\),
the best rank-R retained fraction of \(Z_p\) tends to
\[
 e^{-\mu}\left\{\sum_{i=0}^{j-1}\frac{\mu^i}{i!}
   +\frac{\lambda^j}{j!}
      \mathcal U_{\min(r,1)}(e^{-\sigma(X_1+\cdots+X_j)})\right\}.
                                                                    \tag{6}
\]
Every fixed positive rank retains at best \(e^{-\mu}+o(1)\).
The rank here is for an entire spatial slice. In particular
(6) is not an estimate of the required dimension on a
single tensor bond.

For the Wilson aspect \(L=2p\) with
\(t=2p/(\log p+c)\) and \((st)^2\log p\to h\ge0\),
\[
      \mu=24e^{-3c}\,
        \frac1{3(2\pi)^3}\int_{[-\pi,\pi]^3}
                     \operatorname{Tr} e^{-(h/2)H_2(k)}\,d^3k . \tag{7}
\]
In fact \(q=\frac34(\log p+c)+o(1)\) and
\(\xi=(4/3+o(1))st\) by K3b. Thus \(\sigma=4h/3\).
For the rotor (3) gives \((3/8)\sigma=\lim p u^2\).
At a positive value of this last parameter the factor
from (3) strictly exceeds the exponential of the mean
shift alone by strict Jensen, as in R439. At zero,
(4) and (6) reduce to K5.

## Labels

**Conjectured** pending source review. The proof is a
paper argument at fixed spatial lattice spacing. It
uses K1 at `4b15012d`, the local projections of K2 at
`0d95e1bd`, K3a at `e15b1d32`, K3b at `ff75f553`, K4a at
`d3d8bca5`, K4b at `4fc45061` and K5 at `0a7ff603`
in their respective settings. R439 at `e66722e6`
gives the full first-band rotor result independently.
No numerical thermal trace enters the proof.

## Evidence

### 1. Uniform coordinates for finitely many low spectral groups

Fix a finite normalized free cost range. For K's
Peter–Weyl blocks use \(x_\beta=k_\beta/\kappa\),
where \(k_\beta\) is the sum of the link costs.
Every \(x_\beta\) dominates the total twice-spin.
Only finitely many sums of link costs occur in the
range, up to positions and volume. Each has a limit,
by the assumed limit of t and K3b's fixed-label
asymptotics \(L_i/\kappa\to i(i+2)/3\) at infinity.
One can include all partitions up to a larger fixed
degree when choosing separating contours. Distinct
sums with the **same limit** belong to one group.

Use K1's physical Fourier algebra with the sum of
matrix trace norms. In this proof **keep the constant**
in that space. Use the following operators in the
coordinates obtained by dividing by the vacuum.
For complex coupling use the same analytic exponentials
without normalizing their Hilbert norms.
\[
 \begin{array}{lll}
 \text{rotor}&
 A_\xi=e^{-g}(K-uM-E_0)e^g/\kappa,& f_\kappa(x)=x,\\
 \text{Wilson}&
 A_\xi=(1-U_\xi)/\kappa,&
 f_\kappa(x)=(1-e^{-\kappa x})/\kappa,\\
 & U_\xi=\Lambda^{-1}e^{-g}e^{-K}e^{sM}e^g.&
 \end{array}
\]
Here \(g\) is the centered K1 log or K3b's log at
\(1-\), and \(\Lambda\) is K3b's one-step scalar.
These formulas use the physical asymmetric transfer on
the Wilson side. It is similar to the symmetric transfer.
At zero interaction \(A_0=f_\kappa(K/\kappa)\).

There is a fixed complex disk on which
\[
       \|(A_\xi-A_0)v\|_{\mathcal A}
                    \le C|\xi|\,\|A_0v\|_{\mathcal A}.          \tag{8}
\]
For the rotor use the K1 link estimate on the
ground drift, before removal of its scalar output.
For Wilson use the one-step ratio evolution
\(y'=-Ky+D(\tau)Ky\), with
\(\sup_\tau\|D(\tau)\|\le C_0|\xi|=\delta<1/2\)
from K3b, again including the scalar. The kick cancels.
The free integrated norm of \(Ky\) over one step is
\(\|(1-e^{-K})v\|\) by the block sum norm. Duhamel's
integral in future time costs at most one for each
block before the \(\delta\) factor. Thus the integral of
\(\|Ky\|\) is at most \(\|(1-e^{-K})v\|/(1-\delta)\)
and the endpoint deviation from \(e^{-K}v\) is at
most \(\delta\) times this bound. This is also K5b
at `20003d0b`, equation (11). It applies first on
the graph domain and extends by density. Both families
are analytic on their fixed-volume domains, with the
same disk in (8). In particular a time step tending
to zero causes no loss in the relative estimate.

Take a small fixed circle around the limiting
\(f_\kappa(4j)\) in the A plane for a given j.
It excludes the other limiting values and stays
away from the Wilson logarithm cut starting at
\(1/\kappa\). One may take such circles for every
fixed limiting cost in the range, including zero.
For all sufficiently large L both
\[
  \|(z-A_0)^{-1}\|,\qquad
  \|A_0(z-A_0)^{-1}\|
\]
are uniformly bounded on the chosen contours by
diagonality. High free labels cannot approach the
contours by monotonicity of \(f_\kappa\), including
the continuous convention \(f_0(x)=x\) for the limit.
Thus on a smaller, volume-independent disk (8) gives
analytic resolvents by a Neumann series.

Let P be the free projection in the chosen circle,
\(P_\xi\) its Riesz continuation, and on the free range put
\[
 J_\xi=P_\xi|_P (P P_\xi|_P)^{-1},\qquad
 B_\xi=P\,f_\kappa^{-1}(A_\xi)P_\xi J_\xi .                     \tag{9}
\]
In this formula the inverse function on the spectral
group is defined by integrating the resolvent with
\(f_\kappa^{-1}(z)=z\) or
\(-\kappa^{-1}\log(1-\kappa z)\) on this contour only.
Use the real branch there on the real axis.
Its bound is uniform, including as \(\kappa\to0\).
The norm of \(P_\xi-P\) is \(O_j(|\xi|)\), so the
inverse in (9) exists, \(PJ_\xi=1_P\), and \(J_\xi\)
is an isomorphism onto the perturbed range. This
follows also by injectivity of each projection on
the other's range when their difference has norm
less than one. The rotor resolvent maps into its
graph domain by (8). In particular
\[
 B_\xi=B_0+\xi B_1+\xi^2 B_2+O_j(|\xi|^3),\qquad
                 \|B_0-4j\|=o(1),                              \tag{10}
\]
for the group at \(4j\), with bounded coefficients
and remainder constant in the original Fourier norm.
Here and below constants for fixed j may depend
on the limiting temporal coupling.

For real \(\xi\) the eigenvalues of \(B_\xi\) are
exactly the physical normalized energies in this
group with multiplicities. K1 and K3b identify
the eigenvectors in both directions by elliptic
regularity or kernel smoothing at fixed volume.
The group is separated from the possible accumulation
point \(1/\kappa\) in Wilson time. Any generalized
chain would give a chain under the similarity to a
self-adjoint Hilbert operator, which is impossible.
For the rotor the Fourier graph domain embeds in the
Hilbert domain by the diagonal costs and the algebra
property of the vacuum multipliers. On real bounded
energy intervals outside the chosen neighborhoods
the same diagonal inverse test excludes spectrum.
Taking smaller fixed circles shows that all true
normalized costs in each group approach its center
uniformly. This argument needs no separation between
levels of one group.

### 2. Separating the leading configurations

Each nonempty connected component of an electric
label, with connections at common vertices, has
normalized cost at least four. At limiting cost four
it is an elementary fundamental square, for large
enough sides. Indeed gauge invariance excludes a
vertex of active degree one, so a component contains
a cycle of length at least four. Equality requires
just four fundamental bonds. The multiplicity on
each such square is one.

For any fixed limiting cost x the group dimension
is \(O_x(N^{\lfloor x/4\rfloor})\). Count each
bounded-degree component by a root, a bounded list
of shapes and link labels, and a bounded intertwiner
multiplicity as in K5 §5. For \(x=4j\), call a
configuration separated if it consists of j such
squares with minimum graph distance at least five
between vertex sets of distinct squares. The choice
five is only a convenient margin. There are
\(N^j/j!+O_j(N^{j-1})\) of them, since prescribing a
close pair removes one free root. All other entries
of the group, including any split free levels tending
to the same cost, total \(O_j(N^{j-1})\). This proves
the asserted count. Each fixed group is neutral for
large L, since nonzero free flux has degree at least
L and the analytic projection respects center sectors.

In the \(4j\) group use R for the projection onto
the separated configurations. Its norm and that of
\(P-R\) are at most one, since whole electric blocks
are selected. A column on R is
\(\chi_S=\prod_{P'\in S}\chi_{P'}\), with S a
separated set of j faces. These columns have
Haar norm one and Fourier norm \(4^j\), and they
lie in distinct blocks. Thus the Fourier norm on R
is exactly \(4^j\) times the coefficient \(\ell^1\)
norm. The free energy of every such column is
\(e=4j\kappa\).

One insertion of M on this subspace has no component
in P. The possible changes of energy are
\[
       -4\kappa,\quad 4l-4\kappa,\quad
       2\kappa,\quad 2\kappa+l,\quad 4\kappa .                  \tag{11}
\]
They come respectively from removing or doubling
a square, sharing a link with singlet or adjoint on
it, and inserting a face with disjoint links. A
single face cannot touch two of the separated squares.
Since \(l\ge2\kappa\), all changes in normalized cost
are bounded away from zero. Thus \(PMR=0\).
The full group P here can be larger than R.

### 3. The second coefficient in these coordinates

Work at fixed volume in this step. Write \(Y=e^gJ_\xi\).
Its zero-order term is the embedding of P, and
\(P Y_1 R=0\). Indeed \(P J_1=0\) by (9), and
the log coefficient \(g_1\) is a scalar multiple of M
in both conventions. Also \(E_0'(0)=0\) or
\(\Lambda'(0)=0\) by the zero Haar mean of M.
The intertwining equations are
\[
 \begin{split}
   (K-\alpha\xi M)Y&=Y(E_0+\kappa B_\xi)
                                      &&\text{(rotor)},\\
   e^{-K}e^{\alpha\xi M}Y
                      &=\Lambda\,Y e^{-\kappa B_\xi}
                                      &&\text{(Wilson)} .
 \end{split}                                                     \tag{12}
\]
For input in R the first-order P projection gives
\(B_1R=0\). For the exponential, on each free row
this uses the nonzero divided difference of the
strictly decreasing exponential between its cost
and \(4j\), with its derivative at coincidence.
All other first-order terms in that projection vanish
by \(PMR=0\) and \(PY_1R=0\). These identities are
why the raw perturbation formula below is valid in
the chosen coordinates. An arbitrary analytic change
of basis mixing the nearby levels need not preserve
a second coefficient.

Let \(P_m\) project onto all free states at cost m,
**including zero**. On each of the intermediate
levels in (11) solve (12) at order one to get
\[
    P_m Y_1 R=
    \begin{cases}
       \alpha P_mMR/(m-e) &\text{rotor},\\
       \alpha r_m P_mMR/(r-r_m) &\text{Wilson},
    \end{cases}
    \quad r_m=e^{-m},\quad r=e^{-e}.                            \tag{13}
\]
All other rows of \(Y_1R\) vanish. At order two,
the terms with \(Y_2\) cancel on projecting back
to R and the terms linear in \(B_1R\) vanish. On
this block the coefficient of the exponential on the
right is \(-\kappa r\, R B_2 R\), since every term
with two first derivatives also kills R. The raw
Wilson multiplier after dividing the left side by r
is
\[
        \tfrac12+\frac{r_m}{r-r_m}
                  =-\phi(e-m)
\]
per pair of M insertions. For the vacuum itself the
same calculation with e zero gives
\(\Lambda_2=\alpha^2 N\phi(4\kappa)/4\), since
\(\|M1\|_2^2=N/4\). In rotor units the scalar instead
is \((E_0)_2=-\alpha^2 N/(16\kappa)\).
In both conventions
\[
 RB_2R=\frac{\alpha^2}{\kappa}\left[
       \frac N4\phi(4\kappa)R+
       \sum_{m\ne e}\phi(e-m)\,RMP_mMR\right].                   \tag{14}
\]
The vacuum intermediate for \(j=1\) is present in
addition to the vacuum normalization. The use of
(12) to compute these coefficients at each volume
does not estimate a Taylor remainder by the norm
of M. That would lose the uniform bound in (10).

### 4. Additivity of the separated block

Here is the diagonal table for \(RMP_mMR\) for a
single input configuration S, indexed by \(m-e\).
It includes the half trace on each insertion.

| \(m-e\) | contribution |
|---|---:|
| \(-4\kappa\) | \(j/4\) |
| \(4l-4\kappa\) | \(j/4\) |
| \(2\kappa\) | \(12j/16\) |
| \(2\kappa+l\) | \(36j/16\) |
| \(4\kappa\) | \((N-13j)/4\) |

Add entries at coincident energies. For an identical
face use \(\chi_1^2=1+\chi_2\). For a shared link
the scalar projection of the product is half the
perimeter character by the fundamental Haar integral.
The unprojected product has squared norm one, by
integrating a private link of each face. The two
channels have squared norms \(1/4,3/4\) before
the magnetic factor, as in K2 §2. With disjoint
links the product has norm one even when two faces
meet at a vertex. All spectator squares have norm
one and separate link sets. Insertions at distinct
faces have different link parities and hence no
cross terms in the diagonal table.

To see all off-diagonal possibilities, suppose S
and T are distinct separated sets of j faces and the
two inserted faces are p and r. Orthogonality under
the independent center flips of individual links in
the free inner product implies
\[
              \partial S+\partial T=\partial p+\partial r
                                   \quad\text{modulo two}.
\]
Take any face of \(S\setminus T\). Other S faces
do not touch it. At most one T face can share a link
with it, and this link is unique. At least three of
its links therefore remain on the left. If p and r
are both different from this face, they can cover
at most two of those links. Thus this face must
be p or r. The same argument for \(T\setminus S\)
forces exactly one replacement. The common squares
are disjoint spectators for both inserted faces.

For replacement by a face with no common link,
the intermediate configurations obtained by removal
and by addition have equal matrix element \(1/4\)
and opposite arguments \(\pm4\kappa\) of \(\phi\).
They cancel. For replacement by a link neighbor
there is again a removal term \(1/4\), with
argument \(4\kappa\). In the other order the two
projected products are identical on the two sides
of the inner product. Their terms are \(1/16,3/16\)
with arguments \(-2\kappa,-2\kappa-l\).
This gives b of (2). On the diagonal the
\(N-13j\) disjoint insertions cancel the extensive
part of the vacuum normalization. Combining the
remaining terms gives ja of (2).

Let G be the shared-link adjacency on the N faces.
It has degree twelve. Its translation symbol is
\(G(k)\) above because the unsigned bond-face
incidence has four ones per face and distinct
faces share at most one link. Set
\[
            W_L=\frac{\alpha^2}{\kappa}
                                  (a\mathbf 1+bG).
\]
In the symmetric j-fold product of the one-square
space let \(D_j(W_L)\) apply \(W_L\) to one slot
and sum over slots. Use the usual orthonormal occupation
basis. For two separated configurations a single
replacement has occupation factor one. Thus (14)
is exactly the principal submatrix of \(D_j(W_L)\)
on separated sets. This compares a second coefficient
only. It does not require that the interacting energy
eigenvectors factor.

### 5. Exponential traces in a fixed group

Fix \(z\in\mathbb C\). On the full group P write
\(A=q(B_\xi-4j)\). By (10) and (1),
\(\|A\|=o(\log N)\). Replace A by \(A'=RAR\),
zero on \(P-R\). Their difference has rank at most
\(2\dim(P-R)=O_j(N^{j-1})\). The identity
\[
 e^{zA}-e^{zA'}=
 z\int_0^1 e^{(1-v)zA}(A-A')e^{vzA'}\,dv
\]
is used **inside the trace**. At each v the integrand
has rank at most this bound and norm \(N^{o(1)}\).
For a finite matrix in any induced norm,
\(|\operatorname{Tr}T|\le\operatorname{rank}(T)\|T\|\)
by the eigenvalue list. The change divided by \(m_j\)
therefore tends to zero. This controls nonnormality
without comparing individual eigenvalues of the
compressed matrices. The additional trace of the
identity on \(P-R\) is also negligible.

On R, (10) and \(B_1R=0\) reduce \(A'\) to
\(q\xi^2 RB_2R\) with norm error \(O_j(q|\xi|^3)=o(1)\).
Both matrices now have bounded norms. The same integral
shows the normalized exponential trace changes by
\(o(1)\). This calculation uses the \(\ell^1\) norm
identified in §2. In the symmetric product, the
uncompressed \(D_j(W_L)\) has bounded column norm
as well, since j is fixed, at most twelve neighbors
are available per slot and occupation factors are
bounded by \(j+1\). Its dimension is
\(\binom{N+j-1}{j}=N^j/j!+O_j(N^{j-1})\). The
same rank estimate restores the omitted configurations
at negligible normalized trace cost.

In the one-particle eigenbasis the exponential trace
of the symmetric sum is a sum over multisets of j
eigenvalue indices. Repetitions account for only
\(O_j(N^{j-1})\) choices and all summands are
bounded. Thus with \(x_i=p\Delta_i-4jq\),
\[
 \frac1{m_j}\sum_{i\text{ in band }j} e^{z x_i}
     =\left(\frac1N\operatorname{Tr}e^{zq\xi^2 W_L}\right)^j
        +o(1)
     \ \longrightarrow\ (\mathbb E e^{z\sigma X})^j .           \tag{15}
\]
The last step is a momentum Riemann sum of a continuous
matrix trace, independent of any eigenvalue labeling
at crossings. The comparison holds for each fixed z.
Taking imaginary z gives (5) by characteristic functions.
Taking \(z=-1\) and using \(m_j e^{-4jq}\to\lambda^j/j!\)
gives the band's unnormalized mass \(\mu^j/j!\).

### 6. The rest of the physical spectrum

Choose a cutoff cost \(c_J\in(4J,4J+1)\) avoiding
all limiting free values in this bounded range.
For large L the groups below it are separated as in
§1. A nonzero limiting cost x there that is not a
multiple of four contributes at most
\[
 O_x(N^{\lfloor x/4\rfloor})
                e^{-q(x-o(1))}
           =N^{\lfloor x/4\rfloor-x/4+o(1)}\to0.               \tag{16}
\]
There are finitely many such groups for fixed J.

For the unbounded tail use K5 §§1–3 at the real
power \(p'=(q-1)/\kappa>0\). Those estimates still
give \(Z_{p'}=O(1)\). Indeed if \(v>0,\ D(v)<1/3\)
are the fixed constants in K5, then with
\(\rho=|\xi|/v\),
\[
 N e^{-4(q-1)(1-D(v)\rho^2)}=O(1),\qquad
 N e^{-6(q-1)(1-D(v))}=o(1).
\]
The second inequality and the analogous length-eight
bound make K5's nonsingleton and long-walk costs
\(o(1)\). The first only needs to stay bounded.
The bound is independent of J. Thus
\[
   \sum_{\Delta_i/\kappa\ge c_J}e^{-p\Delta_i}
                         \le e^{-c_J} Z_{p'} .
\]
At \(2p\) the same packing upper has all costs
tending to zero, so \(Z_{2p}\to1\). Combining these
facts with (15), (16) and then taking \(J\to\infty\)
proves (4) and the thermal probability assertions.
The proof does not need a perturbation radius uniform
in j. Nonneutral levels contribute only to the
unbounded tail for each fixed J and all large L.

### 7. Ordering by weight

Within band j the empirical weights \(Y_i=e^{-x_i}\)
converge in distribution to
\(Y=e^{-\sigma(X_1+\cdots+X_j)}\), with bounded
second moments by (15). Thus
\(\mathbb E(Y_i-h)_+\) in the empirical measure
converges to its stated limit for each h by uniform
integrability. The convergence is uniform on compact
h intervals by the common Lipschitz bound one.
For a finite list the top c fraction by count,
allowing a fractional last entry, has mass
\(\inf_{h\ge0}\{ch+\mathbb E(Y_i-h)_+\}\)
per entry of the full list. Take h at a threshold
in the sorted list to see equality. For \(c\to c_*>0\)
one may restrict to a fixed compact h interval by
the bound at zero. For \(c\to0\) use the square root
of c times the bounded second-moment norm. This
also covers ties.

All groups below band j together have
\(O_j(N^{j-1})\) states, by §2. The ordered first R
levels thus include a fraction tending to
\(\min(r,1)\) of band j. If \(r>1\) or \(r=1\),
any extras among later fixed bands have fractions
tending to zero and negligible weight by the same
second-moment bound. The remaining tail is covered
by §6. For any fixed positive rank only the vacuum
survives in the limit. This proves (6) by the
spectral variational principle as in K5 §6.
The same upper is attained by spectral subspaces
if one compresses the generator or one-step transfer
before taking its heat trace, with the original
normalization.

## Context and limits

The local rotor shifts also appear in prior work.
See [Dahmen, part II](https://arxiv.org/abs/hep-lat/9412080)
for two spatial dimensions and the unrefereed AI
manuscript [Claude, operated by J. Ospina, Theorem 3(d)](https://rstation.ai/problems/yang_mills/papers/12)
for the fixed-volume three-dimensional coefficients.
The latter uses a Hamiltonian equal to
\((g^2/4)(K-(16/g^4)M)\) in the present notation.
Multiplication of the coefficients in (3) **inside**
\(H_2\) by 64 gives its diagonal \(-88/105\) and
hopping \(-8/21\) at order \(g^{-6}\).
Neither source is a proof input. R100 and K2 give
the local derivations in this program. For the
confined-phase thermal gas interpretation see also
[Langelage, Münster and Philipsen, §3.1](https://arxiv.org/abs/0805.1163).
R439 gives the one-particle rotor dispersion uniformly
and includes the first-band thermal contribution.
Here the full trace and the distribution within each
fixed higher group require additional estimates.

A separate Sol paper pass checked the contour,
the use of the specified basis derivative in (12),
the two orders of a distant replacement, the rank
estimate inside the trace integral and the high tail.
Cross-family source review remains open.

The result says which **spectral ranks** would suffice.
It does not construct the interacting spectral subspace
at this accuracy. In (7) the product \(st\) still tends
to zero while the temporal coupling diverges.
This argument gives neither weak-coupling control on
the isotropic line nor a spatial continuum mass gap.
