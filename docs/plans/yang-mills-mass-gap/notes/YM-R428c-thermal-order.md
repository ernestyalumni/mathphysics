# YM-R428c K4b. Ordered excitation energies and the full thermal trace

## Result

Take the gauge-invariant SU(2) problems of K1 and K3b at
fixed spatial spacing, on an even periodic spatial cube
of side \(L\ge4\). In either case list all **excitation**
energies \(0<\Delta_1\le\Delta_2\le\cdots\) with physical
multiplicity, including every center sector. For K1 use
dimensionless energies of \(BH\) above its ground level.
For K3b use \(-\log(\lambda_j/\lambda_0)\) in temporal
lattice units. Write \(0<k_1\le k_2\le\cdots\) for the
corresponding **free electric** list, excluding the
constant. Within the stated norm criteria of those notes,
let \(\delta<1\) be the relative drift bound below.

**Proposed theorem conditional on the ground transforms.**
Uniformly in these spatial sizes, for every finite r
and real \(p>0\),
\[
 \boxed{\displaystyle
 \sum_{j=1}^r\Delta_j\ge(1-\delta)\sum_{j=1}^r k_j,\qquad
 \sum_{j=1}^r e^{-p\Delta_j}
             \le\sum_{j=1}^r e^{-p(1-\delta)k_j}.}               \tag{1}
\]
The thermal estimate also holds at \(r=\infty\).
The first inequality concerns **partial sums**. Neither
comparison asserts an individual inequality for each j.

There is a stronger weighted version. It allows different
relative costs in each electric block. Section 4 gives an
explicit choice isolating the plaquette band with quadratic
loss at small magnetic coupling. Section 5 uses an upper on
the low excitation energies to bound the omitted weight after
the **best** rank \(1+3L^3\) at a separated band. Using an
arbitrary approximate vacuum or an implementable tensor
subspace needs a further overlap bound.

For the unweighted result let
\(\kappa=3/2\) in K1 and \(\kappa=L_1(t)\) in K3b, and put
\(z=\exp[-p\kappa(1-\delta)]\). For \(z<1/5\) the full
thermal defect of the physical spectrum satisfies
\[
 \begin{aligned}
 Z_p&=1+\sum_{j\ge1}e^{-p\Delta_j},\qquad
 H_p=\log\frac{Z_p^2}{Z_{2p}},\\
 H_p&\le 2\log Z_p
       \le \sum_{n\ge4}\frac{\operatorname{Tr}B_{\rm nb}^n}{n}z^n
       \le \frac{3 L^3}{10}\,\frac{(5z)^4}{1-25z^2}.           \tag{2}
 \end{aligned}
\]
Here \(B_{\rm nb}\) acts on the oriented spatial bonds.
The sums include the contribution of arbitrarily high spin.
Unlike a bound on \(\Delta_1\) alone, this gives a uniform
way of controlling the number of thermally relevant states.

## Labels

**Conjectured** under the project's independent review
standard. **Reproduced** for the separate electric dimension
checks of K4a. **Inconclusive** for an isotropic continuum
mass gap. This is a paper argument. Numerical tests of its
applications are separate.

## Evidence

### 1. Physical quotient and column estimates

Index the nonconstant gauge-invariant Fourier spaces by
\(\alpha\), with finite dimensions \(m_\alpha\) as in K4a.
Zero-dimensional spaces are omitted. Denote the coefficient
space with its matrix trace norm by \(E_\alpha\) and the
positive electric cost by \(k_\alpha\). In this note K
stands for the diagonal operator with these costs. Use
\[
 X=\bigoplus_\alpha^{\ell^1} E_\alpha,\qquad
 \|y\|_w=\sum_\alpha w_\alpha\|y_\alpha\|_1 .
\]
Allow positive scalar weights bounded above and away from
zero on each **fixed** spatial lattice. The equivalence
constants may depend on its size. The proof does not take
a limit of the weighted spaces. Let \(\Pi\) delete the
Haar constant. This identifies functions modulo constants
with the nonconstant sum.

In both problems the ground transformation of a physical
eigenfunction gives a path y over \(0\le\tau\le1\)
satisfying
\[
 y'=-Ky+\mathcal B(\tau)Ky,\qquad
                  y(1)=e^{-\Delta}y(0).                        \tag{3}
\]
The path is continuous in the graph norm of K with the
one-sided endpoint convention of K3b. Its derivative
exists in X between the endpoints. The map from a family
of excited eigenfunctions to initial vectors is injective
on their span. Indeed the denominator is the ground
function and a linear combination with constant ratio
would be a multiple of the ground eigenvector. The same
argument holds under the bounded similarity to the
symmetric transfer.

* In K1 at `4b15012d`, \(K=-\sum_e\Delta_e/2\),
  \(u=bB\), \(g\) is the centered ground logarithm and
  \(\mathcal B=\Pi\Gamma(g,\cdot)K^{-1}\). The sign here
  corresponds to the **evolution** in (3). Multiply the
  projected ratio by \(e^{-\tau\Delta}\). K1 gives
  \(\delta=1-\sqrt{1-8|u|/3+5u^2/18}\) within its radius.
* In K3b at `ff75f553`, \(K=\mathcal L\),
  \(\mathcal B(\tau)=\Pi\mathcal N'(g(\tau))K^{-1}\),
  and use \(\delta=F'(R)\) under its criterion (2).
  The quotient is continuous at the kick because the same
  magnetic factor multiplies numerator and denominator.

Both give an unweighted operator norm bound \(\delta<1\).
For the generalization assume that for each single input
block and every \(x\in E_\alpha\), uniformly in phase,
\[
 \sum_\beta w_\beta
        \|\mathcal B_{\beta\alpha}(\tau)x\|_1
       \le w_\alpha\,\delta_\alpha \|x\|_1,\qquad
              0\le\delta_\alpha\le\delta_*<1.                  \tag{4}
\]
These are bounds on the sum of **output norms on one
input**. They need not hold for sums of operator norms.
The unweighted choice uses \(w_\alpha=1,\delta_\alpha=\delta\).
Write
\[
       c_\alpha=(1-\delta_\alpha)k_\alpha
\]
and let \(c_1^\uparrow,c_2^\uparrow,\ldots\) list these
numbers in increasing order with \(m_\alpha\) repetitions.
Only finitely many entries are below any fixed threshold,
since \(k_\alpha\ge\kappa\sum_e\alpha_e\) and the spatial
volume is finite. The weighted form of (1) replaces
\((1-\delta)k_j\) by \(c_j^\uparrow\).

### 2. Antisymmetry and the cost of r independent modes

Choose r independent eigenfunctions for the first r
excitations and their paths \(y_1,\ldots,y_r\) from
(3). Form in the r-fold projective tensor product the
alternating tensor
\[
 Y(\tau)=\sum_{\sigma\in S_r}\operatorname{sgn}(\sigma)
             y_{\sigma(1)}(\tau)\otimes\cdots\otimes
             y_{\sigma(r)}(\tau).
\]
It is nonzero initially. For example take the determinant
of r coordinate functionals dual to the independent
initial vectors on their span, extended continuously to X.
Its boundary value is multiplied by
\(\exp(-\sum_{j\le r}\Delta_j)\).

The projective tensor norm is the infimum of sums of
products of the input norms over representations by
simple tensors. Here it is exactly the sum over ordered
tuples \(I=(\alpha_1,\ldots,\alpha_r)\) of
\[
      w_I\|Y_I\|_\pi,\qquad w_I=\prod_{j=1}^r w_{\alpha_j},
 \quad Y_I\in E_{\alpha_1}\otimes_\pi\cdots
                         \otimes_\pi E_{\alpha_r}.
\]
For a simple tensor the sum of products over the tuples
is the product of the r sums. Taking decompositions
bounds the tuple norm by the global projective norm.
Conversely embed the decomposition of each tuple and
sum, first at finite support and then by absolute
convergence. This proves the norm identity.

If some label occurs more than \(m_\alpha\) times in I,
the corresponding tuple component vanishes by alternation
in those copies. This follows by expanding those slots
in the same finite basis, since a repeated basis index
has zero alternating coefficient. Thus each surviving I
has
\[
                   \sum_{j=1}^r c_{\alpha_j}
                              \ge\sum_{j=1}^r c_j^\uparrow.     \tag{5}
\]

Differentiation in each slot of the alternating tensor
gives the free diagonal cost \(k_I=\sum_{j=1}^r k_{\alpha_j}\).
The sum \(\sum_I k_I w_I\|Y_I\|_\pi\) is finite by the
graph norm of each factor. On an input tuple I the
perturbation in slot j costs at most
\(\delta_{\alpha_j}k_{\alpha_j}\) times that tuple's
weighted norm. This follows by applying (4) to the jth
factor of each simple tensor, keeping all the other
factors, then taking the infimum. Contributions to the
same output tuple can be added by the triangle inequality.
The same computation proves absolute convergence in
the differentiated equation.

As in K3b, differentiate the diagonal free contraction in
the upper right Dini inequality for the norm. Bound the
perturbation by the preceding sum over input tuples.
This yields
\[
 \partial^+_\tau \|Y\|_{\pi,w}
 \le -\sum_I w_I\|Y_I\|_\pi\sum_{j=1}^r c_{\alpha_j}
 \le -\left(\sum_{j=1}^r c_j^\uparrow\right)\|Y\|_{\pi,w}.
\]
Integrate and compare the two boundary values, canceling
the nonzero initial norm. Thus
\[
                   \sum_{j=1}^r\Delta_j
                            \ge\sum_{j=1}^r c_j^\uparrow.       \tag{6}
\]
The weights and r are fixed throughout this one-period
comparison. There is no volume-dependent constant outside
the exponential. In particular one does not need to take a
trace in a non-Hilbert norm or to assume the drift is
self-adjoint there.

This is the alternating-tensor method familiar from
additive compound matrices. For finite matrix background
see Bar-Shalom, Dalin and Margaliot,
[Compound matrices in systems and control theory](https://arxiv.org/abs/2204.00676).
Here the norm decomposes over ordered tuples of whole
physical blocks, with projective norms within the tuples.
This distinction allows the one-input estimates of (4).

### 3. Exponential moments, sectors and the physical aspect

Write \(x_+=\max(0,x)\). For \(z\ge0\) and each finite
r the ordered lists satisfy
\[
 \sum_{j=1}^r(z-\Delta_j)_+
 =\max_{0\le l\le r}\left(lz-\sum_{j=1}^l\Delta_j\right)
 \le\sum_{j=1}^r(z-c_j^\uparrow)_+ .
\]
Integrate against \(p^2 e^{-pz}\,dz\) on the positive
half-line. The integral of \((z-a)_+\) with this weight
is \(e^{-pa}\) for \(a\ge0\). This gives the second
inequality of (1). Monotone convergence gives it also
for the infinite lists, whose electric sum is finite for
every \(p>0\) at fixed L by the linear cost and at most
\(\prod_e(\alpha_e+1)^2\) multiplicity. Nothing requires
p to be integral for this spectral comparison. For the
Wilson path integral the period remains an integer.

The argument can also be applied in a fixed center sector.
The vacuum is center neutral and the drift respects each
sector. In a nonneutral sector no constant needs removal.
These are energies relative to the **common physical
vacuum**, including any nonneutral sector's lowest energy.

For unweighted (1), apply K4a at `d3d8bca5`, with
\(z=e^{-p\kappa(1-\delta)}\). This proves the first two
inequalities in (2). There are at most \(6L^3 5^{n-1}\)
rooted oriented walks of length n, and only even lengths
contribute to the trace. Summing from four with \(1/n\le1/4\)
proves the last inequality of (2). For example at
\(L=2p\), keeping \(\kappa(1-\delta)>0\) fixed, (2) goes
to zero exponentially up to the cubic factor. If couplings
vary, the sufficient condition
\[
          4p\kappa(1-\delta)-3\log p\longrightarrow+\infty     \tag{7}
\]
still gives \(H_p\to0\) on this aspect. The restriction
\(5z<1\) is eventually automatic under (7). In K3b the
aspect is expressed in numbers of lattice steps and bonds.
It need not be a fixed aspect in physical lengths for
anisotropic couplings.

### 4. A sharper comparison for the lowest physical band

Restrict now to even \(L\ge6\). Let P consist of the
\(N=3L^3\) fundamental square characters of electric
cost \(k=4\kappa\). Let Q contain all other **nonconstant**
physical blocks. Their costs are at least \(h=6\kappa\)
since the total twice-spin is even and at least six,
as in K2. This covers all fluxes, including winding.
At side four the straight winding modes at the first
electric cost would have to be added to P.

Use one perturbation variable for both problems,
\[
 \begin{array}{c|c|c}
 & \xi & \text{cost of link label two}\\ \hline
 \text{K1} & 4u/3 & \ell_2=4\\
 \text{K3b} & 8s/(1-e^{-4\kappa}) & \ell_2=L_2(t)
 \end{array}
\]
so \(2\kappa\le\ell_2\le8\kappa/3\). Let W be any
upper for \(|\xi|\) in the respective majorant radius and
let \(D_*\) be the corresponding certified **coefficient
sum upper** for the drift at W, with linear coefficient one.
Thus in K1 take
\[
       D_*=1-\sqrt{1-2W+5W^2/32}
\]
or a larger bound below one. In K3b use the upper
\(F'(R)\) at a valid radius for W, with \(F\) from K3b.
Put \(E_*=D_*-W\). The coefficientwise estimates of K1
and K3b imply that **all terms of degree at least two**
have summed norm at most \(E_*\) for every \(|\xi|\le W\).
For K3b the scalar series for the logarithm starts at
W and its derivative majorant starts at W as well, before
evaluation inside the radius bound. This is why the full W
can be subtracted even when W is a rounded upper. A bound
on a drift at a single real parameter without the
coefficientwise argument would not imply this conclusion.

The first-order drift coefficient from an input electric
block of cost m to an output of cost l is the corresponding
M block times
\[
       \gamma(\tau)\frac{4\kappa+m-l}{8m},\qquad
       \gamma(\tau)=1\ \text{in K1},\quad
       \gamma(\tau)=e^{-4\kappa\tau}\ \text{in K3b}.             \tag{8}
\]
This follows from the logarithm coefficient
\(g_1=\gamma M/8\) in the variable \(\xi\) and the
quadratic product rule. The total unweighted first-order
norm is at most one, and \(P\mathcal B_1P=0\) by the
center sign of K2. The two sharper bounds are
\[
 \|P\mathcal B_1Q\|\le 1/32,\qquad
 \|Q\mathcal B_1P\|\le
 C=\frac38+\frac{45}{64}\left(\frac{\ell_2}{\kappa}-2\right)
                                                     \le27/32. \tag{9}
\]
For the return, the multiplier in (8) reduces to
\(\gamma/8\). Use \(\|PMQ\|\le1/4\) from the labelwise
calculation in K2 at `0d95e1bd` Section 3. It uses the same
Fourier blocks on this graph, independently of the
electric cost function. For the forward direction the
table for a fixed unscaled input character is as follows.
The norm before the multiplier is that of its component
after applying M, in one output label.

| Contribution | Cost l | Number | Norm before (8) |
|---|---:|---:|---:|
| Shared bond, trivial | \(6\kappa\) | 12 | 2 |
| Shared bond, adjoint | \(6\kappa+\ell_2\) | 12 | 6 |
| Repeated square, adjoint | \(4\ell_2\) | 1 | \(9/2\) |
| No common bond | \(8\kappa\) | volume dependent | 8 |

The last coefficient is annihilated by (8). Multiply
the first three rows by \(|8\kappa-l|/(32\kappa)\),
divide by the input norm four and sum. This gives,
respectively, \(3/8,\ 9(\ell_2/\kappa-2)/16\) and
\(9(\ell_2/\kappa-2)/64\). As in K2, the two families
of distinct squares are distinguished by their sign
signatures. The bound on the return applies to arbitrary
rank within each incoming label, including intertwiner
multiplicity at a common vertex.

Choose weights \(w_P=1,\ w_Q=\eta\), with \(0<\eta\le1\).
Valid values in (4) are
\[
 \begin{aligned}
   \delta_P&=E_*+\eta C W,\\
   \delta_Q&=W+(\eta^{-1}-1)W/32+E_*/\eta .
 \end{aligned}                                                   \tag{10}
\]
In the P column the linear term goes only to Q and gains
\(\eta\). In a Q column use the total linear norm once,
then pay for the larger P weight on the returning part
only. Use (10) when both numbers are below one. One may
also take the unweighted bound \(\delta_P=\delta_Q=D_*\)
independently. Both estimates are uniform along the
segment from zero perturbation to the specified one.

For analytic rather than gridded radii one can have
\(E_*=O(W^2)\) by using the convergent positive
coefficient majorant itself for sufficiently small W.
Taking \(\eta=A W\) with a sufficiently large fixed A
makes \(\delta_P=O(W^2)\) and keeps \(\delta_Q\) below
\(1/3\) for small W. In particular the smallest comparison
cost can have quadratic loss. A gridded upper may introduce
additional rounding error.

### 5. Separating the ordered levels and bounding the tail

Suppose
\[
       k(1+\delta_P)<h(1-\delta_Q)=:\Omega .                    \tag{11}
\]
The first N true excitations then belong to
\([k(1-\delta_P),k(1+\delta_P)]\) and all others
are at least \(\Omega\).

For the proof choose any real z in the open interval
\((k(1+\delta_P),\Omega)\). If z were an actual excitation
energy, set \(x(\tau)=e^{z\tau}y(\tau)\) in (3). The new
path is periodic and satisfies
\[
 (\partial_\tau+K-z)x=\mathcal B(\tau)Kx .
\]
On a periodic block the inverse of
\(\partial_\tau+k_\alpha-z\) has integrated norm at most
\(1/|k_\alpha-z|\). For positive \(k_\alpha-z\) sum
the decaying convolution over past periods, and for
negative use its negative over future periods. These
are the same scalar integral bounds in the block
\(L^1\) norm in time. Equivalently the periodic inverse
has a kernel of one sign with this absolute integral.
Applying (4) gives
\[
 \sum_\alpha w_\alpha |k_\alpha-z|
             \int_0^1\|x_\alpha\|_1\,d\tau
 \le\sum_\alpha w_\alpha \delta_\alpha k_\alpha
             \int_0^1\|x_\alpha\|_1\,d\tau .
\]
For every input label the left coefficient strictly
exceeds the right by (11) and the choice of z. Both sums
are finite by the graph domain, giving a contradiction.
The lower bound on the first energy follows already
from (6).

To count the levels, vary the **real physical**
perturbation continuously from zero to its target.
The same excluded interval applies along the segment.
At finite L the K1 Hamiltonian has compact resolvent
and a bounded magnetic perturbation. Its ordered
eigenvalues are continuous by the variational principle.
The K3b symmetric transfer is compact and depends
continuously in operator norm on s at fixed t, by its
bounded multipliers. Its ordered nonzero eigenvalues
and their ratios to the positive vacuum are continuous.
In particular the Nth and \((N+1)\)st excitation cannot
cross any of the excluded z values. At zero precisely
N excitations precede each such z. This proves the claim
without any spectral-continuity assertion about a
non-self-adjoint operator on X.

Define \(S_p=\sum_{j\ge1}e^{-p\Delta_j}\) and the
ordered tail \(S_p^{>N}=\sum_{j>N}e^{-p\Delta_j}\).
Under (11),
\[
 \begin{aligned}
 N e^{-pk(1+\delta_P)}\le S_p
 &\le N e^{-pk(1-\delta_P)}
                 +\sum_{\alpha\in Q}m_\alpha e^{-p c_\alpha},\\
 S_p^{>N}
 &\le \sum_{\alpha\in Q}m_\alpha e^{-p c_\alpha}
                 +2 N p k\delta_P\, e^{-p\Omega}.               \tag{12}
 \end{aligned}
\]
The first upper holds even without separation, by (1)
on the full list. For the tail both high positive-part
sums in Section 3 vanish below \(\Omega\). Above it
subtract the actual N low terms from the full comparison.
The extra contribution is
\(\sum_{j=1}^N\Delta_j-N k(1-\delta_P)\le2Nk\delta_P\).
Its integral against \(p^2e^{-pz}\) over \(z\ge\Omega\)
is at most the second term of (12). The factor
\(e^{-p\Omega}\) is important. Dropping P blindly from
the thermal majorant would miss the low-band correction.
This is a bound on the sum of **ordered** eigenvalue
powers beyond the best rank \(1+N\), including the
vacuum in that rank. A particular tensor basis may lose
more.

To evaluate the high comparison sum take
\(z_Q=e^{-p\kappa(1-\delta_Q)}<1/5\). With
\(J(z)=\sum_{n\ge4}(\operatorname{Tr}B_{\rm nb}^n)z^n/(2n)\),
K4a gives
\[
 \sum_{\alpha\in Q}m_\alpha e^{-p c_\alpha}
                       \le e^{J(z_Q)}-1-N z_Q^4 .              \tag{13}
\]
Indeed all coefficients through degree four are exact
on this geometry, and the higher coefficients are
nonnegative. A certified upper for z can be substituted
in the complete expression on the right. The removed
electric states in (13) are comparison states, whereas
the second equation of (12) deals with the true
interacting spectrum.

### 6. Independent argument for the full thermal sum

For an integer number p of Wilson steps, or any real
\(p>0\) in continuous time, there is a direct cyclic
proof of the infinite-list comparison. It helps identify
which part of the estimate can be used for an actual
periodic tensor contraction. It does not give (6) or the
low-band subtraction.

On X let \(U\) be the quotient evolution over the period
p. Its physical realization on the quotient of Haar
\(L^2\) is trace class. At fixed volume, the unperturbed
heat trace is finite and the Hamiltonian has a bounded
perturbation. For Wilson time the normalized electric
step is trace class and all magnetic factors are bounded.
The ground functions used for conjugation have bounded
reciprocals. The normalized conjugated evolution fixes
constants. Its quotient trace equals \(S_p\) since the
constant block contributes exactly one.

On any finite Fourier input the actual ratio evolution
solves (3) in its graph domain between the kicks, extended
over the p steps. For K1 this also follows by evolving
the smooth initial function multiplied by the smooth
vacuum. On a fixed compact slice this product lies in
the domain of every power of the elliptic Hamiltonian.
The spectral semigroup preserves these domains with
continuous dependence on time in each one, implying
the required graph regularity by the same Sobolev
argument as K1. For K3b the one-step ratio argument
applies to smooth initial data in each successive step.
The endpoint denominator is the same vacuum up to the
positive one-step eigenvalue.

The Duhamel expansion on these inputs converges in X.
Indeed for the free diagonal
\[
     \int_0^p\|K e^{-\tau K}x\|_w\,d\tau
                    =\|(I-e^{-pK})x\|_w\le\|x\|_w .
\]
In the integral equation for \(Ky\), the Volterra operator
with kernel \(K e^{-(\tau-v)K}\mathcal B(v)\) has norm
at most \(\delta_*<1\) on \(L^1([0,p],X_w)\), by this
formula and (4). Its Neumann series determines the
solution there. Substitution into the mild equation gives
convergence at the endpoint. Expanding in intermediate
blocks converges absolutely on each input by the same
estimates applied to sums of norms.

For a diagonal trace term the ordered jumps form a
closed path of blocks. At a jump with input i the map
is \(\mathcal B_{ji}(\tau) k_i\). Between jumps, split
the free exponent into the two nonnegative rates
\[
                 q_i=\delta_i k_i,\qquad c_i=(1-\delta_i)k_i .
\]
For the piecewise constant block history \(i(\tau)\)
on a closed path, convexity gives
\[
 \exp\left(-\int_0^p c_{i(\tau)}\,d\tau\right)
      \le\frac1p\int_0^p e^{-p c_{i(\sigma)}}\,d\sigma .        \tag{14}
\]
For each cut \(\sigma\) away from the jumps, cyclically
rotate the trace and make this point the time origin.
The block dimensions may differ along the closed path.
Cyclic invariance of the trace of rectangular products
applies. At a fixed number of jumps, keep the block
history constant between jumps and rotate the jump
times modulo p. On each region of fixed wrap pattern
this is a translation and permutation with absolute
Jacobian one. It bijects the original paths with paths
rooted at the cut, including the sum over root blocks.
A jump exactly at the cut is a null set. The values of
\(\mathcal B\) are those at the actual shifted times.
There is no multiplicity from choosing a marked jump.

Starting at this new root with a fixed vector x in
block i, sum the norms of the compensated paths with
free rates \(q_j\) and the original jumps. Include
**all** final blocks with their weights. Over any
remaining duration T the sum is bounded by \(w_i\|x\|_1\).
Indeed prove this first with at most n jumps. The
no-jump term has multiplier \(e^{-q_iT}\). For a first
jump at time v apply the induction bound to the
remaining path and sum the outgoing norms by (4).
The integrated multiplier is at most
\(\int_0^T q_i e^{-q_i v}\,dv\). The two add to one,
including when \(q_i=0\). Pass to the monotone limit.
In particular this bounds all returning paths, with
the weight at start and finish identical.

In the root block use a basis of norm-one vectors with
norm-one dual coordinate functionals. Such a basis
exists by maximizing the absolute determinant of a
tuple of unit vectors in finite dimension. Replacing
one vector by any unit vector proves the dual bound.
Thus the sum of absolute path traces costs at most
\(m_i\) after compensation. Using (14) and integrating
over the cut proves \(S_p\le\sum_i m_i e^{-p c_i}\).
This estimate also justifies the diagonal trace summation.
Apply it first to each finite jump expansion with
absolute values, then use monotone convergence of the
majorant. The diagonal blocks are finite and have the
same trace in any basis. In the physical Hilbert space
they are orthogonal Peter-Weyl summands, whose diagonal
traces sum to the trace of the trace-class quotient.
This proves the full thermal upper independently of
exterior powers.

## Not done / not checked

The project has two independent derivations of the
exterior-power idea. The other investigation addresses
charge and winding applications. Sol also checked
the tensor norms, cyclic proof and band subtraction on
paper. These checks do not replace source review.
The calculations in K4a test the electric dimensions.
They do not test the interacting spectral argument.
In particular (7) does not extend the hypotheses of
the ground transformation to the isotropic weak
couplings required for a spatial continuum limit.
