# YM-R483. One-loop Hessian for a complete factor-two Wilson block

This is a fixed finite-volume identity near the flat boundary
field. R479c computes a determinant from selected star variables.
R480b includes quadratic relaxation of the remaining variables.
The determinant below includes those remaining variables as well.
Its dependence on lattice size and its behavior under repeated
blocking are open.

## 1. Exact conditional Haar measure

Use a periodic fine lattice of even side \(L\ge4\) in dimension
\(d\), with all-even coarse vertices. Prescribe the oriented
coarse links \(W_{a,\mu}=U_{a,\mu}U_{a+\hat\mu,\mu}\) for each
even \(a\). These two-edge paths are edge-disjoint. Changing each
second link to the path product preserves product Haar measure.

Use a rooted forest inside the cells \(a+\{0,1\}^d\). From each
nonroot vertex remove its first nonzero parity coordinate to find
its parent. Gauge transformations with value one at the coarse
roots preserve the coarse observations. They set all forest links
to one, with no residual transformation in this group. Each
first half of a prescribed path is a forest link. In tree order
the change from forest links to nonroot gauge variables is a
triangular sequence of translations and inversions, hence
preserves normalized product Haar. The second halves now equal
the prescribed \(W\). The remaining fine links are integrated
against independent Haar. The conditional partition therefore
has a boundary-independent measure in these coordinates.

Write \(C_f,C_r\) for the ordinary oriented fine curl on free
links and on the prescribed second halves. At unit coarse links
the minimum action is zero and is attained only at unit free
links. Indeed a flat field is determined, up to vertex gauges,
by its coordinate holonomies. Each periodic coordinate loop
from a coarse root is a product of prescribed links. These
holonomies are trivial here. Transport in the forest and
coarse graph then fixes all the vertex gauges. The same
argument for real cocycles shows \(D_0=C_f^*C_f>0\).
It uses the prescribed cycles to remove the real periods,
then the forest and prescribed edges to make the potential
constant.

## 2. Moving geometry at a prescribed Abelian source

Let \(X=e_3\) be a unit imaginary quaternion. Specify
\(W_{a,\mu}(s)=\exp(s w_{a,\mu}X)\) with real \(w\). The
gauge-fixed fine minimizer is unique and analytic in \(s\)
for fixed \(L\) and sufficiently small \(|s|\), by the
positive Hessian, compactness, and uniqueness at zero.
Constant conjugation about \(X\) fixes the action and the
observations. The unique minimizer is thus Abelian.
Simultaneously negating all its Abelian angles and the
source preserves the action, so the angles are odd analytic
functions of \(s\).

Let \(h\) be the derivative at zero of the fine angles.
On the forest \(h=0\), on the prescribed edges \(h=w\),
and on the free edges
\[
 h_f=-D_0^{-1}C_f^*C_r w,\qquad
 \theta=C_fh_f+C_rw.
\]
The minimized action has second derivative \(\|\theta\|^2\).
Parametrize each free link by a left Haar translation of its
minimizing value. In this chart the Haar density at the origin
is independent of \(s\). Let \(D(s)\) be the real action
Hessian in these coordinates. For
\(F_\beta(s)=-\log Z_\beta(W(s))\), fixed-graph Laplace expansion
gives
\[
 F_\beta''(0)=\beta\|\theta\|^2+
        \tfrac12(\log\det D)''(0)+O_L(\beta^{-1}).       \tag{1}
\]
For the differentiated remainder, choose a fixed neighborhood
on which the analytic branch and the Hessian lower bound hold.
Translate a smooth cutoff with the minimizer and expand in
scaled free coordinates. The compact complement has a strictly
positive action excess uniformly in a smaller source
neighborhood. These parameter-dependent charts permit the
ordinary \(C^2\) Laplace estimate, with constants depending on
the graph and the prescribed source direction.

## 3. Rational determinant coefficients

Fix an oriented plaquette whose edges in traversal order are
\(e_j\) with signs \(\epsilon_j=\pm1\). In first-order angles put
\[
 \alpha_j=\sum_{k<j}\epsilon_k h_{e_k}
                  -1_{\{\epsilon_j=-1\}}h_{e_j},
 \qquad \theta_p=\sum_j\epsilon_j h_{e_j}.
\]
The extra term for a backward step arises because its inverse
background appears before its inverse fluctuation. Conjugate
each oriented left fluctuation past the preceding backgrounds.
Its transverse complex coordinate is
\(\epsilon_j e^{2is\alpha_j} y_j\) through second order. The
holonomy to the right is \(e^{s\theta_p X}+O(s^3)\).

Write \(G=D_0^{-1}\). The longitudinal contribution per
plaquette is its curl outer product times
\(\cos(s\theta_p)\). In the transverse Hermitian block the
diagonal per free edge is \(\cos(s\theta_p)\). For free
positions \(j<k\), the entry in row \(j\), column \(k\)
is, through degree two,
\[
 \epsilon_j\epsilon_k
       \exp\{is[2(\alpha_k-\alpha_j)-\theta_p]\}.        \tag{2}
\]
The lower entry is its conjugate. The real scalar part
of a product of two rotated transverse fluctuations
followed by \(e^{s\theta_p X}\) is minus
\(\operatorname{Re}(e^{-is\theta_p}\bar y_j^{\,\rm rot}
 y_k^{\,\rm rot})\). Longitudinal and transverse do not mix.

Put \(Z_\parallel=D_\parallel''(0)\),
\(Z_\perp=D_\perp''(0)\) and \(D'_\perp(0)=iM\)
with \(M\) real skew. Formula (2) determines these matrices
using rational arithmetic for rational \(w\). The coefficient
in (1) is
\[
 \mathcal B(w)=\tfrac12\operatorname{tr}(G Z_\parallel)
       +\operatorname{tr}(G Z_\perp)
       +\operatorname{tr}(G M G M).                    \tag{3}
\]
The transverse real determinant is the square of the Hermitian
determinant. In particular the last trace is nonpositive
because \(G^{1/2}MG^{1/2}\) is skew. The first trace is
nonpositive since
\(Z_\parallel=-C_f^*\operatorname{diag}(\theta_p^2)C_f\).
The middle trace needs its own estimate.

At fixed source, elimination of any subset of fine variables
factors \(\det D\) into the eliminated principal determinant
and the determinant of its Schur complement. Differentiating
this exact factorization includes the changes in the minimizer
and in the retained Hessian.

## 4. Two-dimensional control

In two dimensions each constrained \(2\) by \(2\) tile has
four fine plaquettes and all its boundary links fixed
after this forest gauge. The conditional partition factors
per tile. Tree elimination inside a disk and Haar invariance
identify the tile factor with the fourfold SU(2) convolution
of \(e^{\beta\tau}\) at the coarse plaquette holonomy, up
to a source-independent constant. The tile interiors are
disjoint also on the periodic lattice.

For an \(n\)-fold convolution with input
\(W=\exp(\vartheta X)\), integrate \(g_1,\ldots,g_{n-1}\)
with action \(\sum_{j=0}^{n-1}[1-\tau(g_j^{-1}g_{j+1})]\),
where \(g_0=1\), \(g_n=W\). Near zero the minimizer has
equal spacings on the unique short geodesic of the unit
\(S^3\). Let \(\delta=\vartheta/n\). In geodesic tangent
coordinates the longitudinal Hessian has diagonal
\(2\cos\delta\) and off-diagonal \(-\cos\delta\).
In each of the two transverse normals the diagonal
is \(2\cos\delta\) and the off-diagonal is \(-1\).
The respective determinants are \(n\cos^{n-1}\delta\)
and \(\sin(n\delta)/\sin\delta\). The latter follows
from the two-term tridiagonal determinant recurrence.
The coefficient multiplying the squared coarse curl is
\[
 \mathcal B_{\rm face}=
 -\frac{n-1}{2n^2}-\frac{1-n^{-2}}3.
\]
For \(n=4\) it is \(-13/32\) with leading stiffness
\(\beta/4\). This gives a control for the normalization
and transverse term of (3).

## 5. Basis for a finite test

For the \(L=4\) torus, the generating translation group for
the fiber Hessian is \((\mathbb Z/2)^d\), and each
free-link fiber has \((d-1)(2^d-1)\) link types. Take the
single transverse coarse source \(w_{a,1}=(-1)^{a_0/2}\)
with directions numbered from zero and all other components
zero. The harmonic continuation is in the same translation
character \(q\). Then \(Z_\parallel,Z_\perp\) preserve
every character, and \(M\) changes \(k\) to \(k+q\).
Equation (3) reduces to ordinary rational traces of three
by three blocks in \(d=2\), and 45 by 45 blocks in \(d=4\).
In \(d=2\) the squared coarse source curl sums to \(16\),
so the predicted leading and one-loop terms are \(4\)
and \(-13/2\), respectively.

Bhattacharjee, Bhattacharya, Lockwood and Romanov previously
used this straight-path, product-Haar fiber in dimension four.
Their global coercivity and block-composition comparison are
in §12.2. The coefficient evaluated here is the full
background-dependent determinant on that fiber.
[arXiv:2610.00341v5, §12.2](https://hexagonmath.org/pdf/2610.00341v5#page=81)
