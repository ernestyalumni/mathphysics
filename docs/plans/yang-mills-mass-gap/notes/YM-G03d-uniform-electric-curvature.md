# YM-G03d. A uniform lower bound on fixed-frame electric curvature

## Result

Consider the periodic isotropic SU(2) Wilson lattice of side $L\ge3$, at bare coupling $\beta>0$, with the original right face insertions of YM-G03c. Write $h_0=(\log Z)''(0)$ for one face with a unit color rotation. Define
$$
 z_1=\int_{SU(2)}e^{\beta\tau(U)}dU=2I_1(\beta)/\beta,\qquad
 r=I_2(\beta)/I_1(\beta),\qquad
 a=\frac{\log z_1}{13\beta},\qquad
 g=\frac{4r^4a^2}{117},\qquad c(\beta)=\frac{g}{2\log(64/g)}.
$$
Then $-h_0\ge c(\beta)>0$, independently of $L$. The negative curvature for the single ordinary link coboundary of YM-G03c is at least $3c(\beta)$. For every $\beta_0>0$, the same lower bounds with $c(\beta_0)$ hold for all $\beta\ge\beta_0$. As $\beta\to\infty$, the displayed floor tends to $c_\infty=g_\infty/[2\log(64/g_\infty)]$, where $g_\infty=4/(9\cdot13^3)$.

**Conjectured** under the program's ledger convention for this paper argument pending independent review. **Reproduced** for the finite transfer and counting controls below.

## 1. A variational bound on the three-dimensional spatial measure

Let $E=3L^3$, also the number of spatial plaquettes. On a single spatial slice let $W^2(U)=\exp[\beta\sum_p\tau(U_p)]$, $G=\int W^2dU$, and let $m_3$ be the mean of any plaquette under $W^2/G$. Haar measure has mass one and $\tau=\operatorname{Tr}_{\rm fund}/2$. Choose a family $S$ of $k\ge E/13$ edge-disjoint elementary squares. Each chosen square excludes at most itself and twelve other squares since each spatial link is incident on four faces.

Set $Q(U)=\prod_{p\in S}(e^{\beta\tau(U_p)}/z_1)$, a probability density on the links. For any one chosen square, every proper subset of its four edge variables has product Haar marginal under its tilted density. Integrating one missing edge first gives the constant $z_1$. Different chosen squares use independent variables under $Q$. Each unchosen plaquette intersects every chosen square in a proper edge subset, and therefore its links have product Haar marginal and its expected trace vanishes. Jensen applied to $G=\mathbb E_Q(W^2/Q)$ gives $\log G\ge k\log z_1$. Convexity in $\beta$, $G(0)=1$, and spatial lattice symmetry give
$$
 m_3=(\log G)'/E\ge \frac{\log G}{E\beta}\ge a.
$$

Write $K=\bigotimes_e K_\beta$ for the normalized temporal convolution of YM-G03c. Each link in its dimension-$d$ Peter–Weyl space has eigenvalue $r_d=I_d(\beta)/I_1(\beta)$. Positive spatial transfer on the physical subspace is $A=K^{1/2}W^2 K^{1/2}$. Write $P$ for spatial gauge projection. The gauge-invariant test vector $\psi=\prod_{p\in S}(1+u\tau(U_p))$ has squared norm $(1+u^2/4)^k$, since a Haar fundamental trace has second moment $1/4$. Expansion over subsets of $S$ shows $K^{1/2}\psi=\prod_{p\in S}(1+ur^2\tau(U_p))$. Each selected word puts a fundamental matrix coefficient on exactly four distinct links. The Jensen step below retains all correlations under the interacting spatial measure.

Take $u=4r^2a/9<1/2$. Jensen under $W^2/G$, followed by $\log(1+x)\ge x-x^2$ for $|x|\le1/2$, gives
$$
 \log\frac{\langle\psi,A\psi\rangle}{G\|\psi\|^2}
 \ge k[2ur^2m_3-2u^2r^4-u^2/4]
 \ge k[2ur^2a-9u^2/4]=k\frac{4r^4a^2}{9}\ge E g.
$$
The physical trace satisfies $F(0):=\log\operatorname{Tr}(P A^L)\ge L\log G+ELg$, by the largest eigenvalue bound.

## 2. Interpolating the link Casimir

For a unit imaginary quaternion $X$ the fundamental one-parameter translation has frequencies $+1,-1$. Let $C_e$ act on the dimension-$d$ space of edge $e$ by $(d^2-1)/3$, and put $C=\sum_e C_e$. Define $K_s=e^{sC}K$ for $s\le0$, $A_s=e^{sC/2}Ae^{sC/2}$, and $F(s)=\log\operatorname{Tr}(P A_s^L)$. Gauge invariance and trace cyclicity give
$$
 F(s)=2L\log\|e^{sC/2}K^{1/2}WP\|_{2L}.
$$
On a strip with real ends $s_0<s_1\le0$, imaginary translation of the exponent multiplies the operator on the left by a unitary. The Schatten norm three-lines inequality gives convexity of $F$. Equivalently, one can apply scalar three-lines to the dual trace pairing against each norm-one Schatten dual vector and then take the supremum. Finite representation truncations converge in Schatten norm at both ends by the factorial decay of the Wilson coefficients. The same decay makes the left derivative at zero finite with an inserted $C$. Multiplying the $L$ factors and cycling gives
$$
 F'(0-)=L\operatorname{Tr}(\rho C),\qquad \rho=A^LP/\operatorname{Tr}(A^LP).
$$

For $t>0$, the single-link kernel of $K_{-t}$ is the Wilson probability density convolved with the probability heat kernel at the stated Casimir normalization. Its supremum is bounded by
$$
 H_t=1+\sum_{d\ge2}d^2 e^{-t(d^2-1)/3}.
$$
The character expansion of the heat kernel uses $|\chi_d|\le d$. Positivity follows from the heat semigroup. Represent the physical trace by $L$ slices, with one independent vertex gauge average at the periodic seam. The normalized temporal factors are bounded pointwise by $H_t$ even across this seam. Integrating the remaining independent spatial weights gives $F(-t)\le L\log G+EL\log H_t$. This uses an upper bound on the mass, so signs of individual Fourier terms never enter.

For $q=e^{-t}\le1/2$, $(d^2-1)/3\ge d-1$ and
$$
 H_t-1\le\sum_{n\ge1}(n+1)^2q^n
 =q(4-3q+q^2)/(1-q)^3\le32q.
$$
Taking $t=\log(64/g)$ gives $\log H_t\le g/2$. The secant bound at zero yields $\operatorname{Tr}(\rho C)/E\ge g/(2t)$.

For a single translated spatial link $e$, YM-G03c identifies $Z(\theta)/Z(0)=\operatorname{Tr}(\rho D_e(\theta))$. The parameter here is the fixed-color rotation angle. Its mean generator vanishes by color invariance. Tail-vertex rotations leave $\rho$ invariant, so the three orthogonal color-generator squares on $e$ have equal expectation. Their sum on dimension $d$ is $d^2-1$, giving $-h_0=\operatorname{Tr}(\rho C_e)=\operatorname{Tr}(\rho C)/E$ by spatial symmetry. The outgoing three-face test in YM-G03c yields $h_\parallel\le0$, and the link coboundary has curvature $3h_\parallel+3h_0$. This proves both bounds.

Finally $r=(\log z_1)'$ is increasing by the variance of $\tau$. Convexity gives that $\log z_1/\beta$ also increases. Exponential tilting on the compact group concentrates $\tau$ at one as $\beta\to\infty$, so both tend to one. The function $g/[2\log(64/g)]$ is increasing over the displayed range.

A stronger weak-coupling estimate, including linear order when $L^3\ge\log\beta$, is in `notes/YM-G03d-growing-electric-curvature.md`.

## Checks and scope

The standalone `ledger/evidence/YM-G03d/square_control.py` checks the overlap count and the heat-kernel envelope, and independently compares an actual compact single-square transfer, a temporal heat derivative, and a single-link rotation. Run the script with Python 3 and NumPy from its evidence directory and compare with `checks.txt`. On an open spatial square gauge invariance leaves one loop character $\chi_d$ for each $d$. Its magnetic matrix is $I_{|d-e|}-I_{d+e}$, checked by direct radial Haar quadrature. The program rotates one edge through its $d$ magnetic weights and differentiates the separate four-edge heat trace, dividing by four and the temporal length. The numerical representation truncation is a control for factors. The volume-independent inequality above uses the full compact transfer.

This lower bound applies to an original-frame microscopic source of fixed lattice norm. Along any growing boxes with $\beta\to\infty$, an error asserted to vanish uniformly for all unit link directions in this norm conflicts with the bound. The argument gives no sign for $h_\perp$ by itself. Norms that suppress microscopic sources, sources on a gauge quotient, blocked or averaged insertions, physical long-distance correlations, and the continuum mass gap require separate estimates.
