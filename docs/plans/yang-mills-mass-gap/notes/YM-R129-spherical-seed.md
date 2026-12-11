# A positive full-trace seed on the four-dimensional SU(2) Wilson box

**Paper theorem with directed arithmetic, awaiting independent review.** Use the standard pure isotropic Wilson weight \(\exp[(\beta/2)\sum_p\operatorname{Tr}U_p]\) and probability link Haar measure. Let \(B=(2,4,4,4)\), \(D=(4,4,4,4)\). For any short-axis orientation the full periodic cost obeys
\[
 \begin{array}{lll}
 0\le\beta\le0.326 &: & 2\log Z(B)-\log Z(D)\le0.012341<1/80,\\
 0\le\beta\le0.348 &: & 2\log Z(B)-\log Z(D)\le0.021881<1/45.
 \end{array}                                                       \tag{1}
\]
These are sufficient endpoints of an explicit comparison. At a fixed coupling in the first interval this supplies the finite input to the program's conditional periodic thermodynamic-limit, clustering, and area-law implications at lattice side two. In the second interval YM-R56 and the five-enlargement result in YM-R21 give the corresponding input at a larger lattice scale. The bound applies on the original aspect and includes every gauge-invariant electric-flux sector. It concerns strong coupling. The physical bare couplings of the returning continuum family grow outside this interval. The fixed \(n=2\) theorem does not give that family's fixed-physical-length seed or a continuum mass gap.

## Rank one on the full physical slice

Let the slice be the \(4^3\) spatial torus, with 64 vertices and 192 undirected nearest-neighbor bonds, each given one orientation. The one-link normalized electric kernel is \(k(g)=e^{\beta\,\mathrm{ReTr}(g)/2}/c(\beta)\), where \(c(z)=\mathbb E_{u\in S^3}e^{zu_1}\). Its Haar convolution is positive semidefinite with constant eigenfunction of eigenvalue one: the powers of the fundamental character have nonnegative representation multiplicities, so the character expansion has nonnegative coefficients. The tensor product \(K\) commutes with the gauge projection \(P\). The normalized full Wilson transfer on the physical space is \(T=hPKPh\), where \(h\) is the positive magnetic half weight rescaled to \(\int h^2=1\). The normalizations omitted from \(T\) scale every eigenvalue equally and cancel in \(Z(D)/Z(B)^2\). This is the transfer comparison of YM-R84b; the original Wilson transfer construction is classical.

Writing \(\Pi\) for projection onto the constant electric state, \(PKP-\Pi\ge0\); hence \(T\ge |h\rangle\langle h|\) and \(\lambda_0(T)\ge1\). For \(s_j=\sum_{a>0}(\lambda_a/\lambda_0)^j\), we consequently have \(s_1\le\mathrm{Tr}\,T-1\). The projected transfer diagonal at a fixed spatial configuration \(X\) is
\[
 D(X)=c(\beta)^{-192}\int\prod_{e=(v,w)}
 \exp\{\beta\,\mathrm{ReTr}(X_e^{-1}g_vX_e g_w^{-1})/2\}\prod_v dg_v .
\]
This follows by evaluating the normalized link convolution on \(X\) and its gauge orbit. Gauge averaging on one side is enough since \(K\) commutes with \(P\) and \(P^2=P\). The full trace is \(\int h(X)^2D(X)\,dX\); the electric positive kernel on the compact finite graph has the usual diagonal trace, equivalently the sum of its nonnegative Peter–Weyl diagonal terms. The same is true after inserting \(h\). Thus \(s_1\le\sup_X D(X)-1\). Since \(s_2\le s_1^2\),
\[
 \kappa(2)=2\log(1+s_2)-\log(1+s_4)
                  \le 2(\sup_X D(X)-1)^2.                          \tag{2}
\]

## Orthogonal holonomies and the spherical comparison

Site gauges are independent Haar unit quaternions \(u_v\in S^3\). Each exponent in the diagonal is \(\beta\,u_w\cdot O_eu_v\) for some orthogonal \(4\times4\) matrix, from conjugation by \(X_e\). The ferromagnetic integral \(Z_s\) with all \(O_e=I\) bounds the numerator for every background. To see this, expand in the nonnegative powers of the individual couplings. The even moment of \(2k\) coordinates of a uniform unit vector is the sum over pairings of Kronecker deltas, divided by \(4\cdot6\cdots(4+2k-2)\); odd moments vanish. One obtains this formula by factoring a four-dimensional standard Gaussian into independent radius and direction. Pairings at every vertex join the matrix indices into disjoint loops. Each loop is the trace of a product of the \(O_e\) and their transposes, of absolute value at most four, and equals four at identity. Thus the absolute value of each contracted term is at most its ferromagnetic counterpart. The exponential series is absolutely integrable on the finite product of spheres. This gives \(\sup_X D(X)\le Z_s/c(\beta)^{192}\). The spherical pairing formula is classical. [Vignat and Bhatnagar, “An extension of Wick's theorem”](https://arxiv.org/abs/0709.1999).

The same formula gives \(c(z)=\sum_{k\ge0}(z^2/4)^k/[k!(k+1)!]\le e^{z^2/8}\). Put \(x=\beta^2\le1/4\). From \(c(\beta)\ge1+x/8+x^2/192\) and \(\log(1+y)\ge y-y^2/2\) for \(y\ge0\),
\[
       x/8-\log c(\beta)\le x^2\left[-1/192+
                   \tfrac12(1/8+x/192)^2\right]\le x^2/360.        \tag{3}
\]

## A closed determinant bound

Integrate the 32 black sites of the bipartite \(4^3\) torus conditional on the white spins. Each contributes \(c(\beta|\sum_{w\sim b}u_w|)\le\exp[(x/8)|\sum_{w\sim b}u_w|^2]\). Let \(B\) here denote the black-to-white incidence matrix. The diagonal of \(B^{\mathsf T}B\) is \(6I\), contributing the exact constant \(192x/8\), since \(|u_w|=1\). The remaining white spin interaction is \((x/8)\sum_{ij}C_{ij}u_i\cdot u_j\), \(C=B^{\mathsf T}B-6I\). Its entries are nonnegative off the diagonal. Its spherical moment expansion with identity orientations is termwise bounded by the Wick expansion for independent Gaussians of covariance \(I/4\), because the sphere's moment denominator is at least \(4^k\). For the couplings in (1) the Gaussian integral converges and is \(\det(I-xC/16)^{-2}\); the power two counts four real components. The eigenvalues of \(C\) are \(30,10,-2,-6\), with multiplicities \(1,6,15,10\). For example the full bipartite adjacency has Fourier eigenvalues \(2\sum_i\cos(2\pi k_i/4)\); the nonzero eigenvalues of \(B^{\mathsf T}B\) are squares of the positive full-adjacency eigenvalues with their multiplicities.

By (3) and \(e^y\le1/(1-y)\) for \(0\le y<1\), the following rational function bounds the normalized diagonal:
\[
 J(x)=\big[(1-8x^2/15)(1-30x/16)^2(1-10x/16)^{12}
                        (1+2x/16)^{30}(1+6x/16)^{20}\big]^{-1}.    \tag{4}
\]
On \(0\le x\le1/4\) it is nondecreasing. For the determinant factor, the derivative of its logarithm is \(2\sum_i a_i/(1-xa_i)\) with \(a_i=\mu_i(C)/16\). Its value at zero vanishes since \(\mathrm{Tr}\,C=0\), and its derivative is nonnegative. The other factor is increasing. Direct rational evaluation of \(2(J-1)^2\) gives \(<1/80\) through \(\beta=0.306\) and \(<1/45\) through \(0.327\).

## A stronger certificate by eliminating individual spins

Write \(J_{ij}\) for the current nonnegative ferromagnetic coupling. Integrating a single \(v\) with \(c(z)\le e^{z^2/8}\) adds
\[
  \tfrac18\sum_i J_{iv}^2\quad\hbox{to the log bound},\qquad
  \tfrac14 J_{iv}J_{vj}\quad\hbox{to }J_{ij}\quad(i<j).
\]
The first sum is a constant *because each remaining spin has unit length*. Delete \(v\) and repeat until no spins remain. If \(C_*(\beta)\) is the sum of the exact constant increments, \(Z_s\le e^{C_*(\beta)}\). Each coupling and each increment is a polynomial with nonnegative coefficients in \(\beta\). The linear coupling on each uneliminated original edge remains \(\beta\), and generated couplings start at quadratic order. Each original edge is counted exactly once in the squared increments at the moment its first endpoint is removed. Consequently \(C_*(\beta)-192\beta^2/8\) has nonnegative coefficients and is nondecreasing for \(\beta\ge0\). For any endpoint \(b\le1/2\), (3) proves throughout \(0\le\beta\le b\)
\[
       \log(\sup_X D(X))\le C_*(b)-192b^2/8+192b^4/360=:u.
\]
The check rounds **up** every positive coupling and every scalar increment on a fixed \(2^{-48}\) grid. Monotonicity of the arithmetic recursions bounds \(C_*(b)\) from above. The exact unrounded \(192b^2/8\) is subtracted. For the endpoint upper bound \(0\le u<3\), the exponential series gives \(e^u-1\le u+u^2/[2(1-u/3)]\). Inserting this into (2) yields (1). The two vertex orders, grid and decisions were registered before the exact run. Both use \(i=x+4y+16z\): the improved result in (1) uses increasing \(i\); the alternate order first eliminates even \(x+y+z\), each parity in increasing \(i\). The latter certifies \(0.307\) and \(0.328\) at thresholds \(1/80\) and \(1/45\), respectively. The first grid point beyond a reported endpoint failed only its sufficient arithmetic test.

**Verification and scope.** The exact oracle is `Rust/exact-transfer/examples/ym_r129_spherical.rs`; the output is recorded next to the design. It verifies the graph and all determinant inequalities exactly, and the elimination using outward arithmetic with overflow checks. The two evaluations share the electric-diagonal reduction and provide different upper bounds on the same ferromagnetic integral. A second family is needed for the physical normalization and theorem. No optimality or novelty over all strong-coupling methods is claimed. The use of spherical moments gives explicit constants for SU(2); comparable small-coupling arguments exist for Abelian groups, so this is not a mechanism that distinguishes their continuum infrared phases.
