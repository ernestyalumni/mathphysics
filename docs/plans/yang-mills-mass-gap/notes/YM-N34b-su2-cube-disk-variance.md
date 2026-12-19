# YM-N34b — Exact disk-convolution formula for the SU(2) open-cube face-sum variance

## Result

For the ordinary isotropic SU(2) Wilson law on one open 3D unit cube, with its twelve links and six plaquettes, the auxiliary outgoing-link vertex block energy of the all-face trace sum reduces exactly to two scalar Haar integrals of SU(2) character series. This is a tractable positive tensor contraction at finite coupling. It uses the fact that the six faces form a closed sphere. The same formula does not apply to the 4D hypercube with shared three-cubes.

## 1. Boundary disk integration

Let w_beta(U)=exp(beta*tau(U)), tau=Re Tr(U)/2, and let A_m=w_beta^{*m} be the m-fold Haar convolution of the central class function. For a connected simply connected patch of m faces in the cube surface, integrating its internal links with fixed exterior gives A_m(U_boundary), with U_boundary the oriented boundary holonomy. This follows by integrating a link shared by two adjacent faces, joining their boundary holonomies by convolution; a redundant vertex gauge edge integrates to one. The converse derivation is the usual 2D sphere/disk Haar character integration, applied here to the six faces of a single cube. For each vertex block:

- with three outgoing links (one vertex), the three incident faces form a disk and the three shared edges are free; quotient by the common vertex gauge gives two independent internal links;
- with two outgoing links (three vertices), the affected disk is again the three incident faces; one shared edge is the incoming fixed edge. This fixes the redundant vertex gauge, leaving exactly two free internal links with Haar integration;
- with one outgoing link (three vertices), the two affected faces form a disk with one shared free edge;
- the remaining vertex has no outgoing link and contributes zero.

The other faces form the complementary disk in each case. Gauge-transforming along its boundary, the integrated boundary holonomy has Haar measure, and the product of disk factors gives its actual density A_m(U) A_(6-m)(U^-1)/Z. Since w is invariant under inversion, write A_(6-m)(U). The partition of the full cube is Z=A_6(1).

## 2. Exact scalar and conditional derivatives

If F=sum_(six faces) tau, its global variance is Z''/Z-(Z'/Z)^2. Conditional on the exterior of the vertex block, the variation of F is its affected face sum. Its first two moments arise by differentiating A_m in the common affected-face coupling at fixed boundary. Thus define

    D_m(beta) = (1/Z) integral A_(6-m)(U)
                       [A_m''(U)-A_m'(U)^2/A_m(U)] dU .

For the full vertex-block generator at unit rates, the Rayleigh quotient of F is

    R(beta) = [4 D_3(beta)+3 D_2(beta)] /
                       [Z''(beta)/Z(beta)-(Z'(beta)/Z(beta))^2].    (1)

Each term is an exact positive conditional variance. The fixed boundary denominator is essential. In particular replacing A_m by a global partition would change this quantity.

## 3. Character contraction

Index SU(2) irreducibles by n=0,1,... with dimension d_n=n+1 and normalized trace x=cos(theta). The character chi_n(x)=sin((n+1)theta)/sin(theta) is the Chebyshev polynomial of the second kind. The normalized Haar measure for x is (2/pi) sqrt(1-x^2) dx. Let I_n denote the modified Bessel function. The standard Haar character integral gives w_beta=sum_n d_n a_n chi_n with a_n=2 I_(n+1)(beta)/beta, continuously at beta=0. The convolution law chi_n*chi_j=delta_(nj) chi_n/d_n gives

    A_m(x) = sum_n d_n a_n^m chi_n(x),
    A_m'   = sum_n d_n m a_n^(m-1) a_n' chi_n,
    A_m''  = sum_n d_n [m(m-1)a_n^(m-2)(a_n')^2
                        +m a_n^(m-1)a_n''] chi_n,
    Z      = sum_n d_n^2 a_n^6.

For beta>0 use the derivative recurrence I_n'=(I_(n-1)+I_(n+1))/2 and its second derivative. At beta=0 the only nonzero a_n and first/second derivatives are a_0=1, a_0''=1/4, a_1'=1/4 and a_2''=1/12. These follow directly from the Bessel power series. The Haar convolution identity gives integral A_2 A_4 = integral A_3^2 = Z, a precise contraction normalization check.

A uniform tail can be bounded from |chi_n|<=n+1 and the positive Bessel series factorial majorants. For m>=2 the conditional Haar mean of each affected face is zero, so Jensen gives A_m>=1 for the unshifted weight. This avoids any denominator singularity on a fixed real beta interval. For a rigorous directed bound, evaluate or enclose A_m,A_m',A_m'' with explicit Bessel tails and integrate the smooth positive rational expression with controlled quadrature or interval arithmetic. The present analytic formula is exact; a floating evaluation still requires its own numerical status.

At beta=0, D_2=1/2 and D_3=3/4, Z variance=6/4, yielding R=3. N34 gives the leading all-face response R=3-beta^2/8+O(beta^4). A direct one-dimensional integral at small positive beta can check this coefficient.

## 4. Claim boundary

The sole scalar quotient (1) is an upper variational bound on the full auxiliary block-generator gap of one open 3D cube. It is exact at any finite coupling, without a spin cutoff in its infinite series, but a truncated numerical evaluation needs explicit numerical control. It does not estimate a Wilson temporal transfer eigenvalue, a physical-size weak variance constant, or the continuum mass. This method is a disk character integration application familiar from two-dimensional lattice gauge theory, with the cube-specific block update and conditional variance ratio as the target calculation. Check source priority before a paper claim.

## Literature

For established antecedents on two-dimensional Haar character expansions and tensor contractions, see M. Fukuma, D. Kadoh and N. Matsumoto, *Tensor network approach to 2D Yang-Mills theories*, arXiv:2107.14149, Sections 2.2 and Appendix C (PTEP 2021, 123B03). Their group-theoretic tensor reduction concerns 2D partition functions. The present finite-cube formula uses the standard disk/sphere character construction and differentiates the actual conditional partition for a specified outgoing-link auxiliary update. No priority claim for character convolution or the general 2D exact solution is made.
