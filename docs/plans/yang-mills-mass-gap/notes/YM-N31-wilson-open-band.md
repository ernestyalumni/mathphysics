# YM-N31 — Finite-time Wilson analog of the open-graph rotor band and its tensor cutoff control

## Proposed result

On a finite rectangular open spatial cubic graph with at least one square, the actual symmetric SU(2) Wilson transfer with independent temporal coupling t>0 and spatial coupling s has a graph-local quadratic first-band cost matrix. Both fundamental-only truncations, exponentiation of the projected magnetic operator and outer-electric compression of the exact spatial exponential, have strictly positive quadratic lowest-gap shifts at every t>0. The full operator can have a negative shift; in particular it does so for two adjacent cubes at sufficiently large t. This yields a finite-time version of the N30 rotor cutoff control, including a distinction between the two ways of truncating the magnetic transfer. The paper formulas and remainder require an independent review.

## 1. Electric spectrum and perturbation

Use ordinary probability Haar on the physical spatial link Hilbert space, and put M=sum_f chi_f/2, where F is the number of elementary faces. In particular ||M||<=F. Let D be the normalized electric Wilson step, diagonal with eigenvalues product_e a_(n_e)(t), where a_n=I_(n+1)(t)/I_1(t) and n is twice-spin. Set

    T(s)=D^(1/2) exp(s M) D^(1/2),
    x=a_1, w=a_2/a_1, z=x^4.

This has the same nonzero spectrum as the transfer with the two half spatial factors around D. Normalizing by its top eigenvalue gives the physical gap cost -log(lambda_1/lambda_0).

For t>0, 0<x<1 and a_n<=x^n. For the latter inequality the integer-index sequence I_j(t) is log-concave: e^(-t)I_j(t) is the convolution of the law of a Poisson(t/2) variable and the reflection of that same law. Log-concavity of each sequence with interval support implies nonnegativity of its order-two Toeplitz minors, and convolution preserves those minors by Cauchy-Binet (first truncate each Poisson support and then pass by absolutely convergent sums). Thus the consecutive ratios I_(j+1)/I_j are nonincreasing; multiply these ratios starting at j=1. The fundamental ratio x is positive by the Bessel series and less than one by its positive-Haar expectation of the normalized fundamental character under the one-link Wilson density. In the physical decomposition the total twice-spin sum is even, since the odd-label support is an even edge subgraph of the bipartite spatial graph. As in N30, every nonvacuum state of total twice-spin sum four is a fundamental plaquette loop; larger labels cannot have total sum four by the vertex triangle inequality and simplicity of the graph. All other states have sum at least six. Consequently the vacuum 1 and the first band z are isolated in the full all-spin operator, with complement separation at least

    delta = x^4(1-x^2)>0.

The uncoupled band consists of the orthonormal characters phi_f=chi_f. The usual center-link sign transformation reversing all elementary plaquette signs commutes with D and preserves both the vacuum and band projections as scalar parities. Therefore the scalar or matrix Schur expansion on either eigenspace is even in s.

For either unperturbed eigenvalue z_0 (1 or z) with projection P, expand the eigenvalue-normalized second-order effective coefficient for log eigenvalues:

    L_P = P M Q [1/2 + D_Q/(z_0-D_Q)] Q M P.                    (1)

Indeed the direct second-order term is z_0 P M^2 P/2, and the return term is z_0 P M Q D_Q/(z_0-D_Q) Q M P. Here Q=I-P, and P M P=0 by center parity. Dividing the second coefficient by z_0 gives the log coefficient; the linear term vanishes. This is valid also for the degenerate first band, with its eigenvalue coefficients ordered by the Hermitian matrix.

## 2. Exact graph matrix

Let A be the face-edge-sharing adjacency and D_g its degree diagonal (distinct from electric D), and let Q_g=D_g+A be the signless graph Laplacian. On a rectangular open graph, a nonempty even face-boundary relation contains at least six distinct plaquettes. One way to see this is to take any face in a nonzero mod-two closed face chain; in a contractible rectangular cubical complex the chain is the boundary of a nonempty set of cubes. If it has a cube, in each coordinate direction choose its column through that cube and the two end faces of the occupied segment. These are six distinct boundary faces. Thus no different unordered two-face pair products overlap except through the identical parity cases in N30. The N30 three Haar Gram cases apply on all such graphs with every intertwiner retained.

For s^2 log eigenvalue shifts in (1), define F_0(r)=r/(1-r) and

    U=F_0(x^4), V=F_0(x^2), W=F_0(x^3 w), Y=F_0(w^4),
    phi_U=1/2+U, phi_V=1/2+V, phi_W=1/2+W, phi_Y=1/2+Y.

Do not confuse scalar V here with a coarse link variable. The relative D eigenvalues of the intermediate states from a band loop are x^(-4) for the vacuum, w^4 for the spin-one plaquette, x^4 for two edge-disjoint faces, x^2 for the six-edge fused loop, and x^3 w for the adjacent pair with its common edge in spin one. The vacuum coefficient in the band resolvent is -phi_U. The squared amplitudes are 1/4 each for identical-face channels, 1/4 for a disjoint pair, and 1/16,3/16 for the two adjacent-pair channels. The vacuum log eigenvalue itself has coefficient F phi_U/4. Off-diagonal pair products are as in N30: the vacuum contribution is common, and only the identical unordered distinct pair has the same nonvacuum projection.

Subtracting the band log coefficient from the vacuum log coefficient gives the exact cost matrix

    G_full = a_0 I + b Q_g,
    a_0 = (2 phi_U-phi_Y)/4 = 1/8 + U/2 - Y/4,
    b = phi_U/4 - phi_V/16 - 3 phi_W/16
      = U/4 - V/16 - 3 W/16.                                  (2)

This agrees with the bulk periodic expression in R428c C7a when the face degree is 12. The lowest gap cost is 4 kappa + s^2 min eig(G_full)+O(s^4), kappa=-log x. The graph radius for one cube is 8 and for two adjacent cubes is the Perron root in (11.1,11.2) from N30. The eigenvalues of Q_g are in [0,24] on open cubic spatial graphs, by the elementary edge-square form and the maximum degree 12.

At large t, the fixed-index Bessel ratio satisfies -log a_n=n(n+2)/(2t)+O(t^-2) by Gaussian Laplace expansion of its angular Haar integral at identity (or the usual fixed-index Bessel asymptotic). Hence a_0/t->7/120 and b/t->-1/168. This yields the N30 rotor limit, with a positive shift on a single cube and negative lowest shift on two cubes for sufficiently large temporal t. The t-dependent sign in the open geometry must be checked at the actual coupling rather than inferred from its periodic analog.

## 3. Two different fundamental-only transfers

Let R retain every physical representation vector with each label n_e<=1. Both the vacuum and first band belong to R. Consider

    T_mag=D_R^(1/2) exp(s R M R) D_R^(1/2),
    T_elec=R T(s) R on the retained space.

For T_mag, all spin-one intermediate channels are removed from both the direct second term and the return term of (1). For T_elec they are removed from the return only, and the direct term has the full intermediate contribution. The vacuum coefficient is unchanged in both cases. Their graph matrices are therefore

    G_mag = (phi_U/2) I + (phi_U/4 - phi_V/16) Q_g,
    G_elec = (1/8+U/2) I + (U/4-V/16) Q_g.                      (3)

The first is strictly positive: phi_V/phi_U=(1+x^2)^2/(1+x^4)<=2, so its Q_g coefficient is positive. For the second, put y=x^2 and let lambda be any eigenvalue of Q_g (0<=lambda<=24). Its coefficient along that eigenvector multiplied by 16(1-y^2)>0 is

    2 - lambda y + (6+3 lambda) y^2.

Its discriminant is lambda^2-24 lambda-48<=-48 on [0,24], hence this polynomial is positive for every y. Both truncations have strictly positive quadratic gap response at all positive temporal coupling, including where the full graph matrix has negative bottom. Keeping the exact spatial exponential before the electric compression does not, in general, fix the missing return channel.

## 4. An explicit all-spin fourth-order error

The following crude bound certifies a finite nonzero s neighborhood of any strict sign in (2)--(3). It is not a numerical estimate at isotropic coupling. Let P be the vacuum or first band projection, z_0 its unperturbed eigenvalue, Q its complement, and alpha a real trial eigenvalue with |alpha-z_0|<=delta/4. The operator family T(s) is entire bounded in complex s, and ||T(s)-D||<=exp(F|s|)-1. Put r=delta/(8F). On |s|<=r this difference is at most delta/4. The complement Q(T-alpha)Q is then invertible with resolvent norm at most 2/delta, by its distance of at least 3delta/4 at s=0.

The Schur complement S(s,alpha) on P is analytic in the complex disk. Its difference from (z_0-alpha)P has norm at most delta/4+(delta/4)^2(2/delta)<=delta/2 on the disk, and is even by the center parity. By the coefficient Cauchy bound, its terms after degree two have norm at most

    (2 delta/3) (|s|/r)^4

on |s|<=r/2, using the even geometric series. The second-degree coefficient W(alpha) has norm <=F^2/2+4F^2/(3delta)<=2F^2/delta. The resolvent identity gives

    ||W(alpha)-W(z_0)|| <= (4 F^2/(3 delta^2)) |alpha-z_0|.

For |s|<=delta/(64F) and |alpha-z_0|<=4F^2 s^2/delta, these inequalities imply

    ||S(s,alpha) - [(z_0-alpha)P+s^2 W(z_0)]||
                       <= 3000 F^4 s^4/delta^3.

To locate every band eigenvalue, use trial points z_0+s^2 w_i +/- 3000 F^4 s^4/delta^3, where w_i are the ordered eigenvalues of W(z_0). Both endpoints lie in the asserted smaller alpha range and inside the separated cluster. The complement's positive and negative inertia counts are fixed there (the band complement contains the higher vacuum for the first band and all other lower levels). Hermitian Schur congruence and min-max of the finite P-block enclose the ordered eigenvalues of the full compact transfer between the corresponding endpoints. The same argument applies to T_mag and T_elec on the retained spaces, with the same norm bounds and complement distances.

Each eigenvalue's deviation from z_0 is at most 4F^2 s^2/delta, less than half z_0 since z_0>=delta. The scalar log Taylor bound |log(1+u)-u|<=u^2 for |u|<=1/2 then gives error at most 3100 F^4 s^4/delta^4 in its log expansion, using z_0>=delta. Combining the vacuum and first band yields

    |gap(s) - 4 kappa - s^2 min eig(G)| <= 6200 F^4 s^4/delta^4     (4)

at the stated s radius for each of the three operators. The top of the first band corresponds to the minimum of its cost matrix. This bound is conservative but controls the full omitted-spin spectrum without assuming positivity of any truncated eigenstate error.

## 5. Numerical and tensor follow-up

N31A is a registered exact-arithmetic coefficient check on the one- and two-cube graphs. The signed N30A basis and full intermediate Gram data supply natural input for a finite-s Wilson tensor implementation, including the difference between truncating before and after the spatial exponential. The higher-spin physical sparse basis and independent reducer of N30A2 remain relevant. No prior finite-open-cube result establishes this two-cube response at isotropic t=s, and the finite-s perturbative error in (4) is a small-anisotropy guarantee only.
