# YM-CMV7g — Gaussian Dirichlet shift angles and a normalized mixed-Hessian gate

## Proposed result

The shifted-skeleton angle in CMV7f can be proved for a scalar Gaussian Dirichlet transfer without a pointwise rank-one comparison of extensive slab kernels. Transverse Dirichlet confinement alone supplies a uniform physical-cell angle through all but the last axis removal. For the last removal, the transverse zero mode is a genuine obstruction to that uniform argument.

A separate covariance argument gives a sufficient nonlinear angle test based on normalized mixed Hessians of the exact slab marginal. This is a possible analytic alternative to direct kernel ratio certification. It does not establish that the actual compact Yang–Mills root law or its good-domain restriction satisfies the nonlinear premise. No numerical measurement or mass-gap claim.

## 1. Gaussian control, complete slab vectors

Consider a real scalar lattice field on a proper finite Gaussian regulator (positive mass m_0, or Dirichlet outer boundary). In lattice units its energy is

    1/2 sum_{nearest neighbor edges v,w} (X_v-X_w)^2
                   + m_0^2/2 sum_v X_v^2.

Condition on the common transverse skeleton of CMV7f for an axis removal j from J. Coordinates in the remaining components have fixed Dirichlet transverse pins at the retained cuts. The conditional Gaussian mean depends on the pins; its covariance does not. The components factorize, with complete nearest-neighbor read supports as in CMV7f. Translate to centered fields.

Within one component, diagonalize the transverse quadratic form by an orthogonal change of variables separately on each normal layer. The transverse operator has eigenvalues mu_i including m_0^2, and the one-dimensional normal energies decouple. For a transverse mode of eigenvalue mu>0, the normal scalar chain has edge term 1/2 (x_{z+1}-x_z)^2 and mass term mu/2 x_z^2. Put

    alpha=arcosh(1+mu/2)=2 asinh(sqrt(mu)/2).

For an interslab gap whose retained endpoints x and y are d lattice edges apart, allocate half of the endpoint mass to this gap and the full mass of each interior site to it. The other endpoint half belongs to its other adjacent edge or gap. Eliminating the interior Gaussian coordinates gives the endpoint energy (up to a constant)

    1/2 D_d(x^2+y^2)-C_d x y,
    D_d=sinh(alpha) coth(d alpha),
    C_d=sinh(alpha) csch(d alpha).                               (1)

To check this, the minimizing interior path solves x_{z+1}+x_{z-1}=2 cosh(alpha) x_z and equals

    x_z=[sinh((d-z)alpha) x + sinh(z alpha) y]/sinh(d alpha).

At the left endpoint the derivative of the minimized energy is cosh(alpha)x-x_1=D_d x-C_d y. The right derivative is analogous. The Gaussian integral and the quadratic minimum differ only by a constant independent of x,y. At d=1, (1) reproduces exactly the single-edge energy with its endpoint half masses. If one transverse mode has mu=0, (1) still has the continuous limit D_d=C_d=1/d.

Retain the two alternating exclusive-slab families A and B. Within-slab edges and masses are retained exactly and are nonnegative quadratic forms. A normal Dirichlet endpoint contributes a nonnegative form after elimination of its one-sided gap. The same holds for an unpinned normal endpoint with the leftover mass allocation. Only interslab gaps contribute cross terms between A and B. Their endpoint precision ratio is

    C_d/D_d=sech(d alpha).

Let Q denote the centered retained-layer precision matrix for the two full slab vectors, with diagonal precision blocks Q_AA and Q_BB. For any two vectors a,b on A and B, respectively,

    |a^T Q_AB b| <= theta * sqrt(a^T Q_AA a)*sqrt(b^T Q_BB b),
    theta=sech(d_min alpha),                                     (2)

where d_min is the shortest interslab endpoint distance. Indeed, apply Cauchy-Schwarz to the sum of interslab terms C_d a_endpoint b_endpoint with weights D_d. The weighted squared norms of each endpoint vector are bounded by its diagonal-block quadratic form because all other allocated contributions are nonnegative. Multiplicity at a one-layer slab adjacent to two gaps is handled by summing both D_d contributions.

For a nondegenerate joint Gaussian law, (2) implies the normalized maximal correlation of the complete coordinate vectors A and B is at most theta. Whiten each precision block separately and use the singular value decomposition of the mixed block. The resulting joint precision splits into independent 2x2 factors with unit diagonal and off-diagonal entries s_i, plus possible one-variable factors; their correlation coefficients are -s_i. For a standard bivariate Gaussian pair of correlation r, conditional expectation acts diagonally on normalized Hermite polynomials with eigen-coefficients r^k. This follows by applying the conditional Gaussian integral to the generating function exp(tX-t^2/2) and comparing coefficients, and Hermite polynomials form a complete L2 system. On centered functions the norm is |r|. Tensorization across pairs gives the largest |s_i|, equal to the mixed precision norm in (2). This proves the assertion for all square-integrable slab observables, not only linear ones.

The transverse orthogonal mode decomposition and the column product factorization preserve this result with the largest theta over the modes and components. In particular no extensive prefactor appears. The pointwise near-rank-one kernel criterion of CMV7f is unnecessary here and would be inappropriate on the unbounded Gaussian configuration space.

## 2. Dirichlet confinement and the last removal

If there are k=|J|-1 retained common transverse slab families, then k transverse coordinate directions have widths at most n with Dirichlet pins. Previously removed directions may extend across the entire box. Each retained direction contributes at least 4 sin^2(pi/[2(n+1)]) to the transverse eigenvalue. Thus

    mu_min >= m_0^2 + 4 k sin^2(pi/[2(n+1)]),
    alpha_min >= 2 asinh(sqrt(k) sin(pi/[2(n+1)])).

The same lower bound holds for rectangular cells cut by a fixed Dirichlet exterior, because any nonempty subinterval of a pinned direction is no wider. Any additional transverse Dirichlet or positive mass terms only improve it. When R/n tends to zero, the shortest endpoint distance satisfies d_min/n >= 1/2-o(1). Hence for fixed k>=1, the maximal conditional correlation in CMV7f obeys

    theta <= sech(pi sqrt(k)/2 - o(1)) < 1 uniformly.             (3)

This remains true if unpinned transverse directions span arbitrarily many cells. It gives a uniform Gaussian control through the first three removals, with k=3,2,1. Applying (4) of CMV7f along those removals proves

    average_s D_{one remaining axis,s}(f)
       <= product_{k=1,2,3} [2/(1-theta_k)] E_overlap(f),

using the corresponding finite-n values of theta_k. The proof cannot remove the last skeleton with a volume-independent scalar bound from transverse confinement, since then k=0. A positive mass m_0 with n m_0 bounded below provides a last-angle bound. A transverse finite-box Dirichlet gap of order the inverse square of the whole box side only controls that angle relative to the larger box.

A direct control on a periodic normal ring of n sites and one scalar transverse zero mode uses the smallest two single-layer skeletons separated by n/2 edges (even n). The two interslab gaps both have this length. Their summed precision has diagonal 2D_{n/2} and mixed entry -2C_{n/2}, so the normalized slab angle is exactly sech(n alpha/2), approaching one when n m_0 tends to zero. For positive-width slabs the same qualitative obstruction follows already by testing a single coordinate on each exclusive slab: at fixed periodic box the covariance as m_0 tends to zero is dominated by the common constant mode, giving correlation tending to one. The massless periodic Gaussian with its zero mode left unconstrained is improper, so this is a proper massive regulator limit.

This illustrates the role of the remaining variance of the last skeleton. The first three geometric reductions do not produce a mass or rule out residual infrared correlations. The scalar model is only a control: an unprojected compact gauge field has gauge redundancies, a different exact interaction, and possibly nontrivial holonomy and bad-chart components. The scalar Dirichlet estimate cannot be substituted for the corresponding conditional gauge-field estimate.

## 3. A sufficient nonlinear normalized mixed-Hessian condition

Let a,b range over a product of fixed convex coordinate domains with product Lebesgue reference, and let the normalized joint density be proportional to exp(-V(a,b)). Assume V is C2, V_aa and V_bb are positive definite, differentiation of its marginals under the integral is justified, and the conditional and marginal Brascamp-Lieb variance inequalities apply (for example uniform strict convexity on bounded smooth convex domains, or on Euclidean space with sufficient growth). The conditional angle follows from

    |v^T V_ab w| <= theta sqrt(v^T V_aa v) sqrt(w^T V_bb w)
           for all coordinates and tangent vectors,   theta<1.  (4)

No pointwise factorization of the density into nearly independent weights is required. To derive the bound, let A(a)=E[V_aa(a,B)|a] and define the marginal potential W(a)=-log integral exp(-V(a,b)) db. Its Hessian is

    W_aa = A(a)-Cov(V_a,V_a | a).

Conditional Brascamp-Lieb in B and (4) imply for every v

    Var(v^T V_a | a)
       <= E[v^T V_ab V_bb^-1 V_ba v | a]
       <= theta^2 v^T A(a) v.

Consequently W_aa >= (1-theta^2) A(a) and the marginal is strictly convex. For any bounded g of B set F(a)=E[g(B)|a]. Its directional derivative is -Cov(g,v^T V_a|a). Conditional Cauchy-Schwarz yields

    |v^T grad F|^2 <= theta^2 Var(g|a) v^T A(a) v,
    grad F^T A(a)^-1 grad F <= theta^2 Var(g|a).

Marginal Brascamp-Lieb now gives

    Var(F) <= theta^2/(1-theta^2) E Var(g|a).

By the total variance identity, (1-theta^2) Var(F) <= theta^2 [Var(g)-Var(F)], or

    Var(E[g(B)|A]) <= theta^2 Var(g(B)).                          (5)

Approximation by bounded functions and L2 continuity extend (5) to all square-integrable g. This proves maximal correlation at most theta. The argument handles any number of retained slabs simultaneously and works with fixed common pins provided the premises hold for their conditional slab density. Fixed product domains matter in the differentiation step. Chart boundaries depending on a,b or on the pinned variables during differentiation require a separate argument.

For example, suppose the exact marginal slab Hessian H is relatively close to a constant Gaussian Schur precision Q from (2),

    (1-delta) Q <= H <= (1+delta) Q,  delta<1.

Then |v^T (H-Q)_ab w| <= delta sqrt(v^T Q_AA v) sqrt(w^T Q_BB w) by the symmetric relative operator norm bound. Therefore (4) holds with theta=(theta_0+delta)/(1-delta), where theta_0 is the Gaussian angle bound, as long as 2 delta<1-theta_0. This gives an explicit perturbation budget for the exact slab-marginal Hessian.

## 4. Marginal Hessian comparison on whole Euclidean space

For a whole-Euclidean strictly convex field, one can also establish the needed slab Hessian comparison starting before integrating the gaps. Write retained coordinates x, eliminated coordinates y and assume globally

    (1-delta) H_0 <= Hess V(x,y) <= (1+delta) H_0,

where H_0 is a fixed positive definite Gaussian precision on the full field. Let Q=H_0,xx-H_0,xy H_0,yy^-1 H_0,yx be its Schur complement. Conditional Brascamp-Lieb gives

    Hess W(x) >= E[V_xx - V_xy V_yy^-1 V_yx | x]
                >= (1-delta) Q,

the final comparison following from the variational minimum of each quadratic form with the retained direction fixed. To prove the matching upper bound, set y=z-H_0,yy^-1 H_0,yx x. This affine shift in the eliminated Euclidean variables preserves their integration measure and domain. The transformed potential has x-Hessian bounded above by (1+delta)Q, because the direction is the H_0-harmonic extension of that retained direction. The exact marginal Hessian is the mean of this transformed Hessian less a positive covariance, so it is at most (1+delta)Q. Finite-dimensional differentiability follows, for example, from the stated global relative upper and positive lower Hessian bounds and the resulting Gaussian domination of the integrals.

The upper-bound argument uses whole-Euclidean integration. In bounded logarithmic product balls the affine shift changes the integration domain, and extra boundary terms cannot be overlooked. The lower comparison alone does not give (4). Actual compact gauge-field slab integration also includes nonconvex and bad-chart sectors. Applying Sections 3–4 would require a legal whole-domain or fixed-domain effective Hessian estimate after such integration, plus the residual actual-law comparison or weak bounded-test defect. In particular the strict local posterior Hessian in an observed good window (CM7/8) is not automatically a global unobserved root slab Hessian.

## 5. Concrete analytic and tensor tasks

For a proposed root criterion, first derive the exact conditional slab marginal after fixing the three transverse families. A scalar Dirichlet Gaussian control should satisfy (1)–(3) for all transverse modes, retaining complete boundary vectors. A gauge-field analog needs the actual constrained quadratic form, treatment of its physical and gauge sectors, pin distributions, and nonlinear or nonconvex corrections. On a finite product-bin discretization one may instead certify the conditional angle directly by centered singular-value bounds of the full slab marginals, checking tiny label weights. Both are distinct from computing just a few long-distance correlators. The final skeleton still requires an infrared variance input.

The nonlinear test uses the usual Brascamp-Lieb covariance inequality for strictly log-concave measures. It is a sufficient analytic criterion, with no novelty assertion. Neither its premises nor an actual weak-coupling root slab angle are established here.
