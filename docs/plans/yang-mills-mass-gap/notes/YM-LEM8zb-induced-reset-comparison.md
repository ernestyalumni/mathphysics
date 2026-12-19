# YM-LEM8zb — Clipped principal-action reset comparison and remaining induced-law costs

## Scope

Use the November represented input at an intermediate stage, at source c1bb5a5566b2bad9d593980d470439f815895317. This paper candidate bounds local differences of its clipped path action and regular activities and identifies additional requirements for a deterministic induced posterior reset of the LEM8y type. It is complementary to the reset-free reduction LEM8za. No new local relative estimate of the signed forced gas is assumed. History.Selected is used for the likelihood oscillation in Section 4. Small-field convex Hessians are studied separately in CM4 and subsequent work.

## 1. Clipped geometric coercivity

Let d be quaternion angle in [0,pi], equivalent up to fixed constants to SU(2) chord. Let theta>0 be the input mask threshold, at most one, and put

    phi_theta(s) = min(s^2, theta s),    s>=0.

The direct clipped cost in PathActions.lean 197–213 is c_dir s^2/2 for chord s<=theta and c_lin theta s for s>theta. It is uniformly comparable to phi_theta(angle), with constants depending on the actual positive c_dir,c_lin, including across the downward jump. The large-angle linear coefficient is essential.

For nonnegative a,b, phi_theta(a+b)<=2[phi_theta(a)+phi_theta(b)]. If both inputs are <=theta, use the squared triangle bound and, when their sum exceeds theta, theta(a+b)<=(a+b)^2. If the larger input is >=theta, use a+b<=2 max(a,b). For a fixed number of terms a constant comparison with the sum of their clipped costs follows, as does phi_theta(Cs)<=max(C,C^2) phi_theta(s).

Use the tree chart and finite-route comparisons of LEM8y (1)–(2). The inside links and interface crossings compare to their root reference by products of conjugated plaquette holonomies. The minimizing frame and predictor squared-angle bound implies a bound on their angle deviations by the sum of finitely many fine plaquette angles. Both statements hold for all tags. Therefore for

    w_i^theta = sum_{active links e in i} phi_theta(d(U_e,R(c)_e))

there are fixed witness sets P_i,E_i such that for every tag assignment

    w_i^theta <= C_(L,J) [
        sum_{p in P_i} phi_theta(angle(U_p))
                     + sum_{e in E_i} price(c_e Q_e^-1) ].        (1)

For the noise part use phi_theta(d)<=d^2<=C price. The witnesses have bounded incidence and the noise coefficient rho/beta stays positively bounded. This clipped local coercivity is a deterministic geometry statement, independent of the input law.

## 2. Local principal-action bounds from source budgets

The principal is the signed-channel average of a direct clip, a nonnegative gated row-square, masked cubic and quartic atom series weighted by beta, and masked loop atoms weighted separately. Relevant source locations are PathActions.lean 24–48, 71–122, 151–173, 197–229, and Masks.lean 33–61, 83–112, 145–167. Write C for row/cubic/quartic coefficient budgets, Lambda for the loop budget, sigma>0 for path width, and r_relax for relaxation. Stage.slow_selector requires sigma r_relax>=12.

Whenever an atom is active, its whole footprint is healthy, so every slot curvature norm is at most theta. For k=2,3,4 norms a_l<=theta,

    product_l a_l <= theta^(k-2) (sum_l a_l^2)/k.

This follows by arithmetic-geometric mean on squares and product_l a_l<=theta^k. For a fixed atom and slot, a specified translated plaquette has at most one matching anchor. Summing the absolute signed atom values over any subset of anchors and labels thus charges at most the corresponding coefficient budget times theta^(k-2) to the sum of squared chords of healthy plaquettes in those supports. These plaquettes are in the quadratic branch of the direct clip. Consequently, if

    C(theta+theta^2) + Lambda/beta <= c_dir/4,                  (2)

all included negative atom contributions can be absorbed by half the included direct quadratic terms on their healthy supports (adjust constants if the budgets have further fixed normalization factors). The direct terms on unhealthy plaquettes retain their positive linear clip. The gated row-square is nonnegative. For a local comparison include all direct terms in the supporting region needed for this absorption, even if some are unchanged, on both sides of the reset. Apply this argument channel by channel, using the orientation average of the whole action. This absorption uses no loop-jet cancellation at rough fields and (2) must be checked with actual stage constants.

The upper bound for the row-square also respects the clipped norm. On its kept branch the actual predicate bounds the chord at plaquette base y by theta exp(dist(x,y)/r_relax) for the row anchored at x. Hence its squared curvature norm is at most exp(dist(x,y)/r_relax) phi_theta(chord). The row is zero when not kept. Cauchy-Schwarz gives

    ||sum_i a_i Slot_i(U)||^2
        <= (sum_i |a_i|) sum_i |a_i| ||Slot_i(U)||^2.

Use dist(x,y)<=slot length and sigma r_relax>=12 to absorb the exponential factor in the coefficient budget. Summing over anchors again charges at most C^2 to the sum of clipped plaquette costs on the relevant supports. The cubic, quartic and loop absolute upper bounds follow from the healthy-slot argument. Thus the upper principal cost divided by beta is bounded by C_P times the sum of clipped plaquette costs over its supports, with C_P depending on actual budgets and Lambda/beta. There is no forced theta^-1 loss in the principal shell itself.

For finite supports truncate row slots and atoms at path-length r but include the full kept predicate and mask inspection. By the chord bound two, kept reads only plaquettes of distance at most

    r_keep = ceil[r_relax log(2/theta)] + 1

from the anchor, plus a fixed endpoint margin. For a change on fine active-link base set B, the oscillation of the discarded principal tail is at most

    |Delta principal_tail|
         <= C'(beta+Lambda) |B| (1+r_keep)^4 exp(-sigma r/2),   (3)

with C' depending on coefficient budgets and inverse width. To see this, expand a row-square into ordered pairs of slots at least one of which has length>r. Their common gate reads the radius-r_keep neighborhood. A changed link can hit at most |B| times C(1+length_i+length_j+(1+r_keep)^4) translates of their combined footprint. Sum the absolute pair weights, using half the exponential length weight for this factor and the other half for the tail. Atoms instead have inspected footprint size at most C(1+total path length) and absolute bound 2^k times magnitude. Their translation counting yields the same type of estimate. Periodic coincidence decreases the counts; signed pullbacks preserve them. This is a local oscillation bound and no global volume term is incurred.

For the masked regular terms write b_i for their supBounds values, h=2B_cover+1 and kappa=supportExponent. The anchor lies in its support, whose diameter is at most h c_i if it has a connected cover of c_i balls. Inspected support adds one layer. A regular term anchored at y reading site x thus has c_i >= (dist(x,y)-C)_+/h. The per-anchor boundE and empty derivative list of supBounds give

    sum_{regular terms reading some x in B} b_i
        <= C |B| delta_reg (1+h/kappa)^4.                        (4)

Sum over x in B then y and the bound delta_reg exp[-kappa (dist(x,y)-C)_+/h] for anchor y. The same proof splitting the exponent bounds the local oscillation of discarded long regular supports exponentially. Equation (4) alone bounds the oscillation of the whole regular sum, even at its discontinuous masks. These estimates derive from actual absolute budgets without taking the logarithm of a signed forced cover.

## 3. Deterministic induced reset: sufficient additional comparisons

After truncation choose R covering finite principal/observation supports and the witnesses of (1). For a candidate reset B_j include every changed truncated principal factor and observation factor, plus the direct plaquettes needed to absorb negative atom values and local coercivity witnesses. Include precisely the affected frame and bond tag sets of LEM8y. The complete supports lie in B_j^{+R}. Under (2) the included truncated principal plus noise action divided by beta is at least gamma M_j, where M_j is the sum of w_i^theta over the inner reset region. The principal upper bound at the reset is controlled by its clipped shell mass S_j, clipped deviations within the reset ball, and clipped reference curvature, using Section 2 and finite-route comparison.

The noise cost is quadratic at small residual angle and is not clipped at greater angles. Its all-tag upper estimate from LEM8y requires unrestricted squared shell deviations, for which

    sum_shell d_e^2 <= (pi/theta) sum_shell phi_theta(d_e),
    sum_shell d_e^2 <= S_j + theta^(-2) S_j^2.                  (5)

The second follows by splitting at theta and can be sharper at small total mass. The first gives a crude reset upper action of form

    C theta^(-1) S_j + C(zeta^2+delta^2) |B_j^{+R}|,             (6)

for reset angle zeta<=theta and reference coarse curvature delta<=theta. A crude uniform shell condition S_j<=eta M_j with eta a fixed fraction of theta makes the first term absorbable. But this weakens radius selection when theta shrinks.

At good-chart radius b comparable to theta, a bad-cell minimum clipped mass is of order theta^2 and its maximum is of order theta (compactness). The elementary worst-case growing-ball proof requires J_* with

    b^2 (1+eta)^J_* > C_L theta (4J_*R+1)^4.

For eta=O(theta) this cannot be justified using J_* much smaller than theta^-1 log(1/theta). The uniform bound on reset-ball Haar entropy is of order (J_*R)^4 log(1/zeta), while the minimum action gain is of order beta theta^2. At the native theta=P/sqrt(beta_hat), beta theta^2 is of order P^2=beta^o(1), so this crude deterministic estimate does not close. Even incorporating the elementary lower growth of M_j does not make the crude estimate uniformly adequate on intermediate radii j of order theta^-1. This is a limitation of that proof bound, not a counterexample to a reset theorem. The sharper bound in (5), surgery preserving predicted boundary links, or actual small-shell information may avoid it.

Additionally, a sufficient local relative gas hypothesis would bound

    log G(U) - log G(U_reset) <= g_B                              (7)

for all admissible original and reset fine assignments at the fixed exterior, independently of those assignments. Let e_B be the discarded principal and regular oscillation cost from (3)–(4), and a_B beta the gain of included principal and noise action. The normalized local sum over affected tags would then bound the conditional density ratio by exp[-a_B beta+e_B+g_B]. The inverse Haar ball volume and the finite candidate count are the other costs. An exponential reset tail requires the action margin to dominate all of them. The absolute KBound of the signed forced cover gives no such relative estimate (7) with small g_B. This is the CM1 exact-cover obstruction. Even strict positivity of the whole selected density does not turn its absolute activity budget into a small local logarithmic variation.

## 4. A local likelihood oscillation specific to the actual selected push

There is a further exact restriction on the actual intermediate density, in contrast to a general abstract Lawful representation. Suppose q_m is the positive output of the source push from level m+1. By Block.lean 63–67, given the hidden input and tags its observation density is a product of factors proportional to exp[rho_prev tau(V_e Q_e^-1)]. For two fields V,V' differing on any set of links the ratio of these conditional products lies between exp(-D) and exp(D), with

    D = rho_prev sum_{changed e} d(V_e,V'_e).

This follows from Lipschitz continuity of the scalar quaternion coordinate on a shortest geodesic. Integrate the inequalities over the common positive hidden input/tag law. Therefore every actual selected intermediate output obeys

    |log q_m(V)-log q_m(V')|
                  <= rho_prev sum_{changed e} d(V_e,V'_e).       (8)

There is no dependence on the values of the untouched links. A related bound follows along product geodesics V_e(s)=exp(sX_e)V_e. If F(s) is the hidden conditional observation exponent, F''(s)=-rho_prev sum_e |X_e|^2 tau(V_e(s)Q_e^-1). Differentiating the positive mixture gives (log q_m)''=E F''+Var(F') with the s-dependent hidden posterior. Consequently

    (-log q_m(V(s)))'' <= rho_prev sum_e |X_e|^2.                (9)

This is an upper curvature bound on the negative log density. It does not give a lower convexity estimate.

Using q_m=const exp[-principal-additive] G, (8) also gives

    |Delta log G| <= rho_prev sum changed-link angles
                             + |Delta principal+Delta additive|.

The same local translate estimates as (3)–(4) without truncation bound the second term by a stage-dependent coefficient times the support size. This is a genuine relative oscillation cap on the actual gas for fixed changed support. It is too weak to close the clipped reset: a Lipschitz change at chart scale theta costs order beta theta per changed link, versus the desired beta theta^2 margin. Neither (8) nor (9) establishes the needed favorable reset sign.

## 5. Small-shell regime and relevance to LEM8za

The theta^-1 loss in (6) disappears if all unreset shell coordinates have angle at most C_b theta, and reference coarse curvature is also of this size: then squared deviations are at most max(1,C_b) times their clipped costs. A possible case is a prescribed bad connected component S with an enlarged halo all in the small chart. Use expanding sets S^{+2jR}, as in LEM8yr3, and select a clipped-mass growth candidate. When each shell outside S is C_b theta-small, a fixed small eta can be used at fixed stage constants. The growing-neighborhood bound then needs J_*=O(log(1/theta)+log(2+R)). Reset zeta,delta smaller than theta by the finite geometry constants. The exponent gain is of order beta theta^2 |S| and Haar entropy is a polylogarithmic factor per cell when R is polylogarithmic. At the native monitor scale P^2 the entropy is dominated. If constants vary with the stage this is a numerical gate to check.

This remains conditional on a suitable relative gas charge and confinement of the bad component. It is not the hereditary reset under arbitrary exterior fine pins. In a positive finite-range trial gas cost such as R552as, if every flag contribution affected by the reset belongs to an erased component and no other retained cost changes, removing those nonnegative penalties with no new flags improves the trial gas factor. A sufficiently wide already-small halo could ensure this without resetting its full width. An actual probability or pressure comparison and a valid construction of such reference patches are still necessary.

LEM8za avoids the deterministic induced reset for the influence input by charging good-window failures under complete actual marginals through R552aw joint tails, and comparing core marginals conditional on the good-window event. It instead needs a valid actual finite-range factorization or a sufficiently close trial, together with local convex-window Hessian and support control. The reset obstacle in Section 3 therefore does not automatically block the event-reveal reduction. The intermediate weak variance premise remains open in either route.
