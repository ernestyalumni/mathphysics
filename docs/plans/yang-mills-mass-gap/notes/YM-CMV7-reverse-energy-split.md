# YM-CMV7 — Reverse variance by splitting the fine block energy

## Proposed result

The local posterior comparison needed in CMV2 admits an improved reverse energy estimate. Instead of bounding a coarse conditional mean update by twice the entire fine block variance, one can bound it by the part of that fine block variance *remaining after the observation is included in the conditioning*. The two variance contributions then use a common fine energy without double-counting. The estimate holds for bounded tests, finite-window marginal laws with their actual boundary mixture, and averaged rather than pointwise exterior independence.

Under the hypotheses below, a fine posterior block constant omega_p and a coarse block constant omega_c give the reverse constant min(omega_p,omega_c/a), where a is the fourth power of the physical near-cube side enlargement. This replaces the reciprocal addition in CMV2 (7). Global oscillation defects add at an explicit rate. It remains necessary to provide the initial infrared/coarse variance premise and to control accumulated defects on the intended openings. This is a paper candidate pending independent review.

## 1. Single-update TV and exact variance split

Let f=f(F) be a bounded real observable of a finite fine marginal, and write its full oscillation O=osc(f). Shift its values to [0,O]. The observed Y can be any chosen finite observation window. For a coarse update W let A=Y_W (with intersection with that observation window), C=Y_outside W within the observed window. Let B be the fine coordinates of the test marginal exterior to a proposed enlarged fine near cube V. All these are actual random variables under the fine law and its actual native channel. Define conditional means

    h(A,B,C)=E[f|A,B,C],     g(A,C)=E[f|A,C].

Let P denote the law of (A,B,C), and Q its conditionally independent comparison law P_C P_{A|C} P_{B|C}. Define delta=TV(P,Q) in event-total-variation convention (equivalently the actual averaged conditional TV of B given A,C versus just C). The bounded h is taken in any common measurable version in [0,O]. Put

    g_Q(A,C)= integral h(A,b,C) P(db|C).

The (A,C) marginal is the same under P and Q. By conditional TV,

    E_{P_AC}|g-g_Q| <= O delta.

The integrated conditional variance of a bounded variable k in [0,O] given C equals inf over measurable m(C) in [0,O] of E(k-m(C))^2. The two squared-loss functions for g and g_Q differ in absolute value by at most 2O|g-g_Q| for any such m. Hence the two integrated variances differ by at most 2O^2 delta. Under Q the variables A and B are independent given C, and Jensen applied to the conditional fluctuation in A gives

    E_Q Var_Q(g_Q|C) <= E_Q Var_Q(h|B,C).

For the function h on the whole triple space, the right hand conditional variance under either law is the infimum of E(h-m(B,C))^2 over m in [0,O]. Each loss is nonnegative and bounded by O^2, so changing the joint law from Q to P changes this infimum by at most O^2 TV(P,Q). Combining these three comparisons yields

    E Var(g(Y)|C) <= E_P Var(h|B,C) + 3 delta O^2.

Finally A,C together are the chosen observed field Y, so the actual nested variance identity says

    E_P Var(h|B,C)
        = E Var(f|B,C) - E Var(f|B,Y)
        <= E Var(f|B) - E Var(f|B,Y).

Thus the exact local split is

    E Var(g(Y)|Y_outside W)
        <= E Var(f|F_outside V)
              - E Var(f|Y,F_outside V) + 3 delta O^2.            (1)

The fine exterior here is only the fine marginal used by f. This is an integrated conditional statement and tolerates arbitrary actual boundary mixtures. On a whole torus O can be replaced by a suitable global upper bound; our finite-window application uses O itself. Equation (1) does not require constructing a coupling of full fine interiors. An averaged coupling of their *exterior marginal* suffices to bound delta. In detail, convexity bounds delta by the average TV of B's conditional laws for two independent coarse A,A' draws at fixed C, so the outward/inward event-reveal coupling applies. Since all the variables in (1) may be projected from a compared finite-window joint law, the CMV6b TV-transfer bound also applies.

The subtraction of the second fine variance term is crucial; it is the same posterior energy appearing in the posterior variance inequality. There is no subtraction of a hypothetical independent posterior or reference-law variance.

## 2. Finite-window form and shifted aligned posterior energies

Let Lambda be a specified finite fine window supporting f. Its fine block form for side u is

    E_f(f) = u^-4 sum_{x all fine bases}
                    E Var(f|F_{Lambda minus V_x}).

The summands are zero when V_x misses Lambda. Let Omega be the coarse observation window including sufficient halo around Lambda, chosen in the same aligned coordinates for all shifted channels used below. Let W_y be the ordinary translated coarse cube of side v and use its intersection with Omega. The coarse marginal form is

    E_c(g) = v^-4 sum_{y all coarse bases}
                        E Var(g|Y_{Omega minus W_y}).

Both forms condition only on the stated marginal interiors; no volumes outside their windows are kept artificially pinned.

Let L be the native integer block ratio. Choose integer coarse-cell buffer b>=0 and define the fine near-cube side u=L(v+2b), with a=(v+2b)^4/v^4>=1. It covers the cells from y-b to y+v+b-1 in each direction, including the fixed centered cell offset d_0 in the fine coordinates. Use shifts q in {0,...,L-1}^4, observing the actual channel on translated fine field tau_q F and restricting outputs to Omega. Denote these actual observations by Y^q. Their law is the same true coarse marginal of Omega by fine translation invariance. This is only an auxiliary choice of observation in the proof, not a new selected native history. The fine cube associated to y,q has base

    x(y,q)=L(y-b)+q-d_0

on the fine torus and side u. The maps q,y enumerate every fine base exactly once. This exact count works with truncated intersections of the fixed Lambda, even though the marginal conditional variances depend on their base. Choose Omega with the small extra halo and endpoint offsets needed for all q.

For each shift denote the aligned posterior energy by

    P_q(f) = (v+2b)^-4 sum_y
               E Var(f | Y^q, F_{Lambda minus V_(x(y,q))}).       (2)

This is normalized on the aligned coarse-cell grid, and must be retained as such before averaging. In particular, replacing it by the full fine-grid posterior energy for that same observation Y^q is not justified by the shift count, because that conditional law itself depends on q.

The finite-window augmented posterior bisection of CMV6a can supply a bound by (2). Use a coarse cell root region containing all fine active variables and tree supports needed by Lambda, including endpoint cell margins, and choose its target side v+2b. The root-tree gauge f represents an original invariant fine f on Lambda and ignores the tags. Configurations in the auxiliary root-preserving gauge representation can be reconstructed with all removed independent tree gauges. These gauges remain independent of the active field and observations after the root-preserving invariant law and its gauge-fixed tag lift. Including them does not change the integrated conditional variance of f. Given augmented exterior of a target coarse cell cube and those gauges, every original fine link based in Lambda minus its associated fine near cube is determined. Thus the augmented cube conditional variance is at most the corresponding term of (2), by the usual integrated variance monotonicity. Additional hidden cells in the auxiliary root region only supply additional conditioning, which goes in the same direction. The posterior root conditional variance of f still equals E Var(f|Y^q). Fine tests depending on variables outside Lambda require enlarging Lambda to their actual support before using this comparison.

Assume therefore, uniformly for the actual shifted joint laws,

    omega_p E Var(f|Y^q) <= P_q(f) + eta_p O^2.                  (3)

This can use the finite-window bisection with global range defect, after verifying its local posterior TV hypotheses in the appropriately observed larger joint window. It does not require the augmented posterior on all fine coordinates of the complete torus.

For each q,y use (1) with A=Y^q_{W_y intersect Omega}, C the other observed variables, B=F_{Lambda minus V_(x(y,q))}. Let delta_(q,y) be the resulting mean exterior independence error. If W_y misses Omega, its coarse update is zero and we may set delta_(q,y)=0, since the difference of fine/posterior terms in (1) is nonnegative. Sum over every y and average q. The unconditional fine variance sums give exactly a E_f by the base count. The negative posterior part gives exactly a times the average P_q by (2). Consequently

    E_q E_c(g_q) <= a [E_f(f)-E_q P_q(f)] + 3 Delta O^2,
    Delta = v^-4 E_q sum_{y: W_y intersects Omega} delta_(q,y). (4)

There is no extra factor L^4. Nested conditional variance and the same positive fine-base count give 0<=E_q P_q<=E_f. If all update errors are at most delta, then Delta<=delta times v^-4 times the number of coarse cubes meeting Omega, a physical-volume ratio at each finite window.

## 3. Reverse constant and global range defect

Assume the actual coarse finite marginal satisfies for every bounded invariant test

    omega_c Var(g) <= E_c(g) + eta_c osc(g)^2,                   (5)

with omega_c>0. A local-oscillation weak form can be converted to a global-range defect at that window by the upper bound on its cube count. Conversely the global defect can later be converted once to the local oscillation sum by the finite-window tile telescoping in CMV6a. The posterior mean g_q is invariant by joint gauge equivariance of the actual channel and invariance of f, after integrating unobserved coarse variables. It is a bounded measurable test (and the positive continuous likelihood gives a continuous mean for bounded f on this finite marginal). Its global oscillation is at most O.

For each q total variance is Var(f)=E Var(f|Y^q)+Var(g_q). Divide (5) by a, add (3), and average q. Use (4) to cancel the occurrences of the aligned posterior energy exactly. Since the two variance terms are nonnegative, the result is

    omega_new Var(f) <= E_f(f) + eta_new O^2,
    omega_new = min(omega_p, omega_c/a),
    eta_new = eta_p + (eta_c+3 Delta)/a.                         (6)

Thus a uniform posterior constant is not added reciprocally at every reverse stage. This differs from applying two separate upper bounds by the full fine energy. The global defect is carried without repeated multiplication by a physical-volume factor from a coarse local oscillation norm.

For exact independence delta=0 and zero defects, (6) is an exact reverse bound. For small averaged delta it includes a global range defect. This does not give a zero-defect gap merely by making delta small at one fixed stage.

## 4. Finite-window coupling geometry and mesoscopic additions

The error delta_(q,y) is just the averaged exterior comparison between two coarse observation conditionings differing on W_y intersect Omega. Do not require that the whole changed coarse cube have a common observed exterior when it meets Omega's boundary. Instead retain the target fine exterior B=Lambda minus its near fine cube as the protected set. If that set is empty the error is zero. Otherwise, because the fine near cube is enlarged by b coarse cells, the target is separated from the changed coarse observations and their fixed predictor support by a buffer proportional to b. Enlarge Omega around the whole Lambda by such a buffer also, so B is separated from unobserved exterior sites. Use the inward good-event exploration of LEM8za: begin infected outside the common observed region (including the changed cube and unavailable observations), and protect the target B by a mesoscopic distance margin. Successful common augmented separators surround the protected target globally, not just inside Lambda. This works for B consisting of several components or a cube complement. A failure requires a path of seeds through at least c b/ell tested blocks (ell is the mesoscopic tile side), starting at the changed cube or the outer available-observation boundary. Both completed marginal distributions are the actual fine/output marginals when averaged over the coarse conditional resampling pair. The finite-window trial of R552ayr2 transfers the resulting averaged TV back to those actual marginals. All test windows and predictor supports must fit in the compared trial interior. This is a sufficient geometric use of that theorem; it is separate from a pairwise uniform exterior estimate.

For the posterior variance part (3), finite-window bisection complementary parts are separated by their overlap. Common lateral augmented pins within the finite root region can be included in the tested good events as in R552ayr2 Section 4. If a pin is bad it is an intrinsic event in the completed marginal, while good-window affected tag pins are dummy uniform. Use an outward separator around the additionally pinned complement, with a mesoscopic collar narrower than the overlap. Permit it to extend beyond the finite root region into the enlarged observed halo and compared hidden interior. This avoids bypass through unconditioned exterior hidden variables. Only common pins within the original finite marginal, and the specified enlarged observation window, occur in the target conditional TV.

The buffer and overlap additions can both be mesoscopic rather than fixed positive physical lengths. For example choose b in coarse cells comparable to ell(1+s)^2, with analogous bisection overlap chosen larger than this exploration width but smaller than u/32 in the respective grid. For ell=e^{o(s)} and the positive rates of LEM8za this gives superpower crossing errors, while b a_k=e^{-s+o(s)} is summable along the native scale sequence. The same applies to the observation-window halo. Thus successive near physical cube side lengths l_i can be chosen with l_(i+1)=l_i+2 b_i a_i and a_i^{split}=(l_(i+1)/l_i)^4. The product of these factors telescopes. The corresponding finite observation windows may shrink by only summable physical halo widths when applying the reverse comparisons toward finer stages. These statements rely on the paid fitting and convex/curvature/TV gates for the actual stages.

The min-constant bound in (6) and telescoping physical side ratios can preserve a positive coefficient along such a reverse sequence if an initial coarse inequality with that coefficient is available. The defect recurrence is additive, with all contributions referring to the same actual finite-window geometry. A tail of superpower stage defects beginning at a sufficiently fine opening can be summed with physical-window polynomial factors; it is not legitimate to claim that a fixed earlier positive defect vanishes on returning to finer openings. A uniform initial infrared/coarse block variance inequality for the needed growing physical windows and the choice of starting opening remain separate, as does the final spectral deduction.
