# YM-CMV7b — Reverse variance restricted to bounded time differences

## Proposed deduction

R552be uses variance only for differences w=(1-tau_{-2})U of a primitive 0<=U<=1, and allows a vanishing additive defect after the ordered returns. Its one-sided temporal prediction estimate removes the variance of the distant-pin conditional mean for this class. The energy-splitting reverse argument CMV7 can retain that restricted class, including on finite marginal windows, by localizing the conditional primitive. This avoids assuming an infrared inequality for unrelated observables. It does not prove even the restricted infrared inequality.

The localizations below use the same native posterior event-reveal and finite-window trial estimates as CMV7a. All statements are for actual observable marginals; a trial is only used to pay the averaged posterior localization/coupling errors. This is a proposed paper consequence pending independent review.

## 1. Conditional means of differences

For a full aligned coarse observation Y on the finite torus, covariance of the joint source channel under integer schedule-time translations implies

    E[(1-tau_{-2})U(F) | Y]
                    = (1-tau_{-2}) E[U(F)|Y].

The primitive on the right is still valued in [0,1], and is coarse gauge invariant if U is fine gauge invariant. The identity follows by a simultaneous change of variables in the actual joint law, using that two schedule units are integer translations of both fine and coarse lattices on the aligned grid. It also holds for each shifted auxiliary observation grid used in CMV7. This observation alone does not give the identity on a finite *fixed* marginal window, because its boundary observation sigma-field is not translation invariant.

For the finite-window version let Omega be the chosen observed coarse window for one reverse step, and let the fine primitive U have its finite support in a central fine window P. Its shifted support must also fit the fine test marginal Lambda. Choose a coarse inner observation window Omega_0 enveloping P in the sense of all its relevant fine cells, with a common observed collar of mesoscopic width b around P. Let Omega_0^- be the shifted window so that tau_{-2} of a function supported on Omega_0 is supported on Omega_0^-. Both must fit Omega, which includes their prediction and comparison supports. Put

    G_0(Y)= E[U(F)|Y|Omega_0],
    h(Y)=G_0(Y)-tau_{-2}G_0(Y).

Then h is an allowed coarse difference with bounded primitive G_0. Joint translation covariance of the complete actual law gives the exact shifted identity

    tau_{-2}G_0(Y)
       = E[tau_{-2}U(F) | Y|Omega_0^-],

using the appropriate restriction to the translated window. This only uses translation of the conditioning sigma-field, not commutation with a fixed window projection.

Compare the posterior of F restricted to the primitive support under all observations Omega with that given only Omega_0. Their differing observations are exterior to the common observed collar. The inward event-reveal comparison of LEM8za protects the fine support of U and couples its completed hidden configurations, rather than output bonds at an inner target. The proof of the separator and all three failure categories is identical for this hidden target; on success sample the protected fine variables and their independent removed gauge coordinates identically. Its augmented support and complete output observations fit the larger finite hidden trial of R552ayr2. Averaged TV of the primitive support's posterior marginals is therefore at most delta_loc with the superpower stage rates CMV7a, provided the observation halo and convex-window assumptions hold. The comparison for the shifted primitive follows by translation, or by the same collar test.

Write w=(1-tau_{-2})U and g=E[w|Y|Omega]. With the preceding actual conditional comparisons and 0<=U,G_0<=1,

    E|g-h| <= 2 delta_loc,       -1<=g,h<=1.                    (1)

The expectation is under the actual coarse marginal of Omega. The bound is uniform in the bounded primitive, including measurable tests, because the comparison couples the full relevant local fine coordinates. No deterministic support assertion is made for g itself; h is the localized coarse difference.

## 2. Transfer the coarse difference variance to the actual conditional mean

For any conditional sigma-field H, the integrated variance of a [-1,1]-valued variable k is the infimum of E(k-m(H))^2 over measurable centers m in [-1,1]. For g,h in this range, the two squared losses at any common center differ by at most 4|g-h|. Consequently (1) gives

    |E Var(g|H)-E Var(h|H)| <= 8 delta_loc.                    (2)

This includes the trivial H and every individual coarse block exterior in Omega. Write Q_c=v^-4 times the number of coarse side-v cubes meeting Omega; it is a physical-window volume ratio. Summing (2) gives E_c(h)<=E_c(g)+8 Q_c delta_loc, with the normalized coarse marginal form of CMV7.

Suppose the actual coarse difference inequality holds for primitives supported in the admitted inner window region (in particular G_0):

    omega_c Var[(1-tau_{-2})G] <= E_c((1-tau_{-2})G)+epsilon_c,
    0<=G<=1, invariant.                                       (3)

The defect here is uniform for such bounded primitives, rather than an all-function local oscillation norm. It follows from (1)–(3) that

    omega_c Var(g) <= E_c(g)+epsilon_c
                                  +8(omega_c+Q_c)delta_loc.    (4)

Thus no pointwise posterior oscillation or full coarse variational premise is needed to use the actual conditional mean in the reverse split. Apply the localized comparison on each auxiliary shifted grid q; choose their finite observation windows and halo geometry as in CMV7. The conditional mean and localized primitive may depend on q and the regulators. Their range and the stage error estimates are uniform.

## 3. Reverse constant on the difference class

Retain the posterior variance hypothesis of CMV7 at the fine step, with omega_p>0 and global-range defect eta_p O_f^2, and its averaged exterior-independence error Delta in the normalized coarse update sum. For the fine test w, O_f<=2. The exact energy split of CMV7 gives, after averaging the aligned grids,

    E_q E_c(g_q) <= a(E_f(w)-E_q P_q(w)) +12 Delta,

where a is the fourth power of the physical near-side ratio. The fine posterior contribution is bounded by

    omega_p E_q E Var(w|Y^q) <= E_q P_q(w)+4 eta_p.

Divide (4) by a, add the posterior bound, use total variance and cancel the aligned posterior energy. The resulting fine difference inequality is

    omega_new Var(w) <= E_f(w) + epsilon_new,
    omega_new = min(omega_p, omega_c/a),
    epsilon_new = 4 eta_p +
                [epsilon_c+8(omega_c+Q_c)delta_loc+12 Delta]/a.  (5)

The reverse constant retains the energy-splitting advantage. The new two temporal copies do not require enlarging the physical update cube to contain their whole joint support; the fine energy is applied to their common finite marginal as in the original difference criterion.

At successive reverse stages choose the primitive support/observation halos in physical coordinates. From one finer primitive support to the next coarser localized primitive, enlarge by the required mesoscopic observation collar and complete chart supports. Both its original and fixed time translate must fit the chosen coarse observation window. The fixed two-unit translation margin can be included at the start: translating an enlargement commutes with that enlargement, so successive collar additions around the primitive and its translate are the same small physical widths, not an additional two-unit growth per stage. Fine marginal windows, observation windows, bisection collars and near-update cubes must fit the corresponding geometry of CMV7a. Under its paid rates the mesoscopic collar additions are summable and the constants a telescope as physical cube side ratios.

Equation (5) propagates a difference-only infrared premise rather than a uniform variance bound for unrelated f. Its superpower UV errors are sufficient for a vanishing tail of stage defects when the starting opening tends to infinity and all explicit uniform stage gates apply. A fixed positive error kept at an earlier starting stage still requires a separate estimate.

## 4. One-sided temporal slab at the starting variance test

If the available coarse root premise is R552be (2) on the admitted differences w, conditioned on the separated future pin set S, then its one-sided prediction estimate gives the corresponding unconditioned difference bound. Indeed the difference mean is zero by aligned translation invariance, and total variance adds at most omega_c times the squared conditional-mean norm. In the ordered upper returns, R552be (1) bounds that extra cost by

    omega_c [2/(p+2)]^2,

where p is of order the physical outer radius. Thus a uniform coarse conditional difference BP with a vanishing defect and physical outer radius tending to infinity supplies (3) with vanishing returned defect. This step only uses the distant one-sided temporal data; it cannot be applied to arbitrary complete exterior pins. If used at a starting stage, account for that returned cost in epsilon_c and do not introduce a new temporal prediction defect at every reverse step.

The final R552be evolution criterion likewise needs only o(1) total defect at fixed positive omega. Its positive spectral-energy conclusion eliminates (0,Delta) rather than the zero-energy eigenspace. Therefore the present reverse transfer is compatible with that weaker spectral target and does not require unique vacuum or a full tail-triviality statement. If starting openings and their outer window radii tend to infinity slowly, the finite observation/hidden comparison windows can be chosen within their fitting regions, with only the summable mesoscopic additions above; the fixed-delay order of R552be is preserved.

The outstanding premise is still a uniform positive **infrared difference variance bound** on the required sequence of growing physical windows, with a vanishing root defect including its possible one-sided prediction cost. Neither local positive trial approximation, conditional posterior convexity nor the one-sided prediction estimate proves that root bound. A conclusion of positive spectral gap cannot be drawn just from this propagation result.
