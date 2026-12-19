# YM-R552ayr2 — Good-domain finite-window trial from the repaired native density

## Proposed bridge

R552az gives a native mean collar estimate directly. For a different use, the local lower density from R552ay can also produce a finite-window local Gibbs trial retaining the actual distribution of its exterior collar. Such a trial is close in total variation to the actual finite-window marginal, by a packing chain rule for relative entropy. One additional choice in the repair is necessary: the classification threshold Y should be above the good posterior chart's maximal plaquette chord. Otherwise the lower trial's penalty for large Y-components can be nonsmooth even inside the healthy mask chart.

Below we justify that threshold change, the finite-window trial construction, and its relation to LEM8za and finite-window posterior bisection. The result remains conditional on the R552aw–az paper estimates and the local good-window convex Hessian comparison (CM6 and subsequent work). It does not itself close the physical-scale variance recursion.

## 1. Raise the auxiliary repair threshold

Write b_0=hatBeta, P for the November monitor, theta=P/sqrt(b_0) for the native mask threshold. R552aw gives joint site-tail estimates at arbitrary z<=theta, from its explicit (1) and (6). Its ordinary good-curvature choice z_0=sqrt(P/b_0) yields xi>=P^(1-o(1)) under the paid coefficient hypotheses of R552ba. In the CM6 good posterior chart the native predictor witnesses yield an admissible link-log radius u>=C_(L,J) z_0, with C_(L,J) polylogarithmic in b_0 on the paid stages, and an observed curvature cutoff delta of the comparable adjacent-stage scale. Along the good chart its fine plaquette chords are bounded by a fixed multiple of u+delta, hence P^(1/2+o(1))/sqrt(b_0) under these gates.

The lower reference exp(Phi-B) of R552az uses both the small-component log shares and the penalty K N_large. With the original Y threshold z_0, N_large might change within this chart even if every input plaquette is below theta and there are no actual flags. Thus one cannot drop the gas/error part just from the healthy mask condition. Instead redo R552ay with

    z_R = P^(3/4)/sqrt(b_0) = theta/P^(1/4),

using Y_R = sites incident to a plaquette with chord>z_R. Then

    max good-chart plaquette chord < z_R < theta

eventually on the paid polylog coefficient and adjacent-scale gates. The exact constants in the admissible good chart must satisfy this strict bound; the separation factor is P^(1/4-o(1)).

Every step of R552ax–ay still holds with this modified threshold. In the cubical filling q_R=ceil(z_R^-1/2) decreases and the fixed filling curvature constant satisfies C z_R<theta. The bound K_R for changes of at most 64(2q_R+1)^4 |C| links therefore decreases relative to the original R552ay choice. The graph cutoff L=ceil(exp(P^(1/3))), range r=hL, size cutoff m_*=ceil((1+s)^2), and floor a=exp(-kappa_0 L/16) remain the same. In particular K_R m_*=o(L), 4r>10q_R, and all support radii are d_ref=e^{o(s)} with logarithm O(P^(1/3)) up to smaller paid factors. The small-component isolation, large-component repair and short/long resource comparison depend only on these inequalities and on the unchanged fact that all actual flags at theta are in Y_R. No new factorization is needed.

At threshold z_R, R552aw (1) has beta z_R^2 of order P^(3/2), while beta theta^2 is of order P^2. Under the same polylogarithmic coefficient gates its positive term is at least P^(3/2-o(1)). The subtraction B_0(65D)^4 does not depend on this z and stays smaller, so its joint tail is stronger than at z_0. Counting connected Y_R components against the same graph degree with log O(P^(1/3)) therefore still gives an expected local large count satisfying R552ay (7), or better. The pointwise log envelope and both entropy proofs of R552az apply verbatim with Y_R.

Let gamma_R be the normalized local lower density from this modified repair:

    gamma_R proportional to exp(Phi_R - B_R),
    B_R=M(Delta+2a)+K_R N_large,R.

It is positive and has finite interaction diameter d_ref, with

    M^-1 KL(nu || gamma_R) <= 2 b_k,                             (1)

where b_k is smaller than every mesh power. Constants are uniform in the later cutoff and fitting periods as in R552az. For the posterior chart, allocate the log g_C/|C| terms and K_R N_large,R per site of Y_R as in the audited local construction. If every input fine plaquette in the complete read buffer of an inner free region has chord<z_R, then any such site anchoring a log-sum or large-count term reading those free variables is absent from Y_R. The corresponding terms vanish throughout the good chart, including under variation of the free coordinates. Thus the lower trial's local conditional prior action there is exactly the truncated regular path/additive exponent E_*, plus constants and the ordinary conditioned noise terms when used in the native posterior. This is the precise good-window condition needed for CM6. Enlarging the read buffer by the full d_ref is essential; merely leaving a good core would permit nonlocal gas penalty factors anchored outside.

## 2. From per-site KL to a local trial with the actual boundary marginal

This step applies to any finite-range positive reference with (1), not just the chosen gas comparison. Let nu be the actual fine input on a large fitting periodic torus of M sites. Let I be a rectangular interior window of the desired enlarged hidden size, side w_f=e^{O(s)}, and C_I its exterior interaction collar of width at least d_ref. The window includes whole local cell supports and sufficient room for all future observation and separator tests. Pack disjoint translations of the combined I+C_I box with enough separating space that no reference interaction reads two interiors. For sufficiently fitting periods the number p of such boxes is at least M/[C(w_f+2d_ref)^4] (with the appropriate rectangular generalization). Let U be the complement of all interiors.

By finite-range factorization,

    gamma_R((I_i)_i | U) = product_i gamma_R(I_i | C_i).

The KL chain rule, dropping nonnegative terms, and then splitting the joint conditional KL to this product of kernels give

    KL(nu || gamma_R)
      >= E_nu_U KL(nu((I_i)_i|U) || product_i gamma_R(I_i|C_i))
      >= sum_i E_nu_U KL(nu(I_i|U) || gamma_R(I_i|C_i))
      >= sum_i E_nu_Ci KL(nu(I_i|C_i) || gamma_R(I_i|C_i)).       (2)

For the second inequality one subtracts the KL of the actual conditional joint to its own product of conditionals. The third follows by convexity in the first argument on averaging over U given C_i. In particular at least one packed window has the last expected conditional KL at most C(w_f+2d_ref)^4 b_k. Actual nu is translation invariant. One may translate that favorable reference interior/collar kernel to the desired window; its support and all local numerical estimates are unchanged. Alternatively gamma_R is translation invariant by the history's address Moves, invariant cover cutoff, translation-covariant Y_R-components and their local log shares, so all summands already agree. This step makes no claim that a small specific KL controls all full-exterior conditional KLs.

On the selected I+C_I define the trial

    tilde_lambda(dC_I,dI)
                  = nu_CI(dC_I) gamma_R(dI | C_I).

Its boundary marginal is the actual one. Comparing to the actual full marginal on this window, the KL chain rule gives exactly the conditional KL just bounded. Hence

    TV(nu_{I+C_I}, tilde_lambda)
          <= C (w_f+2d_ref)^2 sqrt(b_k).                          (3)

This is smaller than every mesh power, because b_k has that property at the fixed stage and w_f=e^{O(s)}. It is uniform over the fitting later-cutoff and period regulators used in the packing. At each finite regulator, conditional densities exist and are positive; no thermodynamic conditional measure is invoked.

The local trial factorization inside I is exact. Its density relative to product Haar is the product of all reference factors meeting I, times a factor supported entirely on C_I (the actual boundary density divided by the conditional reference normalizer, with any pure exterior terms absorbed). This boundary factor can be highly nonlocal within C_I and is retained, rather than replaced by fixed or independent pins. Conditional on its boundary, the trial interior keeps exactly the reference local Gibbs specification. Any future separator whose full interacting support is in the protected interior of I can use that local factorization, with the arbitrary boundary factor residing wholly to one side or conditioned on common exterior pins.

The fine window can be chosen as a union of aligned native cells with endpoint margins for their root-tree gauges. In the comparisons on its protected interior, root-preserving gauge transformations are identity outside their entire cells and leave the boundary factor unaffected. The local gauge-fixed active variables and the source tag lift are obtained by the same measurable transformation and conditional sampling in both actual and trial laws. Equivalently apply the partial native observation law to the needed hidden input support. All observed output bonds of the target coarse window and all tested latent neighborhoods have their complete native fine/frame/connector supports inside the enlarged hidden window. Unneeded site/bond tags and observation noises integrate to one, as in Block.chosen and noise_mass. By the data-processing property of TV, (3) gives the same finite-window error for the joint gauge-fixed hidden variables, the necessary latent source tags, and the specified native observations generated by this identical kernel. No comparison of global full-conditionals on arbitrarily large tori is needed.

## 3. Application to reset-free event reveal

Use the modified trial from Sections 1–2 for the input to the native coarse step. Choose all compared observed regions and test windows within the enlarged I, with full read margins of d_ref, the native predictors, and the local convex proof. Pick the mesoscopic tile side ell much larger than d_ref and the inverse convex comparison rate as needed; one may take log ell=O(P^(1/3)) times fixed paid factors for the interaction diameter. The CM6 local Hessian hypothesis and the massive convex comparison then give the conditioned good-window TV of LEM8za (2), since on that whole window the correction terms of gamma_R reading the inner free variables all vanish. The history's possible nonlocal boundary factor is outside the test zone. True-window event constraints restrict to common product balls and do not change this specification. The native good-branch tags are uniform in the full buffer.

Intrinsic fine-chart and observed-window failures are paid under the completed actual hidden/output marginal by R552aw at the two neighboring stage scales z_0, and the all-tag local witness/noise comparison of LEM8za Section 5. The repair threshold z_R is only used to choose the local lower reference; the failure witnesses still use the lower z_0. With the paid polylog constants and the stated good-chart choice, their joint witness exponent is at least P^(1-o(1)), dominating the log of the number of candidate witnesses in a window of scale ell. Under the trial coupling transfer the *global bad-path event* once from the actual hidden/output marginal using (3), exactly as in LEM8za. The random-failure category is uniformly small conditional on the sampled true-window events by the convex comparison. Since the physical collar width grows as e^s while ell=e^{o(s)}, the resulting path exponent and the finite-window comparison are smaller than every mesh power. This supplies the averaged coupling estimate whenever that event-reveal geometry and the required Hessian premises apply, not merely an influence estimate of one observed bond.

## 4. Lateral common pins and outward coupling in a finite bisection region

For use of the posterior bisection argument CMV6 on a finite hidden region Lambda, condition on an observed output window containing a physical halo of Lambda and on any common augmented pins in Lambda minus the rectangular split region R. The two complementary parts A,B of an overlapping split are at distance at least the overlap width. Compare the hidden posterior with additional A pins from an actual conditional draw to the posterior without those pins. This is the conditional pair of CMV6 (1), with its observations and common pins restricted to the specified finite marginal.

The reset-free method handles the lateral common pins as follows. The next tested block may contain both free and previously fixed fine coordinates. Its event G_W tests all fine values in its full good-window support, including the fixed ones. A bad fixed common pin makes the event false and is therefore an intrinsic failure, charged under the actual completed marginal; no uniform small-pin conditional probability is needed. When G_W is true, any fixed tag reading a free coordinate in the convex comparison has its full relevant fine support good. Its likelihood/predictor branch is deterministic, and its pin merely fixes an unused uniform tag. Thus the convex conditional specification and TV estimate hold on the free coordinates, with all common good pins and product-ball constraints included.

To avoid a path around the lateral edge of the split, explore **outward** from a buffered neighborhood of A, through a collar of thickness a fixed fraction of the overlap width in the full hidden window. Let B be outside the protected outer boundary of this collar. The collar can extend outside Lambda; those fine variables are unpinned, included in the enlarged trial, and are observed through the additional output halo needed for its good-chart conditions. The initial infected set contains A and its required support margin, and all differing pins and noncommon revealed event supports are absorbed into it. An elementary factor cannot cross a successful common augmented separator around this infected region, including via outside Lambda. On success the conditional exterior laws coincide, since the only distinguishing original pins were on A and every other noncommon constraint is inside. Couple the exterior completion, hence B, identically. Common lateral pins do not impede the factorization. A failed exploration requires a seed path crossing the specified width, with the same path-fraction estimates.

This proves, via LEM8za, a superpower bound on the mean conditional TV of B given H,A versus B given H for these finite-window conditionings, when the physical overlap has positive fixed width and all test windows and their required observations fit the stated halo. The marginal law of (A,B,H) is a projection of the compared hidden-output finite-window laws; the mean conditional TV changes by at most six times their whole-window TV as in LEM8za Section 4. No bound for conditioning on the entire torus exterior follows from (3). A slab restricted only to Lambda without the observation halo could allow a bypass through unobserved exterior variables; the global outward separator is required here.

A finite-window bisection and inter-stages variance comparison still have to choose their observation and hidden halos consistently through the iterative construction, retain the true boundary mixture, and verify the corresponding root/coarse variance input. The present result supplies the finite-window local reference comparison and the posterior mixing estimates conditional on the convex-window hypotheses.
