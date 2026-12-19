# YM-CAL1 — Native stage entrance freedom and physical mesh-scale defect budgets

## Result

The November calendar permits arbitrary additional finite entrance requirements at each already chosen stage. One can request a large enough reference coefficient to absorb fixed-L,J constants from a one-step compact posterior construction. This is a numerical scheduling capability of the source. Applying it to a produced family requires threading the strengthened requests through the actual producer, and a uniform physical-scale estimate remains necessary.

The source's existing monitor allowances have slower decay than any fixed positive power in the physical mesh. The ratio of the logarithmic coupling to the logarithmic inverse mesh is unchanged by delaying a stage.

## 1. Source entrance mechanism

Use the source OpenAI-YM-20261104 pin c1bb5a5566b2bad9d593980d470439f815895317. The numeric API is in Price/Intent.lean lines 86--162, Push/PRICE_COMPILER/Post.lean lines 33--86, Price/Length.lean lines 19--37 and 86--106, and PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors.lean lines 25--39 and 109--135.

First fix the kernel, stage profile, block factors and protection parameters in that order. The Delays structure then allows arbitrary entrance functions betaEntry(j), scaleEntry(j,bar) and volume constants. DelayLe means componentwise larger requests. The theorem delay_extra on lines 74--86 explicitly takes any family F_j(x) eventually true as x->infinity for each fixed j, and any analogous scale requirement f_j(bar,s). It produces larger Delays with each requirement satisfied when its entrance threshold is met. It uses an ordered envelope, so all fixed finite requests can be combined. The first plateau's beta bound is paid through Bar.exists_above with the initial mesh logarithm zero. Wait.engine then constructs the actual calendar satisfying Paid.pays at every step, and Paid.paysHigher above the first plateau, as well as cofinal divisible periods. The numeric exhaustion chooses arbitrarily many repeated intervals of each fixed stage before advancing.

Consequently, suppose a paper one-step result for fixed L_j,J=j yields effective constants A_j>=1 and e_j>0 and some finite radius R_j, and for sufficiently large beta has a defect bound A_j exp(-e_j beta), as in the ordinary-input local reset candidate LEM8y. After fixing L_j and the protection, one can ask for the eventual condition

    A_j exp(-e_j beta) <= 2^-j beta^(-j)

and any finite inequalities comparing beta to R_j and the other stage constants. Each is eventually true at fixed j. These are legal beta-entry requests independent of period and mesh at the time they are placed. Such a request can also absorb fixed additional normal-form derivative constants or polynomial-in-beta neighborhood sizes. The already selected factors L_j remain parameters of the post-L request.

The source's construction call sites have further obligations. For example AllOrder/Construction/Noel.lean lines 47--51 obtains a Delays, a Bar, a Wait, calls a continuation with DelayLe and then uses Wait.engine; its continuation takes the resulting Levels and Paid receipt. A source audit for the actual unselected issued producer must trace the same strengthening through its corresponding continuation. The numeric extension applies to a newly requested admissible calendar; a new issued family requires its own producer construction and identification if equivalence with an already fixed family is needed.

## 2. The physical-scale budget

Write s_k=log(1/a_k), b_0>0 for the fixed source slope constant, and beta_hat(k)=bar+b_0 s_k. RG/History.lean lines 70--77 set

    P_k=exp[(log log beta_hat(k))^2],
    threshold_k=beta_hat(k)^(-1/2) P_k,
    allowance_k=beta_hat(k)^(-11/10),
    forcedAllowance_k=exp[-P_k^(1/5)].

The source itself proves the subpower estimate for P in Vac/Treasury.lean lines 66--77. Since beta_hat is asymptotically linear in s_k, for every fixed eta>0,

    P_k^(1/5)=s_k^{o(1)} = o(s_k^eta).

In particular -log(forcedAllowance_k)/s_k ->0. The regular allowance also has -log(allowance_k)/s_k ->0. A fixed positive power of either allowance, multiplied by a fixed physical inverse-mesh power a_k^-D with D>0, diverges as a numerical majorant. The actual defect may be much smaller; this majorant supplies no vanishing physical-scale error. The monitor allowances alone do not suffice for the superpolynomial condition of R552anrs or for a direct union bound on all links in a fixed positive four-volume.

For a fixed stage j with exponential defect A_j exp(-e_j beta_hat), the numerical product with a_k^-D has logarithm

    log A_j - e_j bar + (D-b_0 e_j) s_k.

When D>b_0 e_j, increasing the duration of that stage makes this expression grow. Finiteness of A_j and positivity of e_j therefore pay fixed-stage local costs via Section 1 but cannot pay an arbitrary physical-volume factor or arbitrary renormalized word degree. If the exponent e_j deteriorates with the stage, a growing-stage bound needs further quantitative structure. The ability to choose a large bar likewise adds a fixed offset and leaves the asymptotic ratio beta_hat/s_k unchanged.

A gain across physically separated scales, such as the discrepancy factor exp[-(s_k-s_l)/8] of R552ak with fixed l, is a genuine mesh power at that stop. A defect from failure probabilities requires its own analogous gain, an estimate in a weaker norm that avoids the physical-volume or word-degree charge, or a verified true mixing inequality at the induced levels. The raw monitor allowance has the rates displayed above.

## 3. Next work

Use the stage entrance freedom in a future producer extension after establishing a well-scoped fixed-stage property and tracing all concrete source continuation contracts. The immediate candidate is to replace the ordinary Wilson prior in LEM8y by the actual intermediate representation on a finite local reset region. An adequate relative-density estimate must compare the actual signed covered gas and regular interactions at the two local configurations.

Independent review should check the numeric APIs at the cited locations, the actual producer dependency chain for larger delays, and the distinction between fixed-stage eventual gates and a uniform physical-scale bound. The one-step posterior and the calendar are separate inputs to the missing physical estimate.
