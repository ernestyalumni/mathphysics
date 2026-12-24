# YM-GLUE15. The one-box criterion is an open condition on the action

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026 (UTC). Packet YM-GLUE15, branch `ym/YM-GLUE15-claude-mac-open-condition`, on top of YM-GLUE14. Definitions of the schedule, the cone, F_l, F_l^+, r, R = rT and R_T are those of YM-GLUE4, section 1.

## Result

YM-GLUE4 shows: if R_T < 1 for a finite-range gauge-invariant action S_0, correlations decay uniformly in the volume. A renormalization step never returns such an action. It returns one with exponentially decaying terms of every range, known up to an error. This note shows that the criterion survives.

**Theorem.** Let R_T(S_0) < 1 and kappa > 0. There are eta_0 > 0, lambda > 0 and C, which depend only on S_0, T, the schedule and kappa, with the following property. Let S = S_0 + V, V = sum_X V_X gauge invariant, V_X a continuous function of the links in X, and

    ||V|| := sup_l sum over X containing l of e^{kappa diam X} sup|V_X| <= eta_0,

where distances and diameters are those of the torus (section 1).

Then on every torus of YM-GLUE4, Theorem 1, for bounded f and g that depend on the links of the sets A and A', f gauge invariant (g need not be),

    |Cov_S(f,g)| <= C |A'| osc(f) osc(g) e^{-lambda d(A,A')}.

So each finite-range action with R_T < 1 for some T has a neighborhood, in this norm, in which clustering is uniform in the action and the volume. No reflection positivity and no transfer matrix is used. This matters, because reflection positivity of a coarse action is not known (YM-R05: not claimed at the unit scale). Section 5 weakens the hypothesis and shortens the proof.

**Use.** The infrared part of a continuum proof can be put as one finite statement: *the renormalized action at some physical scale lies in this neighborhood of an action with R_T < 1.* This is false for U(1) at weak coupling in four dimensions, where the flow stays near the massless fixed line, and it is expected for SU(2). **Neither ingredient is known for SU(2):** no action beyond strong coupling is known to satisfy R_T < 1, and nothing brings the flow into such a neighborhood. The November construction stops far from it, at weak coupling (YM-SYN2, section 1).

## Labels

Theorem: **conjectured** (complete paper proof). Two models of other families, Kimi K3.1 Pro and Gemini 4 Argon, were asked to find an error. Both rederived sections 1 to 4 and found every step correct; the formal repairs they asked for are made (reports in `ledger/evidence/YM-GLUE15/`). Section 5 was written after the reports. `claude-mac-a` (Claude Fable 5.2) read it on December 24 and accepts it; it is complete only together with the paragraph "On G" of section 3. The theorem uses the coupling of YM-GLUE4, Theorem 1, step 1. The paragraph "Use" is an assessment. That high-temperature regions are stable under such perturbations is classical; the point here is that the hypothesis is the one-box criterion and that gauge symmetry is kept. No priority is claimed.

## Evidence

### 1. Dynamics and constants

d is the maximum distance of initial sites on the torus, diam is the diameter in d, h = max_k(1 + diam W_k) <= r. Let eta = ||V||, and for a block W let v_W be the sum of the V_X with X meeting W, so sup|v_W| <= |W| eta. gamma^0_W and gamma^S_W are the conditional laws for S_0 and S.

*Order.* Under V the translates of a block that are updated in one step are not independent. So update them **one after the other** in a fixed order. Each update preserves m_S. For S_0 the order does not matter. Q_S denotes T rounds.

*Two facts.* (a) The density of gamma^S_W with respect to gamma^0_W is at least p_W := e^{-2|W| eta}. So gamma^S_W = p_W gamma^0_W + (1 - p_W) nu_W with a probability kernel nu_W: toss a coin, and use gamma^0_W with probability p_W.
(b) Let U and U' agree at the pins of W for S_0 and differ outside W on a set Delta. Then

    TV(gamma^S_W(.|U), gamma^S_W(.|U')) <= eta sum over l in Delta of e^{-kappa d(l,W)}.

Both laws have the same reference gamma^0_W. The exponents differ by at most D = 2 sum of sup|V_X| over the X that meet W and Delta, so the variation distance is at most tanh(D/2) <= D/2. Every such X contains some l in Delta and has diameter at least d(l,W).

*Weights.* Let 0 < lambda < kappa/2, and let omega > 0 be a function of the links with omega(e) <= e^{lambda d(e,l)} omega(l) for all links e and l. Put d_omega(U,V) = min over gauge transformations g of the sum of omega(e) over the links with U_e != (gV)_e. It is gauge invariant in each argument, and Q_S and all single updates are covariant.
Constants c_i below depend on S_0, T, the schedule and kappa only, and lambda and eta are taken below suitable such constants.

### 2. Lemma (no blow-up)

*Any run of consecutive updates of at most T rounds has Lipschitz constant at most C_2 in d_omega.*

*Proof.* By covariance and a path that changes one link at a time it is enough to start from two configurations that differ at one link. Couple each update: equal outcomes with the largest probability if the S_0-pins agree, arbitrary otherwise. Let D be the expected weight of the differing links at the start of a step.
By (b), a differing link l creates in a block W differences of expected weight at most

    omega(l) |W| e^{lambda (d(l,W) + diam W)} [ 1{l is a pin of W} + eta e^{-kappa d(l,W)} ].

The sum over the blocks of the step is at most c_1 omega(l). Within the step, a difference made in an earlier block acts on a later block only through the second term, because no block contains an S_0-pin of another; the sum over the later blocks is at most c_2 eta times its weight.
So the total new weight Z satisfies Z <= c_1 D + c_2 eta Z, hence Z <= 2 c_1 D if c_2 eta <= 1/2 (all quantities are finite on a torus). One step multiplies the weight by at most 1 + 2 c_1, and there are at most qT + 1 complete or partial steps. QED

*Remark.* The coupling bounds the expected weight of the differing links themselves, without a gauge transformation. In this form the Lemma holds for every family of single-block kernels that satisfies (b), covariant or not. This is used for the modified kernels below.

### 3. Contraction

**Proposition.** For small lambda and eta there is rho < 1 with W_{d_omega}(Q_S(U,.), Q_S(V,.)) <= rho d_omega(U,V) for all U, V and all such omega.

*Proof.* Again let U' = U^{l,u} differ from U at the link l.

*Inner updates.* Let I be the set of updates in the T rounds whose block lies within distance 2R + 1 of l. By YM-GLUE4 it contains all cone blocks and all backward ancestors of the cone blocks and of the links of F_l^+. A block outside I has a link at distance at least 2R + 2. So all its links are at distance at least 2R + 3 - h and its S_0-pins at distance at least 2R + 2 - h >= R + 2. So it is not a cone block, and none of its pins lies in F_l^+, which is within R + 1 of l.

*Modified run.* Q~ is Q_S with one change: an update outside I uses gamma^S_W( . | U#), where U# is the present configuration with all links of F_l^+ replaced by 1. By (b) this changes the law of the update by at most eta times the sum over l' in F_l^+ of e^{-kappa d(l',W)}. All links of W have omega <= e^{lambda(d(l,W) + diam W)} omega(l).
Replace the updates one at a time, use the Lemma for the updates that follow, and sum over all updates outside I:

    W_{d_omega}(Q_S(U,.), Q~(U,.)) <= C_2 c_3 eta omega(l),   and the same for U'.                       (1)

*Coins.* In I toss the coins of (a). Let G be the event that all of them select gamma^0. The number of links updated in I is bounded, so P(not G) <= c_4 eta.

*On G.* Fix the coins. The updates outside I and the updates in I that are not cone blocks never read a link of the reachable sets D_j: the former by the modification, since D_j lies in F_l; the latter because gamma^0 reads only pins, as in YM-GLUE4. So they form a common part that evolves by itself, equally from U and from U'.
The cone blocks use gamma^0. They and the cost read the common part only through ancestors, all of which belong to I and use gamma^0. So the joint law of these variables is that of the S_0 dynamics in the box, and a coupling for S_0 extends as in YM-GLUE4, step 1. The results differ, after a gauge transformation supported on V(F_l), only in F_l^+. So, given the coins,

    W_{d_omega}(Q~(U,.), Q~(U',.)) <= e^{lambda (R+1)} R_T(S_0) omega(l).

*Off G.* Given the coins, couple the updates outside I as in the Lemma, in the form of the Remark, now for the modified kernels, for which (b) holds as well, and the updates in I arbitrarily. The links of the blocks of I are at most c_5 many and have weight at most e^{lambda(2R+1)} omega(l). Differences outside grow by a bounded factor in each step, by the proof of the Lemma with this bounded source added. So the expected weight at the end is at most C_1 omega(l).

Together

    W_{d_omega}(Q_S(U,.), Q_S(U',.)) <= [ e^{lambda(R+1)} R_T(S_0) + c_4 C_1 eta + 2 C_2 c_3 eta ] omega(l).

Choose lambda, then eta_0, so that the bracket is at most rho = (1 + R_T(S_0))/2 < 1. For general U, V take g optimal and change U into gV one link at a time; Q_S is covariant. QED

### 4. Clustering

Let f and g be as in the Theorem. Adding a constant and scaling, 1 <= g <= 2 and osc(g) = 1. Put m^g = g m_S/m_S(g). Then |Cov_S(f,g)| = m_S(g) |m^g(f) - m_S(f)| <= 2 |m^g(f) - m_S(f)|.

Take omega(e) = e^{-lambda d(e,A)}. If f(U) != f(V), then for every gauge transformation U and gV differ at a link of A, where omega = 1. So |m^g(f) - m_S(f)| <= osc(f) W, W := W_{d_omega}(m^g, m_S).

An update of a block that does not meet A' preserves m^g, because g does not depend on that block. An update of a block W that meets A' changes only links of W, whose weights are at most e^{-lambda(d(A,A') - diam W)}. In T rounds at most qT|A'| updates are of this kind. By telescoping and the Lemma

    W_{d_omega}(m^g Q_S, m^g) <= C_2 c_6 |A'| e^{-lambda d(A,A')}.

Since m_S Q_S = m_S, the Proposition gives W <= C_2 c_6 |A'| e^{-lambda d(A,A')} + rho W. W is finite on a torus. So W <= C_2 c_6 |A'| e^{-lambda d(A,A')}/(1 - rho). QED

### 5. A weaker hypothesis and a shorter proof

Let m be a gauge-invariant probability measure on the configurations of a torus, with gauge-covariant conditional laws gamma_W( . |U) of the links of W given the others, for the blocks W of the schedule. Suppose

- (a') TV(gamma_W(.|U), gamma^0_W(.|U)) <= eta for all W and U,
- (b') TV(gamma_W(.|U), gamma_W(.|U')) <= eta sum over l in Delta of e^{-kappa d(l,W)}, if U and U' agree at the S_0-pins of W and differ outside W on the set Delta.

*Then the conclusion of the Theorem holds for m if eta is below a constant that depends on S_0, T, the schedule and kappa only.* The norm condition implies (a') and (b') with a constant times eta. So only the conditional laws of single blocks matter, not an expansion of the action.

*Proof.* The Lemma and section 4 use only (b') and the invariance of m under its own updates. For the Proposition change Q_S in two ways: an update outside I uses gamma_W( . |U#), and an update in I uses gamma^0_W( . |U). One change costs in variation at most eta times the sum over l' in F_l^+ of e^{-kappa d(l',W)}, or eta, and only links of W can then differ. Replace the updates one at a time, the changed updates first and the true ones after them. The Lemma bounds the effect of the true ones, and the number of updates in I is bounded. So the changed run Q^ satisfies

    W_{d_omega}(Q_S(U,.), Q^(U,.)) <= C_2 (c_3 + c_7) eta omega(l),   and the same for U'.

In Q^ every update in I uses gamma^0. The paragraph "On G" applies to it without coins:

    W_{d_omega}(Q^(U,.), Q^(U',.)) <= e^{lambda (R+1)} R_T(S_0) omega(l).

The triangle inequality gives the contraction with the bracket e^{lambda(R+1)} R_T(S_0) + 2 C_2 (c_3 + c_7) eta. QED

*What it does not cover.* Both conditions are uniform in the pins. The coarse density of the November source contains masks and a gas of flagged regions (YM-R05), so its conditional laws are not close to those of a fixed finite-range action when the pins are rough. A version with exceptional pins, as in Theorem 2 of YM-GLUE4 and Theorem A of YM-GLUE13, is needed for it.

## Not done / not checked

- The constants were not computed. eta_0 is small like the inverse of the number of links in a box of side 4rT, times inverse powers of the growth constants. A quantitative form would be needed for a real use.
- The theorem speaks about the renormalized field. To transfer the decay to the original lattice one also needs that conditional expectations of local observables, given the renormalized field, are local up to exponential tails. That is a statement about the ultraviolet part.
- A version for exceptional pins (end of section 5).

## Questions

1. Is there an action with couplings beyond the Wilson term, near the renormalized trajectory at a scale where a^2 sigma is of order one, for which R_T < 1 can be proved with a small box? The benchmark 2.3898 has a^2 sigma near .08, which makes every box large; a coarser effective action would need a smaller one.
2. For Theorem A of YM-GLUE13 the argument of section 5 should apply, with (a') and (b') for good pins only and the escape estimate for the true dynamics. Not written.
