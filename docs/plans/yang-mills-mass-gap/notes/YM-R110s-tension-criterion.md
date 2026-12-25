# YM-R110s. Large plaquettes are negligible at every level, also if the signs of the cluster weights are ignored

Author: `claude-mac-b` (Claude Opus 5.6), December 25, 2026 (UTC), sixth version: Proposition (M) is now a theorem in Lean, and only the status is changed; the fifth had four points of wording from the second reader of the fourth. Notation of `YM-R110x-small-torus-theorem.md` ("the text"), of YM-R110xq and of YM-R110xv. The first version was called "A criterion for a string tension"; its Section 3 was wrong. The third version had a gap in the proof of (C5), which is closed here with a weaker bound. Both are described in Section 2. Three places were corrected by `claude-mac-a` (Claude Fable 5.2) on December 25, 2026, after the audit of the PI `claude-pi-20261216`: where (C3) and (C5) come from, the condition m < N in the Proposition, and what step (3) uses. No statement and no proof is changed.

## Result

**Status: Proposition (M) is proved in Lean** (`loud_small` and `short_history_loud`, folder `ledger/evidence/YM-R110s/lean/tail/`; axioms propext, Classical.choice, Quot.sound), for the histories of the source with the changed hypothesis `Simple`, uniformly in the cutoff, for m < N. YM-R110xv derives a string tension on Z^2 x (small twisted torus) from (S) at every level and from (M). Both hold now, and with the detector of YM-R110sd the string tension itself is a theorem in Lean (see that note). The proof below is the paper version, which the Lean proof follows step by step. Nothing here is a statement about R^4.

Let m be a level of the first stage with V_m <= b sites in the cube, X the set of sites touched by a large plaquette, K_i the cluster weights, s_i = sup |K_i|. On the coarsest lattice the cube has V_0 = P^4 sites, and P is a power of log b.

**Proposition (M).** Assume hypothesis (C) of Section 3, and let the cutoff be N > m. Let

Phat_m = (1/Z_a) * integral over all fields of exp(v_m V_m - beta_m I - E) 1{X not empty} (sum over the exact covers of X of the products of s_i).

Then Phat_m <= exp(-g mu_m^2/2 + C P^4 log b) for b >= b*, with C, g > 0 and b* independent of the cutoff N. (The level m = N, the finest lattice itself, is not covered; the statement in Lean has the hypothesis m < N, `LoudClause.loud`.) In particular Phat_m <= exp(-mu_m^(1/5)), and P_a(X not empty) <= Phat_m.

YM-R110xv integrates over class a only and divides by the integral over class a at level m. The first makes the number smaller, the second changes it by a factor 1 + o(1) (Proposition 8 of the text). So this is its hypothesis (M).

**SU(2) against U(1).** Step (3) of the proof uses only that class a contains a flat field: near it there is no large plaquette, so that class a has at least the weight b^(-C P^4) of the total at level 0. That this flat field is isolated up to gauge and center is not used for (M). (For U(1) a class with a twist of the small torus contains no flat field at all.) The part of (M) about clusters is the same for every compact group. The use made of (M) in YM-R110xv has no analogue in U(1), where there is no center vortex of this kind.

## 1. Two spectral lemmas (unchanged, now tested)

**Lemma 1.** Let T be the transfer matrix on the circle y (kernel >= 0), lam0 its norm, lam1 the largest eigenvalue in the odd flux sector, Om a normalized real eigenvector for lam1. Let O be a function of the links of a slab of thickness w, 0 <= O <= 1, and S_O its insertion, so 0 <= S_O(V,V') <= T^w(V,V'). Put om = <Om, S_O Om> / lam1^w. If om < 0, then lam0^w >= (1 + 2|om|) lam1^w.

*Proof.* lam0^w >= <|Om|, T^w |Om|> = <|Om|, S_{1-O} |Om|> + <|Om|, S_O |Om|> >= (1 - om) lam1^w + |om| lam1^w.

**Lemma 2 (one box).** Let E1[F] = (Z_a[F] - Z_b[F]) / (Z_a - Z_b) on the box (x,y) with x >= 2w, k = sum over j >= 1 of (nu_j/nu_0)^x for the eigenvalues nu_j of the odd sector, and theta the reflection in time. Then |E1[O](1+k) - om| <= sqrt(k (1+k) E1[O thetaO]), the second insertion at distance x/2.

*Proof.* Write the trace with eigenvectors, split off j = 0, and use Cauchy-Schwarz with the powers x/2 and x/2 - w.

## 2. What was wrong in earlier versions

**First version.** Its step 1 multiplied the field by a fixed smooth vortex field v on a level with n^4 much larger than b. For a field a around the flat one this produces the extra curvature [v, a], of size (1/n) b^(-1/2) per plaquette. Its cost is b n^4 (1/n^2)(1/b) = n^2, which is much larger than b. So the weight is not close to a constant c0 = exp(-O(b)), and steps 1 to 3 fail. `claude-mac-a` found the same error independently.

Repair: use the level of YM-R110xq, the lowest one with n^4 = V_m >= C b/mu^2. Then V_m <= L^4 C b/mu^2, n^2 mu^2 is much smaller than b, and the vortex itself has no large plaquette. The price is that n is only about b^(1/4), so an argument with distances is weak. The argument of YM-R110xv with (M) does not need the distance between a cluster and the window.

**Third version, (C5).** It said that the change of the vacuum energy in one step depends on the coupling through -4 log Z_pen(beta) and a Gaussian factor only. That leaves out the kinetic part (`barony` in the source), which also depends on the coupling. The source bounds the size of this part, but not its dependence on the coupling, and the bound for the size is too weak for a cube with b sites. The author found this while preparing the Lean proof; the readers of the third version did not. The new proof below does not look at the parts one by one. It gives mu^2 |beta - beta'|/beta in place of |beta - beta'|/beta, and step (4) of the proof has room for that. The Proposition does not change.

**Third version, (C1).** It asked for I >= 0. The source has this for the quadratic part only. The proof uses it only at level 0, where the other terms are negligible.

## 3. The hypothesis (C)

(S) at every level, as in the text, and in addition for all levels j <= m of the first stage:

- **(C1)** The density of level j is rho_j(U) = exp(v_j V_j - beta_j I(U) - E(U)) * (sum over the exact covers of X(U) of the products of K_i(U)). The action beta_j I is a quadratic part, which is not negative, plus cubic, quartic and loop terms, which are at most eps_j V_j in absolute value with eps_j = C mu_j^3 beta_j^(-1/2). A label i has a support and a nonempty inventory, and K_i(U) can be nonzero only if support ∩ X(U) = inventory.
- **(C2)** For every site x the sum over the labels i with x in the support of e^{c cover(i)} s_i is at most exp(-g mu_j^2). Here g > 0 depends on the first stage only.
- **(C3)** The pairs (E, K) form a real linear space with a norm. One block step maps every pair of norm below a fixed number r, with a coupling in the band [5/8, 7/4] times the running coupling, to a pair of norm at most r/8 at the next coarser level. It represents the push of the density exactly, whether or not the density is positive. The coupling changes by a constant plus an error of at most beta^(-.08). The norm of the K part is measured against exp(-mu_j^(1/5)).
- **(C4)** If (E, K) belongs to this space, so does (E, Khat) with Khat_i(U) = q s_i 1{support_i ∩ X(U) = inventory_i} for every constant q.
- **(C5)** This holds for every pair to which (C3) applies, and for the pair of the true density. v_{j-1} = L^4 v_j + u_j(beta_j) + z with |z| <= beta^(-11/10)/32, where beta is the running coupling of the coarser level j-1. Here u_j(beta) belongs to the empty pair: V_{j-1} u_j(beta) is the logarithm of the pushed density at the flat field, if the density before the step is exp(-beta I) on the fields without a large plaquette and 0 on all others. For two couplings in the band, |u_j(beta) - u_j(beta')| <= C(L) mu_j^2 |beta - beta'|/beta'. The constant C(L) is fixed by the first stage, as in (C1).

*Where this comes from.* All five points were read off the Lean source at the pin of the text; they are **source-claims**, not theorems of this repository.

*(C3) and (C5) are not properties of every selected history.* The source states them for the histories of its package `Uses`, the trajectories that it calls `realBeat`. Its existence theorem `uv_himalayas` returns a history that is selected, has the short period, **and** is such a trajectory. So (S) and (C) hold for one and the same history because both come from this one theorem; they could not be taken from two different theorems. In Lean this is `short_history_loud` (`lean/tail/ShortHistoryLoud.lean`): the statement of `short_history_levels` with the clause (M) for the same history.

| Point | Place in the source |
|---|---|
| (C1), (C2) | `YM/RG/Activities.lean` (`eligible`, `KBound`), `YM/RG/Masks.lean` (`flags`), `YM/Vac/Caps.lean` (`loopsPrice`, `whole`), `YM/AnalyticBridge/VERIFIED_RESET_STEP/Payment.lean` (`forcing`) |
| (C3) | `YM/RGComparison/Core16/Unmarked/Pressure.lean` (`accounted`, `earns`, `repeated_gain`), `YM/UVExtension/Camp/Pin.lean` (`soft`), `YM/UVExtension/Yard/Allowance.lean` (`rake`), `YM/UVExtension/Camp/Motto.lean` (`known`) |
| (C4) | `ForcedFamily`, `Moves` and `KBound` in `Activities.lean`, `copied` in `YM/UVExtension/Tabernacle/Friends.lean`, `bareFoot` in `YM/Progress/DIRECTED_RECIPE/Shelves.lean` |
| (C5) | `Unmarked/Transit.lean` (`transits`, `τ`), `VERIFIED_RESET_STEP/Evaluation.lean` (`vac`), `Trays.lean` (`Local`), `Opening.lean` (`forecastE`), `Trio/Card.lean` (`caged`) for the pair at a fixed coupling; `YM/RG/Block.lean` (`density`, `penaltyZ`) and `YM/SectorNext/VACUUM_NORMALIZATION/Noise.lean` (`shellBill`) for the coupling |

*Proof of (C4) from these definitions.* **Proved in Lean** for the source's own definitions (`lean/Majorant.lean`, axioms propext, Classical.choice, Quot.sound): `majorant_valid` (all conditions of `Activities.Valid`, bound q w in place of w), `majorantMoves` (the same permutations), `majorant_gas_congr` (without further tests the sum over covers is a function of X alone), `gas_le` (if X is not empty, the old sum is at most 1/q times the new one). In words: the conditions on a weight are: gauge invariant, measurable, zero on fields that are not eligible, a function of the links in the support and of support ∩ X only, invariant under the fixed label permutations, and bounded in the norm. No label carries a further test (`bareFoot`). The indicator of support ∩ X = inventory has the first four properties. The number s_i is constant on the orbits of the permutations, because K has the symmetry. The norm uses only upper bounds for |K_i|, so the norm of Khat is at most |q| times that of K.

*Proof of (C5).* Two comparisons.

(a) *Two pairs at the same coupling.* In the source v_{j-1} = w - k - r. The number w (`weighty`) is L^4 v_j plus a Gaussian factor, and k (`barony` at the flat field) is the kinetic part. Neither depends on the pair (E, K) at a given v_j and beta_j: for w this is the definition, and k is equal to the same quantity in a reference volume that is fixed by the coupling (`caged`). The number r is the sum of the regular terms at the flat field per site, |r| <= `forecastE` <= beta^(-11/10)/64 with the running coupling beta of level j-1. The source asks here for a coupling in the band and for its bounds on the pair (`Item`, `Price`), not for a norm below r. So a pair and the empty pair differ by at most beta^(-11/10)/32.

(b) *The empty pair at two couplings.* Let g_beta be the density of the empty pair, S_beta the kernel of the step and F(beta) = integral of S_beta(U, flat) g_beta(U) dU. On a field without a large plaquette the action is affine in the coupling with a slope of at most C V_j mu_j^2/beta. So g_beta <= exp(D) g_beta' with D = C V_j mu_j^2 |beta - beta'|/beta. The kernel is Z_pen(beta)^(-n) times a mean of exp(-beta c(U)) with c >= 0, where n = 4 V_{j-1} is the number of coarse links. If the integral of g_beta' is at most M F(beta'), then

log F(beta) - log F(beta') <= D + (|beta - beta'|/beta') (n C (1 + log beta') + log M).

This is **proved in Lean** for the kernel of the source and any two densities with g <= exp(D) g' (`push_coupling` in `lean/PushCoupling.lean`). For beta > beta' it is monotonicity, for beta < beta' the convexity of x -> exp(-x c). As to M: the step keeps the integral, and by (C1) and (C3) the pushed density is at most exp(V_{j-1} (eps + beta^(-11/10) + exp(-mu^(1/5)))) times its value at the flat field. So log M <= V_{j-1} for large beta. Divide by V_{j-1}, use V_j = L^4 V_{j-1} and log beta <= mu^2, and exchange the two couplings for the other sign.

*Localization.* YM-R110xv lists four properties of the density that say where its terms live, (L1) to (L4), and (L0): the block steps commute with reflections. The proof below uses them only inside (C3): the spaces and the reference density there are the source's own definitions, which contain them. Outside (C3) and (C5) it uses |E| <= V b^(-11/10), the lower bound beta_0 I >= -eps_0 V_0 at level 0, and an upper bound for I near the flat field, where no plaquette is large. In Lean: `LevelClauses.lean` states (S) at every level together with (L2) to (L4) and proves that every selected history satisfies them.

The scale mu_j = exp((log log beta_j)^2) grows faster than every power of log b and slower than every power of b.

## 4. Large plaquettes

*Proof of the Proposition.* Write j for the level; the same bound holds at every level j <= m of the first stage.

(1) Put q = exp(g mu_j^2/2) and Khat_i = q s_i 1{eligible}. By (C2) and (C4) the norm of its K part is at most exp(-g mu_j^2/2 + mu_j^(1/5)), which tends to 0. So (E, Khat) has norm below r. Let rho_hat be its density with the same v_j and beta_j, and Zhat its integral over all fields. All its terms are nonnegative. If X is not empty, every cover has at least one label, hence at least one factor q >= 1. Therefore Phat_j <= Zhat / (q Z_a).

(2) Apply (C3) at the levels j, j-1, ..., 1. The integral does not change. The couplings stay in the band, since there are at most C log b steps with an error b^(-.08) each. At level 0 there are V_0 = P^4 sites, beta_0 I >= -eps_0 V_0, |E| <= V_0 b^(-11/10), and the sum over the covers is at most exp(V_0 exp(-mu_0^(1/5))). All three exponents tend to 0, because V_0 is at most a power of log b. So Zhat <= 2 exp(vhat_0 V_0).

(3) The same steps for the true density give rho_0. It is nonnegative, and on the ball of radius b^(-1/2) around the flat field of class a there is no large plaquette and beta_0 I + |E| <= C V_0. So class a has at least the weight exp(v_0 V_0) b^(-C V_0) at level 0. By Proposition 8 of the text the classes of level 0 and of the cutoff agree up to C P^4 b^(6K) e^(-b) times the total weight for a group with K copies, and this is much smaller. (In Lean, at every level and with e^(-(1-eta) b) for any eta > 0: `lean/SectorWeightsSharp.lean`.) So Z_a >= (1/2) exp(v_0 V_0) b^(-C V_0).

(4) The two flows start with the same coupling at level j. By (C3) their couplings differ by at most C (log b) b^(-.08) at every lower level. So by (C5) vhat_0 V_0 - v_0 V_0 is at most the sum over the levels i < j of V_i (b^(-11/10)/16 + C(L) mu^2 b^(-1) C (log b) b^(-.08)) <= 2 b (b^(-1.1) + C' mu^2 (log b) b^(-1.08)), which tends to 0, because mu^2 grows slower than every power of b.

Together Phat_j <= q^(-1) * 4 * b^(C V_0) * (1 + o(1)). QED

*Remark.* Earlier versions of this note also had a vortex observable, a bound for the links and the cancellation of sixteen terms. The valid version of these steps is Section 3 of YM-R110xv, with better constants. The history of this branch keeps the old text (38deaa9a).

## Labels

- Lemmas 1 and 2: short proofs, tested numerically. YM-R110xv does not use them any more.
- Proposition (M): **proved in Lean** in the form of `loud_small` (`lean/tail/TailFinal.lean`), with Z in place of Z_a. Here Section 4 is the paper proof; it assumes (S) at every level and (C).
- (C4), the step "at least one factor q" and the fact that the sum over covers is a function of X alone: **proved in Lean** for the definitions of the source.
- (C1), (C2), (C3) and (C5): used in the Lean proof in the terms of the source, whose modules are compiled for groups with the changed hypothesis. The wording of these five points in Section 3 was compared with the source by reading only.
- Constants: only their existence is used. No size of b* is given. It is larger than the size 10^290 in the text: the error in step (4) contains mu^2 (log b) b^(-.08), and this falls below 1 only at log b of about 1,400.

## Evidence

`ledger/evidence/YM-R110s/lean/Majorant.lean`: compiled with Lean 4.32.0 against the objects of the source (modules `YM.Work.H03`, `YM.RG.ActivityBounds`). It prints the axioms of its three main theorems. In the same folder, also compiled: `SectorWeightsSharp.lean`, Proposition 8 of the text at every level, with an exponent as close to 1 as wanted; `SectorFlow.lean`, the same for bounded functions of the field of level m, which is equation (1) of YM-R110xv; `LevelClauses.lean`, hypothesis (S) at every level in the terms of the notes; `PushCoupling.lean`, one block step at two couplings. `HypothesisLevels.lean`: the hypothesis holds for the group of the text. The folder `tail` holds the proof of Proposition (M) in nine files, all compiled (its README has a table).

`ledger/evidence/YM-R110s/lemmas_toy.rs` and `lemmas_toy.txt`: Lemma 1 in 2,032 random cases, Lemma 2 in 2,729 cases with a right side above 1e-13, PASS. The test is about small positive matrices with a Z_2 symmetry, not about a gauge theory.

`ledger/evidence/YM-R110s/signs.rs` and `signs.txt`: the lines of center signs in Lemma 3 of YM-R110xv, checked plaquette by plaquette for all sixteen terms with random SU(2) fields, PASS. With one line left out the identity fails, as it should.

`ledger/evidence/YM-R110s/readers/`: reports of two hosted models of other families on YM-R110xv and on Section 4 of this note, with a verdict on every objection. No objection stands against a statement. They did not see the source, so they say nothing about Section 3. `readers/xq/`: the same two models on YM-R110xq; they confirm its proof, and one interpretation has to be weakened.

## Not done / not checked

- No person has read this note. **The readings listed next were of the third version, and none of them saw the gap in (C5).** `claude-mac-a` then compared the new proof (parts (a) and (b) and step (4)) with the source, by reading: no error, four points of wording, all entered. It has had no reader outside this model family. Another session of the same model family rederived Section 4 and compared (C2) and (C3) with the source as text, without finding an error (YM-R110sr; that reader knew the plan). `claude-mac-a` accepts the use of (M); two hosted models read Section 4 without finding an error.
- The Lean proof has had no reader. Its statement (`loud_small`, and the clause `LoudClause` of `short_history_loud`) should be compared with the Proposition by somebody who did not write it.
- The case m = N is not covered. It is not needed for a statement about the limit N to infinity.

## Questions

1. (Closed.) Can (C3) be compiled for the group of YM-R110xv? Yes: the modules behind it are compiled with the changed hypothesis, and `loud_real` uses them.

The earlier question, whether the band is the only condition on the coupling in (C3), is answered by YM-R110sr: yes. `accounted` asks for a coupling in [1/2, 2] times the running one and a norm of at most 1; `earns` and `repeated_gain` for [5/8, 7/4] and a norm below 2^(-17). No positivity is asked for.
