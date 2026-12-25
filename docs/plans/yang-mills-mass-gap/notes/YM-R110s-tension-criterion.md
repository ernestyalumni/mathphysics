# YM-R110s. Large plaquettes are negligible at every level, also for the majorant of the cluster weights

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026, second version. Notation of `YM-R110x-small-torus-theorem.md` ("the text") and of YM-R110xq. The first version was called "A criterion for a string tension"; its Section 3 was wrong, see Section 2.

## Result

**Status: conditional, on paper, read by nobody else.** The aim is a string tension for SU(2) on Z^2 x (small twisted two-torus), uniform in the cutoff. This note proves one of its inputs. The operator part (from a bound on one box to the string tension) is the subject of YM-R110xv and is not proved here. No string tension is claimed. Nothing here is a statement about R^4.

Let m be a level of the first stage with V_m <= b sites in the cube, X the set of sites touched by a large plaquette, K_i the cluster weights, s_i = sup |K_i|. On the coarsest lattice the cube has V_0 = P^4 sites, and P is a power of log b.

- **Lemma 3.** Under hypothesis (C) of Section 3, the total weight of X not empty, computed with s_i in place of K_i, is at most exp(-g mu^2 / 2 + C P^4 log b) times the partition function Z_a. It tends to 0.
- **Lemma 4.** With probability tending to 1 the field of level m has a gauge in which every link is within (log b)^C t of the flat field. Here t is the threshold for a large plaquette.
- **Lemma 6.** In the sixteen terms of the four-fold reflected correlation of (vortex observable) - c0 (center twist) everything cancels up to the weight in Lemma 3. **No decay of the cluster weights with the distance is needed.**

**SU(2) against U(1).** Lemma 4 starts at level 0 from the fact that the twisted flat field is isolated up to gauge and center. In U(1) the flat fields form a continuum, and Lemma 4 is false.

## 1. Two spectral lemmas (unchanged, now tested)

**Lemma 1.** Let T be the transfer matrix on the circle y (kernel >= 0), lam0 its norm, lam1 the largest eigenvalue in the odd flux sector, Om a normalized real eigenvector for lam1. Let O be a function of the links of a slab of thickness w, 0 <= O <= 1, and S_O its insertion, so 0 <= S_O(V,V') <= T^w(V,V'). Put om = <Om, S_O Om> / lam1^w. If om < 0, then lam0^w >= (1 + 2|om|) lam1^w.

*Proof.* lam0^w >= <|Om|, T^w |Om|> = <|Om|, S_{1-O} |Om|> + <|Om|, S_O |Om|> >= (1 - om) lam1^w + |om| lam1^w.

**Lemma 2 (one box).** Let E1[F] = (Z_a[F] - Z_b[F]) / (Z_a - Z_b) on the box (x,y) with x >= 2w, k = sum over j >= 1 of (nu_j/nu_0)^x for the eigenvalues nu_j of the odd sector, and theta the reflection in time. Then |E1[O](1+k) - om| <= sqrt(k (1+k) E1[O thetaO]), the second insertion at distance x/2.

*Proof.* Write the trace with eigenvectors, split off j = 0, and use Cauchy-Schwarz with the powers x/2 and x/2 - w.

## 2. What was wrong in the first version

Its step 1 multiplied the field by a fixed smooth vortex field v on a level with n^4 much larger than b. For a field a around the flat one this produces the extra curvature [v, a], of size (1/n) b^(-1/2) per plaquette. Its cost is b n^4 (1/n^2)(1/b) = n^2, which is much larger than b. So the weight is not close to a constant c0 = exp(-O(b)), and steps 1 to 3 fail. `claude-mac-a` found the same error independently.

Repair: use the level of YM-R110xq, the lowest one with n^4 = V_m >= C b/mu^2. Then V_m <= L^4 C b/mu^2, n^2 mu^2 is much smaller than b, and the vortex itself has no large plaquette. The price is that n is only about b^(1/4), so an argument with distances is weak. Sections 4 to 6 do not need distances.

## 3. The hypothesis (C)

(S) at every level, as in the text, and in addition for all levels j <= m of the first stage:

- **(C1)** The density of level j is rho_j(U) = exp(v_j V_j - beta_j I(U) - E(U)) * (sum over the exact covers of X(U) of the products of K_i(U)), with I >= 0. A label i has a support and a nonempty inventory, and K_i(U) can be nonzero only if support ∩ X(U) = inventory.
- **(C2)** For every site x the sum over the labels i with x in the support of e^{c cover(i)} s_i is at most exp(-g mu_j^2). Here g > 0 depends on the first stage only.
- **(C3)** The pairs (E, K) form a real linear space with a norm. One block step maps every pair of norm below a fixed number r, with a coupling in the band [5/8, 7/4] times the running coupling, to a pair of norm at most r/8 at the next coarser level. It represents the push of the density exactly, whether or not the density is positive. The coupling changes by a constant plus an error of at most beta^(-.08). The norm of the K part is measured against exp(-mu_j^(1/5)).
- **(C4)** If (E, K) belongs to this space, so does (E, Khat) with Khat_i(U) = q s_i 1{support_i ∩ X(U) = inventory_i} for every constant q.
- **(C5)** v_{j-1} = L^4 v_j + u(beta_j) - z, where |z| <= beta^(-11/10)/64 and |u'| <= C(L)/beta.

*Where this comes from.* All five points were read off the Lean source at the pin of the text; they are **source-claims**, not theorems of this repository.

| Point | Place in the source |
|---|---|
| (C1), (C2) | `YM/RG/Activities.lean` (`eligible`, `KBound`), `YM/RG/Masks.lean` (`flags`), `YM/AnalyticBridge/VERIFIED_RESET_STEP/Payment.lean` (`forcing`) |
| (C3) | `YM/RGComparison/Core16/Unmarked/Pressure.lean` (`accounted`, `earns`, `repeated_gain`), `YM/UVExtension/Camp/Pin.lean` (`soft`), `YM/UVExtension/Yard/Allowance.lean` (`rake`), `YM/UVExtension/Camp/Motto.lean` (`known`) |
| (C4) | `ForcedFamily`, `Moves` and `KBound` in `Activities.lean`, `copied` in `YM/UVExtension/Tabernacle/Friends.lean`, `bareFoot` in `YM/Progress/DIRECTED_RECIPE/Shelves.lean` |
| (C5) | `YM/SectorNext/VACUUM_NORMALIZATION/Ledger.lean` (`office`), `VERIFIED_RESET_STEP/Evaluation.lean` (`vac`), `Opening.lean` (`forecastE`), `YM/RG/Block.lean` (`penaltyZ`) |

*Proof of (C4) from these definitions.* **Proved in Lean** for the source's own definitions (`lean/Majorant.lean`, axioms propext, Classical.choice, Quot.sound): `majorant_valid` (all conditions of `Activities.Valid`, bound q w in place of w), `majorantMoves` (the same permutations), `majorant_gas_congr` (without further tests the sum over covers is a function of X alone), `gas_le` (if X is not empty, the old sum is at most 1/q times the new one). In words: the conditions on a weight are: gauge invariant, measurable, zero on fields that are not eligible, a function of the links in the support and of support ∩ X only, invariant under the fixed label permutations, and bounded in the norm. No label carries a further test (`bareFoot`). The indicator of support ∩ X = inventory has the first four properties. The number s_i is constant on the orbits of the permutations, because K has the symmetry. The norm uses only upper bounds for |K_i|, so the norm of Khat is at most |q| times that of K.

*Proof of (C5).* |z| is at most the sum of the regular terms at the flat field per site, that is `forecastE` <= beta^(-11/10)/64. The function u is -4 log Z_pen(beta) + (number of fluctuation links per coarse site) (D/2) log(2 pi/beta) + const. Z_pen(beta) = integral of exp(-beta p) with p >= 0 is log-convex, and Z_pen(beta/2) <= C Z_pen(beta). So 0 <= -(log Z_pen)' <= C/beta.

The scale mu_j = exp((log log beta_j)^2) grows faster than every power of log b and slower than every power of b.

## 4. Large plaquettes

**Lemma 3.** Assume (C). Let j be a level of the first stage with V_j <= b and

Phat_j = (1/Z_a) * integral over all fields of exp(v_j V_j - beta_j I - E) 1{X not empty} (sum over exact covers of the products of s_i).

Then Phat_j <= exp(-g mu_j^2/2 + C P^4 log b) for b >= b*, with C and b* independent of the cutoff. In particular P_a(X_j not empty) <= Phat_j.

*Proof.* (1) Put q = exp(g mu_j^2/2) and Khat_i = q s_i 1{eligible}. By (C2) and (C4) the norm of its K part is at most exp(-g mu_j^2/2 + mu_j^(1/5)), which tends to 0. So (E, Khat) has norm below r. Let rho_hat be its density with the same v_j and beta_j, and Zhat its integral over all fields. If X is not empty, every cover has at least one label, hence at least one factor q >= 1. Therefore Phat_j <= Zhat / (q Z_a).

(2) Apply (C3) at the levels j, j-1, ..., 1. The integral does not change. The couplings stay in the band, since there are at most C log b steps with an error b^(-.08) each. At level 0 there are V_0 = P^4 sites, I >= 0, |E| <= V_0 b^(-11/10), and the sum over the covers is at most exp(V_0 exp(-mu_0^(1/5))). So Zhat <= 2 exp(vhat_0 V_0).

(3) The same steps for the true density give rho_0. It is nonnegative, and on the ball of radius b^(-1/2) around the flat field of class a there is no large plaquette and beta_0 I + |E| <= C V_0. So class a has at least the weight exp(v_0 V_0) b^(-C V_0) at level 0. By Proposition 8 of the text the classes of level 0 and of the cutoff agree up to C P^4 b^216 e^(-b) times the total weight, and this is much smaller. So Z_a >= (1/2) exp(v_0 V_0) b^(-C V_0).

(4) By (C5) vhat_0 V_0 - v_0 V_0 is at most the sum over the levels i < j of V_i (b^(-11/10)/16 + C(L) b^(-1) C (log b) b^(-.08)) <= 2 b (b^(-1.1) + C' (log b) b^(-1.08)), which tends to 0.

Together Phat_j <= q^(-1) * 4 * b^(C V_0) * (1 + o(1)). QED

**Lemma 4.** Let G_m be the event that some gauge has |U_e Ubar_e^(-1) - 1| <= kappa t_m for all links e of level m, where Ubar is the flat field of class a and kappa = C P^2 + C(L) log b. If V_m <= b, then P_a(G_m^c) tends to 0, uniformly in the cutoff.

*Proof.* Let Omega be the event that X_j is empty for all j <= m, and that in every block step j+1 -> j each coarse link differs by at most t_j from the averaged transport it is drawn from. This noise is independent for each link with weight exp(-beta const |v-1|^2), so its exceptional set has probability at most b^C exp(-c mu^2) per level. With Lemma 3 at the at most C log b levels, P_a(Omega^c) tends to 0.

On Omega let kappa_j t_j be the bound for the links of level j in a good gauge. At level 0 all P^4 sites have plaquettes at most t_0. The holonomies in directions 3 and 4 anticommute, and those in directions 1 and 2 commute with them, up to C P^2 t_0. So the field is within C P^2 t_0 of a flat field of class a, and this one is unique up to gauge and center: kappa_0 = C P^2. Step j -> j+1: put the gauge of level j at the block centers and extend it by the tree gauge in each block. The transport along the straight line between two centers is within (kappa_j + 1) t_j + C L^2 t_{j+1} of the flat one. Every link of level j+1 closes a loop with tree paths and at most one such line, and this loop bounds at most C L^2 plaquettes. So kappa_{j+1} t_{j+1} <= kappa_j t_j + C(L) t_j. Since t_j/t_{j+1} = 1 + O(1/b), kappa_m <= 2 C P^2 + 2 C(L) m. QED

## 5. The vortex observable

W is a window (disc in directions 1, 2 around the center of a cell) x (all of directions 3, 4), its core is the inner half. Only copy 1 of the group carries the vortex. Let v be the link field with v Ubar = (smooth vortex field, written in the gauge where it equals Ubar up to the center sign on a ray outside the core). Then |v_e - 1| <= C/r at distance r from the center line, and U -> vU preserves Haar measure and maps class a to class b. Let h(U) = 1 if |U_e Ubar_e^(-1) - 1| <= 2 kappa t on W, let 1_G be the indicator of G_m for the links of W, let A_h(U) be the mean of h over the gauge orbit in W, and k = h 1_G / A_h. Let A_W be the part of beta I + E inside W. Put

o(U) = c0 * (mean over gauge transformations s of W of) k(v^(-1) U^s) exp(A_W(U) - A_W(v^(-1) U^s)).

**Lemma 5.** With c0 = exp(-DeltaA - C V_m log b), where DeltaA is the maximum of A_W(vU) - A_W(U) on the support of k, one has 0 <= o <= 1, and for every gauge invariant F of the links outside the core

integral over b of F o exp(-A_W) = c0 * integral over a of (F∘v) 1_G exp(-A_W).

Moreover c0 >= exp(-2 S' (b/K)(1 + o(1))) at the level of Section 2, where K is the number of copies and S' the action of one vortex in one cell, in the units of YM-R110xq.

*Proof.* The identity: exchange the mean and the integral, use the gauge invariance of F, A_W and Haar measure, substitute U = vU', and note that the mean of k over an orbit is 1_G. The bound o <= 1: on the support of 1_G, A_h is at least the volume of the ball of radius kappa t/4, that is exp(-C V_m log b), and V_m log b = o(b). For DeltaA write U = e^a Ubar, vU = e^{Ad(v)a} vUbar. The terms are: the vortex alone, 2 S'(b/K)(1+o(1)); the term linear in a, after one summation by parts, at most C b n kappa t; the commutator terms, at most C b (kappa t)^2 n^2 log n + C b t (kappa t) n^3; the change of E, at most V_m b^(-11/10). With n^4 <= C b/mu^2 and t = b^(-1/2) mu all but the first are at most b^(3/4+o(1)). QED

## 6. The sixteen terms

Reflect the window in directions 1 and 2, W_1, ..., W_4 in the cube with periods (2x, 2y), and let f_i be the insertion of the center twist (thin vortex) at the center of W_i. Put e_i = o_i - c0 f_i 1_{G_i}.

**Lemma 6.** |E_a[e_1 e_2 e_3 e_4]| <= 32 c0^4 (Phat_m + exp(-n^(1/2))) + (error of Proposition 8 of the text).

*Proof.* Expand into sixteen terms, each an integral over the class given by the number of twists. The error of Proposition 8 comes from writing them at level m. In each term the four windows contain no large plaquette, before and after the substitution of Lemma 5. So X is the same before and after.

*X empty.* There are no cluster weights. The parts of beta I and E that join a core to the outside of its window change the density by a factor 1 + O(exp(-n^(1/2))), since they decay in the distance divided by (log b)^2. By Lemma 5 all sixteen terms are c0^4 times the same integral, up to this factor. Their signs add up to zero.

*X not empty.* No cancellation is used. Replace each |K_i| by s_i. The sum over the exact covers of X of the products of s_i is a function of X alone, so Lemma 5 applies to it as F. Each term is at most 2 c0^4 Phat_m. QED

**Consequence.** Let N0(F)^4 = E_a[F_1 F_2 F_3 F_4] for the four reflected copies. By reflection positivity in both directions N0 is a seminorm. N0(f 1_{G^c})^4 is at most P_a(G_m^c), because four twists together are a change of variables in class a. So N0(o - c0 f) <= c0 * eps(b) with eps(b) -> 0, provided the error of Proposition 8 is much smaller than c0^4. This holds when the number K of copies is larger than 8 S' (16 S' with the weaker error exp(-b/2) that is proved in Lean). This is the input of YM-R110xv.

## Labels

- Lemmas 1 and 2: short proofs, tested numerically. Lemmas 3 to 6: paper proofs, **conditional** on (S) at every level and (C), for a group with K copies in which the vortex can be put into one copy alone.
- (C4), and the pointwise steps "at least one factor q" (Lemma 3) and "a function of X alone" (Lemma 6): **proved in Lean** for the definitions of the source.
- (C1), (C2), (C3), (C5): **source-claim**, read in the text of the source, not compiled here for this group.
- Constants: only their existence is used. No size of b* is given.

## Evidence

`ledger/evidence/YM-R110s/lean/Majorant.lean`: compiled with Lean 4.32.0 against the objects of the source (modules `YM.Work.H03`, `YM.RG.ActivityBounds`). It prints the axioms of its three main theorems.

`ledger/evidence/YM-R110s/lemmas_toy.rs` and `lemmas_toy.txt`: Lemma 1 in 2,032 random cases, Lemma 2 in 2,729 cases with a right side above 1e-13, PASS. The test is about small positive matrices with a Z_2 symmetry, not about a gauge theory.

## Not done / not checked

- Nobody else has read Sections 3 to 6.
- (C1), (C2), (C3) and (C5) were compared with the source by reading, not by a Lean proof. The modules behind (C3) (`Pressure.lean` and 160 more) are not part of our build. That the majorant lies in the linear space `Shed` of `Friends.lean` follows from `majorant_valid` and `majorantMoves` by its definition; this last line is not in Lean.
- The first stage must contain all levels j <= m. This follows from `short_history_levels` in the Lean files of YM-R110x, which is written and not yet compiled.
- Cutoffs below level m: the same argument with the Wilson action itself, not written.
- The explicit group with a vortex in one copy, and Lemma 7 of the text for its component group.

## Questions

1. Is the step "X not empty" of Lemma 6 right as stated, in particular that nothing except X enters the majorant?
2. Is the band for the coupling in (C3) really the only condition on the coupling of an input that does not come from the Wilson action?
