# Lean files of YM-R110s

Compiled one by one with Lean 4.32.0 against the objects of the source at the pin of YM-R110x and against `Clauses.lean` and `SectorWeights.lean` of YM-R110x. All print the axioms propext, Classical.choice, Quot.sound and nothing else.

| File | Content |
|---|---|
| `Majorant.lean` | Clause (C4) of the note. `majorant_valid`: the weights q sup abs(K_i) on the eligible fields satisfy all conditions of `Activities.Valid`. `majorantMoves`: with the same label permutations. `majorant_gas_congr`: if the further tests depend only on the set of flagged sites, so does the cluster sum. `gas_le`: if this set is not empty, the old cluster sum is at most 1/q times the new one |
| `Loud.lean` | `loud Q`: the integral of the density Q over the fields with a large plaquette, after every cluster weight has been replaced by its supremum on the eligible fields. Two facts about the majorant that need no more than `Majorant.lean` |
| `SectorWeightsSharp.lean` | Proposition 8 of YM-R110x at **every** level m <= N instead of level 0, with the error 14 P^4 exp(-(1-eta) bar) for any 0 < eta <= 1/2 (`sectors_keep_level`). `sectors_keep_three_quarters` is the exponent 3/4 that YM-R110xq asks for. YM-R110xv needs it with K copies |
| `SectorFlow.lean` | Equation (1) of YM-R110xv. The density of the finest level, restricted to a sector H and pushed down to level m, differs in L^1 from the density of level m restricted to H by at most 14 P^4 exp(-(1-eta) bar) times the partition function (`flow_sector`). So for a bounded measurable function of the field of level m it does not matter at which level the sector is read (`flow_test`) |
| `LevelClauses.lean` | Hypothesis (S') of YM-R110xq and YM-R110xv as a Lean statement. `LevelClauses A N p m`: the form of the density of level m, with b_m in the bounds, together with the localization clauses (L2), (L3), (L4) of YM-R110xv; (L1) is `Clauses.patch_radius` of YM-R110x, and (L0) is a consequence of `Clauses.symmetric`. `level_clauses`: every selected history satisfies it at every level m <= N. `HypothesisLevels G e`: hypothesis (S) with a first stage that lasts up to the logarithmic scale e(bar). `HypothesisLevels.levels`: the same in the terms of the notes, with all constants chosen before the bar |
| `PushCoupling.lean` | `push_coupling`: one block step at two couplings beta, beta' and two densities g <= exp(D) g'. The logarithm of the pushed density at a point grows by at most D + abs(beta - beta')/beta' (number of coarse links times `shellBill` beta' + log M), if the integral of g' is at most M times its pushed value at this point. Nothing else about the densities enters, and there is no cluster expansion. This is part (b) of (C5) |
| `HypothesisLevels.lean` | `levels_of_simple`: (S') holds for every group with the changed hypothesis `Simple`, for every function e. `sheet_levels`: for the group of the small-torus theorem, with e(x) = 2 log x, that is for all levels m with d_(m-1) < bar^2 |

None of these files is part of the proof of Theorem 1 of YM-R110x. All but `HypothesisLevels.lean` speak about any history of the source that satisfies its conditions; `HypothesisLevels.lean` says that such histories exist.

Three folders, all compiled:

* `vortex`: Lemma 1 of YM-R110sd, a vortex on a given field with small plaquettes.
* `tail`: Proposition (M), the fields with a large plaquette with every cluster weight replaced by its supremum, uniformly in the cutoff.
* `detector`: Lemma 2 of YM-R110sd, the cancellation of the sixteen terms, and their sum for a real history. Its last file proves the statement `OnePage.TheoremStringTension` of YM-R110yb without an open hypothesis.
* `audit`: what the statement and the proof of `string_tension_holds` depend on. `AuditTension.lean` has the expected result in its header, written and committed before the first run; `AuditTension.out.txt` is the output of that run.

**The audit against the expectation.**

1. *Statement:* as expected. The axioms are `Classical.choice` and `Quot.sound`; no constant of the November source; no opaque constant outside Lean and Mathlib. Our own constants come from `Box`, `OnePage`, `InfinitePage` and `TensionPage` only. This list of 34 names is what a person has to read.
2. *Proof:* as expected. The axioms are `propext`, `Classical.choice` and `Quot.sound`; no opaque constant outside Lean and Mathlib; 53,314 constants of the source in 3,183 of its modules (the existence of the histories alone needs 50,281 in 2,951).
3. *Changed definitions of the source:* `YM.Gauge.Simple` and `YM.RG.Supply.Wait` occur in the proof, the same two as in the release of YM-R110x; none occurs in the statement. The header says "the four others" for the rest of the list of five; only one of these four occurs, here and in the release.
4. *`trivial_controls`:* compiled. From the statement alone it follows that spectra exist on every circle of length at least `6 l` in both sectors, and that the two largest eigenvalues differ on all long circles.
