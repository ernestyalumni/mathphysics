# Lean files of YM-R110s

Compiled one by one with Lean 4.32.0 against the objects of the source at the pin of YM-R110x and, for the second file, against `SectorWeights.lean` of YM-R110x. Both print the axioms propext, Classical.choice, Quot.sound and nothing else.

| File | Content |
|---|---|
| `Majorant.lean` | Clause (C4) of the note. `majorant_valid`: the weights q sup abs(K_i) on the eligible fields satisfy all conditions of `Activities.Valid`. `majorantMoves`: with the same label permutations. `majorant_gas_congr`: without further tests the cluster sum depends only on the set of flagged sites. `gas_le`: if this set is not empty, the old cluster sum is at most 1/q times the new one |
| `SectorWeightsSharp.lean` | Proposition 8 of YM-R110x at **every** level m <= N instead of level 0, with the error 14 P^4 exp(-(1-eta) bar) for any 0 < eta <= 1/2 (`sectors_keep_level`). `sectors_keep_three_quarters` is the exponent 3/4 that YM-R110xq asks for. YM-R110xv needs it with K copies |

Neither file is part of the proof of Theorem 1 of YM-R110x. Both speak about any history of the source that satisfies its conditions; whether such a history exists for a given group is the hypothesis (S).
