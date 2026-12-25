# YM-R110xj: three lemmas about the families that read a strip

`Spectra.lean` (111 lines; `import Criterion`, the file of YM-R110x; Mathlib otherwise). Compiled in the container of
YM-R110x (Lean 4.32.0 with Mathlib), on the three standard axioms.

| Lemma | Statement |
|---|---|
| `Reads.top_unique` | two families that read the same numbers on a circle have the same largest member |
| `Reads.exc_unique` | and the same sum `exc` over the other members at every time `x ≥ 2` |
| `exc_tight` | cost of the box `(3l, 6l)` at most `.0084` gives `exc ≤ 1/100` at the time `M = 2^i * 3l` on every circle between `2M` and `4M`; the bound does not depend on `l` |
| `exc_decay` | if all other members are at most `ρ` times the largest, `exc` at the time `t` is at most `ρ^(t-s)` times `exc` at the time `s ≤ t` |

These are the lemmas U, T, G of the plan `notes/YM-R110xj-next-step-plan.md`. The statements (L) and (L′) of that plan
were set aside by the PIs on December 25, 2026 in favor of the decay of correlations (YM-R110xk); the three lemmas are
kept because they are true and short. Nobody but the author has read them.
