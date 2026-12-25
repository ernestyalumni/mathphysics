# Proposition (M) of YM-R110s in Lean: the fields with a large plaquette, with every cluster weight replaced by its supremum

Lean 4.32.0 accepts all files below against the objects of the source at the pin of YM-R110x. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other.

**What is proved.** For a density `Q` of the source let `loud Q` (`Loud.lean`, one folder up) be the integral over the fields with a large plaquette, after every cluster weight has been replaced by its supremum on the eligible fields.

* `loud_small` (`TailFinal.lean`): for a real history of the source, a level `m < N` of the first stage and a cube with at most `C (log bar)^q` sites at level 0 and at most `bar` sites at level `m`, `loud <= exp (-(g/2) mu^2) Z`, with `mu` the monitor of level `m+1`, for every cutoff `N > m`. The bar that is needed depends only on the constants of the first stage.
* `short_history_loud` (`ShortHistoryLoud.lean`): such histories exist for every group with the changed hypothesis `Simple`. This is `short_history_levels` of YM-R110s with two more clauses about the same history: the bound above, and that the further tests of the cluster weights depend only on the sites of the large plaquettes.

The files follow Sections 3 and 4 of the note step by step. The order is the order of the imports.

| File | Content | Step of the note |
|---|---|---|
| `ActionBounds.lean` | `channels_diff`: on a field without a large plaquette the action changes by at most abs(beta - beta') V times `slopeBudget`. `mass_le`: the integral of a lawful density against its value at the flat field. `blank_step`: one block step of the empty pair at two couplings | (C5), part (b) |
| `Rate.lean` | `rate_diff`: two pairs with the same coupling and vacuum energy; after one step the vacuum energies per site differ by at most 2 `forecastE` | (C5), part (a) |
| `DescentCore.lean` | `descend`: the induction over the levels, without any field theory (Mathlib only) | (2) to (4) |
| `Descent.lean`, `DescentEnd.lean` | `descent`: a pair of norm at most `soft` with the coupling of a real history gives a density, not necessarily positive, whose integral is at most exp(startErr + sum of stepErr) times that of the real density | (2) to (4) |
| `Tail.lean` | `loud_real`: the majorant of the real cluster weights in `descent` | (1) |
| `TailNumbers.lean` | The two limits: mu(b) = exp((log log b)^2) against powers of log b and of b (Mathlib only) | constants |
| `TailFinal.lean` | `loud_small` | Proposition (M) |
| `ShortHistoryLoud.lean` | `short_history_loud` | existence |

**Differences from the note.** The result is divided by the partition function of all sectors, not by that of class a. The passage to class a is `SectorWeightsSharp.lean` together with Proposition 8 of YM-R110x. The step uses the levels `m` and `m+1`, so it needs `m < N` and not only `m <= N`.

**What it uses of the source.** The recursion of the source for pairs near a real history (`UVExtension`), its bounds for the vacuum energy and its price for a large plaquette. Nothing here says anything about long distances.
