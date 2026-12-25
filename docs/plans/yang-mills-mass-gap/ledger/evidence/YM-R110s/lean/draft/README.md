# Drafts: Proposition (M) of YM-R110s in Lean

**Nothing in this folder has been compiled.** These files are a plan written as Lean text. They prove nothing until a compiler has accepted them. They need 238 modules of the source that are not in the build of YM-R110x (`YM.RGComparison.Core16.Unmarked.Pressure`, `YM.UVExtension.Orchard.Racks` and what these import).

They follow Sections 3 and 4 of the note step by step. The order is the order of the imports.

| File | What it is meant to prove | Step of the note |
|---|---|---|
| `ActionBounds.lean` | `channels_diff`: on a field without a large plaquette the action changes by at most abs(beta - beta') V times `slopeBudget`. `mass_le`: the integral of a lawful density against its value at the flat field. `blank_step`: one block step of the empty pair at two couplings | (C5), part (b) |
| `Rate.lean` | `rate_diff`: two pairs with the same coupling and vacuum energy; after one step the vacuum energies per site differ by at most 2 `forecastE` | (C5), part (a) |
| `DescentCore.lean` | `descend`: the induction over the levels, without any field theory (Mathlib only) | (2) to (4) |
| `Descent.lean` | `descent`: a pair of norm at most `soft` with the coupling of a real history gives a density, not necessarily positive, whose integral is at most exp(startErr + sum of stepErr) times that of the real density | (2) to (4) |
| `Tail.lean` | `loud_real`: the majorant of the real cluster weights in `descent`. The integral over the fields with a large plaquette, with every weight replaced by its supremum, is at most forcing / (soft forcedAllowance) times the bound of `descent` | (1) |
| `TailNumbers.lean` | The two limits: mu(b) = exp((log log b)^2) against powers of log b and of b (Mathlib only) | constants |
| `TailFinal.lean` | `loud_small`: for a large bar the same integral is at most exp(-(g/2) mu^2) times the partition function, for every cutoff N > m, with a bar that depends on the constants of the first stage only | Proposition (M) |

Differences from the note: the result is divided by the partition function of all sectors, not by that of class a. The passage to class a is `SectorWeightsSharp.lean` together with Proposition 8 of YM-R110x. The history is any history of the package `Uses` of the source; that such a package exists for a given group is not proved here.
