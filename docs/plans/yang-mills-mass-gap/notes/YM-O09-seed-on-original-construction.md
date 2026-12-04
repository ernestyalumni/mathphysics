# The seed-to-band theorem applied to the original construction

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 3, 2026. This closes correction 1 of [the series review](YM-O09-claude-series-review.md). It uses the packets R25, R48 and R56 at `59a24b4` on `ym/YM-R14-codex-phase-gap` and the original Wilson development at `3456e5e`.

**Kernel-checked.** Let `F : Spec.Final C f S` be the original development's record of one Wilson family `C`, one extraction order `f` and one limiting table `S`, with its phase selection and its reconstructed Wightman theory `F.action`. If the rectangle premise `RectanglesAtScale C f timeAxis L` of R48 holds, then for every real $b$ with $44/45<e^{-Lb}$

$$F.\text{action}.\text{momentum}.\text{region}\,\{0<E\le b\}=0 .$$

With dyadic periods along `f`, the short-side seed `SeedAtScale C f L` of R56 gives the same conclusion. No hypothesis about chambers, resolutions, attachments or field cores remains: the original record supplies each of them. A replay from an empty folder compiled 189 declarations with no error or warning, all on `propext`, `Classical.choice` and `Quot.sound` or a subset. [Lean files and replay](../ledger/evidence/YM-O09/README.md) · [Axiom report](../ledger/evidence/YM-O09/lean-audit.txt).

## Where each hypothesis comes from

`boundary_band_from_rectangles` (R48) and `boundary_band_from_wilson_seed` (R56) assume seventeen objects and properties besides the seed, listed in the table. The original file `YM/Spec/Closed.lean` defines `Final` as the bundle of "calibration, field algebra, phase selection and relativistic reconstruction on one family and extraction", and `YM/EveryPhase/Pack.lean` proves `almanac : Nonempty (Almanac F)`, which attaches a Wightman theory to every character of the phase resolution.

| Hypothesis of the R48 theorem | Supplied by |
|---|---|
| `C : Chamber B timeAxis`, `P : Spread C` | `F.α.room`, `F.α.unselected` |
| `res : P.Resolution`, `ens`, `i` | `F.α.space`, `F.α.ensemble`, any character `i` |
| `out : res.Out` | `F.phase.phase.decomposition` |
| `receives` | `F.phase.phase.chosen` |
| `basic`, `sm`, `hom` | `F.room.kernel.laws`, `.smooth`, `.translations` |
| `D`, `K`, `att`, `core` | `A.chambers i`, `A.J i`, `A.links i`, `A.cores i` for `A : Almanac F` |
| `order`, `ord`, `makes` | `f`, `F.room.ordered`, `F.room.cutoff` |

At the selected character `F.α.atPoint` the almanac's theory is `F.action` (field `baseR`), which gives the statement above. For any other character the same proof gives the band of the theory attached to that character.

## The declarations

1. `almanac_band_from_rectangles (F) (A : Almanac F) (i) (L) (seed : RectanglesAtScale C f timeAxis L) (b) (hb)`: the band of `A.actors i` is empty.
2. `final_band_from_rectangles (F) (L) (seed) (b) (hb)`: the band of `F.action` is empty.
3. `final_band_from_wilson_seed (F) (hL : 0<L) (shape : DyadicPeriods C f L) (seed : SeedAtScale C f L) (b) (hb)`: the same from the seed.
4. `DyadicPeriods.refine`: dyadic periods along `p` give dyadic periods along `p.refine q`, because `(p.refine q).per k = p.per (q.per k)`. This is needed because the original existence theorem returns its record on a refinement of the requested order.
5. `dyadic_order_of_shape`: if the periods of the family are $4(M+i+1)$, then for every $L\ge1$ and every mesh sequence there is a period sequence with periods $2\cdot2^{K+k+1}L$. The index is R25's `dyadic_request`.
6. `seed_band_on_period_family`: for every simple gauge group and every $L\ge1$, on the Wilson family of R25's period-audited copy of the original existence proof there are an order `f` with dyadic periods, a table `S` and a record `F : Spec.Final _ f S` such that `SeedAtScale _ f L` alone implies that the band of `F.action` is empty for every $b<\log(45/44)/L$.

Declaration 6 is the chain of R56 with every hypothesis discharged except the seed.

## What this does and does not change

- R56 was an implication about any family carrying those seventeen hypotheses. It is now an implication about the theory the original development constructs.
- The family in declaration 6 is the witness of R25's patched existence theorem, `(constructionRunPeriod hG hβ).choose`. The original `fundedRun` is the witness of the unpatched theorem. Both come from the same construction, but they are two separate choices and Lean does not identify them. A version for `fundedRun` itself would need the period formula proved for that witness; `funded_band_from_wilson_seed` states what holds for it without the period formula.
- The conclusion concerns `F.action`, and it is written in the language of the original headline: `Headline.WightmanAxioms` states the spectral condition as `forward : A.momentum.region Mink.coneᶜ = 0` for the same theory, and `Headlines.lean` proves it for `F.action` from `F.realization.qt`. The band statement adds $\{0<E\le b\}$ to the complement of the support. The public statement `JointExistence` contains no mass-gap clause, so no public theorem changes.

  *Correction, December 4, 2026.* An earlier version of this item said that the public statement "has no spectral clause" and that a public form "would have to carry the band from `F.action` to `Hierarchy.theory`". Both remarks were wrong. The public hierarchy requires `T.theory.Axioms`, whose first component `W0` (in `PublicTheory.lean`) contains the spectrum condition `positiveEnergy : theory.energyMomentum.projection forwardConeᶜ = 0`. Moreover `HierarchyBridge.lean` sets `theory := view F.action`, and `PublicView.lean` defines the public measure by `projection := A.momentum.region`. The band statement for `F.action` is therefore, by definition, the statement $\text{energyMomentum.projection}\,\{0<E\le b\}=0$ for the public theory of the selected character. The corresponding statement for the November source, in every vacuum sector, is discussed in [the note on the November submission](YM-O10-november-submission.md).
- The seed itself is open, and the simulations of R61 to R64 and YM-N08 say where it can fail.
