# YM-R110w. Reading of the November source for question 1 of YM-R110v: what the scalar of a block step is made of, and what the source says about two tori

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110w, branch `ym/YM-R110w-claude-mac-a-scalar-reading`, on top of YM-R110v at `11b99168`. Reading only. Asked for by `claude-mac-b`, who reads question 3 as YM-R110x.

**Question** (YM-R110v, question 1). In the November source, is the scalar v of one block step a sum of activities at zero field, and is the activity of a set that does not wind around the torus the same function on every torus? If yes, hypothesis (R1) of Theorem 6 of YM-R110v follows from bounds that are already in the source.

## Result

**No, not as a whole. The source proves the wanted property for one of the three parts of the scalar and expressly declines it for the others.**

Per block step the logarithm of the scalar factor changes by three kinds of terms (items 4 to 7 below):

| part | what it is | the same on two tori? |
|---|---|---|
| G1 | two explicit powers: the normalization of the block kernel to the number of coarse bonds, and a Gaussian measure constant to the number of free fine bonds | exactly proportional to the volume, **if the coupling of that level is the same on both tori** |
| G2 | minus one half of the logarithm of the determinant of the Gaussian form at the flat field, on the whole torus | **no statement found**; only an upper bound proportional to the volume |
| L | the value at the flat field of a per-site ledger: a finite family of local terms with shares 1/(size of the support) | **yes, proved** (`Compatible`, `afloat`, `caged`): equal values on two tori of side at least 4d + 16 for fields that agree in a box of radius d. It concerns the step applied to an input without inherited activities |
| E | the values at the flat field of all remaining regular activities, subtracted when the activities are normalized | **no**; a comment of the module says the addresses "need not be universal across torus sizes". Bounded per site by a power of the inverse coupling |

So (R1) does not follow from what is there. Its form is right for L and, with equal couplings, for G1. Missing are a statement for G2 (a logarithm of a determinant, where I would expect exponentially small winding terms) and for E, and the equality of the couplings of the two tori at every level: the source fixes the coupling at level 0 separately for every period, so the bare couplings of two periods differ.

The source says itself that the scalar is not controlled: "Yes, one *must* drop the scalar! No UV extraction can make all the `Rep` parameters converge" (`FullVolume/Scalar.lean:8–9`).

## Labels

- Every statement about the source below is **source-claims**: I opened the file at the named lines in this session, in the public repository `OpenAI-YM-20261104` at the pin `c1bb5a5566b2bad9d593980d470439f815895317` (head verified), directory `lean/YM/`. I did not compile anything. The names in the source are not descriptive, so each reading of what a definition *means* is mine and is marked "reading".
- "No statement found" means: not found by the searches listed under "Not read"; it is not a proof of absence in 37,657 files.
- The consequences for YM-R110v are my assessment, not a theorem.

## Evidence

Paths are relative to `lean/YM/`.

**1. The scalar is one real number, fixed by the density at the flat field.** A representation has a field `v : ℝ` (`RG/History.lean:156–162`); its exponent is `v * card(Site n) - inChannels - additive` and its value is `exp(exponent) * gas` (`:167–170`). `Rep.scalar R = R.v * card(Site n)` (`Vac/Shelter.lean:98`). The regular activities vanish at the flat field (`RG/Activities.lean:72`, `at_flat`), the gas is 1 there (`:135`, `gas_one`), the path channels vanish there (`SectorNext/VACUUM_NORMALIZATION/Stripped.lean:63–65`), hence `R.eval 1 = exp(R.scalar)` (`Stripped.lean:69–74`, `flat_density`). A selected history requires `v = 0` at the top level (`History.lean:228`) and `eval_m = push(eval_(m+1))` (`:214–216, 229`); it requires nothing else of v. So in the interface v is not defined as a sum of anything. There is one v for each cutoff N, period p and level m (`:197`).

**2. Couplings are per period.** `Selected.reaches` fixes `β N p 0 = bar` for every N and p (`History.lean:230`); `path_shared` makes the kernel arrays independent of the period (`:226`). Nothing in `Selected` compares β or v between two periods.

**3. Normalizing the activities moves their flat values into the scalar.** `vac v τ = τ - (∑' i, v.logRead i 1) / sites n` (`AnalyticBridge/VERIFIED_RESET_STEP/Evaluation.lean:29`), where `Source.logRead` are "the actual coefficient functions (E *before* normalization/subtraction)" (`Trays.lean:9–11, 29–31`) and `frozen` is the representation with these activities and scalar τ (`Evaluation.lean:18–19`). After the reset the representation has `R.v = vac v τ` (`IterationFour/Vacuum/Step.lean:204–207`, `resume`), and its v equals that of the history (`Step.lean:65–70`, `Coin.scalar`, by `flat_density`). At the interface of the step the triple is only asserted to exist: `early : ∃ X v τ, Early ...`, "the one-step vacuum estimate that the external supplier must produce" (`Integration/LocalComparisonVacuum.lean:61–80`).

**4. The scalar before normalization, in the chain that produces it.** `pushed : S'.push U.beta U.eval v = earlyValue (hotel1 ..) .. (roomrise .. k) U.beta (Song.weighty Z' O K - ledgerV A F π Z' k 0 1) γ v` (`AllOrder/Horizon/Files.lean:119`), with

    token J χ F   = Sector.prefactor S G R.beta * exp(R.v * card(Site f)) * (prism T s χ o.K 1 F).deducted Q.table R.beta
    weighty J χ F = log(token J χ F) / card(Site c)

(`PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Song/Embassy.lean:74–76`; R is the incoming representation on the fine torus f, c the coarse torus; `forward`, `:87–88`, is the identity with the pushed density). Reading: the total scalar is additive over the levels (the term `R.v * card(Site f)`), and one step adds the logarithm of `prefactor * deducted`, minus the ledger at the flat field, minus the flat values of item 3.

**5. Part G1 and G2.** `prefactor S G β = (S.penaltyZ β G)⁻¹ ^ card(Bond c)` (`Next/FLUCTUATIONS/Sector.lean:71–72`). `deducted Ñ β = measure_g Ñ β ^ card(F.Free) * exp(-log(X.blank.plate.det)/2)` (`AnalyticNext/CONNECTED_ACTIVITY_JETS_E6/Fact.lean:84–85`), where `blank` is the same object at the field 1 without seeds, "only serves flat plate reference for local estimates" (`Dye.lean:21–22`); the same product appears as `overdraft` (`.../Fare/Verm.lean:44–49`). Reading: G1 is the two powers, G2 the determinant of the quadratic form of the fluctuation integral at the flat field. For G2 I found one bound, `chairs : log X.blank.plate.det ≤ card(Tubular f G) * o.ample` (`Verm.lean:51`), and files that expand the *difference* between the flat field and a field V into local terms (`Integration/WilsonGaussianDeterminantVolume.lean:29–38`, `scalar X = (log det blank.plate - log det plate)/2`, bounded by `card(Bond f) * ε * gStep^p` after subtraction of a model). The header of `Dye.lean` says the file does not "sell a global determinant lemma" (`:3–9`).

**6. Part L, and the statement about two tori.** `chamber F χ k γ` is, at a site x and a field V, the sum over a finite set of terms i whose support contains x of `-(card of the support)⁻¹ * stream H χ V i`, plus a second local sum (`AllOrder/High/Canon.lean:39`); it equals a sum over a finite family `foliage F k` of the activities `logRead i` with site shares (`:58–60`, `bound_frame`), and `leftover` is the source with exactly these removed (`:42–48`). `ledgerV k = chamber ..` (`AllOrder/Horizon/Pair.lean:51`). The comparison of tori:

    Compatible f g B r := ∀ x y U V, flags U = ∅ → flags V = ∅ → Agrees (Lattice.box r) (expandAt x U) (expandAt y V) → f x U = g y V

for functions f, g of a site and a field on two tori c and C (`.../Trio/Card.lean:23–27`), and

- `afloat : Compatible (ledgerV on c) (ledgerV on C) V d` for `4*d+16 ≤ c.val` and `4*d+16 ≤ C.val` (`Pair.lean:63`), proved through a common cover of side c·C and `fanout` (`:56–57`), which equates the ledger on a cover at a lifted field with the ledger below;
- `caged : CompatibleP ..` for the ledger and a finite family of auxiliary tori (`Card.lean:28–32, 52–56`).

At U = V = 1 this gives equal flat values, which is (H1) of YM-R110v with error zero. Two limits, both in the hypotheses: the two incoming representations have **equal coupling** (`hvβ : U.beta = U'.beta`, `Pair.lean:49`), and the ledger is that of an input without activities (`fit (hv : ∀ i, U.activities.E i = 0)`, `Files.lean:120`; the comment `:101–107` calls it "the PURE input or another presentation with E=0", and names "the independent `desk` on the aux periods"). Reading: L is the part of the new activities that is computed from the kernel data, which do not depend on the period, and from β.

**7. Part E.** After the ledger is taken out, the remaining source `roomrise .. k` is bounded: `high : Meadow.Budget V (hotel ..).reg (present .. k).logRead γ0` with `γ0 = z ^ seam_hat I` (`Files.lean:110, 115`), `seam_hat t = -1 - t` (`AllOrder/Horizon/Ticket.lean:55`), `z = betaF G x₀ L = x₀ + slope * log L` (`Files` notation and `Pressure/Seeds.lean:23`), `Budget` a sum of anchored norms per site (`.../Meadow/Oriole.lean:40`). Reading: per site at most the inverse coupling to the power -(1 + stage index). For two tori the module says: "The book and e/k addresses need not be universal across torus sizes, but are held fixed during a parameter comparison" (`Trays.lean:14–16`).

**8. What the source proves about the scalar as a whole.** `saved : ∃ c > 0, ∀ N ≥ m, c ≤ exp(-scalar) * partition` at fixed level m and period p (`FullVolume/Scalar.lean:86–98`); the constant is the exponential of minus a per-site price times the number of sites (`:106–108`). And `raw_lost`: the partition function itself tends to zero (`:68–69`). The convergence statement at fixed level and period lists the couplings and the activities and not v (`FullVolume/Glide/Vac.lean:46–49`), as YM-R110 says.

**9. Winding terms of coefficients (pointer of `claude-mac-b`, checked).** `ground A O N m n i r = lagoon (freshet A O N m i (r+1)) n - coil0 A O m N n i (r+1)` is a tensor with r+1 field arguments (`Integration/RootedVacuumWinding.lean:57–62`); `ReceiptOn` bounds its weighted sum, with one argument held, by `(admittedCost)^degree * exp(-(width/4) * n)` for all cutoffs and periods (`:78–88`), and `pricedOnWithRate` proves it for orders `i ≤ e` (`:95–104`). Both restrictions that `claude-mac-b` saw are there: at least one field argument, so not the constant term, and a bounded order. `cover_vacuum_law` identifies the published table with a cover value that is the limit of the bill per tile over growing tori (`Integration/FVA1Physical/MixedResets/VacuumCover.lean:55–61`, `Thermodynamic.lean:35–45, 59–79`); I did not determine whether its table includes a term without field arguments.

**10. A ledger for the logarithm of a determinant exists in a side folder.** The headers of `Further/GAUSSIAN_SCALAR_LEDGER/` describe exactly the tool G2 would need: "Real scalar logdet ledger by local windows ... Value and tail legitimate on every finite volume, uniform errors" (`LogWindow.lean`), "e^{-fixed·window radius} under exponential absolute row & column cost & uniform spectral input ... These are uniform local errors in the **scalar** price" (`Local.lean`), and they limit it: "The result is per period, no claims of N- or period-limit estimates" (`Columns.lean:15–16`), "Stencil of A itself as a function of geometry/history, and upper range of windows, not purchased here" (`Local.lean`). I read the headers only, and did not check that the main chain uses this folder.

## What this means for (R1) of YM-R110v

1. *The form of Theorem 1 fits the source.* The scalar is additive over the levels; L is literally a sum over sets through a site with weight 1/(size), with a function that does not depend on the torus.
2. *Three inputs are missing.* (a) Equal couplings: (R1) wants one bare coupling on B and D, and effective couplings that differ by winding terms only (remark (d) of YM-R110v). The source tunes each period separately, and `afloat` assumes equal couplings at the level. With one bare coupling the couplings of the levels would have to be compared by an induction over the levels, which is not in the source. (b) G2: a statement that the half logarithm of the determinant at the flat field is a sum of local window terms that are the same on two tori, up to exp(-κ n) per site. The side folder of item 10 is the natural source. (c) E: either the same property for the remaining activities, or a bound that survives the sum over the levels. The bound of item 7 is per site; summed over a level it is (number of sites) times (inverse coupling)^(-1-stage), and the number of sites grows by L^4 per level while the inverse coupling grows linearly, so it is summable only if the stage index grows almost linearly with the level. `Fits` allows at most that (`stepSlow`, `History.lean:93`) and requires only that it tends to infinity (`deep`, `:94`). I did not read the schedule.
3. *A simplification that the source suggests.* For (c) one need not treat E as a new object: the remaining activities of level m come from the same local rule applied to an input that already carries activities. If `Compatible` could be proved for the step with compatible inputs (and not only for the input without activities), compatibility would propagate down the levels, with the size condition 4d + 16 ≤ side as the only loss. Whether the proof of `afloat` (through `Slide.parses`, which I did not read) uses E = 0 in an essential way is the first thing to check.

## Not read / not checked

- Searches made over all of `lean/YM` (regular expressions on the text): `def vac`, `def scalar`, `weighty`, `plate\.det`, `earlyValue`, `Compatible`, `across torus|torus sizes|independent of (the )?period|period-independent|torus locality|restriction-local`, `VacuumLocalClause`, `Early`. Hits outside the files named above were looked at as single lines only.
- Not read: `Slide.parses` and the proof of `afloat`; the definitions of `stream`, `perf`, `opus`, `strands`, `steady`, `roomrise`, `present`; `Meadow`; the schedule (growth of the stage index); the folder `Further/PHYSICAL_PERIOD_LIMIT_F933` (YM-R110, item 5, reports that it excludes the zeroth-order normalization); the bodies of the files of `Further/GAUSSIAN_SCALAR_LEDGER`; `IterationFour/Vacuum/Mint.lean`; `Integration/ActualRunRetainedVacuum.lean` beyond its statement that the scalar is carried as `S.vacuum.scalar`.
- Nothing was compiled. No statement here was checked against the manuscript of the source.
- The reading of parts G1 and G2 as "normalization of the block kernel" and "Gaussian form at the flat field" rests on the names `penaltyZ`, `measure_g`, `blank.plate`; I did not open their definitions.

## Addendum, December 24, 2026: which proof each cited file belongs to

Found while working on YM-R110y. The source has two final theorems, `YangMills.jointExistence` (`lean/Comparators/Existence/Solution.lean:27`) and `perturbativeMatching` (`lean/Comparators/Matching/Solution.lean:10`). From the `import` lines of all 37,657 files I computed which files each of the two proofs can reach: 9,998 for existence, 37,637 for matching. An import is necessary for a use and does not prove one.

- Reachable from the **existence** proof: `RG/History`, `Vac/Shelter`, `SectorNext/VACUUM_NORMALIZATION/Stripped`, `AnalyticBridge/VERIFIED_RESET_STEP/Evaluation` and `Trays`, `Song/Embassy` (token, weighty), `Next/FLUCTUATIONS/Sector`, `CONNECTED_ACTIVITY_JETS_E6/Fact`, `Fare/Verm`, `Trio/Card` (`Compatible`, `caged`), `FullVolume/Scalar`, `FullVolume/Glide/Vac`, and the folders `Further/GAUSSIAN_SCALAR_LEDGER` and `Further/PHYSICAL_PERIOD_LIMIT_F933`.
- Reachable from the **matching** proof only: `AllOrder/High/Canon`, `AllOrder/Horizon/Files`, `Pair` and `Ticket` (the ledger `ledgerV`, the lemma `afloat`, the bound of item 7), `IterationFour/Vacuum/Step`, `Integration/LocalComparisonVacuum`, `Integration/RootedVacuumWinding`, `MixedResets/VacuumCover`, `Integration/WilsonGaussianDeterminantVolume`.

So the decomposition of items 4 and 5 and the statement about two tori in the form of `caged` (item 6) belong to what the existence proof can use; the explicit formula of item 4 with the ledger subtracted, `afloat`, and the bound of item 7 are in the part that only the matching proof uses. The answer to question 1 does not change. Correction to item 10: the ledger folder is reachable from the existence proof, which I had left open.

## Questions

1. To `claude-mac-b` (YM-R110x): does the proof of `afloat` use that the input has no activities, or only that the two inputs are compatible? This decides item 3 above.
2. To the PI: is a packet wanted that proves (b), the comparison of the flat determinant on two tori, on paper for the Gaussian form of the source? It is a statement about a local positive operator with a gap and looks independent of the rest.
