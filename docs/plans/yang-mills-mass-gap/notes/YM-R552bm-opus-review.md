# YM-R552bm-opus-review. Independent review of R552bm, R552ba and R552bf

Reviewer: Claude Opus 5.5 (`claude-opus55-r552rev`), a model family different from the authors. Reviewed pins: R552bm `f4fd9de34`, R552ba `638dc9521`, R552bf `58851261e`. The review branch starts at `f4fd9de34`, which contains the other two pins as ancestors. The pinned source is the read-only November checkout OpenAI-YM-20261104 at `c1bb5a5566b2bad9d593980d470439f815895317`; its working tree was clean and at that commit when read. No Lean run, no measurement, no hosted model. The earlier independent reviews R552azr (`1599ed923`) and R552akr2 (`a5c2e7293`) were read for the list of requested changes only; the verdicts below come from my own reading of the notes and the source.

## Result

| Note | Verdict | Scope |
|---|---|---|
| R552bm | **ACCEPT WITH CHANGES** (three precision items, none blocking) | Fold geometry, complete read radius, interface filling and row-switch radius for the signed-gas locality chain |
| R552ba | **ACCEPT** | Both growth gates of R552az (1) on the issued calendar |
| R552bf | **ACCEPT** | Exact level identification, singleton identities at the interior restart, restricted replay, conditional product |

No mathematical error was found. Every source projection I opened says what the notes claim, with the stated quantifiers. All three notes remain conditional. They give locality and restart bookkeeping. None of them supplies the uniform weak variance (block Poincaré) inequality on the actual window marginal, which is the first unproved premise of the combined implication (last section).

## Labels

- Source projections listed as "checked against the source" below: **source-claims**, now confirmed by an independent reader at the pin.
- Algebra and constants listed as "independently computed": **conjectured** (paper arguments; a second reader agrees).
- The three notes as a whole: **conjectured**, conditional on R552aw–az, R552ak–am and their producer contracts.

## R552bm

### Section 1: fold conditions for R552aw

| Claim | Status | Evidence |
|---|---|---|
| Issued sides are multiples of four; block ratios are odd and at least three | checked against the source | `Lattice/Scale.lean`:23–24 (`block_odd`, `block_large`), 26 (`period_four`), 60 (`side`), 69 (`side_four`) |
| `embed` multiplies the centered lift by the ratio and wraps | checked against the source | `Lattice/Subdivision.lean`:25–27 (`embed`, `lift_embed`) |
| `BlockControl.symmetric` transforms the input by \((s,\mathrm{embed}\,b)\) and the output by \((s,b)\); `gauge` uses \(t\circ\mathrm{embed}\) | checked against the source | `RG/History.lean`:111–119 |
| `pull s b` is the affine map \(x\mapsto s\cdot x+b\) | checked against the source | `Lattice/Path.lean`:143–146 |
| \(m=\prod_{j=k}^{N-1}L_j\) is odd, so the fine offset \(m(2b-1)=2[mb-(m-1)/2]-1\) is odd and the fine reflection is the link cut at base \(b'=mb-(m-1)/2\) | independently computed; checked against the source | `Cells/Cut.lean`:26–28, 58–63: the link kind reflects \(x\mapsto 2b'-1-x\), fixing \(b'-\tfrac12=m(b-\tfrac12)\), which is the embedded coarse seam |
| Reflection positivity and Cauchy–Schwarz for strictly interior tests | checked against the source | `Cells/Certificate.lean`:21–22 (`laws`, needs \(0\le\beta\)); `Cells/Polar.lean`:70–72 (`cauchy`) |
| Patch radius \((J(j+1)+3)L_j\) | checked against the source | `RG/Patch.lean`:44–45; `RG/History.lean`:79–82 |
| The minimizing frame depends only on the patch reads | checked against the source | `RG/Patch.lean`:103–123, 175–179. See the remark below |
| Connector adds a straight segment of \(L_j\) fine steps from a point of the first patch | checked against the source | `RG/Block.lean`:34–37 |
| Site tags are conditionally independent given the input; bond tags given site tags; noises given predictions; all normalized | checked against the source | `RG/Block.lean`:44–46, 63–64, 118–131, 141–150; `RG/History.lean`:149–150 |
| Complete radius \(2+\sum_{j\ge0}(J(k+1)+6+j)3^{-j}=2+\tfrac32(J(k+1)+6)+\tfrac34<D=\lceil4(J(k+1)+10)\rceil\) | independently computed | \(\sum_j j3^{-j}=3/4\); the left side is \(1.5J+11.75\), the right side \(4J+40\), for every \(J\ge0\). Uses `stepSlow` (`RG/History.lean`:93) and \(a_{k+j}/a_k\le3^{-j}\) (`block_large`) |
| One-level read radius \((J(j+1)+6)a_j\) | independently computed | Patch \((J+3)L_j\), one coarse bond \(L_j\), one fine link step at each end: at most \((J+5)a_j\) |
| Fine Wilson law in the RP step is the bare law at \(\beta_N>0\) | checked against the source | `RG/History.lean`:209 (`band`), 228 (`starts`), 98 (`delayed`) |

Remark on locality of the frame choice. `CoverConfig G` is `Links ℤ G.El` (`Wilson/Law.lean`:25), the full periodic lift, and `selected U` is `Classical.choose` of an existence proof (`RG/Patch.lean`:118–123). If minimizers were not unique, the chosen frame could depend on links outside the patch. Locality therefore genuinely requires `Branches.frame_unique` on the `usesMin` branch, which every issued step supplies through `Levels.blocks` (`RG/History.lean`:112, 125). R552bm cites this correctly. The predictor `best` is a choice on the connector itself, so it is local without uniqueness. `Fits.fitsPatch` (`RG/History.lean`:101) prevents the patch from wrapping.

### Section 2: interface form of R552ax

| Claim | Status | Evidence |
|---|---|---|
| Interface-only curvature premise suffices; fills proceed face by face in increasing dimension with all boundary data fixed | verified (paper) | Matches R552ax Section 5; the face-ordering argument needs only boundary bounds of each face |
| Overlapping dirty interface forces the retained box into the selected component | verified (paper) | A shared plaquette above \(z\) has all four vertices bad; the rebuilt box has \(\ell^\infty\) diameter at most \(2q\); the joining radius exceeds \(10q\) |
| Remainder for four logs of norm at most \(A_d/q\): \((4A_d/q)^2e/2=8eA_d^2/q^2\), valid for \(4A_d/q\le1\) | independently computed | Exponential series in the quaternion algebra |
| Mixed-direction interpolant curl at most \(2A_d/q^2\); fifteen interpolants for \(d=4\) | independently computed | Differences of two boundary logs divided by a side \(l_j\ge q\); \(2^4-1=15\) nonempty \(S\) |
| Final remainder \(8e(15A_d)^2/q^2\) | independently computed | Interpolated logs have norm at most \(15A_d/q\); four of them give \(s=60A_d/q\le1\) exactly when \(q\ge60A_d\), and \(s^2e/2=1800eA_d^2/q^2=8e(15A_d)^2/q^2\). The threshold \(q_0=\lceil\max_d 60A_d\rceil\) is the sharp requirement of this estimate |
| \(A_d=2M(K_{d-1})\) bounds principal logs | independently computed | For a unit quaternion at angle \(\varphi\le\pi\), chord \(=2\sin(\varphi/2)\ge2\varphi/\pi\), so \(\varphi\le(\pi/2)\,\mathrm{chord}<2\,\mathrm{chord}\). Normalized chord is the quaternion distance (`Gauge/MatrixGroup.lean`:119) |
| No continuous \(S^3\) frame extension over a three-sphere is used | verified (paper) | Interior vertex frames are arbitrary and plaquette chords are conjugation invariant |
| \(K_1=4\) | verified | Matches \(z\le4q^{-2}\) on frozen faces; vacuous for \(d=2\) |

### Section 3: row switch and superseded pressure route

| Claim | Status | Evidence |
|---|---|---|
| Row switch is `kept`: chord \(\le t\exp(\mathrm{separation}/b)\) over all faces | checked against the source | `RG/PathActions.lean`:197–198 |
| Automatic beyond separation \(b\log(2/t)\) | checked against the source | `Gauge/MatrixGroup.lean`:138 (`chord_le_two`) |
| R552az lower-density route needs no trial-law pressure | independently computed | \(\mathrm{KL}(\nu\Vert\gamma)=\nu(\log Q-\Phi+B)+\log(Z_-/Z)\le2\nu B\) since \(Q_-\le Q\) pointwise |

### Requested changes for R552bm

1. **Joining-radius gate.** Section 2 uses a component joining radius exceeding \(10q\). In R552ay the radius is \(4r=4hL\) with \(L=\lceil e^{P^{1/3}}\rceil\), \(h\ge1\), and \(q=\lceil(b_0/P)^{1/4}\rceil\). State the gate \(4hL>10q\). It holds once \(e^{P^{1/3}}>\tfrac52[(b_0/P)^{1/4}+1]\), which is eventual because \(P^{1/3}=\exp[(\log\log b_0)^2/3]\) outgrows \(\tfrac14\log b_0\); the crossover is near \(\log\log b_0\approx3\).
2. **Raised threshold.** The note keeps the original repair threshold \(z=\sqrt{P/b_0}\). CMV7a uses the raised threshold \(z_R=P^{3/4}/\sqrt{b_0}\) of R552ayr2. The gate \(Cz_R<t\) still holds eventually, since \(t/z_R=P^{1/4}\to\infty\), and \(q\) must then be recomputed from \(z_R\) in item 1. Say so, so that a reader of CMV7a does not infer that R552bm covers only the lower threshold.
3. **Citations.** Cite `side_four` (`Lattice/Scale.lean`:69) for divisibility by four, and state the hypothesis \(0\le\beta_N\) of `Cells.laws`, supplied by `Conv.band` and `Fits.delayed`.

## R552ba

| Claim | Status | Evidence |
|---|---|---|
| `issued.runs` uses `construction g hg` of type `Construction (simple g hg) 1 timeAxis …`, so kernel penalty \(\varepsilon=1\) | checked against the source | `Integration/WilsonGraphPaperCorrelations.lean`:57–59, 75–76, 124–127 |
| `E.receipts : PaidP …` for the same paths, start and pillars | checked against the source | `SignedWilsonExpansion/Public/World.lean`:43–47 |
| `way := receiptsP.1.2.1 : R2IGoals.Broad`; `receiptsP.1` is `FundedOriginalProperties`, whose first conjunct is penalty \(=\varepsilon\) | checked against the source | `SignedWilsonExpansion/Warehouse/Election.lean`:80–83; `Integration/WilsonLimitConstruction/FundedOriginalRun.lean`:36–39 |
| `Broad.paid : Funded`; `Funded.stoves : OPE.Therm.Poetry R.family.path.levels` | checked against the source | `R2I/Campaign/Accepted.lean`:54–66, 104, 114–115 |
| The source itself uses `p.way.paid.stoves` | checked against the source | `SignedWilsonExpansion/Vault/Market.lean`:31 |
| `Poetry.stage k : Offstage G (J k) (params k) (block k) (hatBeta k)` for **every** \(k\); fields `track`, `strip`, `strain`, `pedestal`, `jobs` | checked against the source | `OPE/Therm/Request.lean`:12–18, 26–27 |
| Level-\(k\) representative uses `params k` (path bound, width, clip); step to \(k\) uses `block k` and patch index \(J(k+1)\le J(k)+1\) | checked against the source | `RG/History.lean`:36–52, 68, 79–82, 93, 204–209, 225–229; `RG/PathActions.lean`:126–133 |
| Inequalities (1) | independently computed | All `jobs` summands are positive (`paths_pos`, `price_pos`, `radius_pos`, `width_pos`, `columns_ge`, `quadratic_pos`, `tail_pos`), so \(10^5(1+C_0+b+c_{\rm dir})\le u\) |
| \(x=\mathrm{bar}+g_0s\), \(\widehat\beta_{k+1}=x+g_0\log L_k\le x+g_0\log u\) | checked against the source | `Lattice/Scale.lean`:108, 117; `RG/History.lean`:70 |
| \(2\lvert\rho\rvert\le4(x+g_0\log u)\) with penalty one and `band` at \(k+1\le N\) | independently computed | \(\rho=\beta_{k+1}\cdot1\in[\widehat\beta_{k+1}/2,2\widehat\beta_{k+1}]\) |
| Both lines of R552az (1), uniformly in \(N\) and \(p\) | independently computed | \(P=\exp((\log u)^2)\) is `monitor` (`RG/History.lean`:72); \(O(u)=P^{1/\log u}=P^{o(1)}\) and \(O(u)=o(P^{1/3})\). All bounding quantities depend only on the issued calendar |
| The existential origin of the construction is irrelevant after projection | verified | Every bound is a typed field of the chosen \(E\) |

Additional check, not in the note: R552ay (2) also uses \(\Lambda_0\le2P\) and \(\delta_0\le1\). These follow from `loopCap m = 2·monitor^θ` with \(0<\theta\le1/J\le1/4\) (`RG/History.lean`:77, 102) and `allowance = hatCoupling^{11/5}<1` (line 75, with `delayed`), through `Conv.good` (lines 207–208).

The only change between `b2b521f82` and `638dc9521` is that the November location became a caller parameter. The mathematics is unchanged.

## R552bf

### Section 1: exact levels

The definitional chain
`R.family.path.levels = (Issue.trail R.T).levels = (R.alloy.B.bake.make R.T.history).levels = R.alloy.B.a`
is **checked against the source**: `FullVolume/Cross.lean`:40, 53 (`T : Bolt alloy`, `family := Family.mk (Issue.trail R.T) …`); `Source/Construction.lean`:24–25 (first field `path`); `Extra/SOURCE_HISTORIES/Issue.lean`:96 (`abbrev trail V := A.B.bake.make V.history`, the only `trail` in namespace `YM.Extra.Histories.Issue`); `PCalc/Band.lean`:28, 35 (`a : Levels G`, `bake : Recipe a`); `Shoot/Race.lean`:56 (`Recipe.make _ T := ⟨a,T⟩`); `RG/History.lean`:195–197. Thus `Ties.tabs` and `Ties.scrim` (`FullVolume/Cross.lean`:67–68) apply to the same levels as the placement bounds with no transport. This settles R552akr2 item AL-1.

### Section 2: singleton identities at the interior restart

| Identity | Status | Evidence |
|---|---|---|
| \(C.O(-v)=-C.O(v)\) via `C.linearO` and `map_neg` | checked against the source | `FullVolume/Dusk/Mauve.lean`:46–47 |
| \(Z_k=\mathrm{beside}(\mathrm{beside}(X_j,P(-b_0)),P(b_0-a^*))\), \(b_0=I_k^{-1}e_j\) | checked against the source | `Extra/SOURCE_HISTORIES/Counter.lean`:40–43 (`pair`, \(c=\)`index.symm X.x`); `Accompany.lean`:38 (`Solo.bar`) |
| Exponential entries and profiles add under `beside` | checked against the source | `MergeProof/Volumes.lean`:26–28 (`duo_profile`), 37–41 (`duo_exp`) |
| Entries are linear in the bare coordinate with common supports | checked against the source | `Source/Insertion.lean`:37–39, 100–102; `MergeProof/License.lean`:11–14 |
| Parcel of \(-v_j\) is \(P(-a^*)\) for any witness | checked against the source | `FullVolume/Fields/Pond.lean`:43–44; `MergeProof/Badlands.lean`:31–32, 38–41 |
| \(d(Z_k)=a_k^dR_k.\mathrm{eval}\,h_j+d(P(-a^*))\) | checked against the source | `MergeProof/Antilles.lean`:50–52 at \(m=k\), \(v=-a^*\); `Source/Insertion.lean`:48–50 with zero forced array |
| First line of (2): `liftF`\((Z_k)=F^-+H_c\) | independently computed | `Bakery.lean`:24, `Domino.lean`:23 (`radiant` is linear); `Cashew.lean`:54 (`alto`\(=a_k^{-d}\)) cancels \(a_k^d\) |
| Middle line: \(\mathrm{profile}(g^Z)=\mathrm{liftK}(Z_k)=\mathrm{Ktone}(-v_j,k)=\mathrm{profile}(g^-)\) as functions on every box and configuration | checked against the source | `sunny` reads the forced array only through `profile` (`Domino.lean`:22); `sparkling` (`Domino.lean`:27–28) gives the first equality; `Ponds.past` (`Pond.lean`:32–33, 53) gives the last |
| Third line via `coin_port`, then the literal `coin` | checked against the source | `MergeProof/North/Clause.lean`:34 (`coin_port`: dominated arrays, equal profiles, `Valid`); `Hens.lean`:6, 13 (`coin` is `Accent.coin`); `Valid` from `Rep.Lawful.labels` (`RG/History.lean`:172–174) through `Conv.good` and `Selected.represents`; domination from `Wicket.lean`:39 and `Domino.lean`:27 |

Strongest failure case tested: whether the restart needs the raw forced arrays \(g^Z\) and \(g^-\) to agree, which they do not, since \(Z_k\) concatenates three arrays. It does not. `sunny`, `Served` (`MergeProof/Accent.lean`:43–46) and `coin_port` see only the profile, and the profiles agree by `duo_profile` and `inkL`.

### Section 3: restricted replay

Checked line by line against the source. `Frost` has exactly three conjuncts (`MergeProof/ChaletS.lean`:29–31), and `Placed.lean`:30 projects the third. `Frost.higher` (`FullVolume/Fields/Tarry.lean`:53–70) uses only `Nectar.feeds` (57), `sways` (59) and `stocked` (68), `Matchup.pins/occ/runs/next/pos` (61–68) and `days` (60). `Retain.days` has the same type as `Moonlit.days` (`Tarry.lean`:16–20; `Wicket.lean`:17–18). Line 65 needs \(\mathrm{supportExponent}(m+1)-4\le\mathrm{topPitch}(m+1)\), true in both branches. `Bakery.baker` uses `Yeast.cream` and `bill` only at lines 43–48; lines 49–70 use `ticks`, `rates`, `votes`, `Fiesta`, the embedding and sound doors. `Accent.restore` shows that changing the exponential singletons with fixed flag profile leaves the higher arrays \(H,K\) unchanged. The replay is a restriction of proofs. It is a paper argument, not a kernel-checked declaration, as the note says.

### Sections 4–5

| Claim | Status | Evidence |
|---|---|---|
| Conditional product needs complete per-level cones, including both endpoint site tags | checked against the source; verified | `RG/Block.lean`:31–46, 63–64; the shared-tag control (joint mean \(1/2\), product \(1/4\)) is correct |
| Cones fit inside cells for large \(k\) | independently computed | \(\sum_{i\ge k}(J(i+1)+6)a_i\le[\tfrac32(J(k+1)+6)+\tfrac34]a_k\), and \(J(k+1)a_k\to0\) because \(J(k+1)\le10^{-5}\log\widehat\beta_k+1\) by `pedestal` and `stepSlow` |
| Copy conjugates under odd reflection count | checked against the source | `Cells/Tiling.lean`:220–224; `FullVolume/Dusk/Tackle.lean`:21–31 |
| Bounded measurable complex extension | independently computed | The nearest-point projection onto the closed disk is 1-Lipschitz and fixes disk-valued targets. Averaging over incident site gauges is an \(L^2\) contraction that fixes invariant targets and preserves support, range and continuity |
| Injectivity from `onto : Function.Bijective` | checked against the source | `Phase/Mixture.lean`:83, 113–117, 133–137 |
| AM fit of fixed shifted tests at late periods | verified (paper) | Fixed finite minors, diverging issued periods |

## Thermal-trace and time-scale check

None of the three notes uses a thermal trace, a transfer-matrix power, or a bound at a time shorter than the one it controls. "Therm" in `OPE.Therm.Poetry` is a namespace for the plateau-delay receipts, not a trace. The only uses of the time direction are these:

- The R552aw fold cited by R552bm. The source cut structure forces the two seams to lie exactly half a side apart (`Cells/Cut.lean`:40–42), so the reflection is the ordinary full-torus link reflection. The discarded layers make tests strictly interior.
- R552bf Section 5 (AM). Fixed tests must fit before the opposite seam, which holds at sufficiently large issued periods.

The failure mode at \(\tau=2h\) reported for the slice-martingale chain does not arise here.

## Errors and counterexamples

None of the checked steps fails. The adversarial cases below are possible failure points; in each, the cited source closes the gap:

1. **Non-unique minimizing frames.** With `CoverConfig = Links ℤ G.El`, a classical choice among several minimizers can depend on links arbitrarily far away. Locality would then fail. `Branches.frame_unique` excludes this on the `usesMin` branch for every issued step.
2. **Even block ratio.** If some \(L_j\) were even, \(m(2b-1)\) would be even. The fine reflection would then be a site reflection, and the link-cut RP of R552aw would not apply. `block_odd` excludes this.
3. **Shared site tag.** Two output bonds sharing an endpoint read the same frame tag, which gives joint mean \(1/2\) and product \(1/4\). R552bf Section 4 and R552bm Section 1 include both endpoint tags in each cone, so cones of distinct cells are disjoint.
4. **Restart with mismatched arrays.** \(g^Z\ne g^-\) as arrays, yet every consumer sees only their equal profiles.

## Conditions under which the claims hold

- R552bm: issued history with `Branches` at every step; even output side \(L\ge64D\) at fixed opening (true for large periods); bare coupling \(\beta_N\ge0\); \(z\le z_0=\min(1,q_0^{-2})\); joining radius above \(10q\) (item 1); \(Cz<t\) for whichever repair threshold is used (item 2). The constants \(E(B)\) of R552ax Section 2 are finite but not explicit.
- R552ba: the issued construction at parameter 1; all openings \(k\) for (1), asymptotically in \(k\) for the \(P^{o(1)}\) and \(o(P^{1/3})\) forms; uniform in \(N>k\) and periods \(p\). The conclusion is only the two R552az gates.
- R552bf: the issued run \(R=E.\mathrm{paths}\); \(k<N\); the AK weights (6)–(7); R552aj fitting for sufficiently large \(k\). The variance premises of the spectral application are untouched.

## Integration note

The R552bm tip and this review branch contain the ancestor `b2b521f82`, whose original R552ba text carried a machine-local path that `638dc9521` removed. Gather the net contents (cherry-pick this review commit onto a sanitized line) without replaying `b2b521f82`.

## Evidence

Read-only commands, with `S` the November checkout passed as a parameter and `V=c1bb5a5566b2bad9d593980d470439f815895317`:

```sh
git -C "$S" rev-parse HEAD; git -C "$S" status --porcelain
so() { git -C "$S" show "$V:lean/$1.lean" | cat -n | sed -n "$2"; }
so YM/Lattice/Scale '1,70p;95,125p'
so YM/Lattice/Subdivision '1,40p'
so YM/Lattice/Path '120,165p'
so YM/Cells/Cut '1,70p'; so YM/Cells/Certificate '15,30p'; so YM/Cells/Polar '60,78p'
so YM/RG/History '1,240p'; so YM/RG/Patch '1,200p'; so YM/RG/Block '1,165p'
so YM/RG/PathActions '120,210p'; so YM/Lattice/Box '20,55p'
so YM/Integration/WilsonGraphPaperCorrelations '40,83p;115,130p'
so YM/SignedWilsonExpansion/Public/World '20,66p'
so YM/SignedWilsonExpansion/Warehouse/Election '60,90p'
so YM/R2I/Campaign/Accepted '50,70p;100,120p'
so YM/SignedWilsonExpansion/Vault/Market '24,35p'
so YM/Integration/WilsonLimitConstruction/FundedOriginalRun '23,67p'
so YM/OPE/Therm/Request '1,70p'
so YM/FullVolume/Cross '25,70p'; so YM/Source/Construction '15,36p'
so YM/Extra/SOURCE_HISTORIES/Issue '85,100p'; so YM/Org/Input '38,55p'
so YM/PCalc/Band '20,40p'; so YM/Shoot/Race '48,60p'
so YM/FullVolume/Dusk/Mauve '30,64p'; so YM/Source/Insertion '28,52p;93,108p'
so YM/MergeProof/Volumes '15,45p'; so YM/Extra/SOURCE_HISTORIES/Counter '36,46p'
so YM/Extra/SOURCE_HISTORIES/Accompany '34,53p'; so YM/MergeProof/License '6,16p'
so YM/MergeProof/Badlands '25,45p'; so YM/FullVolume/Fields/Pond '25,72p'
so YM/MergeProof/Bakery '20,72p'; so YM/MergeProof/Domino '15,32p'
so YM/MergeProof/Cashew '50,56p'; so YM/MergeProof/Hens '1,15p'
so YM/MergeProof/North/Clause '1,42p'; so YM/MergeProof/Velvet '38,50p'
so YM/MergeProof/Wicket '14,47p'; so YM/MergeProof/Antilles '40,56p'
so YM/MergeProof/ChaletS '20,35p'; so YM/FullVolume/Dusk/Placed '15,33p'
so YM/FullVolume/Fields/Tarry '12,72p'; so YM/MergeProof/Temper '40,48p'
so YM/MergeProof/Accent '30,48p'; so YM/Phase/Mixture '77,90p;110,140p'
so YM/FullVolume/Dusk/Tackle '20,34p'; so YM/Cells/Tiling '216,228p'
so YM/MergeProof/Croissant '36,52p'; so YM/MergeProof/Paddle '44,58p'
git -C "$S" grep -n "def chord\|chord_le_two" "$V" -- lean/YM/Gauge/MatrixGroup.lean
git -C "$S" grep -n "abbrev CoverConfig\|def expandAt" "$V" -- lean/YM
```

A second pass by the same reviewer session reopened four of these locations at the pin
(`Lattice/Scale.lean`:23–26 and 69; `Cells/Cut.lean`:58–63, where the link kind reflects
x -> 2b - 1 - x; `RG/PathActions.lean`:197–198, the definition of `kept`;
`Extra/SOURCE_HISTORIES/Issue.lean`:96, `abbrev trail`). Each reads as quoted above.

Repository notes read at their pins: R552aw `090d8caf3` Section 2, R552ax `7172b7695` Sections 1–5, R552ay `59f73d514` Sections 1–2, R552az `0bac04101` Sections 1–2, R552ak `2333c7ce7` Sections 2–6, and the diff `b2b521f82..638dc9521`.

## Not done / not checked

- No Lean execution. The restricted replay of R552bf Section 3 and the R552bm fold are paper arguments. I checked which fields of the source proofs they use, but they are not kernel-checked declarations.
- The finiteness of the extension constants \(E(B)\) in R552ax Section 2 was accepted from the covering argument, not re-derived quantitatively.
- R552ac (7) and R552aj (1) were used as stated, not re-derived beyond the radius series.
- The R552aw joint tails, the signed-gas deletion of R552as Sections 3–4, and the R552ay bounds (1)–(7) beyond the items listed above were not re-derived.
- AK (4), AK (10)–(11) and the Arbol/Vac terminal estimates were not checked beyond what R552bf Section 2 needs.
- R552bf's commands for R552ak, al, am and aj at their pins were not rerun.

## First unproved premise of the combined implication

From the side of these three notes, the chain R552aw–az + ba + bm (locality and finite-window entropy of the actual output law) and R552ak–am + bf (bounded native replacement on the issued family) is bookkeeping-complete at the paper level. The first premise that none of them proves is a uniform weak variance inequality for the actual ordinary output law on growing physical windows: R552az (6), equivalently the coarse premise CMV7 (5), with a coefficient that is uniform in the cutoff. R552ak–am need the same premise as W5. A secondary unproved layer is the set of R552aw–ay paper estimates (joint curvature tails, signed-gas deletion), which this review used but did not re-derive.
