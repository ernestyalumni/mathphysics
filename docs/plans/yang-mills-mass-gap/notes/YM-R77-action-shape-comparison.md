# YM-R77. Normalized action shape on two actual volumes and tunings

Request R-28 of the PI. Status: first checkpoint (accessibility of the tuning input only). The
analysis, the inequality and the controls follow in later commits.

November source paths below are relative to
`OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/`; every cited line was opened
in this session, and `git rev-parse HEAD` in the read-only checkout printed that pin. The
kernel-checked declarations of the Codex author are those of `ledger/evidence/YM-R69b/NativeActionScalar.lean`
at the base of this branch (`notes/YM-R69b-action-shape.md`).

## Result

1. The selected tuning of each actual volume is accessible as a named real term,
   `R.tuning.beta p N`, and it is literally the coupling of the Wilson law that every row of the
   selected family integrates against: `R.family.beta N p = R.tuning.beta p N`. Its value is fixed
   only by choice; the source records an interval, a band, a drift bound and a running bound, and
   no relation between two periods beyond period-independent bounds. **source-claims** (definitional
   chain read in the source; a kernel check is planned in the next commit).
2. The kernel-checked declarations `bare_shape`, `bare_scale`, `bare_placement` each concern one
   cutoff and one period, hence one Wilson law at one selected tuning. No kernel-checked or source
   statement contains the Wilson laws of two periods. The two-volume comparison is formulable,
   because both tunings are named terms and the finite Wilson law exists at every real coupling,
   but its value is not computable from the source. **source-claims**.

## Labels

Item 1: **source-claims** (definitions unfolded below). Item 2: **source-claims**.

## Evidence

### 1. Accessibility of the tuning input

**Where the rows' coupling comes from.** For a `Family` \(C\), `Source/Construction.lean:38` defines
`beta N p := C.path.β N p N`, and line 40 defines `omega N p F := moment (C.beta N p) F`, the
expectation in `Wilson/Law.lean:87,99` (`law G n β`, the prior with density
\(e^{-\beta\,\mathrm{energy}}\) normalized; `energy` and `bare` at lines 29 and 58). By
`RG/History.lean:202`, `History.β N p m := (rep N p m).beta`. For the selected run
`R : PhysicalNext.Repeat.Legato.Run G` (`FullVolume/Cross.lean:30–48`), `Run.family` uses the path
`Issue.trail R.T` (`FullVolume/Cross.lean:53`), and `Issue.trail V := A.B.bake.make V.history`
(`Extra/SOURCE_HISTORIES/Issue.lean:96`) with `Recipe.make _ T := ⟨a, T⟩` (`Shoot/Race.lean:56`).
Hence `R.family.path.rep N p = R.T.history N p` by definition.

**Where the tuning is stored.** The field `tuning : FullVolume.Chosen kit T`
(`FullVolume/Cross.lean:41`) has `arc p N`, a real `beta p N`, `found : beta p N ∈ Icc (arc p N).left (arc p N).right`
and `central : (arc p N).replay (beta p N) = T.history N p` (`FullVolume/Rods.lean:53–58`).
The field `Arc.top : ∀ x ∈ Icc left right, (replay x N).beta = x` (`FullVolume/Arc.lean:58–64`)
then gives
\[
  \texttt{R.family.beta}\ N\ p=(\texttt{R.T.history}\ N\ p\ N).\texttt{beta}
  =((\texttt{arc}\ p\ N).\texttt{replay}(\texttt{beta}\ p\ N)\ N).\texttt{beta}=\texttt{R.tuning.beta}\ p\ N .
\]
`FullVolume/Cross.lean:87` (the conjunct `R.family.path.rep N p = U.replay (R.tuning.beta p N)` of
`realized`) records the same identification. The value is produced by choice:
`FullVolume/Rods.lean:48–49` takes `Classical.choice` of an arc for every \((p,N)\), and the proof of
`rod` (lines 61–80) chooses a root `k p N` of the coarse response on that arc for every \((p,N)\)
separately (`choose k hx hz`, line 64).

**What is recorded about the two tunings.** All available facts are bounds that hold for each
period separately with period-independent constants:

- the band \(\beta_{N,p}\in[\hat\beta_N/2,\,2\hat\beta_N]\) (`RG/History.lean:209`, field `band` of
  `Conv`, required by `Selected.represents`, line 227), with \(\hat\beta_N>1\) by `Fits.delayed`
  (line 98). In particular \(\beta_{N,p}>1/2>0\), which is the sign needed for reflection positivity
  below;
- the drift bound of `Transfer` (lines 214–218), `reaches` (\(\beta_{N,p,0}=\bar\beta\), line 230) and
  `Running` (lines 220–221), uniform in \(p\);
- `path_shared` (line 226), which equates only the path dictionaries of two periods at equal
  \((N,m)\).

No declaration bounds \(|\beta_{N,p}-\beta_{N,q}|\) by a quantity that decays in the period; the best
consequences recorded on the base branch are the cap \(N/32\) and the little-o of the logarithmic
scale (`notes/YM-R69b-selected-tuning.md`, item 3).

**What the kernel-checked declarations contain.** In `ledger/evidence/YM-R69b/NativeActionScalar.lean`,
`bareSmear K N q y test` (lines 189–193) integrates the common bare cylinder against `K.omega N q`,
that is, against the Wilson law at `K.beta N q` on the torus `K.side N q`. `bare_scale`
(lines 214–223) and `bare_shape` (lines 225–234) are stated for one pair \((N,q)\);
`bare_placement` (lines 196–208) is stated for one pair \((N,q)\) and shows that the bare cylinder
contains no coupling and no period apart from the torus on which it is placed. `smear_shape`
(lines 176–186) has two period indices, but only \(q\)'s Wilson law appears; \(p\) enters through its
terminal matrix. Therefore no kernel-checked statement on the base of this branch involves the two
Wilson laws of two volumes.

**Consequence for the work plan.** The tuning input is accessible as terms with existence-only
properties. A numerical evaluation of either actual row is impossible from the source. Hardware is
therefore used only for (a) Lean checks of structural statements on the actual rows in the offline
container, and (b) exact finite controls in soluble model theories.

## Not done / not checked

Everything beyond the accessibility check: the identification of separations, smear normalization
and action token; the volume and tuning decomposition of the division-free cross product; the ratio
inference; the inequality or countermodel; the kernel check of the identity in Result item 1.

## Resume here

Next: kernel-check `R.family.beta N p = R.tuning.beta p N` and its positivity, then the
reflection-positivity Gram inequality for centered bare action smears on the actual rows
(`Slice/Reflection.lean`, `Cells/Polar.lean`).
