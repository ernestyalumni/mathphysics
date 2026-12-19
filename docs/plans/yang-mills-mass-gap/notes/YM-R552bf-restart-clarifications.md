# YM-R552bf. Exact restart and issued-family identifications for R552ak–am

## Result

This supplement implements the precision changes requested
by the independent R552akr2 review. The two level objects
are definitionally equal. At the interior restart both
singleton functions agree, including the transported box
profile. The lower induction needs only the restricted
fields listed below. The original pins and numerical
budgets are unchanged.

## Labels

**Source-claims** for the November contracts at the pin in
Section 6. **Conjectured** for their paper application pending
review of these clarifications. Read with R552ak `2333c7ce7`,
R552al `cbecfaaa2` and R552am `1229b1c1c`. The suffixes
AK, AL and AM below refer to these notes.

## Evidence

### 1. Exact levels for AL Section 1

Use paths relative to `lean/YM`. Put \(R=E.\mathrm{paths}\)
for AL's issued construction, \(C=R.\mathrm{family}\).
By `FullVolume/Cross` 40, 53 and `Source/Construction` 24–30
the path of this family reduces to `Issue.trail R.T`. The
following are definitional reductions, not transport by
an equality between two chosen runs.

```text
R.family.path.levels
  = (Issue.trail R.T).levels
  = (R.alloy.B.bake.make R.T.history).levels
  = (History.mk R.alloy.B.a R.T.history).levels
  = R.alloy.B.a
```

In detail, `Extra/SOURCE_HISTORIES/Issue` 96 unfolds
`trail` for a `Bolt`. `Org/Input` 44, 47–51 puts the
history on exactly `R.alloy.B.a`, with `choice` for that
same `make`. `PCalc/Band` 26–35 gives
`R.alloy.B.bake` type `Recipe R.alloy.B.a`.
`Shoot/Race` 56 defines `Recipe.make` as the pair of this
implicit levels parameter and the supplied trajectory.
`RG/History` 195–197 projects the first component. Thus
`Ties.tabs` and all level arguments of `Ties.scrim` in
`FullVolume/Cross` 65–68 apply directly. The projection also
identifies every representative on the specified trajectory.
No substitution of another construction or use of a limiting
identification is needed.

### 2. Pointwise identities for AK Sections 4–5

The precedent is `FullVolume/Dusk/Mauve.puddingR` 38–63.
In particular lines 46–47 use `C.linearO` with `map_neg`,
so \(C.O(-v_j)=-C.O(v_j)\) as functions with the same
\(N,p,d,0\). The top proof uses `Cream` at \(N\). Our
argument uses its coordinate and sign calculation at an
interior stop and supplies the polynomial initialization
there separately.

Fix a column \(j\), one cell \(c\), its motion and its
aligned center. Suppress \(N,p\). Write \(D\) for the
terminal isomorphism, \(a^*=a_j^*\), \(v_j=D a^*\),
\(b_0=I_k^{-1}e_j\), \(P(v)=M_k.\mathrm{plays}(v)\),
and \(R_k\) for the level representative. Write \(E(Z)\),
\(K(Z)\), \(d(Z)\) for the untransported exponential entry,
forced **profile** and singleton density at zero, respectively.
Use `Source/Insertion` 35–50 and `MergeProof/Domino` 22–23.
The actual parcel of \(-v_j\) is \(P(-a^*)\) by the entries
identity in `MergeProof/Badlands` 38–41 and the calculation
in `FullVolume/Fields/Pond` 41–45. Any choice of the witness
there gives the same factory entry at this argument.

With \(X_j\) from AK (3), `Extra/SOURCE_HISTORIES/Counter`
40–43 and `Accompany` 38 give
\[
 Z_k=\mathrm{beside}\bigl(
        \mathrm{beside}(X_j,P(-b_0)),P(b_0-a^*)\bigr).
\]
At every configuration, and for every box for the profiles,
\[
 \begin{aligned}
 E(Z_k)&=a_k^d h_j+ E(P(-a^*)),\\
 K(Z_k)&=K(P(-a^*)),\\
 d(Z_k)&=a_k^d R_k.\mathrm{eval}\ h_j+d(P(-a^*)).
 \end{aligned}                                                     \tag{1}
\]
For the first two lines apply `MergeProof/Volumes` 26–28,
37–41 twice with the remainder receipts of AK Section 2
(the intermediate `pair` also has its remainder budget).
The regular terms are masked on supports common to all
bare coordinates by `Source/Insertion` 100–102, so linearity
is preserved term by term. The summability from the
remainder bounds permits addition of the sums. The forced
profile uses the same argument on each barcode fiber, as
in `MergeProof/License` 11–14. Add the two bare arguments
before evaluating the resulting linear maps. \(X_j\) has
zero forced and regular arrays. The **third** identity is
independent of any identification of enumerated arrays.
Apply `MergeProof/Antilles` 49–52 with \(m=k,v=-a^*\)
and use the zero forced array of \(X_j\).

Let \(a_k^{-d}\) be `alto`, `MergeProof/Cashew` 54.
Use the original transported negative exponential singleton
\(F^-=\mathrm{indexX}(-v_j,k)\). Let \(g^-\) be its dominated
forced array supplied in `Ponds.past`, and \(g^Z\) the
new dominated array chosen using `Domino.sparkling` on
\(Z_k\). Denote by \(H_c=\mathrm{copy}_{c,k} h_j\)
the unscaled copy of the already normalized AK (3).
Writing \(T\) for `tapes` of the forced array as in
`MergeProof/Wicket` 34–35, the identities at the join are
\[
 \begin{aligned}
 F_{\rm disc}(k)&=\mathrm{liftF}(Z_k)=F^-+H_c,\\
 T_{\rm disc}(k)&=\mathrm{profile}_{R_k}(g^Z)
   =\mathrm{liftK}(Z_k)=\mathrm{Ktone}(-v_j,k)
   =\mathrm{profile}_{R_k}(g^-)=T_{\rm nat}(k),\\
 \mathrm{coin}_{R_k}(F_{\rm disc}(k),g^Z)
   &=\mathrm{coin}_{R_k}(F^-,g^-)+R_k.\mathrm{eval}\ H_c .
 \end{aligned}                                                     \tag{2}
\]
The middle line is **function equality on every box and
configuration**, with the cell argument restored by doing
this for each \(c\). The other lines hold on every
configuration. For the first two lines use (1) with the
same `radiant` and `sunny` in `MergeProof/Bakery` 24–25
and `Badlands` 31–32. The real factor \(a_k^d\) commutes
with conjugation and cancels `alto`. The profile equalities
use `Domino` 27–28 and `Pond` 53–54, 61–65.
For the last line, use `MergeProof/North/Clause` 34–40,
`Float.coin_port`. The two forced arrays are dominated
by `Wicket.Nectar.stocked` on the native side and
`Domino.sparkling` on the discrepancy side. The required
`Valid` is `Selected.represents.good.labels` by
`RG/History` 172–174, 204–209, 225–229. Hence, for fixed
\(F^-\), one may change \(g^-\) to \(g^Z\) by the middle
line. Now add \(H_c\) using the literal formula for
`coin` in `MergeProof/Hens` 13 with the array unchanged.
This proves the last line without identifying the raw
enumerations of the two arrays. As a check, the native
construction `MergeProof/Velvet.sweet` 41–48 and the new
construction `Bakery` 41 both choose via `sparkling`,
which also represents their scaled transported densities
directly, consistent with (1).

### 3. Restricted replay for AK Section 5

Retain the same \(N,p\), doors, activity inventories and
representatives throughout. Use the native polynomial
\(\mathcal P_k^-\) and then AK (9). For the native stop
retain all three conjuncts of `Frost.upper` at \(k\),
before `FullVolume/Dusk/Placed` 30 projects the last one.
By `MergeProof/ChaletS` 28–31 they are integrability, the
singleton function identities and `Served`. Bounded
multiplication preserves integrability. Formula (2) proves
the new singleton identities using the unchanged constant
coefficient. In `MergeProof/Accent` 41–46 the added
singleton exponential changes only the exponential
singletons. Its flag profile agrees by (2), so the two
higher arrays and their costs are unchanged. This gives
the three initial assertions at \(k\) for the new polynomial.

For clarity, the following are restrictions of the **proofs**
of the relevant lemmas. They do not construct an artificial
instance of the full top structures at \(k\).

* Replay `MergeProof/Bakery` 41 and 49–70 with `Yeast.ticks`
  and `rates` on \([l,k]\), `votes` on \([l,k)\). The latter
  supplies both the density push and the finite `Tale` by
  `Challenge.ships.debt` and `Accord.plays` as in
  `MergeProof/Croissant` 47–49. Use the original selected
  history, sound section and doors, the embedding path,
  `Fiesta` and the positive decreasing weights from AK (6)–(7).
  Use `sparkling` on the closed interval, the scaled and
  transported `Tale` and its two price checks for each step,
  then `starship` on that step. This gives `Nectar.stocked`
  on \([l,k]\) and `sways,feeds` on \([l,k)\) with no use
  of `Yeast.cream,bill` or `Nectar.writes,patent` for the
  modified input.
* Use `MergeProof/Paddle.desal` 47 onward for the march
  starting at \(l\) with AK (6), retaining `Matchup.pos,occ`
  on \([l,k]\), `next,pins,runs` on \([l,k)\) as defined
  in `MergeProof/Wicket` 24–29. The value at \(k\) agrees
  with the input price of the separate native march starting
  there. The two marches agree at this join without multiplying
  the join weight twice.
* For each \(l\le i<k\), copy `FullVolume/Fields/Tarry`
  53–70 with `Retain.days` at \(i\), the listed restricted
  fields and the actual recurrence for the polynomial push.
  Lines 56–58 give the two integral assertions through
  `push_get` and `feeds`. Lines 59–68 use the transported
  finite sets and costs of `sways`, both occupancies, positions
  and `Repegs`, both endpoint positivities, and `stocked`
  at the output, exactly the uses in `MergeProof/Temper.Duty.pre`
  43–47. The incoming full support exponent dominates the
  same exponent minus four. Lines 69–70 give the outgoing
  full exponent. Since \(i+1\le k<N\), neither endpoint
  uses the top branch of `topPitch`. This recovers all
  three assertions inductively with the original \(N\).

AK Section 6 thus still uses the terminal estimate at \(l\)
on the resulting polynomial. There is no second application
of the birth step, and no continuity requirement on the
modified polynomial at \(k\).

### 4. Conditional product in AK (11)

For **every** copied cell, begin at \(k\) with all bonds read
by its masked stencil including the flag layer, both endpoints,
and any reversal offsets. For a step \(i+1\to i\) with
\(k\le i<N\), include at \(i\) the frame tags at both endpoints
of each read bond, that bond's predictor tag and noise seed.
Propagate to \(i+1\) all input bond reads of both frames and
their probabilities (including the `expandAt` patches),
and those of every connector and straight travel path used
in predictor selection and prediction. Include endpoints
again. Iterate with fresh seeds at each level.

Use the fitting inequalities R552aj (1) with its observation
level taken to be \(k\). The fixed level-\(k\) stencils fit
within \(a_m/4\) of each center for sufficiently large \(k\).
The accumulated expansion through all finer levels including
endpoint margins is bounded as in R552ac (7) by
\(\sum_{i\ge k}(J(i+1)+6)a_i\), with the extra margin in
R552aj (1). Thus the cones lie strictly inside their
respective cells, even across periodic seams. This includes
all cells in the repeated tiling, not just the cells initially
occupied in the word.

`RG/Block` 27–46, 63–67 factors the choices into independent
site frames given the input, independent bond choices given
frames and input, and independent normalized bond noise
given those choices. Consequently **conditional on the fine
field** the copied outputs are functions of disjoint families
of independent seeds. In particular, for any subset of cells,
their stop functions have conditional joint mean equal to
the product of the conditional means. Merely disjoint tested
bonds would not suffice. For example two indicators of a
common fair frame bit have joint mean \(1/2\) and product
of means \(1/4\), the reviewer's control.

`RG/History.BlockControl.symmetric` and `gauge` 111–119
supply the aligned copy and gauge equivariances. Use
`FullVolume/Dusk/Tackle` 23–31 for the migrating centers
and `Cells/Tiling` 220–224 for conjugation. Change variables
in each probability kernel using Haar invariance. The copy
of a conditional mean then equals the conditional mean
of the copy, since conjugation commutes with the real
kernel. Multiplying by the fixed fine marks and expanding
over subsets now proves the conditional product step in
AK (11), including the sign from `C.linearO`.

### 5. AL and AM details

* AL Section 3 uses the bounded measurable complex extension
  of R552ac Section 1 for the moving copied masks. At fixed
  regulator approximate an invariant local disk-valued function
  on its local marginal in ordinary \(L^2\) by continuous
  functions, project to the disk, and average over the
  incident site gauges. These are continuous with the same
  support and range. Disk projection and averaging do not
  increase the error to the invariant target. Real and
  imaginary parts use the real bounds, and reflection
  and translation preserve the norm. Thus products pass
  by Cauchy–Schwarz with the same uniform constants up to
  the fixed complex splitting factor. This extends the
  **resulting readings** without passing single-block
  oscillations to an \(L^2\) limit.
* AL Section 4 uses **injectivity**. `Phase/Mixture` 83
  states `Resolution.Out.onto` as `Function.Bijective`
  on the character map. Lines 128–136 give a point and
  `Selection.Certificate.decomposition`. When the algebra
  is scalar, all unital complex characters agree, so
  injectivity forces the points to coincide. A surjection
  alone could have two preimages. Use lines 113–117 for
  the word barycenter. The argument requires the one-dimensional
  fixed space of AL, which a difference estimate alone
  does not imply.
* AM Section 3 uses each fixed integer forward translate of
  the **whole** fine test including its dependence cone.
  Its left time margin stays positive, and its finite upper
  time extent fits before the other seam for sufficiently
  large periods. For a fixed finite Gram minor take the
  maximum of the finitely many fit thresholds. The issued
  outer lengths diverge. There is no simultaneous fit of
  all shifts on one finite torus.

### 6. Checks

The commands below displayed the source excerpts in the
session. The first argument supplies the local November
checkout. Paper variables refer to the relative note paths
of the indicated suffixes. R552akr2 is the separate review
record on the coordination thread.

```sh
git show 2333c7ce7:$FAK |sed -n '178,335p'
git show cbecfaaa2:$FAL |sed -n '52,73p;151,176p;199,225p'
git show d6e54e553:$FAM |sed -n '159,179p'
git show 638dc9521:$FAC |sed -n '27,75p'
git show d6e54e553:$FAJ |sed -n '37,65p'
git show d6e54e553:$FAJ |sed -n '61,76p'
S=$1
V=c1bb5a5566b2bad9d593980d470439f815895317
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/FullVolume/Cross '30,32p;40,47p;53p;65,69p'
so YM/Source/Construction '24,35p'
so YM/Extra/SOURCE_HISTORIES/Issue '90,99p'
so YM/Org/Input '43,51p'
so YM/PCalc/Band '26,38p'
so YM/Shoot/Race '50,59p'
so YM/RG/History '111,119p;191,199p'
so YM/RG/History '169,180p'
so YM/RG/History '204,209p;225,229p'
so YM/FullVolume/Dusk/Mauve '37,54p'
so YM/FullVolume/Dusk/Mauve '55,63p'
so YM/Source/Insertion '30,51p'
so YM/Source/Insertion '93,107p'
so YM/MergeProof/Badlands '29,44p'
so YM/FullVolume/Fields/Pond '27,47p'
so YM/FullVolume/Fields/Pond '48,60p'
so YM/FullVolume/Fields/Pond '60,71p'
so YM/Extra/SOURCE_HISTORIES/Counter '38,45p'
so YM/Extra/SOURCE_HISTORIES/Accompany '36,41p;48,52p'
so YM/MergeProof/Volumes '22,43p'
so YM/MergeProof/License '8,15p'
so YM/MergeProof/Antilles '43,55p'
so YM/MergeProof/Cashew '52,55p'
so YM/MergeProof/Bakery '23,26p;31,36p;41p'
so YM/MergeProof/Bakery '49,70p'
so YM/MergeProof/Domino '18,24p'
so YM/MergeProof/Domino '27,31p'
so YM/MergeProof/North/Clause '1,13p;29,41p'
so YM/MergeProof/Velvet '41,49p'
so YM/MergeProof/Hens '12,14p'
so YM/FullVolume/Dusk/Placed '17,32p'
so YM/MergeProof/ChaletS '23,34p'
so YM/MergeProof/Accent '35,47p'
so YM/MergeProof/Croissant '30,55p'
so YM/MergeProof/Wicket '24,46p'
so YM/MergeProof/Paddle '46,57p'
so YM/FullVolume/Fields/Tarry '52,71p'
so YM/MergeProof/Temper '43,47p'
so YM/RG/Block '27,44p;68,77p'
so YM/RG/Block '44,67p'
so YM/FullVolume/Dusk/Tackle '23,33p'
so YM/Cells/Tiling '220,227p'
so YM/Phase/Mixture '77,86p;113,118p'
so YM/Phase/Mixture '128,146p'
```

## Not done / not checked

**GAP:** No Lean implementation of the restricted replay
or independent proof of the source contracts. The variance
premises and other dependencies of the spectral applications
remain separate. No unconditional gap claim.

## Resume here

Review (2) using `Float.coin_port` and both domination
receipts. Check the definitional reductions of Section 1,
the restricted time intervals, and the all-cells seed
geometry before relying on the replacement argument.
