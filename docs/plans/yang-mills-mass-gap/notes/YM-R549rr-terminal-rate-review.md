# YM-R549rr. Terminal estimate and the fixed-period rate dependency

## Result

Accept the explicit terminal exponent in Fable's premise ledger
(`8d68c852`) against the pinned November source (`c1bb5a5566b2bad9d593980d470439f815895317`).
Accept \(394/49\) as one sufficient radius threshold for replacing
two grade-four marks, conditional on R546 (1). With the
subpower bound already in R549, any \(gD>8\) suffices for the
same qualitative replacement. Neither exponent is a rate
of convergence of the original Wilson readings.

Following the Cauchy proof past `Branch.stays` leads to the
comparison of two fixed-scale native maps, `Boutique.cams`. Its two
statements are qualitative. The source proof exposes which
numerical errors must be bounded to make this part effective.
This review reads the pinned source and does not execute Lean.

## 1. Terminal linear map

Put \(r=\mathtt{ref}(d)\), \(b_m=\mathtt{block}(m)\), and
\(c_{m+1}=\mathtt{params}(m+1).\mathtt{columns}\). For the
input \(T^{-1}v\) at level \(N\), the coefficient vector reads
\(v\) at \(r\). The `back` field gives
\[
 \|T^{-1}v\|_1\le\|v\|_1\prod_{m=r}^{N-1}c_{m+1}.
\]
Both endpoints and direction are pinned in
`lean/YM/Source/Insertion.lean:95–111`. This is the full norm, including the unit
coordinate, by `lean/YM/Labels/Reference.lean:128`. The inequality is an empty
product at \(N=r\).

`Makes.stages (lean/YM/Source/Construction.lean:47–49)` gives \(J(r)\ge d+3\). By monotonicity
and the logarithmic cost constraint in `lean/YM/RG/History.lean:92,106–109`,
each \(\log c_{m+1}\le (d+3)^{-2}\log b_m\) for \(m\ge r\).
The divisions use \(b_m\ge3\), positive \(J(m+1)\), and
positive priced columns. The exact mesh step in `lean/YM/Lattice/Scale.lean:96`
telescopes the blocks. Thus
\[
 \|T^{-1}v\|_1\le (a_r/a_N)^{1/(d+3)^2}\|v\|_1
\]
for all fitting cutoffs and periods. For \(d=4\) the exponent
is \(1/49\), with no need to choose a large intermediate scale.
The stage, block, and frame bounds in this comparison are
independent of the period. The terminal map itself may
depend on the period.

## 2. Radius for two grade-four marks

For separated points the two fine supports are disjoint
from each other's prediction box for small enough mesh.
Multiplying the \(L^1\) prediction error in R546 (1) by the
other mark's sup norm is valid because that other fine mark
is exterior or its predictor is coarse-measurable.
The radius \(R=\lceil A\beta+D\log(1/a_N)\rceil\) meets the
R546 logarithmic size restriction at sufficiently fine
cutoff and \(A\ge C_0\) gives an error bound
\(2C a_N^{gD}M_1 M_2\). Both statements are conditional
on the law and measurable records of R546.

A fixed polynomial frame and the explicit terminal estimate
give \(M_1 M_2\le C a_N^{-8-2/49}\widehat\beta_N^{(G_1+G_2)/2}\).
The sufficient threshold \(gD>8+2/49=394/49\) is therefore
right. The arbitrary-power estimate for the same product
from R549 gives, for every \(\eta>0\),
\[
 2C M_1 M_2 a_N^{gD}
 \le C_\eta a_N^{gD-8-2\eta}\widehat\beta_N^{(G_1+G_2)/2}.
\]
For \(gD>8\) choose \(2\eta<gD-8\). Equivalently one can use
R549 (1), which already absorbs the logarithms.
The strict threshold \(8\) here is a sufficient infimum for
this argument with \(A\ge C_0\); it gives no claim at equality.
The \(394/49\) margin is useful for advertising a specified
early-stage exponent rather than relying on how far out
the schedule reaches \(J\ge1/\sqrt{\eta}\).
These estimates concern the difference of the native
reading and its exact coarse prediction at a common cutoff.
The finite signed reading has the same conditional error
bound after multiplying each individual error by the
absolute value of its coefficient and adding.

## 3. What would make the source Cauchy argument quantitative

- `lean/YM/FullVolume/Gables/Master.lean` line 44–53 proves `Branch.stays` by
  `Gear.spends` and `Gear.hides`. At each fixed scale it gives a
  Cauchy coefficient and a Cauchy captured insertion. It
  supplies neither an index nor a numerical envelope in the
  cutoff.
- `lean/YM/FullVolume/Mark/Sages.lean`, lines 22–39, contains a geometric error
  \(2^{1-j}\) for replacing the Gram at scale \(i\) by an
  approximation that starts \(j\) levels above it. Its
  eventual threshold uses the finitely many recursions
  being active and the comparison of the truncated sequence.
  The factor \(2^{-j}\) is in the truncation depth, not a
  cutoff-index rate.
- `lean/YM/FullVolume/Mark/Nursery.lean`, lines 39–56 and 61–70, passes first from
  fixed-input comparisons to `NearX` and `TwoFold` and
  then to their variable-Gram versions. It uses an
  arbitrary-cofinal-sequence argument for the fixed-input
  comparisons. The proof in `lean/YM/FullVolume/Gables/Pole.lean`, lines 39–58, invokes
  `Boutique.cams` in `lean/YM/FullVolume/Rank/Tracks.lean` at line 79. This supplies
  coefficient-map and recorded-insertion convergence for
  fixed inputs through `Boutique.hazel` and `Hue.assures`, stated as
  two `Tendsto` limits. This is the next concrete comparison
  to quantify. The bounds inside those two calls are not
  audited here.

The inverse step exposes a simple dependency. For the
relations \(x_{i,n}=S_{i,n}x_{i+1,n}\), let \(B_i\) bound
the inverse norm in the full coefficient norm. Whenever
both relations hold at cutoffs \(n,m\), subtract and apply
the inverse at \(n\):
\[
 \|x_{i+1,n}-x_{i+1,m}\|_1
 \le B_i\bigl(\|x_{i,n}-x_{i,m}\|_1+
      \|S_{i,n}-S_{i,m}\|_{1\to1}\|x_{i+1,m}\|_1\bigr).
\]
The fixed reference readout makes the first term zero for
\(i=r\). Thus an effective map comparison and the known
bounded inverse suffice at that first step. Iterating at
any fixed finite scale would propagate an input modulus,
and the captured insertion also needs the Gram comparison.
As a scope control, in one dimension let the coarser
coordinate be \(1\), with \(S_{r,n}=1+\epsilon_n\),
where \(0<\epsilon_n\le1\) tends to zero at any chosen
speed. The inverse has norm at most one and the finer
coordinate has error \(\epsilon_n/(1+\epsilon_n)\).
The abstract bounded inverse and qualitative Cauchy
properties alone permit every such speed.

## 4. The two estimates below the fixed-input comparison

The next layer separates a countable summation from the
finite collection of comparisons needed for a prescribed tolerance.

- In `lean/YM/FullVolume/Rank/Stitch.lean`, lines 104–130, `Boutique.linters` compares
  main, regular, and forced columns one at a time. The common
  unit column is exactly fixed at lines 108–121. The other
  main columns use `graces`, the regular columns use
  `perfume`, and the forced columns use `verdun`.
  The summable dominating budgets used at lines 124–130
  come from `dolls` (lines 63–77), with the main term
  finite and the remaining budgets taken from the regular
  and forced bounds of the fixed input.
- `lean/YM/FullVolume/Rank/Wind.lean`, lines 27–49, shows explicitly how to turn
  this into an estimate. Write \(w_j\) for a common
  dominating budget of both components at column \(j\).
  For a finite set \(J\), give the difference at each
  retained column a certified cost \(\delta_j(n,n')\).
  The upper bound on the remerged remainder is then
  \[
       \sum_{j\in J}\delta_j(n,n')+
                       2\sum_{j\notin J}w_j .
  \]
  The coefficient error has the same triangle-inequality
  bound if the retained costs also cover the coefficient
  norm. The factor two pays each omitted component once.
  A numerical tail estimate and a finite list of
  two-cutoff comparisons therefore suffice to make the
  summation effective. A plain summability assertion
  provides no computable choice of the finite set.
- The nontrivial column comparisons pass through
  `Boutique.brioche` in `lean/YM/FullVolume/Rank/Brunch.lean`, lines 47–64. It uses
  `Boutique.micro` in `lean/YM/FullVolume/Rank/Lyrics.lean`, lines 82–105. The latter calls
  `Umbra.spanV (FullVolume/Umbra/Bale.lean:62–76)` for the regular component and `Umbra.backdrop (FullVolume/Umbra/Liner.lean:46–61)`
  for the two real parts of the forced contribution.
  This splits the remaining analytic work into effective
  local activity comparisons and effective forced-slot
  comparisons, before the known summation and inverse
  steps. The displayed source contracts summarize
  convergence through `SeatE.cost` and `Credit` rather
  than providing numerical two-cutoff envelopes.

## Resume here

For the fixed-period cutoff error, start with a numerical
two-cutoff bound at one fixed RG level in the comparison
used by `lean/YM/FullVolume/Rank/Tracks.lean`, including the activation threshold.
Propagate through the inverse and Gram recursions before
adding the native pointwise interpolation and truncation
errors. The audit settles the stated coefficient bound and
conditional radius threshold. The physical return and
outer tuning comparison remain open.
