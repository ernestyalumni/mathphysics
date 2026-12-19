# YM-R552ba. The published calendar pays both opening conditions

## Result

For the issued run of R552al both conditions in R552az (1)
hold along **all** sufficiently fine openings. The budget
comes from a field of the construction actually chosen for
publication. There is no new choice of delays, order or
cutoff. This removes the calendar hypotheses in the proposed
ordinary SU(2) finite-window locality argument.

## Labels

**Source-claims** for the November construction and its typed
estimates. **Conjectured** for this application pending review.
The downstream use assumes the paper arguments R552aw–az.

## Evidence

### 1. The exact receipt

Use the same \(E=\) `construction.{0} g hg` as R552al
`cbecfaaa2` Section 1, \(R=E.\mathrm{paths}\) and
\(K=R.\mathrm{family}.\mathrm{path}.\mathrm{levels}\).
The following is a source projection, with paths relative
to `lean/YM` at the pin in Section 3.

* `Integration/WilsonGraphPaperCorrelations` 57–59, 75–76,
  120–127 uses this construction for `issued.runs`, with
  parameter 1. `SignedWilsonExpansion/Public/World` 43–47
  gives `E.receipts` of type `PaidP` for these same paths,
  start and pillars.
* `SignedWilsonExpansion/Warehouse/Election` 76–83 gives
  `E.receipts.way`, a `Broad` witness on those pillars.
  `R2I/Campaign/Accepted` 114–115 and 54–66 project
  `.paid.stoves`. Thus
  \[
        E.\mathrm{receipts.way.paid.stoves}
                   :\mathrm{OPE.Therm.Poetry}\ K .
  \]
  Compare the actual use `p.way.paid.stoves` in
  `SignedWilsonExpansion/Vault/Market` 31. The other projection
  `E.receipts.receiptsP.1` has first conjunct kernel penalty
  equal to 1 by `Integration/WilsonLimitConstruction/FundedOriginalRun`
  36–40.
* `OPE/Therm/Request` 12–18, 26–27 gives `Offstage` for
  **each** \(k\), with \(i=J(k)\), stage \(K.\mathrm{params}(k)\),
  block \(L_k=K.S.\mathrm{block}(k)\) and \(x=\widehat\beta_k\).
  In particular `strain` pays the inverse linear coefficient,
  which is absent from `Calendar.Fits.logCost`.

The construction's existential origin plays no role after
this projection. In particular the existence of a slower
calendar satisfying extra entrance demands would by itself
give no conclusion about a previously fixed publication.

### 2. Arithmetic on the selected history

Write \(C_0,\sigma,b,c_{\rm dir},c_{\rm lin}\) for the
level-\(k\) path bound, width, relaxation, direct and linear
coefficients. `RG/History` 36–52, 68, 204–209, 225–229 and
`RG/PathActions` 126–133 identify these via `Conv` for every
period and \(k\le N\), with positive summands in `jobs`.
Put \(u=\log x\). The five fields `track`, `strip`,
`strain`, `pedestal` and `jobs` imply
\[
 \begin{split}
  L_k&\le u,\quad 10/\sigma,\ 10/c_{\rm lin}\le u,\\
  10^5(J(k)+1)&\le u,\\
  10^5(1+C_0+b+c_{\rm dir})&\le u .
 \end{split}                                                       \tag{1}
\]
Use `Fits.stepSlow` at this point. The patch of the step **to**
\(k\) has index \(J(k+1)\le J(k)+1\) by `RG/History` 79–82,
88–94. The next coefficient enters through the noise in
R552ay. With \(g_0>0\) the fixed slope and
\(s=\log(1/a_k)\), `Lattice/Scale` 108–110, 117 and
`RG/History` 70–74 give
\[
 x=\mathrm{bar}+g_0s\longrightarrow\infty,\qquad
 \widehat\beta_{k+1}=x+g_0\log L_k\le x+g_0\log u .
\]
The `Conv.band` estimate at \(k+1\) applies also if \(N=k+1\).
Thus \(2|\rho|\le4(x+g_0\log u)\) in R552ay (1).
For \(P=\exp((\log u)^2)\) we have
\[
 \begin{split}
 1+C_0+c_{\rm dir}+c_{\rm lin}^{-1}+J(k+1)&=O(u)=P^{o(1)},\\
 \log(2+x+\widehat\beta_{k+1}+C_0+c_{\rm dir}
                      +\sigma^{-1}+b)&=O(u)=o(P^{1/3}).
 \end{split}
\]
Indeed \(\log u/(\log u)^2\to0\). The assertions are uniform
over all later cutoffs and periods since the bounding quantities
depend only on the issued calendar. This proves both gates of
R552az `0bac04101` without taking a subsequence.

In particular, subject to R552aw–az and their other hypotheses,
R552az (4) is available at fixed opening on fitting tori for
the ordinary output law. The prescribed returns first in cutoff
at fixed issued period and then along the same outer return
are unchanged. One still needs uniform variance control such
as R552az (6) and the other hypotheses of the spectral reduction.

### 3. Source checks

Read-only excerpts in the session on December 19, 2026.
The first two commands use the mathphysics repository and
the remaining commands use the local November source.

```sh
git show cbecfaaa2:docs/plans/yang-mills-mass-gap/notes/YM-R552al-issued-family.md |sed -n '23,55p'
git show 0bac04101:docs/plans/yang-mills-mass-gap/notes/YM-R552az-native-window.md |sed -n '22,59p;142,176p'
S=/media/propdev/Expansion/openclaw/.openclaw/workspace/repos/yang-mills-group/OpenAI-YM-20261104
V=c1bb5a5566b2bad9d593980d470439f815895317
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Integration/WilsonGraphPaperCorrelations '40,83p'
so YM/Integration/WilsonGraphPaperCorrelations '119,128p'
so YM/SignedWilsonExpansion/Public/World '22,65p'
so YM/SignedWilsonExpansion/Warehouse/Election '31,90p'
so YM/R2I/Campaign/Accepted '111,119p'
so YM/R2I/Campaign/Accepted '52,74p'
so YM/SignedWilsonExpansion/Vault/Market '26,34p'
so YM/Integration/WilsonLimitConstruction/FundedOriginalRun '23,67p'
so YM/OPE/Therm/Request '1,69p'
so YM/RG/History '32,116p'
so YM/RG/History '201,220p'
so YM/RG/History '225,235p'
so YM/RG/PathActions '122,159p'
```

## Not done / not checked

**GAP:** No Lean replay or independent verification of the
source proofs. This checks the two scalar growth conditions.
It gives neither a block variance bound nor a mass gap.

## Resume here

Check the source projection and the adjacent-level index
independently. For the remaining variance question, retain
the actual distribution of the exterior when comparing a
window with local Gibbs laws.
