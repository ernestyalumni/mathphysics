# YM-R549r. Source audit of the native normalization and return

## Result

R549 at `f506b932` needs a source correction in Section 1.
In the pinned November package, `TransferData.Based.front` has the opposite direction from the claimed iteration, and `Frame.coeffSize` includes the unit coordinate.
The adjacent `back` field gives the required upper bound directly, with no block power. This yields the stronger full-cylinder estimate \(C_{\varepsilon,v}a_N^{-d-\varepsilon}\), uniform in the period index.
The ordinary reduction then goes through under R546 on the native fixed-period patch, with its existing cutoff and refined outer return.
I verified the author revision `e6a0a189`, which implements this repair and restores explicit modular separation. The revised statement passes under its stated inputs.

## Labels

**Source error reproduced and repair checked, conditional.** Same-family manual source audit, without Lean execution.

## Evidence

Read R549 with `git show f506b932:docs/plans/yang-mills-mass-gap/notes/YM-R549-native-coarse-reduction.md`.
Read the repaired version with `git show e6a0a189:docs/plans/yang-mills-mass-gap/notes/YM-R549-native-coarse-reduction.md`.
Verified the November source checkout at `c1bb5a5566b2bad9d593980d470439f815895317` and read the files below at that pin.

### 1. Repair the coefficient iteration

`lean/YM/Source/Insertion.lean:77` defines the actual cylinder from \(a_N^{-d}\), the inverse-threshold scaling, and the fixed section at \(T.\mathrm{terminal}^{-1}v\).
At lines 95–111, write \(x_m=(T.\mathrm{entries}\ m\ (T.\mathrm{terminal}^{-1}v)).x\), so \(x_r=v\) by `reads` and \(x_N=T.\mathrm{terminal}^{-1}v\) by `bare_coord`.
The actual bound at lines 97–99 is
\[
             \|x_m\|_1\le c_{m+1} b_m^d \|x_{m+1}\|_1 .
\]
Even in one dimension this allows arbitrarily large \(\|x_{m+1}\|_1/\|x_m\|_1\) and cannot prove the proposed upper bound on the inverse terminal coordinates.
At `lean/YM/Labels/Reference.lean:123`, `core` sets coordinate zero to zero. At line 128 `coeffSize` is \(\sum_i|x_i|\), without that deletion.

Use `back` at `lean/YM/Source/Insertion.lean:95`, which gives
\[
       \|T.\mathrm{terminal}^{-1}v\|_1
              \le \|v\|_1\prod_{m=r}^{N-1} c_{m+1}.
\]
This bound includes every coordinate.
It is available for the same input and levels via `Family.Makes.calibrated` at `lean/YM/Source/Construction.lean:61`.

The correction needs no new cost estimates. In `lean/YM/RG/History.lean:34` and `lean/YM/RG/PathActions.lean:125` the other terms entering the `logCost` numerator are positive, and the column price is at least one.
Thus `History.lean:106` gives \(\log c_{m+1}\le J(m+1)^{-2}\log b_m\), with \(\log b_m>0\) by `lean/YM/Lattice/Scale.lean:24`.
The `deep` field at `History.lean:94` makes \(J(m+1)^{-2}\le\eta\) eventually for each \(\eta>0\).
Combining the finite prefix and `Scale.lean:96` gives \(\prod c_{m+1}\le C_\eta a_N^{-\eta}\), uniform in \(p\).

`History.lean:70` sets \(\hat\beta_N=\bar\beta+B\log(a_N^{-1})\), and lines 71–74 multiply its inverse square root by an exponential of a real square. Its monitor is at least one.
`Reference.lean:58` scales each coordinate by its own nonnegative second grade component as a power. Consequently the inverse-threshold factor costs at most \(\hat\beta_N^{G/2}\), where \(G\) is the maximal second grade component in the fixed frame.
`lean/YM/Source/Local.lean:85`–106 evaluates finite-stencil entry polynomials. Unitarity bounds entries and their conjugates, so there is a fixed coefficient-sum bound for each basis vector.
Together these estimates give \(\|O_{N,p}(v)\|_\infty\le C_{\varepsilon,v}a_N^{-d-\varepsilon}\) for every \(\varepsilon>0\), after using part of \(\varepsilon\) for the logarithmic factor.

The scalar argument in R549 also checks for a fixed native token. `Reference.lean:78` and `Local.lean:138` make the difference upon deleting the unit a literal constant.
`lean/YangMills/FiniteVolume.lean:33`–42 applies at the one-point origin in the strict period patch, where one-point separation is vacuous and the lattice node is exactly zero by `lean/YangMills/WilsonLattice.lean:51`.
`lean/YangMills/WilsonProof/WilsonBridge.lean:30` identifies its expectation with the ordinary moment. The literal translation at `Construction.lean:69` transports that expectation.
Thus the return would bound the discarded scalar given a core bound. The full `back` estimate already supplies the scalar bound uniformly in the period index.

### 2. Preserve native finite-period hypotheses

`History.lean:220`–231 at \(m=N\) gives asymptotic logarithmic bare tuning and the bare Wilson starting density. The coefficient \(B\) is positive for the simple group by `lean/YM/Gauge/Casimir.lean:174`.
`WilsonBridge.lean:24` identifies the law, with `lean/YM/Gauge/MatrixGroup.lean:116` giving the ordinary \(1-\tau\) price in the fundamental SU(2) representation.
`Scale.lean:60`–69 makes the original side divisible by four regardless of the odd scheduled block factors. The auxiliary factor-two observation requires no alteration of the original path, regulator, or law.

`Construction.lean:103`–111 gives gauge invariance and fixed stencil support for the marks on fitting cutoffs.
Take the moving limiting points in a compact subset of that period's `periodPatch`, as required by the fixed return.
Euclidean separation alone is insufficient for disjoint torus boxes. At period \(P\), \(0\) and \(P e_1\) are distinct in Euclidean coordinates and coincide on the torus.
Compactness within the strict patch and separation there give a positive distance modulo the period.
Choose a buffer coefficient at least the initial-width constant of R546 and then add enough \(\log(1/a_N)\) width to pay the product of the finitely many corrected norms.
At fixed period the boxes are disjoint for sufficiently fine fitting cutoffs, and their physical radii tend to zero.

The ordinary fixed-period rows are unchanged by the telescoping comparison.
`lean/YangMills/WilsonProof/NativeSupport/OriginalPointReturns.lean:22`–29 then takes the outer return along the issued refined indices and uses `correlation none`.
The equality of the inner rows is sufficient at the original outer stage. No uniformity in jointly varying cutoff and period is invoked.

## Not done / not checked

No Lean execution or different-family audit. The repaired normalization and reduction do not determine any physical shell bound for the coarse predictions.
