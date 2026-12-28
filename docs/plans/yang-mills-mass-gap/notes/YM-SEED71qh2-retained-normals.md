# YM-SEED71qh2. Retained normal links at a low facet

## Result

This corrects the pin description in SEED71qh §1 and SEED71qi §1 and the corresponding conditional arguments through SEED71qk. The earlier text treated every nearby sole incoming low normal as an erased pivot. At a target near the end of the cut, some are **retained raw** in \(D_{\partial,k}\). The raw variations may move them. The conditional estimates remain valid on the original range after the following independent-frame reduction. Alternatively impose \(x_j\le k-6r\) in addition to the existing lower margin, which avoids this issue on the moving supports and costs another \(O(r/k)\) fraction of rows.

## Labels

**Correction** to a proof step. **Conjectured** pending independent review. An author-side reader caught the retained links while checking the common separator. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71f-restoration SEED71qh-early-levels SEED71qi-sparse-separators SEED71qj-forecast-labels SEED71qk-threshold-bits
do
    git show db70c24d2:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Which observations to remove temporarily

Use a low facet with inward normal directed from the first outside plane to coordinate \(-s\). At an eligible e, collect all such incoming normals whose anchors have maximum distance at most \(5r/2\) from its tail and whose j level is at least k. Call this list J. These links belong to the retained cut. Lower levels in the moving patch are positive by the \(6r\) starting margin, so the normals there are erased pivots as in SEED71qh. The upper levels are strictly below s because \(k\le s/2\) and \(r=o(s)\).

Each head y of J has exactly one low coordinate. Its only incident link of the sufficient shell is this normal. Every other incident link is anchored inside the transverse box with j index in \(0,\ldots,s-1\), hence in F. No such edge is in Q or P. No relative product or other restoration coordinate uses a link incident to y. The fixed decoder of SEED71f misses y since its transverse spatial coordinates are nonnegative and its time coordinates are in \([0,2s]\), away from \(-s\) even periodically. In particular the decoder does not use these retained cut entries. This last observation uses the specified decoder, without extending it to arbitrary functions of the cut.

In the separated-site experiment the radius-\(3r\) raw separator misses all incident edges of y. So do all other selected links and separators by the \(10r\) separation. The \(5r/2\) radius includes the entire actual moving support, since each center in U is within \(r/8\) and each extension moves edges only within \(2r\) plus a fixed margin. Retained normals farther out are outside the moves, even if still inside the radius-\(3r\) box.

### 2. Gauge disintegration

Rotate the independent sites y arbitrarily. The original Wilson law is invariant. These rotations act transitively by independent right translations on the links in J and preserve every other observation just listed, as well as the target, sign, and the h-measurable plane shifts and detours. Thus J has product Haar law independent of those data jointly. This follows by averaging any test of J over the rotations with the other data fixed.

The scaled scores used in the conditional identity are invariant as well. All plane roots are fixed by these rotations. Under site gauges \(h_x\), the path to x transforms as \(g_x\mapsto g_x h_x^{-1}\). The generator \(g_x^{-1} i g_x\) at each positive tail transforms by conjugation by \(h_x\). Consequently its action derivative on the invariant Wilson action is unchanged at the transformed field. The same applies to the combined parallel scores, since their cochains are deterministic. The residual in SEED71qh (11) is invariant because its other entries use the plane data. This verifies independence also with the random variables inside the conditional score and moment identities.

Remove J from the conditioning before the main integration by parts. The reduced history is fixed by all of the required moves. Reattach J by the independence just proved. In particular one obtains (11)–(12) at the actual original history, even if an unmodified generator would move a retained normal. The conditional peak and pole estimate continue to use the original one-link law.

### 3. Application to the aggregate arguments

For the Markov split in SEED71qi, include **all** raw observed interior links in \(H_0^i\), including retained normals. Factorization given the separator is then immediate from the action and local ownership of the pins. For differentiation at that site remove J as in §2. The target kernel given the separator and the local fixed observations has a version independent of these nuisance coordinates. When other-site observations include functions of \(H_0\) and other separators, first condition on the original \(H_0\) and those separators, using the reduction on the primary raw variables. Then pass to the indicated functions by conditioning. An arbitrary function of \(H_0\) need not itself be invariant under the temporary rotations.

This supplies the same-reference estimates for SEED71qi–qk. The original cut, the supplied-level gain and every retained signed experiment in the conclusions are unchanged.

## Not done / not checked

**GAP:** The reduction depends on the single incident observed edge at each rotated endpoint. Conditioning on extra raw links incident there could invalidate it. The separate problem of proving small aggregate sign information stays open.

## Resume here

For a common separator around the entire restoration list, use both j margins from the outset and price the end rows separately.
