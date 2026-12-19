# YM-DS2g — Sharper frozen-boundary injection in the comparison

The uniform finite boundary injection constant κ_* of DS2b Section 1 was bounded crudely by 432βζ. The hereditary DS condition and the special form of a plaquette improve this to
```
κ_* ≤ α + 3ζ t/(1−2t),   t=β/4,   ζ=w_max/w_min,   2t<1.     (1)
```
This changes the constants in the coupling, fiber and collar estimates but does not increase the coupling interval by itself. It applies across all the arbitrary frozen subsets needed by DS2b–d, including augmented forests. The new result is a paper estimate requiring separate independent review.

Let A be the free-link classes of the *original* hereditary specification, F its fixed links, P⊂A any frozen pattern, and j∈P an external link whose value changes. As before each active link is in six original free-link plaquette blocks B, and update set Q=B\P. Write C^{w,P}(B,j) for the weighted W_1 boundary influence divided by w_j δ_j. We distinguish the two classes of B.

If j∉B, removing j from the frozen set does not change Q, or the set of outside variables on which its conditional law depends. Thus
```
C^{w,P}(B,j)=C^{w,P\{j}}(B,j).
```
The right side allows variation of j as a free outside coordinate of the block, and all other exterior variables still range over the same boundary configurations. Because j∉P\{j}, the hereditary sufficient condition for that frozen pattern applies. Its sum over all B not containing j is at most 6α. No need to re-estimate these coefficients by a global oscillation.

If j∈B then Q⊂B\{j} has m≤3 active variables. The unique central plaquette is the only plaquette in which j shares a partner with any i∈Q: on a fitting side≥4 two distinct edges share at most one plaquette. Therefore changing j affects only this internal product term of the block law. The other five staple fields of each active variable are unchanged. Conditional on the other active variables, the law at i is vMF with parameter consisting of the unchanged external field plus β times a unit-quaternion staple from the central plaquette. Its parameter displacement between the two conditional laws is at most
```
β [δ_j + Σ_{h∈Q\{i}} δ(y_h,y'_h)]
```
by telescoping the internal product and the changed boundary link, using chordal isometry of multiplication/inversion. Hold all other frozen links fixed, including frozen links of this same plaquette. The marked j may be part of an additional frozen forest and have value I in one of the configurations; it is still an outside parameter in the comparison.

Using the source sharp-quarter inequality, choose a coupling of the two full block laws minimizing summed coordinate discrepancies. Resample each coordinate pair with a conditional optimal (or vanishing-error approximate measurable) coupling. Minimality gives
```
d_i ≤ t δ_j + t Σ_{h∈Q\{i}} d_h.
```
The maximum coordinate mismatch is ≤t δ_j/(1−(m−1)t). Therefore a weighted feasible coupling has cost Σ_i w_i d_i, and dividing by w_j δ_j yields
```
C^{w,P}(B,j) ≤ m ζ t/(1−(m−1)t) ≤3ζ t/(1−2t).
```
For empty Q the response is zero. Exactly six original B contain j. Combining this estimate with the first class and dividing by six gives (1).

More generally for strictly positive update rates p_B not necessarily equal, define R_j=Σ_{B∋j}p_B before truncation. The hereditary condition with these rates reads Σ_{B∌j}p_B C≤α R_j for j∉P. The same argument yields
```
(1/R_min) Σ_B p_B C^{w,P}(B,j)
 ≤ (R_max/R_min)[α + 3ζ t/(1−2t)].
```
This is the boundary constant needed in the weighted coupling proof. It remains finite under any chosen periodic positive rates, including augmented forest freezing, though the resulting quantitative constants may deteriorate if R_max/R_min is large.

In DS2b use D_0=κ_*/(1−α) with the sharpened κ_* instead of the former bound. For λ>0 the weighted response remains κ_*exp(2λ)/(1−α exp(2λ)), and the four geometric estimates and split proof continue with these improved constants. No new hardware or arithmetic calculation was needed here.
