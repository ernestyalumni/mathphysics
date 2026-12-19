# YM-DS2c — Rooted forest gauge and the weighted Wilson split

## Result

Assume the coefficient proof of YM-DS2 (e55f7c0c2) and the truncated comparison and split proof of YM-DS2b (9b4ddc422). The W4F period-two forest of W4 E4 can be used for the actual fine Wilson law and its factor-two straight-path block variables. The (F), (D), (L) and screening estimates, and hence the averaged split at sufficiently large fitting cubes, hold for conventional coupling 0≤β_W≤31/100, using the positive periodic weights and exact sufficient coefficient bound of DS2 at .31. This is beyond W4F's partner-Perron single-link sufficient range but below the prescribed class ceiling 49/155. The new part here is the forest gauge dictionary for the required conditional algebras; it avoids assuming that tree-coordinate locality identifies two exterior records. The mathematical dictionary and its split implication received a cross-family review (YM-DS2cr, acceptance with citation changes; review pin on the tracker).

Dependencies: notes YM-W4 and YM-W4r (especially the open dictionary in Section 4); YM-DS2 e55f7c0c2, YM-DS2b 9b4ddc422; notes YM-W2 and YM-W2r. Pins for the external note dependencies are recorded on the tracker. Source Hexagon v7 Lemma 116 (main.tex:9110–9183), Theorem 118 (9254–9282), Theorem 120 proof of (D) (9423–9489).

## 1. Finite rooted tree decomposition on every fitting torus

Let the fine torus have even side 2L and the coarse sites even in each coordinate. The fifteen fixed link classes in W4 E4 form a connected spanning tree of the sixteen site residue classes of the period-two quotient. Four are the first links of the coarse paths, none is a last link of a coarse path. These facts follow directly from the listed classes: the root has children 1000,0100,0010,0001. Vertex 1000 has children 1010 and 1001; 1010 has child 1011; 1011 has child 1111; 1111 has children 0111 and 1101; 0111 has child 0011. Vertex 0100 has child 1100, which has child 1110. Vertex 0010 has child 0110; vertex 0001 has child 0101. All sixteen residues occur exactly once, each nonroot has one parent and there are fifteen edges. This is the quotient tree decomposition. The fixed-edge subgraph of the fine torus covers that quotient tree: from each fine site there is exactly one lift of every incident quotient tree edge. Starting from a coarse site (root class 0000), the unique simple quotient path to each of the other fifteen residues lifts to one fine site. Thus each connected lifted component has one site in each residue class and contains exactly one coarse site. Distinct roots give disjoint components, since lifting the reversed quotient path from an intersection would return the same root. Edges are precisely these lifted tree edges, with no extra cycle. This argument does not require the component to lie inside one geometric 2^4 block. It works on every even torus with fitting side at least four. In particular there is no winding-cycle obstruction to setting the edges of F to I.

Write A=E'\F for the free links, M for all marked last links of coarse paths, and A_0=A\M for the remaining free links. On each finite rooted tree define h(root)=I and h(v) as the ordered product of U along the unique root-to-v tree path (use inverse when traversing an oppositely oriented edge). The gauge transformation h sends every edge of F to I. At the coarse endpoints of every path h=I, and the first path link belongs to F. The transformed marked last link therefore equals the original coarse path product c_e. Let z=(hU)_{A_0} and write Θ(c,z) for the gauge-coordinate configuration equal to I on F, c on M and z on A_0.

Under product Haar on the original links, the variables h(v) at the nonroots are independent Haar: orient tree edges away from root, and generate successively, each edge's Haar variable or its inverse independently multiplied by its already generated parent h. Their joint law is product Haar. Given h, the transformed variables on A are independent Haar by left-right invariance link by link. Thus (c,z) are independent of h, with product Haar reference. The map U↔(h,c,z) is a bijective Haar-coordinate change: U=h^{-1}Θ(c,z), and this inverse gives the original tree products by cancellation.

The Wilson density is gauge invariant, D(U)=D(Θ(c,z)), so h remains independent product Haar under the Wilson law, while the joint density of (c,z) is proportional to D(Θ(c,z)) relative to product Haar. In particular c has a positive continuous marginal density. In D(Θ(c,z)) each original plaquette factor is still exp(β Re(product of its oriented links)), after replacing every F link by I and every mark by its coordinate c. Factors entirely on frozen links cancel from any conditional law. Factors containing at least one unfrozen variable remain exactly the corresponding Wilson factors; the gauge determinant is absent by the Haar-coordinate argument. Conditioning any subset of the marks therefore gives the exact Wilson specification in the remaining marks and A_0 with F and the given marks frozen. The side-four local stencil of DS2 computes partner incidences of that original plaquette graph, deleting F classes only; no extra interactions arise from this change of coordinates. On every fitting even torus each link belongs to six distinct plaquettes and has eighteen distinct unfixed-or-fixed partners before deleting F, and the period-two residue counts agree with the side-four stencil. For gauge-invariant f, f(U)=tilde f(c,z) after choosing a gauge-invariant representative. These are the needed analogs of Lemma 116. They use no assertion about tree gauges preserving the actual exterior sigma fields.

## 2. The fiber inequality by a larger conditioning record

For a fine cube V'_{x'}, let J(x')=A_0∩V'_{x'} and let F_{x'} be its actual fine exterior. The sigma field
```
G_x = σ(c,h,z_{A_0\J(x')})
```
contains F_{x'}∨σ(c). Indeed every link outside the cube has value h(s)^{-1}Θ_e(c,z)h(t), and Θ_e there is I for F, a coordinate of c for M, or an exterior free off-path coordinate of z. These are all in G_x. The same is true if paths whose links meet the cube have endpoints outside; no constraint on h is required in this enlarged record.

By monotonicity of integrated conditional variance,
```
μ'(Var(f | F_{x'}∨σ(c))) ≥ μ'(Var(f | G_x))
   = ∫ μ^c(dc) varsigma_c Var(tilde f_c | z_{A_0\J(x')}).
```
The equality uses independence of h from (c,z), the expression for f, and the conditional law varsigma_c on A_0. Thus the first half of source Theorem 118 still goes through, with inclusion in a larger conditioning record instead of equality of gauge and original exteriors. The latter equality need not be true.

Use the cube resampling argument of DS2b Section 3 on A_0 with all marks frozen. The hereditary comparison allows the further frozen complement of J and all marks. The number of cubes containing i∈A_0 is n'^4, and the number of cubes not containing i but containing any partner is at most 18n'^3−3n'^2. The positive periodic weights are the W4F weights of DS2, held fixed throughout; (4) in DS2b applies with D_0=κ_*/(1−α). At .31 let α=.990 (larger than the recorded rational upper .9894006802468515) and choose κ_*≥432βζ, ζ ratio of largest to smallest free-link weight. The same source spectral argument proves C_F=1/(1−D_0(18/n'−3/n'^2)) for sufficiently large n', uniformly in c. In particular the argument covers all coarse fields essentially uniformly as required by AM1 Lemma B.

## 3. The boundary residual in the original coordinates

For (D), take a gauge-invariant coarse test g_x centered on the coarse exterior of the paths touched by V'_x, and let
```
φ_x(U) = E[g_x(c(U)) | F_x] 
       = ∫ γ^0_{V'_x}(dσ | U) g_x(c(σ,U_{outside})).
```
The conditional kernel here updates the original Wilson field, without freezing forest edges inside the cube. Gauge invariance and covariance of the block map and specification make φ_x gauge invariant by the source Theorem 120 argument: use a gauge-invariant representative of g_x and choose the specification version. Hence φ_x(U)=φ_x(Θ(c,z)) under the actual fine law.

In this gauge-coordinate input all path links are functions of c alone, all fixed F links equal I, and only free off-path links depend on z. The original fine resampling kernel γ^0_{V'_x}(· | Θ(c,z)) depends on its exterior through plaquettes touching V'_x. Thus its input z-dependence lies only in the off-path boundary links
```
B(x)=A_0∩∂V'_x .
```
The other place exterior input enters φ_x is the coarse path product of the updated configuration. Exterior path links of Θ depend only on c, regardless of which tree products h were needed to reconstruct them. Consequently φ_x(Θ(c,z)) depends on z only through z_{B(x)}. Its centered residual (I−Q_c)φ_x is a function of those coordinates centered under varsigma_c. This gives the original-gauge exterior residual needed in (D). The construction never replaces it by a residual conditioned on a larger gauge-coordinate exterior.

The decay comparison in DS2b Section 2 applies given c because F and all marks are fixed and arbitrary further freezing is allowed. Midpoint distances between B(x) and B(y) depend only on their original boundary link positions, as in the source proof and DS2b Section 4. The same row sum estimate proves R=O(n'^4) in the exact (D) norm uniformly over families of g_x. No locality length of the inverse tree gauge appears.

## 4. Layer loss and collar screening

For an end-layer test conditioned on the common coarse exterior, the two residual functions depend only on the marked links of paths lost on removal of opposite end layers. The fixed last-link marking shifts their fine base coordinates from a touching path link by at most one, so s−7/2 is a safe midpoint-distance undercount as in DS2b (the sharper s−3/2 bound also holds for this fixed last-link marking). The conditional law is exactly the fine specification in Section 1 with the corresponding other marks frozen. Section 2 of DS2b gives the L² conditional correlation bound with this distance, both directions of added frozen sets allowed. The W2 layer recursion and all fine translations are unaffected.

For a collar of j≥1 fine layers, every fixed last-link mark of a path touching the inner cube lies in the outer cube. The actual fine exterior and the inner coarse exterior are contained in
```
σ(c outside inner touched paths, h, z_{A_0\V'}).
```
Indeed every exterior link of F contributes through h only; each exterior marked path link is a mark outside the inner touched set, and all other exterior free links are off-path z-coordinates outside V'. Again h is independent of (c,z) and is removed in predicting a coarse residual. Conditional on the coarse exterior of the inner cube, Section 1 gives the Wilson specification on the remaining marks and off-path links. The marks of the inner touched set have midpoint distance at least j−1/2 from the off-path exterior. Apply DS2b's L² estimate and the conditional variance contraction to obtain (S_c).

These are precisely the arguments of DS2b Section 5, now in W4F with the rooted-tree chart used solely to prove the indicated inclusions and exact conditional laws. They give the averaged (X) norm of a coherent family, at logarithmic collar thickness, of order √(log(n')/n').

## 5. Split consequence and open steps

The four hypotheses established above give the same averaged split in Theorem 114 as DS2b Section 6, for b=2, n'≥2n, L≥2n+4 and 2L≥2n'+4, once n' is sufficiently large depending only on the fixed .31 bound. The exact DS2 bound at .31 gives α<.990. Monotonicity with β at fixed endpoint constants and weights gives the whole interval 0≤β≤.31. No use of the wider C4' class, where periodic winding components would obstruct the gauge transformation, has been made.

Thus this closes the W4F (C4) dictionary using a rooted-tree gauge and three distinct arguments for (F), (D), and screening/layer loss. For (F) and screening we use only inclusions and the independent gauge coordinates; for (D) we evaluate the original fine-resampling conditional expectation on gauge-coordinate input and preserve its actual exterior. There is no need for a locality statement identifying gauge-coordinate and original exterior records. This does not produce an averaged split at .31 for arbitrary straight-path factors, nor a uniform multiscale tower beyond the universal .24 range of DS2b. Such an improvement would require a different gauge choice and a uniform coefficient bound for larger composite path sizes. The physical tuning remains open.
