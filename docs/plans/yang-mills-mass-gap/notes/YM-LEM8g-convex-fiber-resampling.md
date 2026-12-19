# YM-LEM8g — An all-function block resampling estimate for uniformly convex fibers

## Result

A direct diffusion integration-by-parts argument gives a block heat-bath Poincare inequality for any finite-dimensional globally uniformly log-concave density, with constant depending only on the Hessian condition number and block coverage. For a regular family of large overlapping lattice cubes, a uniform first spatial moment of the Hessian improves the constant to 1+O(1/u) at cube width u. The proof also allows a product of convex coordinate domains with Neumann boundaries.

Applied to the constrained noncompact curvature model of YM-LEM8, and the nonlinear convex effective energy comparison of YM-LEM8f, the condition number gives a uniform fiber inequality (F) across the linear-average induced-law tower without requiring a uniform effective-kernel moment for this particular inequality. This is distinct from the layer and screening estimates, where locality remains necessary. A conditional product-chart restriction gives a defective (F) if the good chart has high probability, as needed in YM-W5. No such chart probabilities and curvature bounds have been established for the compact tuned Wilson fibers.

Paper candidate pending independent review. The proof uses the usual Bochner integration-by-parts identity for the reversible diffusion; it does not claim priority for that identity or the general Gibbs sampler comparison. Source geometry: Hexagon v7 Definition 438, Thms 330/347 and Prop 444, used in LEM8 to define the linear fiber lift and its gap. Source Theorem 114 uses (F) as an all-function conditional-resampling estimate.

## 1. General block inequality

Let mu have smooth density proportional to exp(-U) on R^D, with

```
lambda I <= U''(z) <= Lambda I,  0<lambda<=Lambda<infinity.
```

Coordinates are grouped into finite cells. Let a finite family of blocks B each contain all coordinates of its constituent cells, such that each coordinate belongs to exactly r blocks (counting multiplicity). Write P_B for conditional expectation given all coordinates outside B and

```
E_blocks(f) = (1/r) sum_B ||f-P_B f||²_mu .
```

Then for every square-integrable real f,

```
Var_mu(f) <= (Lambda/lambda) E_blocks(f).            (1)
```

To prove this, first write f=Lh with smooth compactly supported h and L=-Delta+grad U·grad. It has mean zero. Define L_B by keeping in L only the coordinate derivatives in B. The conditional expectation of L_B h is zero given the exterior, by ordinary integration by parts. Since the coverage is r, sum_B L_B h = r Lh. Hence

```
||f||² = (1/r) sum_B <f-P_B f,L_B h>
       <= sqrt(E_blocks(f)) sqrt((1/r) sum_B ||L_B h||²).      (2)
```

For the full operator and for each partial operator, integration by parts twice gives

```
||Lh||² = E_mu[sum_{i,j} h_ij² + sum_{i,j} U_ij h_i h_j],
||L_B h||²= E_mu[sum_{i,j in B} h_ij² + sum_{i,j in B} U_ij h_i h_j].
```

Use U''<=Lambda I in every coordinate restriction, while the full identity has U''>=lambda I. Each pair i,j occurs in at most r blocks, and each coordinate in exactly r. Consequently

```
(1/r) sum_B ||L_B h||²
 <= E_mu[sum_ij h_ij² + Lambda |grad h|²]
 <= (Lambda/lambda)||Lh||² .
```

Substitution in (2) proves (1) on this dense subspace. To check density, a vector g orthogonal to all Lh in L²(mu) solves div(e^-U grad g)=0 distributionally. Smoothness and positivity of the density give local elliptic regularity. Testing the weak equation against chi_R² g with a compact cutoff equal to one on the ball of radius R, |grad chi_R|<=C/R, bounds the interior gradient integral by 4C²||g||²/R². Sending R to infinity makes the gradient zero, so g is constant. Thus the closure of the range is the centered space. The finite block form is continuous on L² at each finite volume and the inequality extends by density. This argument avoids an assumption that arbitrary f is differentiable or lies in the range of a bounded gradient.

## 2. Large cube improvement

Index the cells by sites y of a fitting four-dimensional torus, and take all translated cubes of side u<=L/2, including every coordinate based in a given cube. The coverage r=u^4. Let

```
w_ij= #{B:i,j in B}/r,
M_1=sup_z sup_i sum_j |U_ij(z)| dist_1(y_i,y_j)
```

with periodic coordinate distance. In fitting geometry, by counting overlap of intervals in each coordinate, 0<=w_ij<=1 and

```
1-w_ij <= min(1,dist_1(y_i,y_j)/u).
```

In particular w_ij=1 if two coordinates are based in the same cell. Average the partial Bochner identities. The Hessian-square term is bounded by its full counterpart since all w_ij<=1. The difference in the second term from the full Hessian form is at most

```
sum_ij (1-w_ij) |U_ij| |h_i h_j|
 <= (M_1/u) |grad h|² ,
```

using symmetry and 2|h_i h_j|<=h_i²+h_j². Since E_mu |grad h|²<=||Lh||²/lambda, (2) now gives

```
Var_mu(f) <= (1+M_1/(lambda u)) E_blocks(f).            (3)
```

This may be combined with (1) by taking the smaller constant. It is a comparison of actual heat-bath projections, with no gradient term remaining on the right. It also holds for inhomogeneous and arbitrarily frozen coordinates as long as the same Hessian lower and upper bounds (and the first moment when used) hold on the remaining coordinate subspace. The coverage still counts each remaining coordinate r times; one simply omits frozen indices from the derivative sums.

## 3. Product convex domains

The same conclusions hold with mu restricted to a product of bounded smooth convex domains, one for each coordinate cell (intervals are included), supplied the Hessian bounds on that product. Use the Neumann generator and h satisfying the Neumann condition on each coordinate face. The full and partial Bochner identities gain a boundary term. On the face of coordinate cell i it is the integral of the second fundamental form of that face on the tangential gradient in cell i, with density exp(-U). This is nonnegative by convexity. Faces of distinct cells meet only in lower-dimensional corners. For a partial operator containing i, its boundary term on that face is exactly the full one, because the normal lies only in cell i and the curvature of the other product directions is zero. Thus the normalized sum over blocks counts the full boundary contribution exactly once. Both comparisons leading to (1) and (3) remain valid. Conditional integration by parts of L_B h at a face is valid since the same Neumann condition holds for all included cells at that face.

For the density justification on the product, the unweighted Neumann Laplacian has a tensor basis of the coordinate-domain Neumann eigenfunctions. Finite sums of their products are smooth in each factor and satisfy all the face conditions. For any centered f in L²(mu), use the weak Neumann equation Lh=f on the compact connected product, with mean-zero h. Its variational solution exists by the ordinary finite-domain Poincare estimate and positivity of the smooth density, with a constant allowed to depend on this finite domain. Testing the equation with a smooth function times exp(U) shows -Delta_N h=f-grad U·grad h is in unweighted L². Thus h lies in the graph domain of the unweighted Neumann Laplacian. The tensor eigenfunction truncations converge in that graph norm and in H¹, so Lh_N→f in L²(mu) since grad U is bounded on the compact product. Applying the already proved inequality to those finite sums and passing to the limit is legitimate. This also justifies facewise integration by parts without a regularity assumption at product corners.

The product hypothesis is essential to this boundary argument. On a general convex domain coupling several coordinates, global Neumann conditions need not imply conditional Neumann conditions on the restricted blocks. Do not use (1) directly for a convex chart with arbitrary coupled face constraints.

## 4. Fiber geometry and uniform constants in the convex curvature tower

Use the local linear chart a=Rc+L_f z of LEM8, for a fixed coarse field c, in a noncompact gauge quotient. The independent z variables are based on coarse cells, and changing a variable based at y only changes fine links in its current block and possibly the preceding block in its direction. The zero-coarse linear gap gives Q(L_f z)>=d_min ||z||² with d_min>=1/224; ||L_f||²<=22, ||Q||<=24. For the nonlinear noncompact model assume its effective action U_j satisfies the uniform Hessian form comparison

```
lambda Q_j <= Hess U_j <= Lambda_* Q_j
```

on the physical directions, uniformly in all configurations and scale. For the effective linear-average tower LEM8f proposes this with lambda fixed and Lambda_*<=256 Lambda, using the Gaussian effective energy S_j and Brascamp-Lieb comparison. Under those hypotheses the Hessian of z↦U_j(Rc+L_f z) has

```
lambda_f=lambda d_min,  Lambda_f=528 Lambda_* .
```

These constants are independent of c and j. Gradients and flat directions have already been fixed or quotiented in LEM8; the fiber coordinates themselves have no remaining null directions. Thus (1) gives a uniform resampling Poincare inequality for all functions on every conditional fiber. If the ambient curvature kernels have uniformly bounded first spatial moment, locality of L_f and d gives a uniform M_1 as required in (3). The uniform Hessian comparison alone suffices for (1); it gives no such moment.

For an aligned fine cube of m coarse blocks per axis, use the chart cube of side u=m-1 after omitting its first layer in every direction. A change of its z variables at fixed c affects only fine links based within the aligned cube. Therefore the fiber block-conditional projection used in the source has conditional variance at least that obtained by varying only these z coordinates (fixed c plus all other z and any independent gauge variables). Nested conditioning and summing over all aligned origins, exactly as in AM3 Section 5, yield

```
E_mu Var(f|c) <= (m/(m-1))^4 (Lambda_f/lambda_f) Phi_al(f).
```

Here Phi_al has normalization m^-4 in coarse base positions. With a uniform first Hessian moment, the ratio Lambda_f/lambda_f can be replaced by 1+M_1/(lambda_f(m-1)). This proves all-function (F) in that noncompact convex model, including arbitrary fixed coarse fields. It does not use a comparison with the unconditional gradient energy. Other inputs to Theorem 114, including the layer and exterior-information estimates at every induced scale, still require their own reasoning.

## 5. Conditional good chart and a defective fiber estimate

Here is a separate exact reduction relevant to compact models. Fix a coarse field c, let mu_c be the full conditional fiber law in valid coordinates, and let G_c be a product of good coordinate domains, on which the restriction nu_c=mu_c(.|G_c) has a Hessian and boundary comparison as in Sections 1–3. Assume conditional coordinates and their Haar densities have been correctly included in U. Let p_c=mu_c(G_c^c); if p_c=1 use the trivial oscillation bound.

For any bounded real f with oscillation O, choosing the good mean as a comparison constant gives

```
Var_mu_c(f) <= (1-p_c) Var_nu_c(f)+p_c O² .
```

For any coordinate block B the integrated conditional variance is the minimum squared distance to a function of its exterior coordinates. Using the full-law conditional mean as a candidate for the good-law minimum gives

```
(1-p_c) E_nu_c Var_nu_c(f|outside B)
 <= E_mu_c Var_mu_c(f|outside B).
```

This comparison of integrated conditional variances is true even for a general good event; the product form was required only to establish the good-law Poincare inequality. Thus if the good-law constant is C_F uniformly, its Poincare bound and the two comparisons yield

```
Var_mu_c(f) <= C_F E_blocks,mu_c(f)+p_c O² .
```

Apply the aligned geometry of Section 4 wherever available and integrate over c. This supplies the W5 defective (F) with d_F=E p_c, including coarse fibers with no good completion by their trivial contribution. A global chart failure event need not be uniformly rare over the volume, and p_c may approach one on growing regions. Any passage to a volume-local defect must account for this. In compact Wilson coordinates the projected map is nonlinear, the affine fiber lift of LEM8 is unavailable away from its linearization, and the product convex good-chart Hessian bounds are unproved. Those are explicit next mathematical requirements, not assumptions on the Wilson family silently inherited from the noncompact example.
