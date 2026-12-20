# YM-LEM8d — Nonlinear collar screening under uniform curvature convexity

Proposed analytic result, December 19, 2026. Depends on LEM8 at `8a7c64920` (linear block-map lift, fiber gap and collar geometry) and LEM8c at `db22c9d6f` (variance-dual covariance identity). Paper only. Independent review required.

For a single factor-two straight-path or block-average step in a real, uniformly curvature-convex model, there is an exponential upper bound on the conditional maximal correlation relevant to hypothesis (S), uniform in the size of a fitting cube and the values of its coarse exterior. This generalizes the Gaussian collar argument to nonlinear noncompact potentials satisfying the stated global curvature-Hessian bounds. It does not require the next-scale coarse measure to be Gaussian or to have a known curvature kernel. Combining the layer and screening results at an iteration step does, however, require the coarse marginal to satisfy LEM8c.

## 1. Full hypotheses

At the fine scale the field takes values in the finite real Maxwell physical energy quotient, with Q(a)=||da||². The coarse linear map V is one of the factor-two maps in LEM8. Conditional on the coarse exterior of the inner cube, the fluctuations are the affine real space with coarse values supported on the inner touched set, with the same null-gradient quotient as LEM8 and LEM8b. Let the conditional density on this space be proportional to exp(-U(a)) with respect to Lebesgue measure. Assume U is smooth on the full affine physical space and that its Hessian on its tangent quotient obeys for every configuration

```
D²U(a)[h,k] = <dh,K(a) dk>,
lambda Q <= D²U(a) <= Lambda Q,  0<lambda<=Lambda.
```

In addition K has uniform absolute exponential row and column moments in the distance between coarse blocks containing the fine plaquette bases:

```
sup_i sum_l e^(eta dist_b(i,l)) |K(a)_il| <= M_eta,
sup_l sum_i e^(eta dist_b(i,l)) |K(a)_il| <= M_eta,
eta>0 .                                                    (1)
```

These are uniform in exterior values, box and torus size, and configuration. Moments in the fine torus distance imply (1) with adjusted constants since the block distance is bounded by the fine distance plus a fixed constant. A common scale factor such as beta may multiply lambda,Lambda,M_eta. Only their relative values enter the final rate. No gauge-dependent exterior chart with changing walls is included in these hypotheses.

Let F denote fine exterior information of the outer cube, G'' the coarse exterior information of the inner cube, and C all coarse physical observations. The conclusion is a bound

```
maximal correlation of C and F, given G'' <= min(1,C_0 e^(-b j))       (2)
```

where j is the fine collar thickness and C_0<infinity,b>0 depend only on the displayed uniform constants and fixed map. In particular (S) in YM-AXP Lemma 7 holds for all square-integrable coarse functions. We prove (2) on each conditional exterior law and integrate to obtain the conditional expectation norm.

## 2. Uniform conditional product metric

Use the lift R and fiber coordinates L_f of LEM8 Sections 1–2 in block tree gauge. A fine fluctuation is represented by

```
a=Rv+L_f z,  V(Rv)=v, V(L_f z)=0,
Q(Rv)=4 Q_c(v), Q_c(v)<=c_v Q(a),
d_min ||z||² <= Q(L_f z)<=d_max ||z||² .
```

Here c_v=1 for the linear average and 4 for straight paths, d_min=1/224 and d_max=528 suffice for both, and v is supported in the inner touched set. Any constrained coarse null direction has a lift under R with zero Q, so quotienting it before choosing a representative of v changes no fine physical observation. The fine zero-coarse fiber has no remaining null after the tree-gauge choice by the fiber gap. Thus this is a parametrization of the physical conditional quotient. More explicitly the coarse fluctuation quotient represents every class with fixed exterior physical observations by a field supported in the touched set, by the restriction-nullspace argument of LEM8b Section 1. The right inverse R lifts coarse null changes to fine null changes, so the corresponding fine physical quotient is independent of that representative. The fixed exterior can be represented by an affine reference point; the statements here use tangent coordinates.

Equip these product coordinates with the constant inner product whose squared norm is

```
N(v,z)=Q_c(v)+||z||² .
```

It is uniformly equivalent to the fine Q on the conditional quotient. In fact

```
Q(a)<=8 Q_c(v)+2 d_max ||z||² <= C_Q N(v,z),
N(v,z)<=C_N Q(a),
C_Q=max(8,2d_max),
C_N=c_v+(2+8 c_v)/d_min .
```

The first line follows by (u+w)²<=2u²+2w². For the second, bound Q(L_f z)=Q(a-Rv)<=2Q(a)+8Q_c(v). Hence D²U>=lambda C_N^(-1) N. The scalar generator and vector covariance form of LEM8c may use N-orthonormal coordinates in this finite-dimensional space; changing a constant coordinate metric affects the reversible generator, but not the density's covariance identity. The change of Lebesgue volume from the coordinate transformation is a constant and cancels from the normalized law.

## 3. Local plateau weight

Let S_0 be the coarse block bases supporting dRv for all fluctuations v in the inner touched set. This is the union over the possible v, a fixed geometric set. Let Omega be the set of retained fiber blocks of LEM8 Section 3, for which a fiber coordinate based in Omega produces no fine-link fluctuation in the outer exterior. The same section supplies the separation

```
dist_b(Omega^c,S_0) >= floor(j/2)-6 .
```

Indeed the larger support of the forcing in LEM8 is within three blocks of those intersecting the inner cube. The support of dRv alone lies within that enlargement. Take j>=14 and set h=floor(j/2)-6. The lift Rv itself has support inside the outer cube at this collar.

Let B=dL_f as a sparse linear operator from fiber coordinates to fine plaquette coordinates. It has a fixed finite range R_B in block base distance and bounded absolute row and column sums C_B, because L_f changes base blocks by at most one and d by at most one, with fixed coefficients and counts. These bounds are uniform. Define for block base y

```
w(y)=exp(alpha min(dist_b(y,S_0),h)).
```

Use W_z on fiber variables, W_F on fine flux variables at their respective block bases. Define W_A(v,z)=(v,W_z z). The coarse variable is unweighted. The weight is one on S_0 and is the constant exp(alpha h) on Omega^c. The logarithm divided by alpha is a 1-Lipschitz function of block base distance, including on the torus. It follows from the finite range of B and the row/column Schur bound that for 0<alpha<=1

```
||W_F^(-1) B W_z - B||, || W_F B W_z^(-1) - B||
    <= C_B(e^(alpha R_B)-1) <= C'_B alpha .
```

The constant C'_B depends only on the fixed stencil. Since W_F acts as the identity on dRv, this gives on the product quotient

```
W_F^(-1)d W_A a= da+E_+ a,
W_F d W_A^(-1) a= da+E_- a,
||E_± a||<=C'_B alpha ||a||_N .                 (3)
```

Here d W_A a means the fine curvature obtained from the transformed product coordinates. On the same flux space, (1) and the Lipschitz property give for alpha<=eta/2

```
|| W_F^(-1) K(a) W_F - K(a)|| <= C_K alpha .
```

For each entry use |w(l)/w(i)-1|<=alpha dist_b(i,l) exp(alpha dist_b(i,l)), and bound the absolute row/column sums with (1). The bound also holds for inverse conjugation. No uniform estimate on W_A or its inverse separately is needed.

Expanding the conjugated Hessian as in LEM8b (6), now using (3) and ||da||<=sqrt(C_Q)||a||_N, gives a constant C_H with

```
| D²U(a)[W_A^(-1)u,W_A v]-D²U(a)[u,v] |
                      <= C_H alpha ||u||_N ||v||_N .           (4)
```

For example one may take
C_H=C_K(sqrt(C_Q)+C'_B)^2+M_eta(2 sqrt(C_Q) C'_B+(C'_B)^2)
for alpha<=1. These constants use the geometry and Hessian bounds, not the exterior value, field configuration or size of the inner support. Choose alpha<=min(1,eta/2,lambda/(2 C_N C_H)), using any positive smaller alpha if C_H=0. Then (4) is at most half the Hessian on the diagonal.

## 4. Variance-dual identity with the plateau

Use the vector covariance form A of LEM8c, now with product metric N. The determinant and block-tree choices are constant in this real linear quotient. The diffusion part of the conjugated vector form is unchanged exactly: W_A is self-adjoint and positive in N, acts on its vector slots with inverse weights, and commutes with configuration derivatives. Its Hessian part remains at least half the original by (4). Thus for every vector in the form domain,

```
A(W_A^(-1)u,W_A u) >= (1/2) A(u,u).              (5)
```

As in LEM8c, the weights are deterministic and do not differentiate the configuration or the conditional density.

For a coarse physical mark f on the conditional space its observation map uses only v. For a fine exterior physical mark g its linear observation map on fluctuations uses only z based outside Omega: Rv vanishes on the exterior, and L_f of a fiber variable based in Omega also vanishes there. This is an inclusion of support spaces. To justify evaluation of physical exterior observations in the chosen tree-gauge representative, note that their coefficient vectors annihilate any global null change. They therefore have the same value on the chosen representative as on the original quotient class. On the affine space their constant reference contribution has zero differential. All the z-coordinates that they use have the *same* plateau weight. Smooth bounded functions of the observations satisfy for every vector field u

```
ell_f(W_A u)=ell_f(u),
ell_g(W_A^(-1)u)=e^(-alpha h) ell_g(u)
```

with ell defined in LEM8c Section 2. Let u_f be the A-Riesz representative of ell_f and put u_W=W_A u_f. From (5) and the variance dual identity,

```
(1/2)||u_W||_A² <= ell_f(W_A u_W)=ell_f(u_W)
                  <= sqrt(Var f)||u_W||_A,
|Cov(f,g)|=e^(-alpha h)|ell_g(u_W)|
           <=2 e^(-alpha h) sqrt(Var f Var g).
```

The representation extends to arbitrary square-integrable functions of the exterior and coarse observation maps by the same density argument as LEM8c. In particular the plateau achieves a single uniform scalar for all exterior forms; there is no sum over exterior links. The resulting conditional correlation is at most min(1,2 exp(-alpha(floor(j/2)-6))) for j>=14. With the trivial bound one for smaller j this is (2).

Conditional expectation onto F vee G'' is the conditional maximal-correlation operator for this pair of conditional laws. If f is centered on G'', integrating the per-exterior bound gives ||E[f|F vee G'']||<=epsilon_c(j)||f||, hence the same inequality with F alone. This is exactly (S).

## 5. Application and remaining problem

At one step of a nonlinear noncompact uniformly convex curvature model, (S) follows regardless of whether the coarse marginal itself has known locality. If that coarse marginal has the hypotheses of LEM8c uniformly on its touched rectangles after exterior conditioning, the all-function (D) there applies. The triangle bound in AXP then gives a shrinking averaged (X) constant. The Gaussian linear-average tower satisfies both by LEM8 and LEM8b. For nonlinear models the key outstanding point is a sufficient curvature-Hessian representation and uniform kernel moments of their effective coarse marginals. Uniform convexity of a coarse marginal in comparison with the quadratic effective energy alone does not give the kernel moment bound needed for (D).

The full real quotient hypothesis is indispensable for the stated vector covariance form: it avoids walls or changing gauge-coordinate domains, and treats all tests including those concentrated on exceptional configurations. The compact SU(2) Wilson law is neither globally uniformly convex in an ordinary real curvature quotient nor covered by this one-step result after merely restricting to weak-field configurations. A separate removal or domination of bad chart configurations in the conditional operator norm would be necessary.

## Review request

Check the coordinate quotient and uniform metric comparison of Section 2, the support-plateau construction and inverse-slot Hessian bound of Section 3, and the differential dependence of exterior marks in Section 4. The proof uses no estimate of the coarse-density Hessian and makes no such implicit assumption. The uniformity required for conditioning is pointwise in every admitted affine reference exterior.
