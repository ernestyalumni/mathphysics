# YM-LEM8c — All-function layer correlation beyond the Gaussian law under uniform curvature convexity

Proposed analytic result, December 19, 2026. Depends on YM-LEM8b, commit `330888915`, particularly Sections 1, 2, and 4. Paper only. Independent review required.

The polynomial end-layer correlation estimate of LEM8b extends from a Gaussian curvature energy to a globally uniformly convex potential on the same finite real physical energy quotient, with a uniformly local curvature Hessian. The method uses the covariance representation of Helffer and Sjöstrand directly in an energy norm. It provides an all-function estimate without bounding the derivatives of the two tests by their variances. This covers, for example, noncompact Abelian models with uniformly convex single-plaquette potentials. The compact Wilson law requires further input.

## 1. Hypotheses and statement

Use the touched-link rectangles, conditioned exterior, and constrained quotient of LEM8b Sections 1–2. Denote the real quotient vector space by X and give it the inner product Q of ordinary Maxwell energy. On this finite-dimensional space assume a measure

```
dμ(x) = Z^(-1) exp(-U(x)) dx
```

where dx is Lebesgue measure and U is smooth on all of X, including arbitrarily large physical coordinates. Assume for every conditioning value under consideration, every x, and every u,v in X,

```
D²U(x)[u,v] = <du,K(x) dv>,
lambda Q(u,u) <= D²U(x)[u,u] <= Lambda Q(u,u),    0<lambda<=Lambda,
sup_i sum_j |K(x)_ij|, sup_j sum_i |K(x)_ij| <= M_0,
sup_i sum_j dist(i,j)|K(x)_ij|,
sup_j sum_i dist(i,j)|K(x)_ij| <= M_1 .            (1)
```

The bounds on K may be imposed just on the active plaquette bases of the rectangle. The constants are required to be uniform in x, the conditioned exterior, and the volume. A common inverse-temperature factor may multiply all four constants without changing the exponent below. Fitting geometry is as in LEM8b, including the periodic-distance requirement.

Then any two square-integrable functions of the opposite lost layers obey

```
|Cov_μ(f,g)| <= min(1,2 max(1,m/2)^(-alpha))
                      sqrt(Var_μ f Var_μ g),
alpha=min(1/30, lambda/[2(4 M_1+15 M_0)]).        (2)
```

Here m is the number of coarse spatial slices, m>=3; for smaller boxes use the bound one. In particular the fine-layer rate is O(s^(-alpha)), independent of transverse size. Unlike the Gaussian proof, (2) directly supplies the all-function maximal correlation. The representation by physical end-layer linear observation maps is the one established in LEM8b Section 2: the functions may be arbitrary measurable functions of those maps.

## 2. Covariance representation in the Q metric

Choose Q-orthonormal real coordinates on X. The positive scalar generator L=-Delta+grad U · grad is symmetric in L²(μ), with nonnegative form integral |grad h|². The vector form for the Helffer–Sjöstrand covariance identity is

```
A(u,v) = ∫ [ sum_i Q(∂_i u,∂_i v) + D²U(x)[u,v] ] dμ(x).
```

It is coercive in L²(μ;X) because of lambda, and its form domain is the corresponding weighted Sobolev space. A vector-valued function here takes values in physical fluctuation coordinates; it need not be a gradient. The constants of a finite-dimensional choice of coordinate basis will not enter the estimates.

For a smooth f with bounded gradient let ell_f(v)=∫ df(x)[v(x)] dμ(x), and denote its A-Riesz representative by u_f. The covariance identity and its dual-norm consequence are

```
Cov_μ(f,g) = ell_g(u_f),
||ell_f||_{A*}² = A(u_f,u_f) = Var_μ(f).           (3)
```

For completeness, differentiate L on smooth scalar tests: grad(Lh)=(L I+Hess_Q U) grad h, where Hess_Q U is the matrix of D²U in the chosen coordinates. Thus the gradient of the scalar reversible semigroup P_t satisfies grad(P_t f)=exp(-t A_op) grad f, with A_op the self-adjoint vector operator of the above form A. This identity follows by solving the differentiated heat equation with initial data grad f. For smooth data it is the ordinary differential commutation with L, and coercivity gives uniqueness in the vector energy space. Smooth compactly supported data suffice initially; approximating bounded smooth functions with bounded derivative by cutoff functions gives the same identity in the form spaces. The uniform upper Hessian bound and the quadratic confinement from the lower bound justify this approximation and the integrations by parts. By the spectral theorem P_t tends strongly to the projection onto constants: a function in the nullspace of L has zero weak gradient and is constant on the connected Euclidean space. Integrating

```
-d/dt <P_t(f-μf),g-μg> = ∫ d g[grad(P_t f)] dμ
```

and using A_op>=lambda yields (3). Equivalently (3) is the usual Helffer–Sjöstrand formula <grad g,A_op^(-1)grad f>. Cauchy-Schwarz in A gives |ell_f(v)|<=sqrt(Var f)||v||_A for every form-domain vector.

This representation is classical. See Helffer and Sjöstrand, *On the correlation functions in a statistical mechanics model*, J. Stat. Phys. 74 (1994), 349–409, DOI 10.1007/BF02186817, as already cited in YM-R517 and YM-R538. The polynomial quotient-coordinate weight below is the addition to that representation.

## 3. Coercivity after conjugation

Use the deterministic linear coordinate map W_A of LEM8b Section 4, with weights W_t=max(1,t/2)^alpha and its matching flux weight. W_A is an invertible linear transformation of X. It can be applied pointwise to vector-valued functions and commutes with all configuration derivatives ∂_i. It is not used to change the measure or its argument x.

For the Hessian part of A, apply LEM8b (4)–(6) at each fixed x with K=K(x). Its bilinear perturbation from replacing u,v by W_A^(-1)u,W_A v is bounded by alpha(4M_1+15M_0)||u||_Q||v||_Q. On the diagonal u=v this is at most one half of D²U(x)[u,u] by (1) and the choice of alpha.

The derivative part uses the same estimate for Q itself (K=I, M_0=1, M_1=0), separately on every ∂_i u. Consequently

```
Q(W_A^(-1)∂_i u,W_A∂_i u) >= (1-15alpha) Q(∂_i u,∂_i u)
                              >= (1/2) Q(∂_i u,∂_i u).
```

The identities for the Hessian and Q use only the deterministic curvature map. There is no derivative of K(x), and no assumption that W_A is orthogonal in Q. The conjugation is on the two vector slots with inverse weights, not a pointwise lower Hessian inequality for one transformed coordinate. Since the dimension is finite, both W_A and its inverse preserve the form domain, even though their individual operator norms need not be uniformly bounded across boxes. Integrating gives

```
A(W_A^(-1)u,W_A u) >= (1/2)||u||_A².              (4)
```

This also handles any energy scale lambda consistently: the Hessian term is compared to its own lower bound, and the derivative term always uses Q.

## 4. End-layer marks in the covariance identity

First take bounded smooth functions f and g of their respective finite-dimensional linear observations. For every x,v in X the observation-map formulas of LEM8b Section 2 imply

```
df(x)[W_A v] = df(x)[v],
dg(x)[W_A^(-1)v] = W_m^(-1) dg(x)[v].             (5)
```

Indeed the first observation map is unchanged under W_A because it depends on coordinates from the first two slices with weight one. Each physical observation in the other group is scaled by the common W_m^(-1) under the inverse transformation. These are statements about differentials at the same x, so nonlinear composition of the observation map with an arbitrary smooth test does not disturb the identities.

Let u_W=W_A u_f, where u_f is the representative in (3). Combining (4), the defining Riesz equation tested against W_A u_W, and (5),

```
(1/2)||u_W||_A² <= A(u_f,W_A u_W)
                 = ell_f(W_A u_W) = ell_f(u_W)
                 <= sqrt(Var f)||u_W||_A.
```

Thus ||u_W||_A<=2 sqrt(Var f). Finally (3) and (5) give

```
|Cov(f,g)| = |ell_g(W_A^(-1)u_W)|
           = W_m^(-1)|ell_g(u_W)|
           <= 2 W_m^(-1) sqrt(Var f Var g).
```

The trivial Cauchy-Schwarz bound gives the minimum with one in (2). Bounded smooth functions of the linear observation variables are dense in their induced L² spaces. If the map has redundant coordinates, restrict to its Euclidean image first. Therefore (2) extends to arbitrary L² physical marks, without any required differentiability or uniform derivative norm on the tests.

If conditional laws for every exterior have (1) with the same constants, the bound applies to the conditional maximal correlation and then to the norm of the end-exterior innovation product on the unconditional L² space by conditioning and integrating. The projection recursion of YM-D1/AXP is a statement about these conditional expectation projections and does not require Gaussianity. Therefore the same all-function layer loss bound of LEM8b Section 5 follows.

## 5. Example, limits, and relation to prior work

For noncompact Abelian curvature energy U(a)=beta sum_p V_p((da)_p), with uniformly bounded positive V_p'' between c and C on the full real line, (1) holds everywhere with lambda=beta c, Lambda=beta C, M_0=beta C, M_1=0. Here a conditioned exterior enters through an affine shift of the curvatures. The exponent in (2) is min(1/30,c/(30C)), uniform in beta and the exterior. This family includes genuinely nonlinear convex potentials. Independent color components can be included, or more generally uniformly convex vector-valued plaquette potentials with uniform local Hessian blocks.

The prior YM-R538 establishes exponential maximal correlation on a product chart with a positive *link-coordinate* Hessian floor. In contrast, the present assumption has its floor in the massless curvature-energy quotient, and the weight is polynomial because of the first-order temporal Hardy estimate. The covariance representation itself is the classical method. The proof here avoids the mark-smoothing estimates used in R538 by bounding the transformed vector representative directly with the variance dual norm.

The Hessian assumption is substantial for compact non-Abelian models. Even at a small constant commuting flat SU(2) background, the quadratic variation in ordinary additive link coordinates is governed by a covariant curl. A constant transverse perturbation in a noncommuting Lie algebra direction can have zero ordinary curl and nonzero covariant curl. Thus a uniform comparison to the ordinary Maxwell Q, with an ordinary-curvature factorization of the Hessian, is not a consequence of having a small background. A separate background-adapted quotient and its weighted derivative estimate would be required. Moreover the representation above uses a globally smooth convex potential on the full real quotient. Restricting a compact law to a small-curvature chart, or approximating the compact law in total variation by a convex noncompact law, does not establish the all-function bound for the original law (the rare-event obstruction in R538 applies).

The theorem supplies the nonlinear layer part (D) under precisely (1), at one coarse scale or uniformly if (1) is uniform for a family of effective coarse laws. It proves neither that a compact Wilson law satisfies (1) nor that nonlinear blocking preserves the required uniform curvature kernel moments. Those are distinct remaining problems. No physical continuum or mass-gap inference is made.

## Review request

Check (3) for the Q metric and finite weighted form domain, the inverse-slot conjugation (4) including its derivative part, and the differential support identities (5). Check that the conditional law and exterior quotient in any proposed application have the full Euclidean support and Hessian conditions (1). In particular do not apply this lemma to a chart with hard walls or to a small-curvature event without establishing the corresponding vector form-domain invariance and control on exceptional observables.
