# YM-DS4b — Tangential distinct-staple response and a radial tilt bound

Proposed improvement of DS4 (4163ea45d), the first certificate results at efc83c87b, and the reviewed radial bounds DS2e–f. Paper derivation. Independent review required before relying on any refined endpoint.

The different-plaquette mediated coefficient of DS4 uses only a spherical gradient, not the full Hessian difference in the ambient ball. A radius-sensitive bound saves part of its contribution, and the oscillation of every integrated plaquette tilt has a direct radial estimate. The same independent-set exact column maximum and all downstream conditional arguments remain valid with these smaller constants.

## 1. Tangential derivative for a norm-changing field

As in DS2e write the radial log integral g(x)=phi(|x|²), and put f(s)=2phi'(s), q(s)=4phi''(s), so

```
H(x)=Hess g(x)= f(|x|²) I + q(|x|²) x x^T,
|q|<=1/48,   |q'|<=1/384 .
```

These bounds come from the entire-function product in DS2e, for all nonnegative radii. Let u be a unit quaternion coordinate and P_u=I-u u^T its spherical tangent projection. For an arbitrary vector field variation delta (there is no equal-norm assumption), differentiate H at x. The scalar derivative term drops after application to u and projection. The remaining terms are

```
P_u (D H(x)[delta]) u
 = q(|x|²)[ (x·u) P_u delta + (delta·u) P_u x ]
   + 2q'(|x|²)(x·delta)(x·u) P_u x .
```

The operator delta→(x·u)P_u delta+(delta·u)P_u x has norm exactly at most |x|: in the decomposition into its scalar u direction and tangent directions it is the row map [P_u x,(x·u) I_tan], whose product with its adjoint is (P_u x)(P_u x)^T+(x·u)² I_tan. The other term uses |(x·u) P_u x|<=|x|²/2. Therefore

```
|P_u (D H(x)[delta]) u|
 <= (|x|/48+|x|³/384)|delta| .                              (1)
```

This estimate remains valid for arbitrary c and c' radii, unlike the sharper equal-radius argument of DS2f.

For the remainder R_c(u)=g(c+beta u)-g(c)-beta grad g(c)·u, its spherical gradient derivative along a straight field interpolation c_t obeys

```
grad_S (partial_t R_(c_t))(u)
 = beta² ∫_0^1 P_u (D H(c_t+s beta u)[dot c_t]) u ds .
```

At radius rho=|c_t|, apply (1) with |x|<=rho+s beta. The resulting norm is at most beta² L_diff(rho,beta)|dot c_t| with

```
L_diff(rho,beta)
 = rho/48 + beta/96
   + rho³/384 + rho² beta/256 + rho beta²/384 + beta³/1536 .
```

In a distinct plaquette of an active eliminated j, DS4 gives |dot c_t|<=beta delta_boundary and |c_t|<=5 beta throughout. The combined linear field derivative from this term has norm at most beta ||H(c_t)|| |dot c_t|. By the source q-lem:moments bound at every radius,

```
||H(c_t)|| <= A(rho)/rho <= 1/(1+sqrt(rho²+9))
```

including the value 1/4 at rho=0. Let E_h and s_h be the multi-tilt constants of DS4 (with the optional improvement of Section 2 below). Interpolating the c_t in the exact term, rather than using a fixed difference of full remainders, and applying the same tilt and Poincare covariance bounds pointwise, gives

```
D_h <= sup_(0<=rho<=5 beta) [
       beta² s_h/(1+sqrt(rho²+9)) + beta³ E_h L_diff(rho,beta)/3 ] .    (2)
```

The total remainder tilt along the interpolation is bounded by its usual r_h omega because one factor is replaced by its value at another admissible radius. The source field comparison and remainder covariance bounds therefore hold at every t. This use of derivatives of the spherical remainder requires no derivative of the test except its 1-Lipschitz property already used in DS4.

The exact certificate evaluates (2) by partitioning [0,5 beta] into 64 equal rational subintervals, bounding the decreasing first term at the lower endpoint (outward square-root enclosure) and the increasing polynomial term at the upper endpoint. Taking the maximum encloses the true supremum. One can also take the smaller of this bound and the original DS4 coefficient, since both are valid.

## 2. Direct radial remainder oscillation

For the same radial representation let rho=|c| and |u|=1. Put S=|c+beta u|²=rho²+beta²+2 beta c·u. The remainder in Taylor linearizing at c is

```
R_c(u)=phi'(rho²) beta² + [phi(S)-phi(rho²)-phi'(rho²)(S-rho²)] .
```

By DS2e, phi is concave and |phi''|<=1/192 on nonnegative arguments. Hence the bracket is between -(S-rho²)²/384 and zero, irrespective of the direction u or whether S lies above or below rho². Since rho<=5 beta for every integrated term, |S-rho²|<=11 beta². Its exponent remainder oscillation is bounded by

```
omega_rad = 121 beta^4/384 .                               (3)
```

Indeed the first term is constant on the sphere. We can use omega=min(omega_rad, beta²(tau-lambda_*)/2) in the r_h-fold tilt and the s_h response. All comparisons, including equal-radius and norm-changing staple perturbations and their exponent interpolations, preserve this oscillation bound per factor. No sign of an entire remainder is assumed when summing factors; oscillations add.

## 3. Effect on hereditary comparison

Use r_h as the original number of candidate eliminated neighbors and recompute E_h=exp(r_h omega), s_h as in DS4. The same-plaquette tangential estimate uses the refined E_h,s_h but otherwise unchanged C_h. The direct coefficient is beta s_h. The different-plaquette coefficient can use (2). The active-eliminated-subset column maximum and frozen-pattern comparison of DS4 are exact sufficient deductions from any such conditional coefficients. Their geometry and injections require no change.

The constants in this refined certificate can be held monotone for smaller beta at an endpoint by bounding the radius interval and derivative constants at that endpoint, bounding the per-factor remainder oscillation by its endpoint value (or the direct monotone expression (3)), and evaluating each response upper expression with the endpoint constants where needed. Thus a passing endpoint again gives the whole lower interval; one may also repeat the exact calculation there. A failed sufficient upper bound is not a lower bound on the true comparison coefficient. This refinement concerns only fixed Wilson coupling.
