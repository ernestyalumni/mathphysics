# YM-LEM8q — Local fluxes detect gaplessness in the uniformly curvature-convex noncompact class

Proposed analytic control, December 19, 2026. Complements the top-law block Poincare obstruction in YM-LEM8n (tracker pin) and the uniform nonlinear real curvature comparison in LEM8f/h. Paper only. Independent review required.

A noncompact exact real flux model whose Hessian is uniformly bounded above and below by its curvature energy cannot have a reflection-positive gapped transfer spectrum in its translation- and hypercubic-invariant torus limit. The proof uses local gauge-invariant plaquette fluxes, rather than a nonlocal vector-potential observable or a heat-bath gap bound. It is conditional on reflection positivity/transfer reconstruction for the model in question. The result is a massless control of the globally convex class, not a statement about compact SU(2) Yang–Mills.

## 1. Uniform comparison of the physical flux covariance

On a hypercubic periodic torus of side M use the real exact fine flux subspace F_M=im(d), with Euclidean plaquette norm. This is the ordinary Maxwell physical quotient, all curvature-null directions removed. Let the probability density be proportional to exp(-U_M(a)) on F_M with U_M smooth and

```
lambda ||h||² <= D²U_M(a)[h,h] <= Lambda ||h||²,
0<lambda<=Lambda<infinity,                                (1)
```

for all physical fluxes h and configurations a, uniformly in M. Assume translation and hypercubic invariance, with the natural orientation signs for reflected plaquette components. This includes the type of fixed-coupling noncompact coarse marginals treated in LEM8h when they have these symmetries. The constants may have a fixed coupling factor. For the transfer conclusion below, assume the torus limit has the standard gauge-invariant OS reconstruction with a positive self-adjoint time transfer contraction and reflection symmetry. Neither this reconstruction nor reflection positivity for arbitrary convex potentials is inferred merely from (1).

Let P_M be the Euclidean orthogonal projection onto F_M in ambient plaquette coordinates. For any real ambient finite-volume array b, its linear observable is f_b(a)=<b,a>=<h,a> with h=P_M b. The upper variance bound follows from the inverse-Hessian estimate (LEM8f Section 2), since its physical gradient is h:

```
Var(f_b) <= lambda^(-1) ||P_M b||² .
```

For the lower bound use the score S=DU_M(a)[h]. Integration by parts in the finite Euclidean quotient gives E S=0,

```
E[(f_b-E f_b) S] = ||h||²,
E S² = E[D²U_M(a)[h,h]] <= Lambda ||h||².
```

Strong quadratic confinement and the upper Hessian bound justify these identities by cutoff approximation. By Cauchy-Schwarz, if h!=0,

```
Var(f_b) >= ||h||²/Lambda.
```

At h=0 both sides are zero. Thus, denoting the ambient physical flux covariance operator by C_M,

```
Lambda^(-1) P_M <= C_M <= lambda^(-1) P_M.                  (2)
```

This is an operator inequality on the full ambient plaquette space; in particular C_M vanishes on nonexact directions.

For each orientation the mean fine flux is zero: translation invariance makes it constant across all plaquette bases of that orientation, while the sum of that flux over the torus is identically zero for an exact curl. Uniform moments of each local flux follow by tilting as in LEM8i: the Hessian is unchanged by a linear tilt, the variance bound is at most 1/lambda, and the zero mean at zero tilt gives a uniform sub-Gaussian moment bound. Hence the finite-dimensional marginal laws have subsequential torus limits and their local second moments and covariances pass to those limits. Equivalently the following argument applies to any specified translation-invariant torus limit. Hypercubic symmetry passes to it. Reflection positivity, if imposed on the finite-volume laws with the relevant reflection and local algebra, passes to bounded local tests and then by L² approximation to these local flux marks; the transfer reconstruction is an explicit hypothesis.

## 2. Direction-dependent Fourier covariance

For a finite-support ambient array b on the infinite lattice, identified without wrap on sufficiently large tori, the quadratic form of P_M converges to that of the infinite exact-flux projection P. Indeed the Fourier symbol is the same as LEM8h (3) at the fine scale:

```
b_mu(p)=exp(i p_mu)-1,
D(p)a_(mu,nu)=b_mu(p)a_nu-b_nu(p)a_mu,
P(p)=D(p)D(p)^*/sum_mu |b_mu(p)|² for p!=0,
P(0)=0 in the finite momentum formula.
```

The symbol is uniformly bounded and smooth away from the single zero momentum; its multiplication against the trigonometric test functions of a finite-support array is Riemann integrable. Thus the discrete normalized Fourier sums converge to the infinite-torus Fourier integral. The value assigned to the symbol at the single zero point is immaterial for the infinite ℓ² projection.

Passing (2) to finite-support tests gives in the torus limit a positive bounded covariance form. It extends by continuity and polarization to a positive bounded operator C on ℓ² of all plaquette bases and planes, with

```
Lambda^(-1) P <= C <= lambda^(-1) P .                       (3)
```

In particular C e_(x,P) is an ℓ² vector for each individual plaquette, and each of its covariance sequences along a coordinate line tends to zero as separation tends to infinity. Translation invariance means C is a matrix Fourier multiplier M(p) of size six by six: it commutes with every base translation. Applying (3) on arbitrary ℓ² tests and localizing their Fourier supports gives for almost every p,

```
Lambda^(-1) P(p) <= M(p) <= lambda^(-1) P(p).                 (4)
```

The claim holds almost everywhere, not just at selected momenta. The same-plane scalar component e_(12)^* P(p)e_(12) is exactly

```
(|b_1(p)|²+|b_2(p)|²) / sum_j |b_j(p)|² .                    (5)
```

For any small positive delta, in a sufficiently narrow positive-measure cone about the first coordinate axis, at sufficiently small nonzero |p|, (5) is at least 1-delta. This uses |exp(i p_j)-1|/|p_j|→1 uniformly near zero. In a sufficiently narrow cone about the third coordinate axis, (5) is at most delta. Choose delta so that Lambda^(-1)(1-delta)>lambda^(-1)delta. By (4), in the first cone the covariance component M_(12,12)(p) is almost everywhere at least the first constant, while in the second it is almost everywhere at most the second constant. Both cones have positive measure in every sufficiently small ball about p=0. Thus this component cannot have a continuous representative at zero. In particular its real-space covariance sequence of the same local plaquette orientation cannot be absolutely summable: absolute summability would give a continuous Fourier series representing that multiplier almost everywhere.

This infrared angular obstruction is imposed by the exact curl constraint and uniform curvature susceptibility. It makes no assumption of Gaussianity and does not depend on an extrapolated numerical dispersion.

## 3. Exclusion of a positive transfer gap using local flux marks

Consider the time-transfer reconstruction in an invariant torus-limit state with site and link reflection positivity sufficient for a positive self-adjoint contraction T, and its associated spectral energy H=-log T on the nonzero transfer spectrum. Use the usual OS representation for positive-time local observables. Spatial lattice translations are represented unitarily and commute with T. These are the standard transfer premises; if they are not available this section makes no transfer-spectral claim.

A local real linear flux observable supported at strictly positive times defines an OS vector. Although the flux is unbounded, its uniform finite L² moment gives bounded continuous approximations by truncation, and the OS norm is no greater than the ordinary Euclidean L² norm by Cauchy-Schwarz and reflection invariance. Thus these approximations define the same vector. Center it by its expectation. Its inner product against its translated self is the centered reflected Euclidean two-point function:

```
<[f], T^t [f]> = Cov(Theta f, tau_t f)
```

with the ordinary conjugation convention for complex tests. For a local linear flux mark this is a finite linear combination of entries of C along time-displaced base coordinates, possibly with reflection orientation signs. Every such term tends to zero by the ℓ² covariance-column consequence of (3). Positivity and the spectral theorem for T imply that the limit of this nonnegative inner product is the squared projection norm onto the T-eigenvalue-one subspace (zero transfer energy). Hence the local centered flux vector has zero projection onto that subspace. This conclusion does not require assuming the uniqueness of that eigenspace.

Now suppose there existed m>0 with the spectrum of H avoiding (0,m), equivalently the spectrum of T in [0,exp(-m)] union {1}. Then every one of the above flux vectors, and each of its spatial translates, has time correlation bounded by C exp(-m t), since its zero-energy projection is zero. The cross correlation of two possibly different local flux vectors has the same bound by the spectral theorem and Cauchy-Schwarz; the spatial shift is unitary commuting with T, so the constant is independent of that shift.

To apply this to the same-plane plaquette covariance at arbitrary lattice displacement x, choose a coordinate j with |x_j|=|x|_infty. By hypercubic invariance one may use that coordinate as the time direction, including a reflection to make the delay positive. The transfer reconstruction and its putative gap are then equivalent by that symmetry. Translate the first plaquette to a fixed negative-time layer and reflect it to a positive-time OS test; translate the second to the corresponding positive-time test and then by t=|x_j|-O(1) units of this time, and by its remaining spatial displacement. The O(1) depends only on the finite plaquette supports, not on x. The flux reflection may change its sign or orientation, which does not affect the absolute bound. There are only finitely many axis and plane choices, with local L² norms bounded by (2), so the covariance obeys

```
|Cov(a_(0,12), a_(x,12))| <= C' exp(-m |x|_infty)
```

with a constant also accommodating the finitely many small separations. This sequence is absolutely summable in four dimensions, contradicting Section 2.

Therefore no strictly positive interval (0,m) can be absent from the transfer energy spectrum in the stated reflection-positive noncompact model. More specifically the absence of a uniform positive threshold for the spectral measures of the finite family of local flux states follows from the same contradiction: if all those states were supported above a common positive m, the convolution/rotation argument would give exponential decay. Any zero-energy degeneracy cannot rescue the exponential bound for these centered flux marks because their zero-energy atoms have already been excluded. The reflection-positive noncompact model has genuine local-flux spectral weight arbitrarily close to zero energy.

## 4. Scope

This result complements the uniform top-law block-Poincare obstruction of LEM8n. Even if one bypassed that particular heat-bath condition, the globally real uniformly curvature-convex class still has the preceding massless local-flux obstruction whenever its transfer reconstruction exists. Uniform conditional split and nonlinear effective curvature locality are consistent with this behavior. They provide useful analytic controls of the split mechanism but cannot by themselves establish an infrared gap.

Generic uniformly convex noncompact multi-plaquette potentials are not asserted to be reflection positive. For possible examples, an even one-plaquette potential V(t)=kappa t²/2+gamma(1-cos t), 0<gamma<kappa, has a uniformly positive Hessian, and its scalar Boltzmann weight has nonnegative Fourier transform by the positive modified-Bessel expansion of exp(beta gamma cos t) times a Gaussian. A full quotient reflection-positivity verification is an additional hypothesis if using such a noncompact example here. No such positivity check is needed for the covariance obstruction alone in Sections 1–2.

The argument is at fixed noncompact regulator/coupling with uniform ellipticity over its growing tori. It does not assert a nontrivial continuum limit of every tuning of that model. A compact non-Abelian SU(2) field has a different nonlinear curvature geometry and no such global real exact-flux covariance comparison, so this supplies no negative or positive mass-gap conclusion for the physical Wilson law.

## Review request

Verify the score lower variance bound (2) on the actual physical quotient, the passage to infinite covariance operator including finite-volume zero modes, and the conflicting bounds on positive-measure cones in (4)–(5). For the spectral statement check the OS approximation of unbounded local fluxes, the absence of zero-energy spectral atoms using ℓ² columns, and the spatial-translation and hypercubic-rotation argument. Reflection positivity and the standard transfer reconstruction must remain explicit premises.
