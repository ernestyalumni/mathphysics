# YM-LEM8s — A concrete reflection-positive nonlinear noncompact massless control

Proposed analytic control, December 19, 2026. Supplies the reflection-positivity and transfer-slice premises in LEM8q/r (`a10d096b6`, `74fe88eec)) for an explicit family of globally uniformly convex noncompact Abelian plaquette models. Paper only. Independent review required.

For a real additive link field modulo all curvature-null directions and potential

```
V(t)=kappa t²/2 + gamma(1-cos t),   0<gamma<kappa, beta>0,
U_beta(a)=beta sum_p V((da)_p),
```

the flux law on each fitting real torus quotient is reflection positive for site and link planes. The proof starts with a Gaussian regulator on every link to justify ordinary integrals, proves reflection positivity there, then removes the regulator exactly in the physical flux law. This provides a genuinely nonlinear noncompact example to which the uniform convex massless controls apply. It is not a compact SU(2) model.

## 1. The positive crossing-plaquette Fourier weight

The action curvature has V''(t)=kappa+gamma cos t in [kappa-gamma,kappa+gamma], hence its Hessian on the real exact flux space is between beta(kappa-gamma) I and beta(kappa+gamma) I. Write the scalar plaquette Boltzmann weight

```
w(t)=exp[-beta V(t)]
    =exp(-beta gamma) exp(-beta kappa t²/2) exp(beta gamma cos t).
```

The Fourier series of exp(beta gamma cos t) has absolutely summable nonnegative coefficients I_n(beta gamma), n in the integers. This follows directly by expanding exp(beta gamma exp(it)/2) and exp(beta gamma exp(-it)/2), whose products give nonnegative coefficients with total sum exp(beta gamma). Multiplication by the Gaussian therefore expresses the real Fourier transform of w as a nonnegative sum of translated positive Gaussian densities. In particular w has an ordinary representation

```
w(t)=∫ exp(i k t) W(k) dk,    W(k)>=0,  W(k)=W(-k), ∫ W(k) dk<infinity.
```

The normalization constants can be left in W. All integrals below converge absolutely after the link regulator is added.

## 2. Regulated finite-torus reflection positivity

Take a real additive link field a on an even periodic torus. Let its probability density, before passing to the physical quotient, be proportional to

```
prod_p w((da)_p) * exp[-epsilon sum_e a_e²/2],  epsilon>0,
```

with respect to independent real Lebesgue coordinates on links. The regulator is reflection and translation invariant, and makes the full-dimensional integral finite since w(t)<=1. Reflection acts on the oriented link variables by pulling back the reflected edge, changing sign if the orientation is reversed. The action is invariant because w is even.

**Site reflection.** Reflect time through a site plane, with the opposite site plane on the even periodic torus. The boundary variables are spatial links on these two planes. Each plaquette either lies within one half (including that half's boundary links) or lies on a boundary; no elementary time plaquette has both endpoints strictly in opposite interiors. The same is true of the single-link mass factors. At fixed boundary values the positive and negative half integrals therefore factor, and reflection and complex conjugation identify them for a test f supported in the positive half. Multiplying by the nonnegative boundary weight and integrating gives the reflection pairing as an integral of absolute squares with nonnegative weight. This proves site reflection positivity, including tests of spatial plaquettes located on the site-reflection slice.

**Link reflection.** Reflect across a plane between time slices 0 and 1, with its opposite half-integer plane on the even time circle. The two halves consist of disjoint sets of sites. Crossing temporal links at either plane belong to neither interior half. The only plaquette factors connecting the halves are the temporal-spatial plaquettes crossing one of these two boundaries. On the first plane, let b_x be its crossing temporal link and let A_i^+(x), A_i^-(x) be the spatial links immediately on its two sides. The crossing plaquette variable is

```
F_(0,i;x) = A_i^+(x)-A_i^-(x) + b_x-b_(x+e_i)
```

(up to the overall orientation sign, immaterial for w). On the opposite plane choose the equivalent orientation with the positive-half spatial value first. Expand each such weight into its real Fourier representation, one integration variable k_(x,i) per crossing plaquette. The factors involving the crossing links at the first boundary become

```
exp[i sum_x b_x sum_i (k_(x,i)-k_(x-e_i,i))].
```

Those b_x occur in no other plaquette terms, and have the independent Gaussian mass factors. Integrating them yields a strictly nonnegative factor proportional to

```
exp[-(1/(2 epsilon)) sum_x |sum_i (k_(x,i)-k_(x-e_i,i))|²].
```

The same independent integration applies at the opposite boundary, with harmless sign changes. No gauge choice across the reflection plane is used. The remaining crossing factors are the products of exp(i sum k A^+) and their complex conjugates exp(-i sum k A^-), with the natural sign choice on the second plane. All noncrossing plaquette and mass factors belong to single halves and are mapped to each other by reflection. Thus for any bounded complex test f on links of the positive half, the reflection pairing is an integral of absolute squares of the positive-half integral of f times its phase factors. The remaining measure is the product of the nonnegative W(k) and the nonnegative divergence Gaussians above. Link reflection positivity follows. This proof integrates the crossing links, whose orientation reverses under the reflection, rather than mistakenly fixing them to zero in the gauge-breaking regulator.

The argument is valid for all even torus side lengths with distinct halves and also on rectangular tori in the time direction. Coordinate permutations give site and link positivity in any direction for the hypercubic law.

## 3. Removing the Gaussian link regulator in the physical quotient

Let N=ker(d) in the full real finite-volume link vector space, including the ordinary gradient and flat harmonic directions. Decompose it orthogonally as a=a_0+a_perp, a_0 in N, a_perp in N^perp. The quotient map F=d a_perp is an invertible linear map of N^perp onto the exact real flux subspace, with a constant nonzero Jacobian. The full action depends only on F and

```
sum_e a_e² = ||a_0||²+||a_perp||².
```

The integral over a_0 is a Gaussian factor independent of F and cancels in normalized physical expectations. Consequently the regulated law of F has density on the exact flux subspace proportional to

```
exp[-beta sum_p V(F_p)] * exp[-epsilon ||d^+ F||²/2],
```

where d^+ is the inverse on N^perp. Since V(t)>=kappa t²/2 and F is finite dimensional at this stage, dominated convergence as epsilon decreases to zero gives the ordinary exact-flux probability density proportional to exp[-beta sum_p V(F_p)]. In particular all bounded local functions of the physical fluxes converge in expectation. Polynomial moments of fixed flux coordinates also converge by the same Gaussian bound at each finite torus.

For a bounded test of the fluxes of plaquettes entirely in the positive half, its value is a function of the link variables of that half in the regulated proof, and the reflected pairing is a bounded function of the physical fluxes. Therefore site and link reflection positivity pass to the unregulated quotient law. This passage concerns local curvature observables; noncontractible flat holonomy observables are not part of this real curvature quotient. Translation, reflection and hypercubic invariance pass as well.

The uniform covariance and moment bounds of LEM8q then apply with lambda=beta(kappa-gamma), Lambda=beta(kappa+gamma). They give subsequential infinite-torus limits (or infinite temporal limits at fixed transverse section) on local flux laws, and uniform integrability of fixed local flux second moments. Reflection positivity and the spatial/time symmetries pass to each such limit, initially for bounded continuous local curvature tests. By ordinary L² approximation they also hold for the relevant unbounded linear flux marks.

## 4. Transfer representation with the slice algebra

For completeness the usual one-step transfer construction follows directly from these two lattice RP properties, and uses no compactness of the field values.

Let the positive half-space algebra consist of bounded local functions of fluxes whose plaquette links all have nonnegative time coordinates, including spatial plaquettes at time zero. On its vector space put

```
<f,g>_OS = omega(theta(conjugate(f)) g).
```

Site reflection positivity makes this positive semidefinite. Its norm is bounded by the ordinary L² norm using Cauchy-Schwarz and reflection invariance. Quotient the nulls and complete. Time translation by one step tau_1 preserves the half-space algebra. On its vectors its induced map T is symmetric since theta tau_1=tau_-1 theta and omega is invariant under time translation.

To see that T descends to the null quotient and is a contraction, before completion set a_n=||tau_n f||_OS. Symmetry gives a_n²=<tau_(n-1) f,tau_(n+1) f>_OS, whence a_n²<=a_(n-1) a_(n+1). Also a_n<=||f||_(ordinary L²) for every n by the OS norm bound and ordinary translation invariance. If a_0=0, the inequality gives a_1=0. If a_0>0 and a_1>a_0, induction would force the nondecreasing successive ratios to grow a_n at least geometrically, contradicting the uniform bound. Thus always a_1<=a_0. T is a well-defined symmetric contraction and extends to a bounded self-adjoint operator.

For link reflection at the first half-integer plane write theta_(1/2)=tau_1 theta. The test tau_1 f lies in its positive half and theta_(1/2) tau_1 f=theta f. Link reflection positivity therefore says

```
<f,Tf>_OS = omega(theta(conjugate(f)) tau_1 f) >=0 .
```

Hence 0<=T<=I and the constant vacuum vector is fixed. Spatial translations preserve the OS form, act unitarily and commute with T. The transfer matrix represents time-displaced OS pairings by construction. The source Appendix transfer uses these same ingredients for compact lattice gauge states, and the Hilbert-space argument just given needs only the local half-space algebra and the L² bound.

For an unbounded linear local flux approximate it by bounded local continuous truncations. Its ordinary L² norm is finite and the OS norm bound gives a well-defined limiting vector. The transfer representation of its displaced pairings follows by ordinary and OS Cauchy-Schwarz. In particular a magnetic plaquette at time zero is purely spatial, unchanged by time reflection (apart from complex conjugation of a test), and belongs to the positive algebra including the boundary. Its Fourier combination on a finite spatial section has exactly the slice autocorrelation representation required in LEM8r.

## 5. Consequences and limits

For this concrete family the noncompact flux model has all the curvature bounds of LEM8q and the reflection-positive transfer premises are now supplied by Sections 2–4. The local-flux covariance comparison therefore excludes any positive transfer gap in its hypercubic torus limit. On a finite transverse spatial torus with time infinite, LEM8r likewise gives a fixed positive fraction of the magnetic spatial Fourier mark's spectral measure in a band of energies proportional to low spatial momentum. These are genuine nonlinear massless controls at fixed regulator and beta. Within the real convex class, LEM8h/l's uniform coarse curvature locality and weak-coupling expansion also apply to V (which is smooth even with globally bounded derivatives of the relevant orders).

This model is a noncompact additive gauge model, even though its potential contains a cosine term. Its strictly quadratic lower bound, globally linear exact flux space, and null quotient are essential. The compact SU(2) Wilson law has none of these globally in the stated variables. No continuum limit existence/nontriviality, physical Yang–Mills gap, or compact chart comparison follows.

## Review request

Check the orientation of both crossing boundaries in the link-reflection factorization and why crossing temporal links occur only in those factors. Verify the Gaussian divergence integration and its nonnegative Fourier measure. Check removal of the regulator in the physical quotient before torus limits, and the inclusion of boundary spatial fluxes in the OS algebra for the slice representation. The finite-dimensional noncompact regularized measure is only an intermediate device; no gauge invariance of that regulator was assumed.
