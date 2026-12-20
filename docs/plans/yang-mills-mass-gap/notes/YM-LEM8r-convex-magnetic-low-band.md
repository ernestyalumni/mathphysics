# YM-LEM8r — A quantitative low-energy band for noncompact convex magnetic flux

Proposed analytic control, December 19, 2026. Complements LEM8q (`f9677f0ca`). Paper only. Independent review required.

On a finite periodic transverse spatial section and infinite time, assume the globally uniformly curvature-convex noncompact model of LEM8q and a reflection-positive transfer representation for spatial plaquettes on a time slice. At every sufficiently small nonzero axial spatial momentum, the magnetic-plaquette spectral measure has a fixed fraction of its weight at energies of order that momentum. This is a quantitative massless-control dispersion estimate without Gaussianity or an assumed approximate spectral pole. It does not concern the compact Wilson spectrum.

## 1. Momentum-resolved curvature covariance

Let the spatial torus have side L and initially take even temporal periods P tending to infinity. The exact real noncompact flux quotient and its convex potential satisfy the same bounds lambda Q<=Hess U<=Lambda Q in link coordinates, equivalently lambda I<=Hess U<=Lambda I in exact flux coordinates, uniformly in the temporal periods and L. Assume translation invariance and the stated time reflection structure. Apply the score-integration lower and inverse-Hessian upper of LEM8q; its comparison (2) holds on the rectangular torus as well, since neither bound uses permutation symmetry or aspect. Let the local torus limit along P be taken at fixed L. The local moment argument from LEM8q provides convergence of covariances along such a limit.

Fix a nonzero spatial momentum k=(k_1,0,0), with k_1=2pi j/L represented in [-pi,pi]. On the spatial time slice define the magnetic plaquette Fourier mark

```
F_k(t)=L^(-3/2) sum_(x in spatial torus) exp(-i k·x) a_(t,x;12).
```

Its expectation is zero, from spatial translation invariance and nonzero k. Denote C_k(t)=E[overline(F_k(0)) F_k(t)]. The finite temporal torus exact flux projection in this Fourier sector has plane-12 diagonal

```
|b(k_1)|² / [ |b(k_1)|² + |b(p_0)|² ],
b(s)=exp(i s)-1 .
```

This follows from the exact curl formula of LEM8q (5), since only time and the first spatial momentum can be nonzero. Put d=|b(k_1)|>0. Passing the finite projection covariance comparison to the temporal infinite limit yields an ℓ² convolution operator in time with scalar multiplier M_k(p), and

```
Lambda^(-1) d²/[d²+4 sin²(p/2)] <= M_k(p)
 <= lambda^(-1) d²/[d²+4 sin²(p/2)]                 (1)
```

for almost every temporal p in [-pi,pi]. As in LEM8q, one can see the almost-everywhere bounds by apply the finite-support temporal quadratic-form estimate and extend it to ℓ², then Fourier transform. The covariance multiplier has no temporal singular measure because the upper operator bound is finite. The normalizations are the spatial Fourier factor displayed above and the temporal integration dp/(2pi).

## 2. Positive transfer slice representation

Assume the standard site-reflection OS transfer representation includes the spatial plaquette fields on a time slice (on the reflection plane). In particular the spatial magnetic Fourier mark has a vector psi_k with

```
C_k(t)=<psi_k,T^|t| psi_k>,       0<=T<=I ,
```

so its temporal sequence is even and real. This is the usual site-slice representation when the reflection-positive algebra includes the spatial links on the time-zero plane. It is an explicit premise rather than an inference from curvature convexity. The unbounded linear mark is admitted by L² approximation, as in LEM8q. Its transfer spectral measure σ_k on energy E in [0,infinity], with E=-log eigenvalue and ∞ permitted at transfer zero, has total mass C_k(0).

There is no atom at E=0: the bounded convolution operator in (1) has each column in ℓ², so C_k(t)→0 as t→∞, while positivity of the spectral representation identifies the limit with that atom. Thus

```
C_k(t)=∫ exp(-|t| E) dσ_k(E).
```

For E>0 define the positive Poisson kernel

```
P_E(p) = (1-e^(-2E))/(1-2e^(-E) cos p+e^(-2E))
       = sinh E/(cosh E-cos p).
```

For E=∞ put P_∞=1. Its total integral over dp/(2pi) is one, and its t-th Fourier coefficient is exp(-|t|E). The nonnegative integral ∫P_E(p)dσ_k(E) therefore has exactly the sequence C_k(t) as Fourier coefficients, by Fubini (the full L¹ norm equals the total spectral mass). It equals M_k(p) almost everywhere. At any p away from zero the Poisson kernel is bounded uniformly in E and is continuous in p locally there, so this integral is continuous there by dominated convergence. The continuous projection bounds in (1) then hold at every such p. At p=0 the one-sided monotone limit also exists and lies within (1) by monotone convergence from nonzero p. This excludes any use of an a.e. bound only at an isolated momentum.

Integration of (1) gives a useful total-weight bound, using the elementary massive one-dimensional inverse integral:

```
d/[Lambda sqrt(d²+4)] <= C_k(0) <= d/[lambda sqrt(d²+4)]
                                  <= d/(2 lambda).          (2)
```

## 3. A fixed fraction in a low-energy interval

Restrict to 0<d<=min(1,lambda/(8 Lambda)), and put

```
a = lambda/(16 Lambda),    A = 8 Lambda/lambda .
```

At p_*=|k_1| the temporal sine factor is d², so (1) and Section 2 yield M_k(p_*)>=1/(2 Lambda). We split its spectral integral into low E<a d, intermediate a d<=E<=A d, and high E>A d.

For the low energies E<=a d<=1, use sinh E<=2E and cosh E-cos(p_*)>=1-cos(p_*)=d²/2. This gives P_E(p_*)<=4 a/d. The low contribution is therefore at most (4a/d) C_k(0)<=2a/lambda=1/(8 Lambda).

For E>A d, P_E(p_*)<=P_E(0)=coth(E/2)<=1+2/E<=1+2/(A d), valid also at E=∞. Its integral on the high range is at most

```
(1+2/(A d)) C_k(0) <= d/(2 lambda)+1/(A lambda)
                       <= 1/(16 Lambda)+1/(8 Lambda).
```

The intermediate range must thus contribute at least
1/(2 Lambda)-1/(8 Lambda)-3/(16 Lambda)=3/(16 Lambda).

A uniform bound on the Poisson kernel at p_* is P_E(p_*)<=4/d for all E. To check it, put s=1-exp(-E), so P_E=s(2-s)/(s²+(1-s)d²). If s<=1/2, the denominator is at least s²+d²/2>=sqrt(2) s d, and the ratio is at most sqrt(2)/d. If s>=1/2, it is at most 2/s<=4<=4/d. Therefore the spectral mass of the intermediate interval obeys

```
σ_k([a d,A d]) >= 3 d/(64 Lambda),
σ_k([a d,A d]) / C_k(0) >= 3 lambda/(32 Lambda).             (3)
```

This holds for each admissible axial momentum on every transverse section, uniformly in that size and in the particular globally convex potential under the stated constants. It shows that the magnetic flux has a nonvanishing normalized spectral fraction on an energy scale linear in the spatial lattice momentum d. It does not claim a sharp eigenvalue, that every excitation in the sector has energy of this order, or a pointwise Gaussian dispersion.

For an alternative upper edge statement only, the zero- and pi-time-momentum values give

```
M_k(0)/M_k(pi) >= (lambda/Lambda)(1+4/d²).
```

If the bottom positive spectral energy seen by this mark were E_min>0, the ratio of the two Poisson kernels is coth²(E/2), decreasing in E. Hence that ratio is at most coth²(E_min/2). For small enough d this forces E_min<=2 arctanh([ (lambda/Lambda)(1+4/d²) ]^(-1/2)), another explicit O(d) upper bound. Formula (3) is stronger in specifying a whole interval with positive fraction of magnetic spectral weight.

## 4. Scope and review

The model is a real noncompact exact-flux quotient with uniform curvature Hessian coercivity and upper bound; the compact non-Abelian Wilson magnetic observable is not governed by (1). Reflection positivity and the time-zero spatial-slice transfer identity are additional hypotheses. No statement here derives them for arbitrary convex potentials or for nonlinear charts outside their domains. The lattice spectral mass in (3) is at fixed coupling and does not assert a nontrivial continuum limit. It supplies a quantitative massless comparison for finite-size spectral calculations of the convex control.

Check the transfer-slice identity, full temporal Fourier normalization, absence of a zero-energy atom and Poisson integral representation. The proof must use the a.e. comparison via continuity at p_* and appropriate limit at zero, and must retain the finite transverse/infinite time geometry.
