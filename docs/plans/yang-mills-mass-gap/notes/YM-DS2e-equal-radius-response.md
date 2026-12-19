# YM-DS2e — Improved marginal interaction at equal external-field radii

## Purpose

DS2's W4F weighted hereditary plaquette response at β=.3162 was α≤1.004393085358 with optimized candidate weights. The main remaining numerical margin is small. We tighten the one-site marginal estimate using the equal norm of the two c_0 arguments in DS2 Section 2. This is a new analytic bound, to be evaluated by separately registered exact arithmetic.

## 1. Radial log partition and derivative bounds

Let Z(s)=∫_{S³} exp(<c,y>)dy at s=|c|². The series (the source's 2I_1(√s)/√s) is
```
Z(s)=Σ_{m≥0} s^m/(4^m m!(m+1)!).
```
It is entire of order at most 1/2: for z=√|s|/2 its absolute value is bounded by Σ z^{2m}/(m!)² ≤(Σ z^m/m!)²=exp(√|s|). All its complex zeros are real negative. Indeed u(r)=Z(s r²) satisfies the radial equation
```
u''+3u'/r=s u,   u(0)=1, u'(0)=0.
```
This follows by differentiating the power series and comparing successive coefficients. If Z(s)=0, the nonzero radial function u on the four-dimensional unit ball has zero boundary value and lies in the domain of the Dirichlet Laplacian. Integrate the equation against its conjugate with weight r³. The boundary terms at 0 and 1 vanish; this gives
```
s ∫_0^1 r³ |u|² dr = -∫_0^1 r³ |u'|² dr <0.
```
Thus s is real negative (the strict inequality follows from u(0)=1 and u(1)=0). The Hadamard factorization theorem for entire functions of order <1 gives a genus-zero product with only these zeros, no nonconstant exponential factor. With Z(0)=1, counting zero multiplicities and writing -a_j<0 for them,
```
Z(s)=∏_j (1+s/a_j),  a_j>0,  Σ_j 1/a_j<∞,
φ(s)=log Z(s)=Σ_j log(1+s/a_j)      (s≥0).
```
The derivative series converge uniformly on compact nonnegative intervals, since the positive a_j are bounded below away from zero and Σ 1/a_j<∞. This classical entire-function argument supplies the sign and monotonicity of φ'' and φ''' used below.

Expand Z at zero: Z=1+s/8+s²/192+s³/9216+O(s⁴), so
```
φ(s)=s/8−s²/384+s³/9216+O(s⁴).
```
With g(c)=φ(|c|²), its Hessian has the radial form
```
H(c)=f(|c|²) I+h(|c|²) c cᵀ,  f=2φ', h=4φ''.
```
The positive-zero product yields -φ''≥0, φ'''≥0, both bounded above by their values at zero. Therefore for all s≥0,
```
|f'(s)|≤1/96, |h(s)|≤1/48, |h'(s)|≤1/384.             (1)
```
These numerical constants follow directly from the three series coefficients. No interval optimization of fourth derivatives is used.

## 2. Equal-radius Hessian comparison

Take c,c' with |c|=|c'|=ρ, δ=c'−c, and a common shift z. Put x=c+z, x'=c'+z, s=|x|², s'=|x'|². Then
```
|s'-s| = 2 |<z,δ>| ≤2 |z| |δ|.
```
The rank-one difference can be written
```
x'x'ᵀ−xxᵀ = ((x'+x) δᵀ+δ (x'+x)ᵀ)/2.
```
For real u,v, the operator norm of (uvᵀ+vuᵀ)/2 is (|u||v|+|<u,v>|)/2 (diagonalize its restriction to span(u,v)). Here |x'+x|≤2(ρ+|z|) and |<x'+x,δ>|≤2|z||δ| by equal original norms. Hence
```
||x'x'ᵀ−xxᵀ|| ≤ (ρ+2|z|)|δ|.
```
Apply (1) to H(x')−H(x), writing its rank-one difference as
h(s')(x'x'ᵀ−xxᵀ)+(h(s')−h(s))xxᵀ. We obtain
```
||H(c'+z)−H(c+z)|| ≤ |δ| [ρ/48+|z|/16+|z|(ρ+|z|)^2/192].    (2)
```
Each term is explicit and uniform in the direction of z, c and c', with no assumption of alignment.

Consider the Taylor remainder R_c(u)=g(c+βu)−g(c)−β<∇g(c),u>. For |u|≤1 its derivative in u is
```
∇R_c(u)=β² ∫_0^1 H(c+tβu)u dt.
```
Using (2) in this integral, the difference R_{c'}−R_c is Lipschitz on the unit ball with constant at most β² L_eq(ρ,β)|δ|, where
```
L_eq(ρ,β)=ρ/48+β/32+βρ²/384+ρβ²/288+β³/768.
```
For ρ≤5β a common constant is
```
L_* = 13β/96 + (25/384+5/288+1/768) β³.               (3)
```
The original one-site tilt bound on oscillation remains unchanged. For the comparison between c,c' of equal radius in DS2, replace only the Lipschitz bound on the difference of remainders β² M|δ| by β² L_*|δ|. The tilted-law variance and Cauchy–Schwarz proof of DS2 therefore gives the improved inter-site coefficient
```
C_eq = β s A + (5/3) β³ L_* exp(ω),                   (4)
```
with all other constants and the m≤4 elimination estimates unchanged. Here s denotes the tilt response constant in DS2 and is unrelated to |c|² in Section 1 of this note. Equation (4) uses equal radii only for the arguments c,c' which arise from multiplying the same b_j by unit quaternions in different remaining configurations. For external field variation of b_i, the original tilt response s is used; no equal norms of b_i,b_i' are needed.

The sharpened coefficient is sufficient for all truncations and all frozen sets in DS2, without assuming any field independence or restricting the range of exterior values. The entire-function derivative bound and the equal-radius comparison await independent-family review before the sharpened result is used.
