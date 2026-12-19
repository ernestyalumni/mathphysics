# YM-DS2 source dependency audit: vMF bounds on the needed field ball

This is a source-proof check for the DS2 coefficient series, supplementary to the new bounds. I followed the vMF Poincaré, Bessel moment barriers and sharp-quarter arguments in Hexagon 2610.00341v7 (main.tex:50350–50767, 50780–51100). Below is an independent algebraic verification of the steps needed at field norm κ≤2.088. The proof of the general sharp-quarter bound beyond that ball is not needed by the registered DS2f results. This check is by the same family as the DS2 proposals and is offered to the reviewer without changing their status.

## 1. Poincaré bound

With radial angle θ on S³ the vMF law proportional to exp(κ cosθ) gives weight sin²θ exp(κ cosθ). The generator in S² harmonic sector l is
```
L_l = ∂²θ + (2 cotθ − κ sinθ)∂θ − l(l+1)csc²θ .
```
For ψ=sinθ exp(aκ cosθ), its logarithmic derivative is cotθ−aκ sinθ, whose square and derivative give
```
−L_1 ψ/ψ=3+(1+5a)κ cosθ−a(1+a)κ² sin²θ.
```
Set a=−1/5 so the last two terms reduce to (4/25)κ² sin²θ≥0. For l≥1 the potential only increases. The ground-state transform of the one-dimensional Dirichlet form by ψ has nonnegative derivative-square term plus potential −L_l ψ/ψ≥3. Endpoints give no boundary term: the weighted factor is O(sin²θ), the smooth angular coefficient of degree l≥1 vanishes at least linearly and ψ vanishes linearly. For the nonconstant l=0 eigenfunction, differentiation of the equation gives a regular derivative h vanishing at both ends, with extra potential −b'=2 csc²θ+κ cosθ where b=2cotθ−κ sinθ. The same ratio calculation changes (1+5a) to (2+5a); choose a=−2/5 for a nonnegative residual (6/25)κ² sin²θ. Thus every nonzero eigenvalue of the smooth compact reversible generator is at least 3, and Var_ν(F)≤(1/3)∫|∇F|²dν. The constants in this argument need no upper bound on κ. The chordal metric is bounded by the geodesic metric, so a chordally 1-Lipschitz test has tangent gradient norm ≤1 almost everywhere. The inequality also applies to the smooth remainder from DS2f, via its tangential gradient.

## 2. Moment barriers and Hessian

The polar density of x_1 is proportional to (1−x_1²)^{1/2}exp(κ x_1). Its integration-by-parts identity κ E(1−x_1²)=3E x_1 and exchangeability of x_2,x_3,x_4 give the covariance Hessian diag(A',A/κ,A/κ,A/κ), with A=I_2/I_1 and A'=1−A²−3A/κ. Here A' also equals Var(x_1)≥0.

Use the three positive barriers
```
φ_- = κ/(2+√(κ²+4)),
φ_+ = κ/(1+√(κ²+9)),
φ_flat = κ/(3/2+√(κ²+25/4)).
```
Direct differentiation and the defining squares of the radicals give the Riccati residuals respectively
```
 -κ²/[r(r+2)²], r=√(κ²+4);
 (u−3)²/[u(1+u)²], u=√(κ²+9);
 -5(s−5/2)/[2s(s+3/2)²], s=√(κ²+25/4).
```
Thus lower, upper and improved lower comparison solutions, all with leading term κ/4 at zero. For differences D between the exact solution and the lower barrier (or upper barrier and exact solution), multiply the linear difference equation by κ³ exp(∫(A+barrier)dκ). The source at zero gives initial product zero and the residual has the sign ensuring D≥0. This proves φ_-≤A≤φ_+, and φ_flat≤A. Since φ_- satisfies 1−φ_-²=4φ_-/κ and A≥φ_-, we get A'≤A/κ≤1/4. Using u_0=1+√(κ²+9), the upper A barrier gives
```
A' ≥ 1−κ²/u_0²−3/u_0 = (8−u_0)/u_0².
```
This lower expression decreases for the needed u_0 range. The norm of ∇g is A≤κ/u_0, increasing in its upper-bound expression in κ. These establish the λ_*,τ,A used by the exact DS2 checks. The final tangential test no longer needs the source's norm bound on D³g: the replacement derivative estimates come instead from DS2e/f.

## 3. Sharp chordal response

For a real-analytic mean-zero signed density U on normalized S³, decompose in spherical harmonics U_n and extend harmonically into the unit ball by ψ=Σ_{n≥1} r^n U_n/n. This solves Neumann data U. Extend a chordally 1-Lipschitz test to the ball via the Euclidean Lipschitz extension; integrate by parts. Since the volume/surface area ratio is 1/4, Cauchy–Schwarz bounds its integral against U by (1/2)√Q(U), with Q=Σ ||U_n||²/n. Elliptic expansions converge for the analytic U here; the Lipschitz extension has |∇|≤1 almost everywhere. This suffices for Kantorovich duality and differentiating the vMF density.

For ν_c with c=κe_1 and its density ρ, the signed response to a unit field h is U=(<h,x>−E<h,x>)ρ. Its zonal and perpendicular components are orthogonal under reflection of x_2. The density has zonal-harmonic coefficients d_n=(n+1)I_{n+1}/I_1 via expansion in the Chebyshev polynomials U_n(x_1), normalized by their orthogonality for (2/π)√(1−x_1²)dx_1. Radial differentiation gives coefficients d_n' for the zonal response. Angular differentiation with respect to the pole gives transverse component κ^-1 d_n x_2 U_n'(x_1). The norm squared of x_2 U_n'(x_1) is n(n+2)/3 by the spherical Laplace eigenvalue and conditional exchangeability. Thus
```
Q_z = Σ_{n≥1} (d_n')²/n,   Q_x = Σ_{n≥1}(n+2)d_n²/(3κ²).
```
To obtain sharp quarter it suffices that both quantities are at most 1/4. At κ=0 direct reflection gives covariance ≤1/4 with equality on the linear function.

For κ>0 set S_j=Σ_{l≥1}l^j I_l(κ)^2. Parseval applied to the derivative of e^(κ cosθ) gives S_2=κ I_1(2κ)/4; the convolution coefficient at unit Fourier frequency gives I_1(2κ)=2Σ_{l≥1} I_{l−1}I_l. With l I_l=κ(I_{l−1}−I_{l+1})/2, expand S_3 as a sum of l times the squared differences. The sum of its two square terms is I_0²+Σ_{m≥1}2m I_m²=I_0²+κ I_0I_1 by telescoping. The mixed sum is κ(I_0I_1+I_1I_2)/4, using the average of the recurrences for l−1 and l+1 and telescoping both difference series. Thus S_3=κ²(I_0²+I_1²)/4, as printed. All sums converge absolutely by the Bessel series.

**Transverse:** Q_x=(S_3+S_2−2I_1²)/(3κ² I_1²). The target Q_x≤1/4 is equivalent to D=(8+2κ²) I_1²−κ² I_0²−κ I_1(2κ)≥0. Vandermonde's identity on the product series gives the κ^{2m} coefficients of I_0² as binom(2m,m)/(4^m m!²) and the κ^{2m+2} coefficients of I_1² as binom(2m+2,m+1)/(4^{m+1}m!(m+2)!). On forming D, its κ^{2m+2} coefficient has numerator
```
N_m=binom(2m,m)[4(2m+1)+(m−1)(m+1)(m+2)]−4^m(m+1)(m+2)
```
and positive denominator 4^m m!(m+1)!(m+1)(m+2). Direct substitution gives zero for m=0,1,2; N_3=80, N_4=1140,N_5=10416. For m≥6 use binom(2m,m)≥4^m/(2√m) by induction (base m=1, successive ratio 2(2m+1)/(m+1), and (2m+1)²≥4m(m+1)). Because m−1≥2√m for m≥6, the (m−1) contribution dominates 4^m(m+1)(m+2) and the remaining term is positive. Hence D≥0. This part gives the same bound on all κ≥0.

**Zonal on the needed ball:** by the positive-series coefficient ratio argument, I_{n+1}/(κ^n I_1) is decreasing in κ; its logarithmic derivative shows I_{n+2}/I_{n+1}≤I_2/I_1. (The coefficient ratio of I_{n+1}/κ^{n+1} to I_1/κ is 2^-n (j+1)!/(j+n+1)!, decreasing in power j, so cross-multiplying the derivative termwise proves the claim.) Thus d_n'/d_n lies between n/κ−κ/4 and n/κ. For n≥2 on κ≤2.088<4 we have |d_n'|≤n d_n/κ. It follows
```
Q_z ≤ 4A'² +(S_3−S_2−4I_2²)/(κ² I_1²).
```
In S_2's convolution sum retain the first three positive terms. Using I_0/I_1=2/κ+A and I_3/I_1=1−4A/κ, the right side is at most
```
1/4+4A'²+T(A),   T(a)=a²/4−a/(2κ)−2a²/κ².
```
T decreases on 0≤a≤κ/4 for κ²≤12, and A' decreases as a function of A in its Riccati expression. Both are valid in our range. The lower barrier A_flat=κ/v, v=3/2+√(κ²+25/4), satisfies κ²=v²−3v−4. Thus upper-bound A' by 4/v² and T(A) by T(A_flat), obtaining
```
4(4/v²)²+T(κ/v)
 = (v−4)(v³−v²−16v−64)/(4v⁴).
```
For κ≤2.088, 4<v<5, and the cubic in brackets increases on [4,5] since derivative 3v²−2v−16>0, with value −44 at v=5. Hence the expression is strictly negative for κ>0 in this field ball, so Q_z<1/4. The source handles the larger κ range with a slightly wider rational polynomial check; that extra range is unnecessary for DS2f/rates as registered.

Combining Q_z,Q_x≤1/4 and the extension estimate gives Cov_ν(F,<h,x>)≤1/4 for the needed ball. Integrating this response along the line between field parameters gives W_1≤(1/4) times their Euclidean difference, provided the line stays in the field ball (it is convex). In DS2 the full vMF conditional field has norm ≤6β, and the tilted marginal linear field after eliminating one coordinate has norm ≤6β because |∇g|≤1. All interpolated fields used in the analytic estimates are therefore covered for β≤.348. This verifies the exact normalization.

## 4. Review dependencies and remaining work

The source steps checked here furnish the vMF input to DS2, not the new forest gauge or hereditary arithmetic arguments. Review independently: DS2 response e55f7c0c2 (especially m≤4 conditional elimination and weighted inverse, and the exact stencil); DS2b 9b4ddc422 (full comparison and all four split bounds); DS2c 5ca76ee21, DS2d e7b175f7c (Haar-coordinate dictionary and even-factor forest augmentation), DS2e 248187d59 and DS2f b69ec9b0c (entire-function derivative bounds and tangential estimate, then exact strict weighted coefficient at .3163); DS2g e7ee5d421 (sharper injection). Gauge-field claims remain fixed strong-coupling statements. An independent reviewer should inspect every source dependency's assumptions and avoid interpreting the numerical candidate generation as a proof of the analytic coefficients.
