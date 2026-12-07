# All temporal powers of the SU(2) Wilson transfer on one spatial square

## Result

Take a single open spatial square, periodic time, and equal electric and magnetic couplings β≥0. Let H_m=2 log Z_m−log Z_{2m} at the physical Wilson endpoint. There exist constants C<∞ and s<1, independent of β and m, such that 0≤H_m≤C s^(m−2) for all m≥2. At sufficiently large β a more precise bound is

    H_m ≤ 2 (0.03)^m                   (m≥2).

At fixed m≥2 the large-β limit is log[(1+r^m)/(1−r^m)] with r=(3−2√2)². These are full-transfer estimates: all character dimensions and all magnetic terms enter. The constants in the first bound and the onset of the second are qualitative here.

**Labels.** **Conjectured** for the paper proof pending independent cross-family review or formal verification. **Reproduced** for the finite rational checks specified below. The open square has one gauge-invariant holonomy. On a periodic cubic spatial graph both the number of characters and their spatial couplings change.

## Exact character transfer

The characters χ_d, d=1,2,…, form an orthonormal basis for class functions of the square holonomy. The electric convolution on its four links has eigenvalues ρ_d⁴, where ρ_d=I_d(β)/I₁(β) and ρ₁=1 (at β=0 use the continuous limit). The magnetic multiplier V is exp(β cos θ). The positive symmetric transfer with the same cyclic traces, multiplied by exp(−β), has entries

    A_de = ρ_d² ρ_e² exp(−β) [I_|d−e|(β)−I_{d+e}(β)].

Indeed χ_d=sin(dθ)/sin θ, so the SU(2) class Haar density (2/π)sin²θ and the cosine Fourier integral give the bracket. Equivalently A=exp(−β) K^(1/2) V K^(1/2), with diagonal K_dd=ρ_d⁴. The cyclic traces agree with those of exp(−β)VK. The scalar drops from H_m. Every fixed-β transfer is positive and trace class. For β>0 all character entries are strictly positive, by the positive character expansion of V or the identity I_n−I_{n+2}=2(n+1)I_{n+1}/β. Thus the top eigenvalue is simple. For example a maximizing real eigenvector can be taken nonnegative by the variational principle; entrywise strict positivity excludes any second orthogonal maximizing vector. At β=0 the transfer is the projection onto the vacuum.

## A Hilbert–Schmidt limit that preserves the excited trace

Set h=β^(−1/2), β≥1. Send the basis vector e_d to h^(−1/2) times the indicator of [(d−1)h,dh) in L²(0,∞), and extend the resulting operator by zero on the orthogonal complement. Its kernel on two such cells is A_de/h.

For nh→x≥0, the Fourier formula for I_n gives

    exp(−β) I_n(β)/h → g(x),      g(x)=(2π)^(−1/2) exp(−x²/2).

After the change of variable θ=hs the integrand, apart from 1/(2π), is exp[β(cos(hs)−1)] exp(−inhs) on |s|≤π/h. Its modulus is bounded by exp(−2s²/π²). This proves the limit by dominated convergence and supplies a uniform bound for the left side. For global domination of the transfer kernel, shift the integral for I_d from θ to θ−ih. Periodicity cancels the sides of the rectangle and gives

    I_d(β) ≤ exp(−dh) I₀(β cosh h)
           ≤ exp(−dh + β(cosh h−1)) I₀(β).

For h≤1 the extra exponent is bounded. The ratio I₁/I₀ at β≥1 is bounded away from zero: it is the mean of cos θ under exp(βcos θ) on the circle, increasing with derivative equal to its variance, and is positive at 1. Therefore ρ_d≤C exp(−dh). The embedded kernels are dominated by C exp[−2(x+y)], square integrable on the quadrant.

Pointwise ρ_d→exp(−x²/2) for dh→x. The limiting kernel on the half-line is therefore

    K₊(x,y) = exp(−x²−y²) [g(x−y)−g(x+y)].

The preceding majorant gives convergence in Hilbert–Schmidt norm. Operator-norm convergence alone would permit many small excited eigenvalues to escape a trace estimate.

## Spectrum of the limiting kernel

On the real line take K(x,y)=(2π)^(−1/2)exp[−3(x²+y²)/2+xy]. The unitary identification of the half-line with the odd subspace uses the odd extension divided by √2. Restricted back to the half-line its kernel is K(x,y)−K(x,−y)=K₊(x,y). Let a=√8, q=1/(3+a)=3−2√2, and put f_t(x)=exp[−a x²/2+tx−t²/(4a)]. Completing the square gives

    K f_t = √q f_{qt}.

The Taylor coefficients in t form the Hermite basis up to normalization. For completeness, if a square-integrable function is orthogonal to every polynomial times exp(−a x²/2), its Gaussian-weighted bilateral Laplace transform is entire with all derivatives zero at the origin. Fourier uniqueness makes that function zero. On the odd subspace the eigenvalues are thus q^(3/2+2j), j=0,1,… . In particular the second-to-first ratio is r=q².

## Uniformity in time and coupling

Write η₁≥η₂≥…≥0 for the eigenvalues of A and B²=Σ_{j≥2}(η_j/η₁)². Hilbert–Schmidt convergence gives convergence of the squared trace and operator norm, and hence

    B² → r²/(1−r²),          B → 0.0294500… < 0.03.

For m≥2 put U_m=Σ_{j≥2}(η_j/η₁)^m. Then 0≤H_m=2 log(1+U_m)−log(1+U_{2m})≤2U_m≤2B^m. This gives the stated large-β bound simultaneously for every m≥2. For fixed m, convergence of the power traces follows by telescoping, using the Hilbert–Schmidt bounds on two factors and operator norms on the rest (for m=2 use the Hilbert–Schmidt inner product). Summing the geometric progression yields the asserted fixed-m limit. For example H₂→log[17/(12√2)]≈0.0017331<1/45.

On every bounded coupling interval the matrices are Hilbert–Schmidt continuous, including at zero. Indeed I_{d+1}/I_d≤β/[2(d+1)] by the positive power series, giving uniform factorial decay in d of ρ_d, and ||exp(−β)V||≤1. The simple top and continuity give sup(η₂/η₁)<1 on each compact interval and bounded B². At infinity the ratio and B² have the limits just computed. Globally s=sup_{β≥0}(η₂/η₁)<1 and M=sup_{β≥0} B²<∞. Using U_m≤M s^(m−2) proves the uniform time estimate, with C=2M.

## Comparison with the fully magnetic reference

The companion cubic calculation marks electric edges while holding the entire spatial Wilson weight fixed. On this square put a₁=A₁₁=2 exp(−β)I₁(β)/β. The weighted covariance on the nontrivial characters equals the nonvacuum block of

    G = [A−A|1⟩⟨1|A/a₁]/a₁.

This is exactly the centered Gram matrix: division by a₁ converts the class magnetic weight to a probability and subtraction removes the means. The numerator is positive by the Schur complement and its vacuum row vanishes. Subtracting one positive rank-one operator gives η₂(A)≤||a₁G||≤η₁(A) by the variational principle. The Fourier limit above gives a₁ ~ √(2/π) β^(−3/2). Both limiting eigenvalues are strictly positive, so ||G|| grows on the order of β^(3/2). In this model the full physical purity tends uniformly toward one as time grows while the electric Taylor coefficients grow and their radius shrinks at weak coupling. A singularity in this interpolation does not imply a physical loss of the real-axis estimate.

## Evidence and open question

Run `python3 -B square_spectrum.py` in `ledger/evidence/YM-R79`; the numerical cases use integer/rational interval arithmetic. The check estimates the complete current-coupling trace tail at several finite couplings and tests the covariance directly. At β=λ=128 the complete m=2 endpoint cost lies between 0.001756668 and 0.001756672. The electric-mark Gram has a Rayleigh quotient greater than 3.72411. For the square at m=2 the total degree of reduced numerator and denominator is at most 32. Thus the degree-eight coefficient is at most 4R^(−8) in absolute value, while (1) of the companion note gives at least 2·3.72411². This puts an uncanceled singularity strictly inside |z|<4/5 on that same square. The analogous β=64 check already gives R<1. The finite values do not certify an onset for every larger β. The Hilbert–Schmidt argument treats that limit.

**Not done.** No growing transverse volume and no estimate for connected spatial plaquettes are included in the Gaussian limit. Extending it to a periodic cube would require control of the increasing gauge-invariant spectrum and of flat holonomies. The single open square gives no continuum mass gap.
