# A temporal-gauge comparison for the full SU(2) Wilson transfer

## Result

At fixed Wilson coupling 0<β<3π/56, the full gauge-invariant transfer on every periodic spatial cube of side L≥4 has a common, explicit subleading-to-leading eigenvalue ratio bound 1/θ<1. For the original aspect L=2m the physical periodic defect Hₘ=log(Zₘ²/Z₂ₘ) obeys Hₘ≤2304βm⁴θ^(−⌊(m−1)/2⌋). At β=0.16 this gives Hₘ≤1/45 for all m≥65. At β=0.168 it gives the same for all m≥433. This extends beyond the obstruction to the eighteen-neighbor comparison in the original link variables. It uses an auxiliary transfer in temporal gauge with the same physical subspace. A second obstruction bounds how much the new fourteen-neighbor method can improve at higher coupling.

## Labels

**Conjectured** under the program's standard for new paper arguments, pending external mathematical review. **Reproduced** for the exact rational certificates and the separate 65,536-field finite enumeration in `ledger/evidence/YM-R96`. **Inconclusive** for a continuum trajectory or a positive physical mass independent of the cutoff.

[YM-R96r](YM-R96r-review.md) — accept with changes, 2026-12-09 UTC. [YM-R96r (mq7x)](YM-R96r-claude-review.md) — accept with two evidence findings, 2026-12-08 UTC.

## Evidence

### 1. Moving the gauge projection outside the transfer

Allow separate spatial and temporal couplings βₛ,βₜ>0. Let U denote all 3L³ spatial links on a slice. With probability Haar set M(U)=exp(βₛ∑ₚ τ(Uₚ)) for its spatial plaquettes and let A have kernel

    √M(U) √M(V) ∏ₑ exp(βₜ τ(Uₑ Vₑ⁻¹)).

The omitted Wilson constant multiplies each period-n partition by the same nth power and cancels in all ratios here. Let P average the independent site gauge transformations on a slice. Integration of the temporal links gives the physical transfer AP=PA: the vertical plaquette on x→y pairs U_xy with h_x V_xy h_y⁻¹ in the half trace. Site-gauge invariance of M and simultaneous gauge invariance of this product give commutation. The full space for A is the product-Haar L² space; the physical Hilbert space is its invariant subspace. Hitting P once per periodic trace implements the temporal holonomy constraint. In particular Tr Aⁿ alone would be the wrong physical partition.

A is compact, self-adjoint and positive as an operator. In quaternion coordinates each factor exp(βₜ u·v) is a sum of positive Gram kernels (symmetric tensor powers with positive coefficients). Products and the magnetic multipliers preserve positivity. The compact continuous integral kernel is everywhere strictly positive. The top eigenvalue is positive and simple; the normalized positive eigenfunction is gauge invariant by uniqueness. Equivalently the strict lower bound of the kernel gives a positivity-improving integral operator. Every nonzero eigenfunction is continuous, and the top eigenfunction has a positive minimum at each fixed L. The physical transfer has the same top eigenvalue, and its remaining eigenvalues form a submultiset of those of A. This includes center-electric states visible only through winding operators. Powers n≥2 have finite trace by Hilbert–Schmidt compactness.

### 2. Single-link conditional and its exact spherical estimate

In the periodic space-time model for Tr Aᴹ each variable is a spatial link. Four magnetic staples and its two temporal copies enter its conditional field. Its conditional law is exp(h·u)du/Z(h) on S³ with |h|≤4βₛ+2βₜ. Changing one link in a spatial staple moves the field by at most 2βₛ; changing one of the two temporal neighbors moves it by at most 2βₜ. For L,M≥4 the fourteen neighbors are distinct. The total variation derivative in a unit direction e is half the mean absolute deviation of Y=e·u. Write μ₀=4/(3π). For r=51/50 we have

    sup_{|h|≤r,e} E_h |Y−E_hY| ≤ μ₀.

Here are the details of the increased field radius. Write t=h·e≥0 by reflection, s²=|h|²−t², and μ=E_hY. The Haar density of Y is f₀(y)=2√(1−y²)/π. Its tilted density is proportional to f₀(y)exp(ty)V_s(|y|) with V_s(y)=sinh(s√(1−y²))/(s√(1−y²)). This factor decreases in |y|. The spherical partition series is Z(h)=Σ(|h|²/4)ʲ/[j!(j+1)!]≤exp(|h|²/8). Differentiation shows t exp(−r²/8)/4 ≤ μ ≤ t/4. Indeed (Z'/|h|)/Z is the series-weighted mean of 1/[2(j+2)] and its numerator has constant term 1/4.

Removing the decreasing V_s raises the absolute mean under the cosh(t|Y|) tilt. The Haar moments satisfy E|Y|=μ₀, E|Y|³=2μ₀/5, E|Y|⁵=8μ₀/35, EY²=1/4, EY⁴=1/8, EY⁶=5/64. Expanding numerator minus μ₀ times denominator gives E_h|Y| ≤ μ₀+a t² where

    a = μ₀[3/40+(8/35)(cosh r−1−r²/2)/r²] < 0.036185.

For centered deviation the sign term is important. At t>0 the reciprocal of E_h sign(Y)/μ is the mean of |Y| under the Haar tilt sinh(t|Y|) V_s. Again removing V_s increases this mean. Set d=33/20. The Haar difference E[sinh(t|Y|)(1−d|Y|)] divided by t is at least

    μ₀−d/4 + (r²/6)(2μ₀/5−d/8) − (5d/64)(sinh(r)/r−1−r²/6) > 0.0043947.

The quadratic coefficient is negative. For all higher negative terms use E|Y|^(2j+2)≤EY⁶. This yields E_h sign(Y)≥dμ. On [0,μ] the density is bounded by p=(2/π)exp(r²/4) using ty≤t²/4, Z≥1 and sinh(z)/z≤exp(z²/6). The exact recentering formula now gives

    E_h|Y−μ| = E_h|Y|−μ E_h sign(Y)+2∫₀^μ (μ−y)f_h(y)dy
             ≤ μ₀+[a−(d−p)exp(−r²/4)/16]t² ≤ μ₀.

The subtracted coefficient exceeds 0.039718. The case t=0 follows by continuity. The rational checker uses alternating arctangents for π and explicit geometric remainders for all exponential series. This argument sharpens the sign estimate in YM-R84c. Without any limit on |h| one can use MAD≤1/2: the Hessian eigenvalues of log Z are m'(r), m(r)/r with m=(log Z)'. The series ratio m(r)/r above decreases because its coefficient ratios decrease, so both are at most 1/4.

### 3. Conditional influence, transfer spectrum and time-period comparison

Let kₛ=μ₀βₛ and kₜ=μ₀βₜ when 4βₛ+2βₜ≤51/50. Outside that range the weaker kᵢ=βᵢ/2 is valid. These are site variation bounds integrated on the segment between the two fields. Suppose 12kₛ+2kₜ<1. Choose θ>1 with

    12kₛ + kₜ(θ+θ⁻¹) ≤ 1.                                              (1)

The largest allowed θ is (y+√(y²−4))/2 for y=(1−12kₛ)/kₜ. In the isotropic case 0<β<3π/56 implies the field restriction, and (1) holds for sufficiently small θ−1. There are twelve same-time neighbors and one at each adjacent time. Directly keeping both spatial and temporal link species in the original unfixed Wilson action instead gives the tilted matrix k[[10+w²,2w],[6w,6]], w=η+η⁻¹, with η the tilt per half-step; at η=1 its maximal eigenvalue is 18k. For that matrix the Perron equation at eigenvalue one is w²=(1/k−10)(1/k−6)/(1/k+6). Moving the projection outside the transfer removes the temporal species from the comparison.

On a time strip [0,M] pin arbitrary spatial slices at both ends. The maximal-coupled single-site Gibbs updates for two different boundary pairs have disagreement probabilities bounded, in the comparison limit, by B_j=θ⁻ʲ+θ⁻⁽ᴹ⁻ʲ⁾ at time j. In detail initialize with the two correct conditional Gibbs marginals, and resample a uniformly selected interior link using a maximal coupling of its local densities. Each marginal stays stationary. By telescoping over differing neighbors, the updated site's disagreement probability is at most Σ_u cᵢᵤpᵤ. At the boundaries B≥1; in the interior B≥Σ cᵢᵤ Bᵤ by (1). If N sites are updated, the supremum of (pᵢ−Bᵢ)₊ shrinks per update by at least the factor 1−(1−12kₛ−2kₜ)/N. Sending the number of updates to infinity gives the bound on differences of expectations of any finite observable by summing its single-site oscillations against B. This works also for different distributions on the two boundary slices by averaging the deterministic comparison.

Apply this to Tr Aᴹ conditioned on the time-zero slice (pin its two periodic copies). For a bounded function of all links on the n-th slice the difference between any two conditional means is at most 2(3L³)‖f‖∞ B_n. Thus its correlation with a bounded centered time-zero function decays as θ⁻ⁿ after M→∞. More explicitly take an orthonormal nonleading eigenfunction ψ of A with ratio ρ>0 and f=ψ/ψ₀. It is bounded for this L. Its stationary mean vanishes, and its limiting autocorrelation at distance n is exactly ρⁿ: the transfer trace tends to the top vector matrix element as M→∞, using Tr A²<∞. The conditional comparison gives ρⁿ≤C(L,ψ)θ⁻ⁿ. Taking nth roots gives ρ≤θ⁻¹ independently of L, without a uniform sup norm for the eigenfunctions. The maximum subleading physical ratio obeys the same inequality.

For the *sum* over all states compare Tr Aᵐ with Tr A²ᵐ by restriction to the strip [0,m]. Given the boundaries their common interior law agrees exactly. Center the target spatial plaquette or temporal bond in time, so every tested link is at distance at least D=⌊(m−1)/2⌋ from the nearest pinned slice. The four- and two-link expectations differ across the two period laws by at most 16θ⁻ᴰ and 8θ⁻ᴰ respectively. Scale both couplings by g∈[0,1]; the same θ stays admissible along this path. Differentiate 2 log Tr Aᵐ−log Tr A²ᵐ in g. There are three plaquette orientations and three bonds per site, and at g=0 the defect is zero. Integration gives

    H̄ₘ ≤ 48mL³(2βₛ+βₜ) θ⁻ᴰ.

Write Sₘ=Tr Aᵐ/λ₀ᵐ and Sₘᴾ=Tr(AP)ᵐ/λ₀ᵐ. Positivity gives 1≤S₂ₘ≤Sₘ, hence log Sₘ≤H̄ₘ. Also Sₘᴾ≤Sₘ and S₂ₘᴾ≥1. Therefore the *original Wilson* Hₘᴾ satisfies Hₘᴾ≤2H̄ₘ. This trace comparison avoids asserting equality of the two finite-period partition functions. With L=2m and isotropic coefficients it yields the bound in the result.

| β | Certified θ | Upper bound for the nonleading ratio | Hₘᴾ≤1/45 for all m≥ |
|---:|---:|---:|---:|
| 0.10 | 11.474797 | 0.087148 | 19 |
| 0.13 | 5.956694 | 0.167879 | 27 |
| 0.14 | 4.613190 | 0.216770 | 33 |
| 0.16 | 2.289424 | 0.436792 | 65 |
| 1/6 | 1.445240 | 0.691927 | 167 |
| 0.168 | 1.170986 | 0.853982 | 433 |

Both parities at each stated threshold are checked. Multiplying by (1+2/m)⁴/θ bounds the ratio two periods later.

### 4. Limitation and independent checks

In the axial model the other five unit fields of any one neighbor can sum to zero, by choosing an equilateral triple and a canceling pair. The four spatial staples depend on disjoint sets of external links, and each of the two vertical copies is its own variable. A selected link can flip its staple sign by changing I to −I. The two conditionals are then opposite spherical tilts ±βe, of variation E_{βe}sign(Y). Each of the fourteen suprema admits such an exterior. The increasing function 14 E_{βe}sign(Y) crosses 1 in (0.1685785270,0.1685785271). The exact checker bounds its two Haar moment series and controls their positive tails. Above the crossing even the unweighted worst-case comparison in these variables fails. The same obstruction applies to a positive reweighting of all sites on a torus since the actual influence matrix dominates this constant times the fourteen-regular adjacency matrix.

Run the following from `ledger/evidence/YM-R96` using Python 3.10 or later (`axial_check.py` uses `int.bit_count`). Set `OUT` to an existing writable scratch directory for the executable.

~~~bash
python3 cylinder.py
python3 axial_check.py
c++ -O2 -std=c++17 spherical_check.cpp -o "$OUT/spherical_check"
"$OUT/spherical_check"
~~~

The first checker independently enumerates space-time incidences on two genuine four-tori. The second enumerates all 65,536 link configurations on a 2×1×1×2 Z₂ Wilson torus and compares its normalized partition with both transfer traces. The projected trace agrees exactly; the unprojected trace differs. This tests the distinction between a periodic Wilson partition and the auxiliary axial model. The separate S³ midpoint quadrature accepts a two-sided error of 2×10⁻⁷. Its sampled maximum exceeds the Haar value by about 1.25×10⁻⁷ at zero tilt. The directional inequality follows from Section 2 and was checked independently by the interval certificate in [YM-R96r, part 8](../ledger/evidence/YM-R96r/check.txt). Outputs are in `checks.txt`.

### 5. A sharper single-link influence

The simple top eigenvector of the auxiliary positive kernel is gauge invariant. The proof bounds each nonleading eigenvalue in the full auxiliary space, including any physical center sector. A fundamental single-link harmonic need not itself be a gauge-invariant state. The spectral comparison uses no lower bound for a particular charged eigenvalue of the interacting transfer.

At radius 51/50 the two certified rational constants in section 2 give
$$
 \operatorname{MAD}_e(h)\le \mu_0-c(h\cdot e)^2,\qquad c=3533/10^6 .
$$
A change along the segment $h+sv$, $0\le s\le1$, has $|v|\le2\beta$ and $e=v/|v|$ when $v\ne0$. The integrated square of its component along $e$ is at least $|v|^2/12$, attained for the centered segment. Integrating the total variation derivative gives the improved single-link influence
$$
 k(\beta)\le \beta\mu_0-c\beta^3/3 .
$$
The bound before maximization is $|v|(\mu_0-c|v|^2/12)/2$, increasing over the admissible segment lengths. The equation $14(\beta\mu_0-c\beta^3/3)=1$ has its first positive root in $(0.168312837,0.168312838)$. At smaller positive isotropic couplings the strip proof applies with this improved influence. The table retains its original conservative constants. The explicit legal single-link variation at 0.1685785271 leaves a small interval where this comparison is undecided.

The variance estimate also improves the bound for arbitrary tilt radius. The tangential variance is $m(r)/r=Z'(r)/(rZ(r))$, a decreasing weighted mean of $1/[2(j+2)]$ with weights proportional to $(r^2/4)^j/[j!(j+1)!]$. Its derivative in $r^2/4$ has the sign of the covariance of this decreasing sequence with $j$. The longitudinal variance $m'(r)$ is bounded above by the same quantity. For $r\ge51/50$, the rational upper bound at $51/50$ is $0.239821546$. Cauchy–Schwarz then bounds all directional MADs by 0.4898, and the inner region already obeys the stronger Haar value. These two refinements do not approach the weak-coupling continuum trajectory.

## Not done / not checked

These are fixed bare-coupling estimates. Their uniformity in spatial volume does not give control along logarithmic Wilson tuning. The small interval between the sufficient threshold and the worst-case obstruction has not been settled. The exact low-volume Z₂ comparison checks the gauge-projection identity only. No computational finite-group test certifies the four-dimensional SU(2) continuum theory.
