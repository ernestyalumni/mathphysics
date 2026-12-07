# The periodic SU(2) Wilson transfer with nonzero center flux

## Result

At fixed rectangular four-torus size, every rank-two center twist of the defining SU(2) Wilson action has a finite, strictly positive weak-coupling partition limit after the usual electric normalization. That limit is exactly two divided by three signed scalar lattice determinants. Rank-four twists have a strictly positive minimum shifted action. On the original periodic spatial box each nonzero purely temporal twist ratio is therefore of order β^(−3/2)/log β; all eight physical electric-flux sectors approach equal weight. Each sector's own purity divided by the complete purity tends to eight. In the subsequent large-box limit at the seed aspect L=2m, the ratios between successive temporal twists tend to 0.685090521277… and 0.814714522323…. The purely magnetic twist has a separate, finite ordered-limit cover cost.

## Labels

**Conjectured** for the compact saddle classification, determinant formula, and their consequences until independent mathematical review. **Reproduced** for the exact quaternion counts, small-lattice integer Hessians, independent signed graph determinants and interval-valued products in the evidence. The order of limits keeps the lattice finite while taking β→∞. The ratios used to measure the physical scale in YM-N09 need separate finite-coupling control.

## Evidence

### Zero action with center-valued plaquette sheets

Use the positive link in every direction at every site, including when an extent equals two. On an N₁×N₂×N₃×N₄ periodic lattice write W=∏N_i. A center twist is an alternating matrix B over GF(2) of size four. Put a factor (−1)^{B_ij} on the stack of ij plaquettes whose i,j coordinates are simultaneously at their selected seam positions. Moving these stacks by link signs preserves the integral. The positively shifted Wilson action is S_B=Σ_p(1−s_p tr₂(U_p)/2). Normalize the compact partition by

    Z_B = J_β^(−3W) ∫ exp(−β S_B) ∏_e dU_e,
    J_β = ∫ exp[−β(1−tr₂(U)/2)] dU.

There are three temporal plaquettes per spacetime vertex. For B with temporal components this normalization uses the center-translated electric density at the twisted plaquettes. It is the same scalar for every B and cancels in temporal cover costs.

At zero action choose a spanning tree inside the box before its seams are identified. On the nonwrapping rectangle every plaquette is then flat and simple connectivity makes every nonwrapping chord trivial. Across any seam, the plaquettes containing no second seam identify all its link values by transport within the cut-open box, which is trivial in this gauge. Thus a based flat configuration is determined by four W_i with

    W_i W_j = (−1)^{B_ij} W_j W_i.

Conversely, repeating a chosen W_i on each link crossing its own seam produces exactly the specified plaquette signs. Only simultaneous conjugation remains.

If B is nonzero, choose a pair a,b of anticommuting generators. Their unit-quaternion imaginary axes are perpendicular and both real parts vanish. Indeed their products have opposite imaginary vectors only if those real parts vanish, since parallel quaternions commute. A spatial rotation takes the ordered pair to fixed quaternion units i,j. Every remaining generator has specified signs under conjugation by i and j. The four simultaneous eigenspaces in the real quaternion algebra are the lines through 1,i,j,ij, respectively. Each remaining W therefore has exactly two possible signs. The induced pairing on the index set is the pullback of the nondegenerate alternating form on two bits. It agrees with B precisely when rank B=2: the a,b pivot block fixes the other pairings by its Schur complement. For rank two the four sign choices of the remaining two generators are inequivalent once the first pair is fixed. The centralizer is {±1}. For rank four the compact action has no zero. Its positive minimum implies exponential suppression up to the polynomial electric normalization, at each fixed volume.

Exactly 35 of the six-bit twists on T⁴ have rank two and 28 have rank four. The explicit quaternion check counts 96 compatible based Q₈ tuples for each rank-two form. The 24 oriented signed quaternion frames give four orbits per such form. The compact argument identifies every flat SU(2) assignment; this finite enumeration checks its combinatorics.

### Normalization and the transverse Hessian

Use the unit three-sphere metric on SU(2) and volume 2π². In local left exponential coordinates exp(iX·σ)U, normalized Haar has Lebesgue density (2π²)⁻¹ at X=0 and J_β∼(2π²)⁻¹(2π/β)^{3/2}. Let d₀ be the infinitesimal vertex-gauge action and d₁ the first variation of the plaquette in Lie algebra coordinates after removal of its central sign. The quadratic part of S_B on link variations is |d₁X|²/2. They are the cellular gradient and curl for the adjoint local system of the flat background. The signs drop under conjugation, so d₁d₀=0.

The adjoint local system has three real line summands. Their sign vectors are the three nonzero b in the two-dimensional binary row space of B. To see this, write the generators as signed i^{p_i}j^{q_i} with binary exponent rows p,q. Conjugation on the three imaginary quaternion axes has sign vectors q,p,p+q. Each line has at least one antiperiodic direction. Fourier decomposition uses the scalar symbol

    μ(k,b) = 4 Σ_{i=1}^4 sin²[π(k_i+b_i/2)/N_i],    0≤k_i<N_i.

All these numbers are positive. In each momentum component the gradient multiplies by its difference vector and the curl is exterior multiplication by the same vector up to consistent unitary phases. Thus d₀ is injective, and the only zero directions of d₁ are vertex gauges. The scalar Laplacian has eigenvalue μ, and d₁* d₁ has eigenvalue μ with multiplicity three on the transverse link components. The determinant computed using complex Fourier modes is also the determinant on the real local system because it is the determinant of the complexification of the same real matrix.

The four compact gauge orbits are the entire minimum set. Each has positive normal Hessian and is compact. The complement of any open neighborhood of the four orbits has action bounded away from zero. The finite-dimensional Gaussian normal integral on an orbit is therefore (2π/β)^{3(4W−W)/2} times the inverse square root of the transverse determinant. The product metric volume of the orbit is (2π²)^W sqrt(det d₀* d₀)/2, obtained by applying the orbit map to vertex gauges. Its stabilizer has two elements, and the singular values are constant along the orbit by invariance. Multiplying this by the link Haar factor (2π²)^(−4W) and J_β^(−3W) cancels every power of 2π, β, and the group volume. Each orbit contributes one half times the square-root ratio of determinants. All four orbits have the same adjoint character signs. For D_b=∏_k μ(k,b) the result is

    lim_{β→∞} Z_B = 2 / ∏_{0≠b ∈ row(B)} D_b.                 (1)

The scalar signed Laplacian is an integer matrix, so this normalized limit is a positive rational at fixed lattice size. Numerical evidence includes absolute rational limits for the three purely temporal twists at extents (3,3,3,2).

There is also a direct compact normalization check in two dimensions. One doubly periodic cell with one center-twisted plaquette has shifted integral e^(−β)[I₀(β)−e^(−β)]/β. To derive it use ∫χ_d([g,h])dg dh=1/d for the d-dimensional character and expand exp(−β tr₂([g,h])/2) using the alternating Wilson character coefficients. Dividing by J_β=2 e^(−β)I₁(β)/β yields the limit 1/2. There is one projective orbit in two dimensions with stabilizer order two, and the scalar and transverse determinants cancel. Treating the basepoint center as a normalized discrete sum without its orbit-volume factor would miss this check.

### The original electric-flux sectors

For zero spatial magnetic twist and nonzero temporal twist vector q∈GF(2)³, the binary matrix has row space spanned by the time sign t and q extended by a zero time bit. Let Z₀ be the electric-normalized untwisted physical partition and let r_q=Z_B/Z₀, with r_0=1. Combining (1) with YM-R81 at fixed box gives

    r_q = [2/(D_t D_q D_{q+t}) + o(1)]/Z₀
        ≍_box β^(−3/2)/log β.

For the original untwisted spatial transfer, moving the temporal stack to the final time bond gives the trace of the corresponding commuting spatial center flip times T^m. The eight spectral projector weights are w_e(m)=⅛Σ_q (−1)^{q·e}r_q. They are all 1/8+O_box(β^(−3/2)/log β). Parseval yields Σ_e w_e²=1/8+Θ_box(β⁻³/(log β)²). This violates the finite-volume necessary condition Σ_e w_e²≥exp(−1/45) at sufficiently large β on every fixed box. The known full purity goes to zero faster than its sector-only upper bound. If P_m=Tr T^{2m}/(Tr T^m)², the within-sector purity obeys P_{e,m}=P_m w_e(2m)/w_e(m)². Hence P_{e,m}/P_m→8, even in the neutral electric sector. All statements are at fixed sides and time period here.

### Relative amplitudes on growing periodic seed boxes

For two spatial twists q and q′, (1) fixes the ratio of their limits relative to the same untwisted denominator. The periodic and antiperiodic time momenta together are precisely the periodic momenta on a circle of doubled length. Thus D_q D_{q+t} is the scalar determinant with the same spatial sign q and periodic doubled time. At the seed aspect L=2m that doubled box has four equal extents L.

Let r_s denote a temporal twist in s of the three spatial directions. To pass from s to s+1, change the sign of one more direction in this scalar determinant. The other three directions have s twisted components, including the effects of keeping the doubled time periodic. On a circle of length L the factor for a transverse squared momentum μ is 2[cosh(Lω)−(−1)^b] at sign b, where cosh ω=1+μ/2. This is the elementary factorization of the degree-L scalar difference polynomial, including a circle with two distinct positive links. The twist ratio becomes

    R_s(L) = lim_{β→∞} r_{s+1}/r_s
           = ∏_{k on the transverse three-torus} tanh²(Lω_k/2),   s=1,2.

In particular 0<R_s<1. Further, R₁<R₂ at every L. To see the strict inequality, use the heat-integral formula for a logarithmic determinant difference of two positive definite matrices. Inserting one more antiperiodic circle gives an integrand equal to the strictly positive difference of periodic and antiperiodic circle heat traces times the heat traces of the other circles, divided by time. A circle heat trace is strictly positive with either sign. Its periodic minus antiperiodic difference is strictly positive for positive heat time, as follows by expanding the nearest-neighbor heat kernel into walks and retaining the odd spatial windings. Replacing another circle by an antiperiodic one therefore reduces this determinant increment strictly. Both configurations already have at least one antiperiodic direction, ensuring convergence at large heat time.

With b_s having s entries one in the three remaining directions, taking L→∞ through the seed aspect gives

    R_s(∞) = ∏_{j∈ℤ³} tanh²(π |j+b_s/2|).

For centered lattice momenta sin(π|j_i+b_i/2|/L)≥2|j_i+b_i/2|/L. The dispersion satisfies ω=2 asinh sqrt(Σ sin²)≥sqrt(Σ sin²), so Lω≥2|j+b/2|. This supplies an absolutely summable majorant for the logarithms, and each finite label converges. The infinite-box products have their own truncation bound.

| L | R₁ = r₂/r₁ | R₂ = r₃/r₂ | r₃/r₁ |
|---:|---:|---:|---:|
| 4 | 0.5730943388 | 0.6929695749 | 0.3971369403 |
| 8 | 0.6636348996 | 0.7918092028 | 0.5254722208 |
| 16 | 0.6801026125 | 0.8094123874 | 0.5504834793 |
| 32 | 0.6838619857 | 0.8134093343 | 0.5562597226 |
| 64 | 0.6847844911 | 0.8143894364 | 0.5576812558 |
| ∞ | 0.6850905213 | 0.8147145223 | 0.5581531968 |

### A purely magnetic twist

If only B_xy=1, all three adjoint colors have a spatial twist and periodic time. The sign vectors on space are x,y,x+y. Temporal factorization of (1) gives the cover cost of this particular magnetic sector,

    lim_{β→∞} H_m(B_xy) = log 2 + 2Σ_{b,k in space} log[(1+e^(−mω_{k,b}))/(1−e^(−mω_{k,b}))].

The log 2 survives the two-period combination. The finite determinant prefactor counts four spacetime gauge orbits, including the two possible remaining temporal-center holonomies. Extracting the per-time oscillator vacuum from the determinants then gives two copies of the thermal oscillator partition. At L=2m→∞ after the fixed-volume limit, the right side lies strictly between 10.30113815 and 10.30113825. This is the sector with a magnetic background, as distinct from the electric weights of the original periodic transfer above.

### Checking the formulas

The exact primary controls enumerate Q₈ tuples, their conjugacy classes among oriented quaternion frames, and all 64 center flux patterns. Integer arithmetic checks d₁d₀=0 and det(d₁* d₁+d₀d₀*)=(det d₀* d₀)^d on 2D and 4D cell complexes with extent two, for every nonzero line sign. A separate direct determinant of each of the three 256-site signed scalar graphs at L=4 agrees with the two quoted ratio enclosures. The computations retain the distinct periodic links at extent two.

The ratio enclosures use integer outward arithmetic on a 10⁻⁴¹ grid. For q=exp(−Lω) or exp(−mω), the positive series 2 log[(1+q)/(1−q)]=4Σ_{j≥0}q^{2j+1}/(2j+1) gives a geometric remainder. For the infinite products omit integer momenta with max_i|j_i|>8. For a shell of radius a there are 24a²+2 labels. Its q is bounded above by 24·500^(−a) for the relative electric twists and by 5·23^(−a) for the magnetic cost; these follow from the limiting dispersions and π. The logarithmic tail is bounded by five times the sum of these q bounds. The code checks the transcendental inequalities and outputs the exact outward-rounded endpoints including that tail.

From `ledger/evidence/YM-R83c/` run

    python3 projective_checks.py
    python3 center_response.py
    python3 ratio_crosscheck.py

## Not done / not checked

The minimum of the action in a rank-four sector is positive but its value was not calculated. The rank-two Laplace expansion is at fixed volume and has no uniform error bound in β and volume. In particular the growing-box numbers are limits of relative twist amplitudes after the fixed-box weak-coupling limit. They do not estimate the absolute twist on the physical running trajectory or give a mass gap. The leading multiplicative constant of the untwisted physical partition remains undetermined here.
