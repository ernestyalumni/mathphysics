# A positive-period SU(2) seed on growing periodic cubes at fixed coupling

## Result

Use the full isotropic four-dimensional SU(2) Wilson transfer on the spatial torus of side L=2m with target time period m≥4. Write H_m=log(Z_m²/Z_{2m}) and u_m=Σ_{j≥1}(λ_j/λ₀)^m. For 0<β<π/24 and η>1 such that

    [4β/(3π)] [12+η²+η⁻²+2(η+η⁻¹)] ≤ 1,                            (1)

the following bound holds for all such cubes:

    0 ≤ log(1+u_m) ≤ H_m ≤ 1536 β m⁴ η^(−m+3).                      (2)

Such an η exists for every β<π/24. The full seed H_m≤1/45 follows at every sufficiently large m for each fixed β. In particular β=1/10 works for all m≥40, with u_m<0.00287. At β=13/100 all m≥256 satisfy u_m<0.00183. The YM-R84 test using only periods strictly shorter than m also passes for all m≥128 and m≥768, respectively. Under (1), for every spatial side L≥3, periods 4≤a≤a′ and 0≤v≤β, the plaquette expectations obey

    |e_a(v)−e_{a′}(v)| ≤ 16 η^(−a+3).                               (4)

The same bound holds for the central plaquette with any pair of exterior configurations in the common strip.

YM-R67, “The periodic purity defect as a sum over clusters that do not lift to the doubled torus,” (off-master comparison, `mathphysics@3dd1e61:docs/plans/yang-mills-mass-gap/notes/YM-R67-periodic-cover.md:7,42–51`), previously gave uniformity on these growing boxes by an absolutely convergent wrapping-cluster series, including decay for a centered Wilson price at β<0.00478. That proof detects clusters with at least 4m plaquettes. Here the local Gibbs conditional and a comparison of different periods extend the certified coupling range. The estimate does not count individual wrapping surfaces.

## Labels

**Conjectured** under the program convention for the paper derivations and physical consequences. **Verified** for the explicitly bounded numerical constants.

[YM-R84cr](YM-R84cr-review.md) — accept with changes, 2026-12-09 UTC.

## Evidence

### Single-link influence

Use probability Haar, τ=tr/2 and the action Σ_p(1−τ_p). Identify a link U with its unit quaternion q∈S³. With every other link fixed its density is proportional to exp(h·q), where h is β times the sum of six unit staple vectors. A change to one neighboring link in one of these staples changes h by at most 2β. There are 18 such neighbors. Each occupies one incidence for spatial sides at least three and the periods considered here. For a unit vector e put Y=e·q. The derivative of this density in direction e has total variation norm (using half of L¹) equal to E_h|Y−E_hY|/2. We use

    E_h|Y−E_hY| ≤ μ₀=4/(3π)     for |h|≤4/5.                       (3)

Consequently each one-link total variation influence is at most k(v)=4v/(3π) at coupling v≤β, since 6β<4/5. Telescoping changes of several neighbors adds their bounds. The unweighted row sum is at most 18k(v)<1.

#### Proof of (3)

Let r=4/5, t=h·e≥0 by reflection, s²=|h|²−t², and μ=E_hY. Under Haar the density of Y is f₀(y)=(2/π)√(1−y²). The conditional sphere at y gives

    f_h(y)=f₀(y) exp(ty) V_s(|y|)/Z,   V_s(y)=sinh(s√(1−y²))/(s√(1−y²)).

Take the continuous value one at zero. The factor V_s decreases on [0,1]. By rotation Z depends on |h| alone. Its Haar series is Σ_{j≥0}(|h|²/4)^j/[j!(j+1)!]≤exp(|h|²/8). Differentiating it gives, for t>0, e^(−r²/8)/4≤μ/t≤1/4: the constant term of (dZ/d|h|)/|h| is 1/4, and its ratio to Z is a positive weighted average of 1/[2(j+2)]. When t=0 one has μ=0 by symmetry.

First bound the raw absolute mean. In the law of |Y| the decreasing V_s can only reduce its mean relative to the tilt by cosh(t|Y|) alone, by the sign of the covariance. Haar has E|Y|=μ₀, E|Y|³=2μ₀/5, E|Y|⁵=8μ₀/35 and EY²=1/4. Expand cosh and subtract μ₀ times its denominator. For powers 2j≥4 the coefficient E|Y|^(2j+1)−μ₀ EY^(2j) is at most 8μ₀/35. The denominator is at least one and the numerator is nonnegative by covariance. Thus

    E_h|Y| ≤ μ₀+a t²,
    a=μ₀[3/40+(8/35)(cosh r−1−r²/2)/r²] < 0.035.

Next the ratio E_h sign(Y)/μ for t>0 is the reciprocal of the mean of |Y| under Haar absolute measure weighted by sinh(t|Y|)V_s. Discarding the decreasing V_s increases that mean. Using ty≤sinh(ty)≤ty·sinh(r)/r for 0≤y≤1 and EY²=1/4 gives E_h sign(Y)/μ ≥ d=4μ₀r/sinh(r). On 0≤y≤μ, f_h(y)≤p=(2/π)exp(r²/4), since ty≤t²/4, Z≥1 and sinh(z)/z≤exp(z²/6) by its power series. The exact correction for recentering is

    E_h|Y−μ| = E_h|Y|−μ E_h sign(Y)+2∫₀^μ (μ−y)f_h(y)dy
              ≤ E_h|Y|−(d−p)μ².

The coefficient (d−p)exp(−r²/4)/16 exceeds 0.041, larger than a. This proves (3), including t=0 by continuity. The checker proves both decimal inequalities by rational series enclosures. A simpler bound E_h|Y−E_hY|≤1/2 follows from the directional susceptibility and would give the smaller interval β<1/9.

### Comparing two time circles

Compare periods a≤a′ at the same transverse size and coupling, with a≥4. Center the time coordinate on a given plaquette. An oriented link has its half-integer or integer temporal midpoint t. Take inside links with |t|<T=a/2−1. Every neighboring midpoint is displaced by at most one, so the inside links and all the local data needed for their conditional Hamiltonian embed in both time circles. Given any two exterior configurations, couple the inside Gibbs measures. Let p_e be the resulting probability of disagreement at link e and put p_e≤1 outside. There exists a coupling satisfying

    p_e ≤ k(v) Σ_{f neighbor of e} p_f                                 (inside e).

For completeness, run the random single-link heat bath on the two interiors with a simultaneous maximal coupling at each update. Its marginal stationary laws are the finite-volume Gibbs laws. Strictly positive continuous conditionals give a uniform minorization for a full sweep in each marginal. The coupled update is Feller: use the common density minimum and, for the residual part, independent draws from the two normalized differences. At zero residual mass its contribution to a bounded continuous test goes to zero. Compactness gives a stationary joint coupling by time averaging. In stationarity the equation for the disagreement at e cancels all updates except the update of e, which gives the stated bound. This argument permits arbitrary exterior gauge links without gauge fixing.

For a temporal link the neighbor sum of η^(2t_f)/η^(2t_e) is 6+6(η+η⁻¹). For a spatial link it is 12+η²+η⁻²+2(η+η⁻¹). The latter exceeds the former by (η+η⁻¹−2)². The counts hold for either sign of the exponent. Thus W(t)=η^(−2T)(η^(2t)+η^(−2t)) obeys kΣW(t_f)≤W(t_e) inside, and W≥1 outside. Subtracting W and taking the largest positive interior excess would give p_e−W(t_e)≤18k max(p_f−W(t_f)), contrary to 18k<1. Hence p_e≤W(t_e).

Every link of the plaquette has midpoint within 1/2 of its center. Its disagreement probability is at most 2η^(−a+3). The shifted plaquette action is in [0,2] and uses four links. Its two expectations differ by at most 16η^(−a+3), uniformly in both exteriors. Averaging the exteriors and then averaging over plaquettes yields the same bound on |e_a(v)−e_{a′}(v)|, where e_t is mean shifted action per plaquette.

### Full trace and shorter-time bounds

There are P=6L³ plaquettes per time slice. In probability Haar normalization all shifted integrals start at one at v=0. Per-slice transfer scalars cancel. Integrating the exact derivative

    H_m = 2mP ∫₀^β [e_{2m}(v)−e_m(v)] dv

gives (2). For the normalized thermal eigenvalues at period m, their squared sum is at most their largest probability, 1/(1+u_m). This gives log(1+u_m)≤H_m. Integrating the temporal links imposes Gauss’s law. The trace includes all electric center-flux sectors of the periodic gauge-invariant Hilbert space and uses no external static charges. Euclidean permutation symmetry gives the same statement for each short-axis orientation.

For β=1/10 take η=2. For β=13/100 take η=8/7. Condition (1) holds with upper bounds 0.90234 and 0.99957, respectively. At the stated thresholds in (2), H_m≤0.002862 and H_m≤0.001826, respectively. The majorant decreases thereafter since (1+1/m)^4<η. The stated u_m bounds follow from exp(h)−1≤h/(1−h) for 0≤h<1.

For a test involving exclusively shorter periods put b=⌊m/8⌋ and n=4b. The unshifted R84 witness uses s₁=Z_{3b}/Z_{4b}^(3/4). Equation (2) of mathphysics@99a6ee4:docs/plans/yang-mills-mass-gap/notes/YM-R84-shorter-period-seed.md:29–39 and the same local comparison give

    log s₁ ≤ 16β(3b)P η^(−3b+3)
            ≤ 2304 β b [8(b+1)]³ η^(−3b+3).

At the two indicated shorter-period thresholds this is <0.00027 and <0.00040 respectively. The last majorant decreases for all larger b. Both numbers are below 1/50≤log(50/49), so F(0,49/50)>0 and u_m<0.0071 by the shorter-time test. The R84b estimate at positive β on a single 10³ cube and the present bound at all sufficiently large cubes use independent comparisons.

### Exact obstruction on logarithmic tuning

For any one of the 18 neighbors of a fixed link choose the other five staple vectors to sum to zero. This is possible since the six three-link staples at the fixed link use disjoint external links: three unit vectors can form an equilateral triangle and two can cancel. Set the two remaining factors of the chosen staple to the identity and switch its neighbor from I to −I. The two conditionals then have densities exp(±βY)/Z(β). Their total variation is E₀ sinh(β|Y|)/Z(β), equivalently E_{βe} sign(Y). It increases in β by the positive covariance of sign(Y) and Y. At β=2/15 each influence is at least β μ₀ exp(−β²/8), so the sum of the exact worst-case influences exceeds 1.0159. Each supremum may use its own exterior, as in the definition of the influence matrix. The construction applies to every row, and continuity gives the same limiting lower bound over neighborhoods of the chosen exteriors. This excludes every positive diagonal weighting on the full finite link graph. Indeed the entrywise influence matrix C dominates c times its adjacency matrix, where c≥(2/15)μ₀ exp(−1/450) for β≥2/15. For any positive weights w take a link e minimizing w. Its weighted row sum (Cw)_e/w_e is at least 18c>1. Equivalently the spectral radius of C is at least 18c by positivity. This argument concerns worst-case single-link influences.

In particular the genuine single-link worst-case comparison fails along any eventually unbounded β, including logarithmic tuning. The lower example has adversarial exterior links. It gives no lower bound on H_m at those couplings. Extending the estimate would require a different comparison, for example control averaged over actual boundaries or contraction after grouping links. The fixed β here does not follow the required continuum trajectory.

### Reproduction

From the plan directory run `python3 -B ledger/evidence/YM-R84c/time_comparison.py`. The output is in `ledger/evidence/YM-R84c/time-comparison.txt`. Only rational arithmetic and elementary series tails enter its inequalities.

## Not done / not checked

The checker enforces the field-radius assumption of (3) and the domain of the rational upper bound on exp(h)−1. The link coupling and the pressure comparison have not been formalized. No cutoff-uniform positive-period estimate has been obtained at intermediate or logarithmically increasing coupling on growing original-aspect cubes.
