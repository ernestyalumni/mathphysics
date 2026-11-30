# The initial response of the short-side cost to transverse Wilson couplings

**Conjectured finite-volume result, with a paper derivation pending independent review. Reproduced combinatorial and integration controls.** Start with independent two-dimensional SU(2) Wilson sheets and switch on every omitted orientation with the same small nonnegative coupling λ. At fixed β>0 and even n≥18 the first change in the short-side cost is positive. In particular a comparison principle asserting that restoring transverse plaquettes can only lower this cost fails along this path. The expansion controls a neighborhood of λ=0 at each fixed box. It supplies no estimate at the isotropic point λ=β.

Use normalized Haar measure and the shifted Wilson weight exp(βa(U)), with a(U)=Re tr(U)/2. All additive action constants cancel in the doubled-time ratio. The short box has spatial sides 2n and time period n. The active plaquettes span time and one spatial direction; directions 2 and 3 are transverse. Write A=2n² for a sheet's plaquette count, w_A for its mean of a(U_p), and N=2 A (2n)² for the number of unit tubes based on an active plaquette and pointing into one *positive* transverse direction. Then the ordinary Taylor coefficient, with the factorial already absorbed, is

    κ(λ) − κ(0) = (N/32)(w_A²−w_{2A}²) λ⁴ + O_{n,β}(λ⁵).

### Why a sheet-dependent term first occurs on a tube

Fix the active links. Integrate the other links at λ=0, when their measure is independent Haar. The coefficients of the conditional log integral of exp(λΣ_f a_f) are sums of joint cumulants of the inactive faces f, allowing repetitions. If the chosen faces split into two sets with disjoint spectator links, their conditional variables are independent. Their joint cumulant vanishes. This connectivity statement uses the conditional measure; the original sheet link variables need not be independent.

A surviving conditional cumulant is gauge invariant as a function of its active links: change variables at each affected site in the spectator Haar integral. If its distinct active edges form a forest on each sheet, choose independent vertex gauges to set all its active edges to the identity. Repeated occurrences of an edge do not add an edge to this graph. Thus such a coefficient is a constant in the sheet variables. Constants from connected local shapes have equal densities in the short and doubled lattices. A union of at most four edge-sharing unit faces fits within graph distance eight of a chosen vertex. Periods greater than sixteen make the needed local shapes and their translation counts independent of wrapping.

A sheet cycle of distinct edges needs at least four edges. Each inactive face has at most one active edge on a specified sheet. With only four faces available there must be four distinct mixed-orientation faces above the four edges of an elementary square on that sheet. Each carries its pair of transverse connectors. Faces can share a connector only at neighboring square edges and only if they go into the same neighboring sheet. Connectivity forces a common neighboring sheet on all four faces. Each unordered unit tube can therefore be counted once by choosing its base plaquette and a positive transverse direction. Through fourth order there are no other sheet-dependent connected shapes. An independent enumeration found 5, 35, 355 and 4,400 translation classes at degrees one through four, with the two orientational tube classes the only classes whose active-edge graph contains a cycle. [Enumerator](../ledger/evidence/YM-R17/check_clusters.py) · [Counts](../ledger/evidence/YM-R17/cluster-counts.tsv).

### Cylinder normalization

Orient the four square edges cyclically, with sheet edge variables U_j and V_j, and write g_j for the four independent connectors. The face variables can be evaluated as a(U_j g_{j+1} V_j⁻¹ g_j⁻¹); reversing the oriented loop preserves the SU(2) half trace. Every nonempty proper subset leaves an unpaired connector with zero fundamental Haar mean. Hence the joint cumulant of the four distinct faces equals their product expectation. Schur orthogonality gives

    ∫ ∏_{j=1}⁴ a(U_j g_{j+1} V_j⁻¹ g_j⁻¹) dg
      = a(U_1 U_2 U_3 U_4) a(V_1 V_2 V_3 V_4)/64.

For an explicit count, the four normalized traces give 2⁻⁴, and the four single-connector contractions each give 1/2 and two Kronecker deltas. Two unnormalized boundary traces remain, giving a factor of four when rewritten as half traces. The four distinct choices occur in all 4! orders and cancel the Taylor factorial. Haar averaging on Q₈, where the same fundamental representation is irreducible, reproduces all fourteen zero subproducts and the four-face normalization on 66 choices of boundary links. [Exact test](../ledger/evidence/YM-R17/check_tube.py) · [Output](../ledger/evidence/YM-R17/tube-controls.txt).

The conditional log integral through degree three is constant. At degree four it is a constant plus the sum of the displayed contractions. Integrating the exponential of this conditional log over the independent sheets, then taking the log, replaces the fourth-order sheet-dependent term by its sheet expectation. Sheet covariances of that term cannot appear at fourth order. The short-box coefficient from the tubes is N w_A²/64 and the doubled-box coefficient is 2N w_{2A}²/64. All remaining local constants cancel in 2log Z_short−log Z_double, giving the formula. Analyticity near zero follows at fixed box from bounded face variables and a strictly positive partition function at zero.

### Sign from the two-dimensional character sum

Write b_d=2I_d(β)/β and a_d=b_d/b₁. The exact torus partition is Σ_d b_dᴬ. Its logarithmic derivative divided by A is w_A. Under probability weights p_d proportional to a_dᴬ this is the mean of h_d=∂_β log b_d. The logarithmic derivative of b₁ is r₁>0, where r_k=I_{k+1}/I_k. Moreover h_{d+1}−h_d=∂_β log r_d>0, since r'_d is the strictly positive variance in the integral representation in R16. Each r_d is below one, so a_d is strictly decreasing. Derivatives can pass through the series locally at β>0: the positive Bessel series gives I_d(β)≤(β/2)^d exp(β²/4)/d!, and h_d=r_d+(d−1)/β. These provide an absolutely summable uniform envelope on compact positive coupling intervals.

The doubled area tilts p_d by a_dᴬ. For independent labels i,j, the product (h_i−h_j)(a_iᴬ−a_jᴬ) is strictly negative whenever i≠j. Its expectation is twice the covariance. Hence 0<w_{2A}<w_A. This proves the strict sign at every fixed β>0. The result concerns the normalized cost. Ordering the two absolute partition functions alone does not imply an ordering of their doubled-time ratios. [Single-sheet estimates](YM-R16-sheet-seed.md).

**Reproduced finite coefficients.** At n=18,24,32,64 with β=n²/3, directed enclosures give fourth-order coefficients approximately 0.00159001, 0.00162273, 0.00164138 and 0.00165953, respectively. These are derivatives at the decoupled-sheet action expressed as coefficients of λ⁴. The calculation does not control the radius of the expansion uniformly in n, prove global monotonicity, or establish any isotropic seed. [Enclosures](../ledger/evidence/YM-R17/response-controls.tsv) · [Calculation](../ledger/evidence/YM-R17/certify_response.py).

**Kernel-checked finite sign.** `YMFormal.strict_opposite_covariance` proves the strict covariance inequality for finite normalized positive weights with one strictly oppositely ordered pair. For the countable character sum used above the absolute convergence and the persistent contribution of the pair d=1,2 justify the same sign on paper. This kernel check does not formalize the Wilson cluster expansion.

**Size of the initial response along logarithmic running.** Since a plaquette half trace is at most one, w_A+w_{2A}≤2. Also w_{2A}≥h₁ and h_{j+1}−h₁≤1+j/β because 0<r_k<1. With q=exp[−A asinh(3/(2β))] and p_{j+1}≤qʲ, the coefficient is at most

    (N/16) [q/(1−q) + q/(β(1−q)²)].

If β grows proportionally to log n this tends to zero faster than every inverse power of n. The positive quartic response alone gives no obstruction to a small cost at that scaling. Higher Taylor orders and the continuation to isotropy still require estimates.

**Scope of independent checks.** On self-contained problems Neon reproduced the conditional-to-unconditional coefficient and the absence of an order-four covariance; Kimi supplied the localized cylinder identity. An objection that a repeated mixed face can cover four distinct edges in four choices fails by counting the distinct edges on the base sheet. A purely transverse face covers none. The enumeration and the analytic classification are available for independent review of the homogeneous expansion. A full second proof has not been received.
