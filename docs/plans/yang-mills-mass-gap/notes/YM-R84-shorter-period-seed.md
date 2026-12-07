# Four shorter Wilson periods as a test for the first full physical seed

## Result

Fix one periodic spatial lattice and its native isotropic coupling. Let T be its positive physical transfer on all gauge-invariant states, with eigenvalues λ₀≥λ₁≥…≥0 counted with multiplicity and Z_t=Tr T^t. Assume the four traces below are finite and nonzero. Write

    u_m = Σ_{j≥1} (λ_j/λ₀)^m,     H_m = log(Z_m²/Z_{2m}).

The following test bounds u_m using only shorter periods on the same spatial lattice. It includes neutral excitations and all flux sectors. It needs neither the absolute vacuum energy nor a gap input. YM-R81 fixes the weak-coupling asymptotic at fixed box and period. YM-R82 and YM-R82a study propagation of an existing seed by spatial gluing. Here the question is the first full periodic seed along a sequence with growing lattice extents.

### An affine test using four periods

Choose integers b≥1 and 3b<n≤m. The four periods are n−3b, n−2b, n−b and n. Put d=n/b, s₀=1, and

    s_k = Z_{n−kb}/Z_n^{1−kb/n}       (k=1,2,3).
    F(c,κ) = 1 − (2c+κ)s₁ + (c²+2κc)s₂ − κc² s₃.

For any 0<κ<1 and c≥0, a strictly positive F implies

    u_m ≤ (κ^(−d)−1)^(m/n),       H_m ≤ 2 log(1+u_m).             (1)

Indeed, define y_j=λ_j^b/Z_n^{b/n}. Then Σ y_j^d=1, and s_k=Σ y_j^{d−k}. The polynomial identity

    F = Σ_j y_j^{d−3}(y_j−κ)(y_j−c)²

forces y₀>κ. The vacuum-normalized excited trace at time n equals y₀^(−d)−1. For the nonnegative numbers a_j=(λ_j/λ₀)^n, one has Σ_{j≥1}a_j^{m/n}≤(Σ_{j≥1}a_j)^{m/n}. Finally H_m=2log(1+u_m)−log(1+u_{2m}). These steps also work in infinite rank. Every s_k is invariant under a common positive rescaling of T.

One choice is b=⌊m/8⌋, n=4b for m≥8 and κ=49/50. A positive F gives u_m≤((50/49)^4−1)^2<0.0071, hence H_m<1/45. The four periods are b,2b,3b,4b. The thresholds and directional interpretation are those of mathphysics@63b204f:docs/plans/yang-mills-mass-gap/notes/YM-R21-wider-short-side-seed.md:3–13. Other period spacings can place the observations closer to m. For any fixed spacing, testing F for one preselected c suffices. If c is selected from the data, enclosing the resulting witness at a fixed rational c still gives a deterministic test. With common absolute error ε in the s_k, the worst error in F is at most ε[(2c+κ)+(c²+2κc)+κc²].

### What can be compared across tuned volumes

On the periodic L³ cube write P=6L³, the number of four-dimensional plaquettes per time slice. Let e_t(v) be the expectation at coupling v of the shifted action Σ_p(1−τ_p) divided by tP. Choose the same a priori spacings at each physical row, allowing the integer periods to depend on the row. For fixed geometry and spacings,

    log s_k(β) = (n−kb)P ∫₀^β [e_n(v)−e_{n−kb}(v)] dv.            (2)

Use probability Haar measure and the shifted Wilson integral, which equals one at zero coupling. Its derivative in v is minus the expected action times the integral. Transfer normalization factors per time slice cancel. Thus (2) applies to the same traces as (1). Each integrand compares ordinary plaquette expectations without operator matching or analytic continuation.

For two actual rows i,j with their own β_i,β_j, define
g_{k,i}(t)=β_i(n_i−kb_i)P_i[e_{n_i}(tβ_i)−e_{n_i−kb_i}(tβ_i)] for 0≤t≤1. Write η_k=∫₀¹|g_{k,i}−g_{k,j}|dt. Then |log s_{k,i}−log s_{k,j}|≤η_k, giving |s_{k,i}−s_{k,j}|≤s_{k,i}(exp(η_k)−1). For a lower margin at row j one may use the sharper signed bound

    F_j ≥ 1 − (2c+κ)s_{1,i}exp(η₁) + (c²+2κc)s_{2,i}exp(−η₂)
            − κc²s_{3,i}exp(η₃).                                    (3)

One can use a direct envelope on each integrated difference in place of η_k. If (3) is positive uniformly from a reference row to every sufficiently fine cutoff at the chosen physical seed size, and the period exponents in (1) meet the threshold there, the full seed follows along that family. One reference measurement alone has no such consequence. For fixed aspect and fixed physical spatial size, bP is of order L⁴. Convergence of unscaled per-plaquette energies gives no usable quantitative error in (2). Comparisons of distinct physical sizes require the corresponding row-specific bounds again.

A discriminating SU(2) calculation would measure the four ordinary plaquette energies in (2) at two adjacent native tuned cutoffs with the same physical spatial size and target aspect. Choose the coupling path from zero to each actual β, record the period differences before integration, and report the three signed integral intervals and the affine margin. At the next refinement test (3) against that margin. Statistical estimates can reveal the size and sign, while a proof requires enclosures including coupling integration error and an all-cutoff estimate. The periods remain strictly shorter than the target for the displayed choice b=⌊m/8⌋. For the program’s directional seed take transverse side L=2m. Euclidean coordinate permutations identify the four choices of the short axis at a common isotropic coupling. The same bound must hold for each axis when the geometry or couplings break this symmetry.

### Active periodic gauge control

Take isotropic Z₂ Wilson theory at w=exp(−2β)=1/3 on a periodic 2-by-1-by-1 spatial lattice. Use the two distinct positive x-links of the periodic extent two and all spatial and temporal plaquettes. The xy and xz magnetic weights depend on the configuration. Fix one x-link to the identity. The physical states are five bits (x,y₀,y₁,z₀,z₁). For the integer-scaled weights W(+)=3,W(−)=1, a sum over the relative temporal gauge bit gives the x-link matrix with diagonal 10 and off-diagonal 6. For each pair (y₀,y₁) or (z₀,z₁), the matrix is diag(9,1,1,9)(K⊗K) with K of diagonal 3 and off-diagonal 1. The complete transfer is, up to a common scalar, the product of these three tensor factors. The two yz plaquettes are identically positive. Their constant weights, the Haar normalization and the constant temporal gauge multiplicity cancel in the ratios.

For m=32,b=4,n=16, κ=49/50 and c=29/100, exact fourth-power comparisons enclose (s₁,s₂,s₃) in intervals of width 10⁻⁵ starting at (1.06175,1.23635,1.80663). Enlarging each interval by another 10⁻⁴ at both ends still gives F>0.00124. Consequently u₃₂<0.0071. With c=0 the best Rayleigh lower bound from that trial function is 1/s₁ and gives only u₃₂≤(s₁⁴−1)²≈0.07337. A direct independent-period check gives exp(H₁₆)>45/44 and exp(H₃₂)<46/45. Thus the shorter period 16 itself fails the H≤1/45 target. All comparisons used for certification are rational. The decimal values in the transcript are displays.

### Two obstructions

**A single shorter purity loses information even for strictly positive transfers.** At b=1 the two normalized spectra (5,2,2)/9 and (61,40,16)/117 both have purity 11/27. Their vacuum eigenvalues are simple. The first has u₈=2(2/5)^8<1/90. For the second the largest thermal probability at time 8 is at most 1/(1+(40/61)^8), so H₈≥log(1+(40/61)^8)>1/45. Here 44·40⁸>61⁸ and log(1+t)≥t/(1+t). Both spectra are realized by symmetric strictly positive three-state transfers. For normalized ratios 1>r₁≥r₂>0 use (1−r₁)P₀+(r₁−r₂)P₁+r₂I, where P₀ averages all states and P₁ averages within blocks of sizes two and one. A scalar sets the indicated trace-one normalization.

**A shorter-time trace bound is a genuine extra assumption in growing volume.** On N sites take independent two-state transfers with eigenvalues 1 and r=(100N)^(−1/m), using the symmetric Markov representation (1−r)P₀+rI. Their tensor product is local, strictly positive and has a simple vacuum. The excited trace satisfies

    1+u_m = (1+1/(100N))^N ≤ exp(1/100),
    1+u_n = (1+(100N)^(−n/m))^N.

Consequently H_m≤1/50 for every N. For any fixed n/m≤α<1, u_n grows without bound as N→∞. Any certificate of the form (1) requiring a uniformly small u_n then fails even with exact shorter traces. With N=L³, m=L/2 for even L, and fixed physical time a m, the energy of each one-site excitation is log(100N)/(a m)→∞. The growing multiplicity is sufficient to destroy shorter-time uniformity. Choosing n closer to m can weaken this particular obstruction and changes the conditioning of F. This example addresses what positivity, locality and the target seed imply for general transfers. Its dynamics differ from isotropic SU(2) Wilson theory.

## Labels

**Conjectured** under the program convention for paper derivations awaiting independent review. This label covers (1)–(3), the physical growing-volume implications and the two obstructions. **Reproduced** by exact rational arithmetic for the stated finite Z₂ control, including agreement of a direct 32-state link construction with the factorized traces. Cross-family verification is pending.

## Evidence

Run `python3 -B ledger/evidence/YM-R84/short_periods.py` from the plan directory. The output is recorded in `ledger/evidence/YM-R84/short-periods.txt`.

## Not done / not checked

There is no certified positive margin for a growing four-dimensional SU(2) Wilson box at its native coupling. The missing inputs are a first row with a quantitative margin and uniform cutoff control, or a direct uniform bound on (2). The exact Z₂ result tests the method on a fixed active finite gauge system. The R81 fixed-box limit and the R82 spatial gluing conditional theorem do not supply these inputs.
