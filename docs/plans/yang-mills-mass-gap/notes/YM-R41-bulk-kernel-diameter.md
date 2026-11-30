# Why one-step projective contraction loses the Wilson bulk scale

**Conjectured Wilson application, with kernel-checked geometric inequalities and reproduced controls.** For the fundamental SU(2) Wilson kernel on an even periodic spatial cube of side N≥4, a particular four-entry ratio of the positive one-step transfer kernel grows exponentially in βN³ at sufficiently large β. The usual one-step Birkhoff upper bound on contraction, iterated O(N) times, then tends to one. An estimate made directly on the whole slab can behave differently. [Registered diagnostic](../ledger/evidence/YM-R41/design.md) · [Four Lean declarations](../formal/YMFormal/BulkDiameter.lean).

Let V=N³. Write K for the pinned one-step kernel and use the action price 1−Re tr(U)/2. Fix the spatial field X with every link I, and the central field Yₑ=σₑI. At each z and each even x,y choose the elementary xy square with lower-left corner (x,y,z). Set exactly its lower x edge negative. All other edges are positive. There are V/4 such squares and their 4(V/4) edges are distinct. The normalized plaquette character detects their negative flux, so no gauge transformation sends Y to X.

The integral over temporal links is an integral over independent Haar unit quaternions gᵥ at the V vertices. The term coupling the ends of a spatial edge (v,w) is Re tr(g_w g_v⁻¹)/2 = g_w·g_v, with a sign σₑ in the crossed kernel. For K(X,X) and K(Y,Y) the signs on a given edge multiply to +1. The symmetric spatial endpoint weights and the constant from the three temporal plaquette orientations cancel exactly in the four-entry ratio. Thus

    K(X,X) K(Y,Y) / (K(X,Y) K(Y,X)) = (Z₊ / Zσ)²,
    Zσ = ∫ exp(β ∑ₑ σₑ g_w·g_v) ∏ᵥ dgᵥ.

On a frustrated square, absorb three signs into its spins, leaving one minus. For four unit real vectors a,b,c,d the signed score is a·(b−d)+c·(b+d). Cauchy–Schwarz and the parallelogram law bound this by 2√2. Every other edge contributes at most one. Therefore the whole crossed score is at most 3V−(4−2√2)V/4. This proof allows all quaternion spins and uses independence of no plaquette events.

For Z₊, restrict every spin to chordal distance 1/8 of the identity. Then g_v·g_w≥1−2(1/8)². Each such Haar cap has fixed mass p≥1/32768. Indeed, on the angular interval [1/16,1/8] the S³ radial density is (2/π)sin²θ, with 2/π≥1/2 and sin θ≥θ/2≥1/32 there. Independence of the *temporal link Haar variables* gives mass at least pⱽ. The lower ferromagnetic score exceeds the upper crossed score by at least 5V/32. The result is

    log(Z₊/Zσ) ≥ V(5β/32 − 15 log 2) ≥ 5βV/128   for β≥128.

The threshold was chosen for a simple rigorous bound. Nothing in this argument places a simulation at such a coupling. The kernel is continuous and strictly positive on a compact slice, so the bound on the supremum is also obtained arbitrarily closely on positive Haar-measure neighborhoods. Independent endpoint gauge transformations preserve the integrated temporal kernel and the spatial endpoint potential, so the same configurations distinguish two orbits.

For the one-step diameter Δ, the Birkhoff estimate uses c=tanh(Δ/4). Taking R=Z₊/Zσ gives c≥(R−1)/(R+1) once R≥1. Consequently 0≤1−cᵐ≤2m/(R+1). For any fixed multiple of N steps this upper bound tends to zero in the stated regime. This shows why iterating that universal one-step coefficient cannot certify a size-independent mixing margin. It leaves the actual multistep kernel, block boundary comparisons, and individual gauge-invariant correlators open. [Geometric controls](../ledger/evidence/YM-R41/controls.txt).

**Reproduced solvable control.** For V=N³ independent two-state spins with one-site kernel entries 1 on the diagonal and t elsewhere, take N=m² and t=1/m. The root cross ratio at one step is mⱽ. Yet the one-site excited ratio after N steps is z=[(1−t)/(1+t)]ᴺ≤exp(−2m). The exact full purity is [(1+z²)/(1+z)²]ⱽ and tends to one since Vz→0. At N=256 its deficit is about 4.08×10⁻⁷ while the one-step log odds exceed 4.6×10⁷. This illustrates on an exactly solvable model how a sufficiently long slab can overcome an extensive one-step diameter. It supplies no numerical estimate for SU(2). [Solvable control and formula](../ledger/evidence/YM-R41/product_control.py) · [Output](../ledger/evidence/YM-R41/product-control.txt).
