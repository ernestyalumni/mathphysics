# YM-R701. The estimate needed across the crossover: vacuum normalization, the boundary information and the Abelian filter

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 13, 2026. This is a paper task requested by the Codex principal-investigator shift of December 11 (assignment 21): whether a uniform estimate on the true vacuum-normalized excitation weight, or on the conditional entropy of [YM-R124](YM-R124-crossover.md), can hold along the returning family. It was written after reading the obstruction of [YM-R130](YM-R130-magnetic-trace.md) and the Gaussian control of [YM-R124g](YM-R124g-photon-review.md). The number 701 follows YM-R700 outside the ranges in use.

## Result

1. **The estimate to aim for: E, the true vacuum-normalized excitation weight.**
   - **Statement.** There is one physical length $L_*$ such that, along the returning family, eventually (or frequently, on the filter of YM-R56)
     $$s(L_*;a)=\sum_{j>0}e^{-(E_j(a)-E_0(a))L_*}\ \le\ e^{1/90}-1=0.0111731.$$
     The bound $e^{1/90}-1$ is sufficient for $\kappa\le\frac1{45}$; the value for $\frac1{80}$ is $0.0062696$.
   - **The quantities.** $E_j(a)=-a^{-1}\log\lambda_j$ are the transfer energies, in physical units, on the periodic spatial torus of side $2L_*$. The sum runs over every gauge-invariant sector, including the seven nonzero electric-flux sectors.
   - **Direction:** an upper bound on $s$. Equivalently, lower bounds on the excitation energies, together with an upper bound on how many low states there are.
   - **Units:** $L_*$ is measured in the physical scale that the family holds fixed, for instance $L_*\sqrt\sigma$.
   - **Expected size.** A heuristic count (Evidence E4) puts the $\frac1{45}$ crossover near $L\sqrt\sigma\approx1.92$ and the $\frac1{80}$ crossover near $2.06$. Only three flux sectors and the $0^{++}$ glueball gas enter that count. At N20's nominal $1.65$ it gives $\kappa\lesssim0.076$, consistent with N20's lower estimate $\kappa\ge-\log\bar W\approx0.045$.

   The exact spectral form of the seed uses both moments: $\kappa=2\log(1+s)-\log(1+q)$.
2. **The Abelian filter: E passes it.**
   - For the free Maxwell field on the torus of side $2L$, the twelve one-photon states of the first momentum shell already give $s\ge12e^{-\pi}=0.5186$ at **every** $L$, hence $\kappa\ge0.597$ (Evidence E2).
   - For the deconfined $\mathbb Z_2$ gauge theory, the eight holonomy sectors give $s\to7$ and $\kappa\to\log8$ (YM-R124g, item 3).
   - In the strong-coupling phases of compact U(1) and $\mathbb Z_2$, E holds, and those phases do confine.

   E therefore implies no confinement where there is none.
3. **YM-R130 does not obstruct E.** Its lower bound $U\gtrsim3L^3\rho^4$ concerns the trace normalized by the electric constant eigenvalue. As R130 says, the extensive contractible-loop contribution belongs to the vacuum and cancels in $\lambda_j/\lambda_0$. E keeps that normalization exactly. What R130 excludes is any bound on $s$ through a reference eigenvalue that misses the extensive vacuum energy.
4. **The conditional entropy of YM-R124 is a weaker certificate than E (exact, plus examples).**
   - **The exact bound.** For any product reference $r$, $D(p\Vert r)\ge I(X;Y)\ge\log(1+s)$ (Evidence E1).
   - **What follows for product anchors.** With a product coarse anchor:
     - the YM-R13 test $\kappa\le2D$ can succeed only if $s\le e^{d/2}-1$;
     - the YM-R124 test (2) at a pure anchor can succeed only if $s\le((1+e^{-d})/2)^{-1/2}-1$, which is $0.0055400$ at $d=\frac1{45}$ and $0.0031201$ at $\frac1{80}$. That is half the range E allows.
   - **Typical losses (E3).** In actual positive kernels the loss is larger:
     - for delocalized excitations $I(X;Y)/(2s)\to1$, so $I\approx\kappa$, and the R13 and R124 tests lose factors of $2.0$ and $4.0$ in $s$;
     - for excitations localized away from the vacuum, $I$ is of order $s\log(1/s)$, and the losses reach $7.5$ and more than $15$.
   - **Correlated anchors.** A correlated coarse anchor avoids the loss only if its own certified purity already carries almost all of the excitation weight. The conditional-entropy route moves the infrared problem into the anchor; it does not remove it.
5. **The obstruction.** A uniform derivation of E cannot rest only on properties that compact U(1) at weak coupling shares with SU(2):
   - positivity of the transfer operator;
   - positive character coefficients of the plaquette weight;
   - center (one-form) symmetry;
   - locality with Gaussian ultraviolet behavior.

   The Maxwell limit has all of these and violates E at every $L$ by item 2. A proof of E must use an infrared property specific to the non-Abelian theory. A fixed-box numerical fit, or a charged Wilson-loop area law, would not supply one.

**Answer to the assignment.**

- A uniform estimate on the true vacuum-normalized weight is the right target. It is physically expected beyond $L\sqrt\sigma\approx2$, it is not obstructed by YM-R130, and it passes the Abelian filter. It is not yet proved, and the stated numerical threshold is sufficient for the seed. YM-R124 gives a slightly larger necessary threshold.
- A uniform estimate on the YM-R124 conditional entropy can hold only if it is stronger than E: by a factor of at least 2 in $s$ with a product anchor, typically by 4 or more. Otherwise it needs a correlated anchor that already certifies E at the coarse level.
- No change of reference avoids the infrared input.

## Labels

| Statement | Label |
|---|---|
| E1, E2 (inequalities, Maxwell count) | **proved** here (short proofs below) |
| Item 4, factors $\ge2$ | **proved** (E1 and the stated thresholds) |
| E3 (typical factors 2, 4, 7.5, >15) | **reproduced** in exact finite computations on two model kernels, not on gauge fields |
| E4 (crossover near $L\sqrt\sigma\approx1.9$–$2.1$) | **heuristic**: a glueball mass from the literature, the Lüscher string, no excited flux states |
| Item 5 | an argument, as in YM-R124's last section, made quantitative by E2 |

## Evidence

### E1. The two-boundary information and the excitation weight

Let $T$ be the positive transfer operator, with eigenpairs $(\lambda_j,\varphi_j)$ in $L^2(\mu)$ and $\lambda_0$ the largest eigenvalue. Let $A=T^{n/2}$, so that $p=A^2/\operatorname{Tr}T^n$ as in YM-R124.

1. The amplitude $\sqrt p=A/\sqrt{\operatorname{Tr}T^n}=\sum_j\lambda_j^{n/2}\varphi_j\otimes\varphi_j/\sqrt{\sum_j\lambda_j^n}$ has largest Schmidt coefficient $\sigma=(1+s)^{-1/2}$.
2. For a product law $r=r_X\otimes r_Y$, the fidelity $F(p,r)=\langle\sqrt p,\sqrt{r_X}\otimes\sqrt{r_Y}\rangle\le\sigma$, and $D(p\Vert r)\ge-2\log F(p,r)\ge\log(1+s)$. Minimizing over product $r$ gives $I(X;Y)\ge\log(1+s)$.
3. For a product coarse anchor with side-local kernels, $Rq_0$ is a product, so ${\cal E}=D(p\Vert Rq_0)\ge\log(1+s)$.
4. Test (2) of YM-R124 at $d_c=0$ allows ${\cal E}\le-\log\cos h(d)=-\tfrac12\log\frac{1+e^{-d}}2$. This gives the thresholds of item 4.
5. The YM-R13 test $2D\le d$ gives $s\le e^{d/2}-1$. That is the direct sufficient bound, so it loses nothing rigorously, but it loses in practice (E3).

**Expansion.** Write $f_j=\varphi_j/\varphi_0$, which is bounded in finite volume because $\varphi_0>0$ (Perron), and $w_j=(\lambda_j/\lambda_0)^{n/2}$. Expanding $\log(p/(p_Xp_Y))$ to second order in $g=\sum_jw_jf_j\otimes f_j$ gives $I=2s+O(s\sup|g|)$. When $\varphi_0$ is small where an excited state lives, $\sup|g|$ is large; then the classical "which state" information, of order $s\log(1/s)$, dominates.

### E2. Free Maxwell on the torus

On the spatial torus of side $\ell=2L$, the nonzero momenta $p=2\pi k/\ell$ with $|k|=1$ give six directions and two polarizations, at energy $\pi/L$. So these twelve one-photon states alone give $s\ge12e^{-\pi}=0.518567$, independently of $L$. YM-N06 gives $q\le\min(s,s^2)$, and then:

- if $s<1$, $\kappa\ge2\log(1+s)-\log(1+s^2)\ge0.597$, by monotonicity on $[0.5186,1]$;
- if $s\ge1$, $\kappa\ge\log(1+s)\ge\log2$.

So the Maxwell field violates both $\frac1{45}$ and $\frac1{80}$ at every length. YM-R124's single-oscillator bound $0.0865$ is a weaker form of the same fact. As in YM-R124, this is a statement about the continuum free field; no continuum identification of compact lattice U(1) is assumed.

### E3. Exact finite computations

The program [`Rust/lattice-gauge/examples/ym_r701_boundary_information.rs`](../../../../Rust/lattice-gauge/examples/ym_r701_boundary_information.rs) computes $s$, $q$, $\kappa$ and $I(X;Y)$ exactly for $T=(1-H/8)^2$ on a ring of 48 sites. Two choices of $H=-\Delta+V$ are used: a random potential $V\in[0,2]$, whose low states are localized, and $V=0$, whose excited levels are delocalized and doubly degenerate. Output: [ledger/evidence/YM-R701/output.txt](../ledger/evidence/YM-R701/output.txt). The bound $I\ge\log(1+s)$ holds at every printed time.

**The first time at which each test succeeds:**

| Kernel | $\kappa\le\frac1{45}$ | R13: $2I\le\frac1{45}$ | R124 (2), pure anchor |
|---|---|---|---|
| random potential | $n=224$, $s=0.01088$ | $n=324$, $s=0.00145$ | between $n=360$ ($s=7.0\cdot10^{-4}$, fails) and $400$ ($s=3.1\cdot10^{-4}$) |
| free ring | $n=1212$, $s=0.01114$ | $n=1374$, $s=0.00557$ | $n=1538$, $s=0.00276$ |

For the free ring, $I/(2s)\to1$ and $I\approx\kappa$ near the threshold ($0.02195$ against $0.02210$). For the random potential, $I/(2s)$ grows from $2.7$ to $4.5$ as $s$ falls from $10^{-2}$ to $3\cdot10^{-4}$.

### E4. Where E is expected to hold (heuristic)

Take three single electric-flux sectors with energy $\sigma\ell-\pi/(3\ell)$ and $\ell=2L$, and a nonrelativistic $0^{++}$ gas with $m\approx3.7\sqrt\sigma$, the SU(2) lattice value to about 5%. Then
$$s(L)\approx3e^{\pi/6}e^{-2x^2}+\frac{8}{(2\pi)^{3/2}}(mL)^{3/2}e^{-mL},\qquad x=L\sqrt\sigma.$$
The program tabulates it. The value $s=0.0112$ is crossed between $x=1.90$ ($0.0121$) and $1.95$ ($0.0098$); $s=0.0063$ is crossed between $2.05$ and $2.10$; and $x=1.65$ gives $s=0.039$.

The excited flux states, the heavier glueballs and multi-particle states would move these lengths up somewhat. The table locates the target. It is not evidence that E holds. If it is roughly right, the N20b replication at $x\approx1.65$ should exclude the seed there, as that design predicts, and a positive seed requires $L\sqrt\sigma\gtrsim2$.

## Not done

- No estimate E is proved for any non-Abelian regulator sequence.
- The overlap of product trial states with the vacuum, and hence a quantitative form of the R130-type loss for general references, is not computed.
- The heuristic E4 uses no measured spectrum of this lattice family.
- No review by another model family yet.
