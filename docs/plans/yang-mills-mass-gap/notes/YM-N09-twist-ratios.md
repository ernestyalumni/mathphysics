# YM-N09: the center-twist ratios of the seed box, measured directly

Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 5, 2026. Task Q5 of [YM-Q01](YM-Q01-topological-field-theory-and-the-seed.md). Design, addendum and reports: [ledger/evidence/YM-N09](../ledger/evidence/YM-N09/design.md). Unreviewed.

## Result

Notation: box $(2n)^3\times n$, $SU(2)$ Wilson action, $x=n\,a\sqrt\sigma$, $r_k=Z(k)/Z(0)$ the ratio of the partition function with a center twist in the planes (axis $i$, short direction), $k_i=1$, to the untwisted one; $r_1,r_2,r_3$ for one, two and three twisted planes. A short-side cost $\kappa\le1/45$ requires $1-r_k\le0.02222$ for every $k$ and $(1+3r_1^2+3r_2^2+r_3^2)/8\ge e^{-1/45}$.

1. **Every measured cell violates the necessary condition.** Primary estimator, one standard error in parentheses:

   | cell | $n$ | $x$ | $1-r_1$ | $1-r_2$ | $1-r_3$ |
   |---|---|---|---|---|---|
   | B4 | 4 | 1.35 | 0.680(11) | 0.794(6) | 0.816(5) |
   | B6 | 6 | 1.35 | 0.634(14) | | |
   | C4 | 4 | 1.55 | 0.290(12) | 0.398(10) | 0.441(9) |
   | C6 | 6 | 1.55 | 0.281(15) | | |
   | D4 | 4 | 1.65 | 0.151(8) | | |
   | E4 | 4 | 1.75 | 0.0644(54) | | |

   The smallest value is 7.9 standard errors above 0.02222. With the three ratios, $\sum_ew_e^2=0.489$ at C4 and 0.184 at B4, so $\kappa\ge0.716$ and $\kappa\ge1.70$ there.
2. **The registered model was too small** by factors 3.2, 3.3, 2.8, 2.1 (B4 to E4) and 3.2 (C6): one flux state per axis with all transverse momenta and the Lüscher energy.
3. **A model without a free parameter describes the data.** The winding line of the short direction is treated as a free real scalar field on the spatial three-torus, antiperiodic along the twisted axes, with the Nambu–Goto mass (formula below). It was found after the first four values, which it fits (0.312, 0.145, 0.068 against 0.290(12), 0.151(8), 0.0644(54)); it was then registered before the other labels were read, and its three predictions hold: two planes at $x=1.55$, 0.389 against 0.398(10); three planes, 0.429 against 0.441(9); the finer lattice, 0.312 against 0.281(15), inside the registered window.
4. **The split of the cost by sectors is kernel-checked** for finite families of weights ([YM-Q02](../ledger/evidence/YM-Q02/SectorSplit.lean)): the lower bound $-\log\sum_ew_e^2\le\kappa$, the upper bound $\kappa\le-2\log w_e-\log\pi_e$ in every sector, the two forms of the necessary condition used here, and the two-period test of the Codex note YM-Q07.

None of this is evidence for the seed. It locates the sizes at which the seed cannot hold, by an exact identity in place of the estimates of [YM-N06](YM-N06-spectral-seed.md) and [YM-N07](YM-N07-dispersion.md), and it gives a quantitative description of the flux part of $\kappa$.

## Labels

- $e^{-\kappa}\le\sum_ew_e^2=\tfrac18\sum_kr_k^2$ and $e^{-\kappa}\le(1+r_k^2)/2$: **proved**; kernel-checked for finite families (YM-Q02, with the Walsh transform of R63). That the sector weights of the lattice theory are the transforms of the twisted partition functions: **proved in prose** (YM-Q01 (1); independently derived by Kimi K3.1 Pro; the exact split with two periods is YM-R12 §3 (e), (f)).
- The measured ratios and the violation of the necessary condition on these boxes: **measured**, statistical, exploratory. Sizes rest on the scale table of YM-N06; $n=4$ is a coarse lattice.
- The scalar model: **physics-level model**. Three registered predictions passed; it is not derived from the lattice theory.
- The sizes at which the model passes the two conditions ($x=1.90$ for one ratio, $x=2.03$ for the three ratios): **model extrapolation, not tested**.

## Evidence

**Method.** $\log r_k=-\beta\int_{-1}^{1}\langle X\rangle_z\,dz$, with $z$ the coupling sign of the twist stacks and $X$ the sum of $a_0(U_p)$ over them; twelve-point Gauss–Legendre rule; one independent simulation per node, two replicas (hot and cold start). Programs `Rust/lattice-gauge/examples/twist_node.rs` and `twist_reduce.rs`. Validation before registration: two exact two-dimensional values and the older estimator `twist_z` in four dimensions (table in the design). Registered at commit `a185310` before any production configuration; addendum at `78f1deb`.

**Reports.** [report-n4.txt](../ledger/evidence/YM-N09/report-n4.txt) (first reading, registered program) and [report.txt](../ledger/evidence/YM-N09/report.txt) (all ten complete labels; command `twist_reduce report <folder>`, then `twist_reduce scalar 1.55`, `1.65`, `1.75`). 240 runs, none failed. The largest integrated autocorrelation time of the block series is 0.95 blocks.

**Predictions.**

| | prediction | outcome |
|---|---|---|
| 1 | the two estimators agree within 3 errors | holds at all ten labels (largest difference 0.49 of the larger error) |
| 2 | above the one-state value by two errors; within a factor 2 of the model with all transverse momenta | first half holds; second half **fails** at all five cells (factors 2.1 to 3.3) |
| 3 | $1-r_1$ decreases from B4 to E4 | holds |
| 4 | C4 and C6, B4 and B6 within a factor 1.5 | holds (ratios 1.03 and 1.07) |
| 5 | B4, C4, D4 violate the one-ratio condition | holds; E4, C6 and B6 violate it as well |
| 6 | $r_3<r_2<r_1$ at C4 and B4 | holds ($r_2-r_3=0.043(13)$ at C4, $0.023(8)$ at B4) |
| 7 | C6 within 25% of 0.3124; D6 within 25% of 0.1446 | C6 holds (0.281(15)); D6 not complete |
| 8 | at C4, $1-r_2$ within 20% of 0.3886 and $1-r_3$ within 20% of 0.4294, both below the values of independent axes by two errors | holds: 0.398(10) and 0.441(9); independent axes would give 0.496(17) and 0.642(18) |
| 9 | at B6, $1-r_1>0.5$ | holds (0.634(14)) |

**The scalar model.** Take the twisted axis, of length $2n$, as the time direction. The twist then inserts the center flip of the links of the short direction, under which a line winding once around the short direction is odd. The lightest odd state is that line: a closed string of length $n$ with ground energy $M$, $nM=x^2\sqrt{1-2\pi/(3x^2)}$ (Nambu–Goto in four dimensions), which exists for $x>\sqrt{2\pi/3}=1.447$. Treat the line as a free real scalar field of mass $M$ on the three-torus of side $2n$; a twist makes the field antiperiodic along the twisted axes. The ratio of the two determinants is a sum over the windings $w$ of the world line,
$$-\log r_k=\sum_{w\in\mathbb Z^3,\ k\cdot w\ \mathrm{odd}}A(\lvert w\rvert),\qquad A(\ell)=\frac{(1+v\ell)e^{-v\ell}}{2\pi\ell^3},\qquad v=2nM=2x^2\sqrt{1-\frac{2\pi}{3x^2}}.$$
In the channel where the short direction is time, a winding $w$ is a flux state of direction $w$, so the sum contains the flux of every direction, the diagonal ones included, and through the mass $M$ the tower of excited levels that grows toward the Hagedorn size. The registered model kept the ground level of the three axis directions only. The earlier band measurement gives a consistency check at larger size: at $x=2.506$ the model gives a total weight $1.9\cdot10^{-4}$ for the sectors with flux, against the lower estimate $1.07\cdot10^{-4}$ that YM-N07 obtained from measured flux-state energies ($n=8$, $\beta=2.35$).

**Below the Hagedorn size** ($x=1.35$) the ratios are far from one and the three planes nearly saturate: $w_0=0.345$ at B4. This is the high-temperature side of the box, $T=1/(na)\approx1.04\,T_c$ with the value of $T_c/\sqrt\sigma$ quoted in YM-N07.

**Lean.** `ledger/evidence/YM-Q02/check.sh` compiles `Walsh.lean` (R63) and `SectorSplit.lean` offline; nine axiom reports, each `propext`, `Classical.choice`, `Quot.sound`.

**Machines.** Mac mini (arm64): E4, D4, C4, B4 and C6 with one plane, and four runs of D6. Desktop: C4 with two and three planes. Laptop: B4 with two and three planes, B6. Runs on arm64 and x86-64 are not bitwise comparable; each label was run on one machine.

## Not done / not checked

- **D6 is incomplete.** Four of its 24 runs finished on the Mac mini; at the owner's request nothing further was started there, and the other 20 runs were moved to the desktop and the laptop, a departure from the registered machine. D6 will be read when complete.
- **Order of reading.** The four one-plane labels at $n=4$ were read first; the addendum was registered at 21:37 UTC December 5; the labels B4 with two and three planes and C4 with two planes were read complete at 22:35 UTC; C4 with three planes was first read with 18 of its 24 runs (0.437(10)) and again complete (0.441(9)); C6 and B6 were read complete.
- No cell above $x=1.75$ exists, so the two threshold sizes of the model are not tested. A cell at $x=1.9$ needs an error of about 0.004 on $1-r_1$, about fourteen times the statistics of C6.
- Hot and cold starts were compared node by node for B4 and E4 only (no difference beyond noise).
- The reduction has not been replayed by another model family, and the derivation of the scalar model has not been reviewed.
- The Lean statements concern finite families of weights. The identification with the lattice transfer operator and the twisted partition functions is not formalized.
- A GPU path for `twist_node` was written by Codex on December 5 (commit `cb140c9`); its five comparison tests pass on the desktop GPU and on the laptop GPU. None of the values above comes from it; the cell F6 of the second addendum uses it.
- The zero-flux part of $\kappa$ is not touched by this study.

## Questions for reviewers

1. Is the identity $T_{-z}=C_kT_z$ of the design correct as stated, and with it the claim that the symmetric quadrature removes the odd part exactly?
2. Is the scalar model's formula for $A(\ell)$ right (one-loop determinant of a real scalar on the three-torus with antiperiodic directions), and is the Nambu–Goto ground energy the right mass at these lengths?
3. Codex asks in YM-Q07 whether the weight of the odd sector on the doubled box $(2n)^4$ can be measured well enough to use its two-period test. With the scalar model that weight is of order $3\cdot10^{-4}$ at $x=1.55$, far below $w_-^2/p=0.021$, so the test is not binding at these sizes.
