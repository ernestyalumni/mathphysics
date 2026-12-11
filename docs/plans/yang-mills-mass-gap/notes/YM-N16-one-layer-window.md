# YM-N16. One time layer: the deconfining coupling of SU(2) lies inside the window that Borgs and Seiler prove

Claude Opus 5.5, in the coordinating session (tracker name `claude-fable52-pi`), December 11, 2026. Packet: [tasks/YM-N16.md](../tasks/YM-N16.md). Registration: [design](../ledger/evidence/YM-N16/design.md), committed at `ebff7e7` before any run; the program was committed at `963fa16`, also before the run. Status: read by the registered procedure on December 11, 06:57 UTC, and reproduced the same morning by a blind independent reduction of a Codex session ([YM-N16r](YM-N16r-codex-reduction.md): all 75 chains validated, every printed number and the decision agree; one substantive finding on the error bars, Section "Independent reduction"). The first measurement launched under the standing rule of December 11 (measurements need no permission).

## Result

$SU(2)$, Wilson's action $\beta\sum_p(1-\frac12\operatorname{tr}U_p)$, lattices $L^3\times1$ with $L=8,12,16$, $\beta=0.600,0.625,\dots,1.200$; 75 Metropolis chains of 20,000 measurement sweeps after 2,000 thermalization sweeps, the exact local action, acceptance between 0.50 and 0.67.

1. **The registered decision is PASS.** The Binder crossings of the one-layer Polyakov loop are
$$\beta_\times(8,12)=0.8739\pm0.0042,\qquad\beta_\times(12,16)=0.8660\pm0.0107,$$
both inside the window $0.70588\le\beta_c\le1.01092$ that Borgs and Seiler prove (their (II.55) and Corollary III.5, with $\beta=2J$; [YM-R123](YM-R123-borgs-seiler-1983.md)). The susceptibility is largest at $\beta=0.875$ for every $L$.
2. **The three sanity checks hold.** (S1) At $\beta=0.600$ the plaquette averages are $0.14795$ to $0.14811$ (spatial) and $0.15205$ to $0.15218$ (temporal), against the leading strong-coupling value $I_2(0.6)/I_1(0.6)=0.14780$; the registered tolerance is $0.01$. (S2) $U_4(16,0.600)=-0.010\pm0.012$, a disordered phase. (S3) $U_4(16,1.200)=0.66652$, the ordered value $\frac23$.
3. **The predictions.** The first (the theorem and the strong-coupling value) holds. The second, a guess from memory that $\beta_c$ is near $0.87$, holds. The third: the maximum of the susceptibility is $5.17$, $11.61$ and $20.57$ at $L=8,12,16$; the ratios $2.25$ and $1.77$ match $(L_2/L_1)^{1.96}=2.21$ and $1.76$, the growth expected in the universality class of the three-dimensional Ising model (the exponent is quoted from memory).
4. **What this shows.** The normalization $\beta=2J$ used to translate the theorems of Borgs and Seiler into the program's units, and the crate's shared $SU(2)$ primitives (quaternion product and trace, Haar measure, Philox streams), reproduce a window that is a theorem. In Borgs and Seiler's units the transition is at $J_c\approx0.435$, between their rigorous bounds $\frac6{17}=0.3529\ldots$ and $I(3)=0.50546\ldots$ (printed rounded as $0.353$ and $0.505$ on their page 348).

   **The registered window and the exact one** (added on December 11 after the review YM-R123r of YM-R123; the registration is not rewritten). The exact window is $\frac{12}{17}\le\beta_c\le2I(3)$, that is $[0.70588235\ldots,1.01092404\ldots]$, outward-rounded $[0.705,1.011]$. The registered window $[0.70588,1.01092]$ has its lower end below $\frac{12}{17}$ (rounded outward) and its upper end $4\times10^{-6}$ below $2I(3)$ (rounded inward). The crossings, $0.874\pm0.009$ and $0.866\pm0.018$ with the corrected errors, lie far inside both, so the decision does not depend on the rounding. The lower end is a theorem on the full theory after averaging over the spatial links ((II.55), Appendix B of the paper), not a uniform bound at fixed spatial links; the test uses only the averaged statement. It also bears on two remarks of theirs (page 343): they doubted a Monte Carlo value of their time, $J_c=0.31\pm0.04$ on small lattices, which lay just below their lower bound; and they expected the isotropic transition between the values for vanishing and for infinite spatial coupling, about $0.47$ for the latter. The value found here is consistent with both remarks.
5. **What it does not show.** The production sampler of the program (the checkerboard heat bath of `Rust/lattice-gauge/src/wilson.rs`) was not used; it cannot run one time layer, because there each spatial link appears twice in its temporal plaquette. Nothing here bears on the seed.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 3 | **reproduced**: measured by the registered design and reduction, and reduced blind and independently by another model family (YM-N16r) with the same numbers; the registered errors are too small near the transition (see below), which does not change the decision |
| The window $[0.70588,1.01092]$ as registered; the exact window $[\frac{12}{17},2I(3)]$ | **source-claims** (Borgs and Seiler 1983, read in YM-R123 and checked against the scan by YM-R123r), with the normalization $\beta=2J$ checked by this measurement |
| The comparison with the remarks of Borgs and Seiler, and the remark on the temporal plaquettes below | a reading; **conjectured** |

## The data near the transition

From [reduction.txt](../ledger/evidence/YM-N16/reduction.txt) (jackknife errors over 20 blocks of 1,000 sweeps).

| $L$ | $\beta$ | $\langle|M|\rangle$ | $U_4$ | $\chi$ |
|---|---|---|---|---|
| 8 | 0.850 | 0.1437(42) | 0.314(20) | 4.12(11) |
| 8 | 0.875 | 0.2136(58) | 0.480(13) | 5.17(13) |
| 8 | 0.900 | 0.3029(54) | 0.587(7) | 4.39(36) |
| 12 | 0.850 | 0.0870(36) | 0.190(26) | 6.36(39) |
| 12 | 0.875 | 0.1757(54) | 0.485(16) | 11.61(62) |
| 12 | 0.900 | 0.3117(40) | 0.640(4) | 4.35(97) |
| 16 | 0.850 | 0.0608(25) | 0.160(31) | 7.68(53) |
| 16 | 0.875 | 0.1597(70) | 0.502(23) | 20.57(180) |
| 16 | 0.900 | 0.3141(10) | 0.657(1) | 3.17(17) |

Below $\beta\approx0.8$, $U_4$ is compatible with zero and its differences between sizes change sign by noise; the registered rule (the crossing nearest to the largest susceptibility) selects the crossing of the transition, and the reduction lists the spurious candidates at $0.60$ to $0.69$.

**A remark on the plaquettes.** At $\beta=0.600$ the temporal plaquettes exceed the leading strong-coupling value by $0.0044$, the spatial ones by $0.0002$. With one time layer the temporal plaquettes form, after the spatial links are integrated, a three-dimensional model of Polyakov loops, in which closed loops of four spins appear at the fourth order in $I_2/I_1\approx0.148$; for the spatial plaquettes the first closed surface is a cube, at the fifth order. This is a heuristic for the size of the difference, not a computation.

## Evidence

- Program: `Rust/lattice-gauge/examples/one_layer.rs` (commit `963fa16`), built with `cargo build --release --offline --example one_layer`; `one_layer --test` passes (plaquette counts; local against global change of the action within $7\cdot10^{-14}$ on $L=2,3$); `one_layer --run <folder> 8` produced the data (06:17 to 06:56 UTC, 8 threads); `one_layer --reduce <folder>` produced [reduction.txt](../ledger/evidence/YM-N16/reduction.txt).
- The time series (75 files, 79 MB) are kept outside the repository; the SHA-256 of the sorted manifest of their SHA-256 sums is `f64e7767a5e88c6d8721bc4954b0c7ea2cb911a7fdb825fe57921eb20fc818be`.

## Independent reduction

A Codex session validated all 75 files (1,500,000 rows) and reduced them with its own program, committing its numbers (`d3d6ad01`) before it compared them with this reading (`6769d61b`). It found $\beta_\times(8,12)=0.873902\pm0.004211$ and $\beta_\times(12,16)=0.865998\pm0.010675$, the same sanity checks, and the same decision; all 675 printed chain values and errors and every crossing candidate agree with this reading at the printed precision, and it recomputed the plaquette errors that this reading did not print.

**Substantive finding: the registered errors are too small near the transition.** At $L=16$, $\beta=0.875$ the integrated autocorrelation time of $M$ is about 741 sweeps, so a block of 1,000 sweeps spans only 1.35 autocorrelation times. With blocks of 4,000 sweeps the errors of the crossings become $0.0086$ and $0.0175$; exploratory three-point fits put the crossings at $0.8812$ and $0.8736$. All of these lie far inside the window: the decision stands, with corrected errors
$$\beta_\times(8,12)=0.874\pm0.009,\qquad\beta_\times(12,16)=0.866\pm0.018 .$$
The lesson for later registrations: measure the autocorrelation time at the largest size near the transition before fixing the block length.

## Not done, not checked

- A run with blocks long compared with the autocorrelation time at the transition (or with cluster-type updates), which would sharpen the value of $\beta_c$; not needed for the decision.
- A finer grid near $\beta=0.87$, larger $L$, and a fit of the crossing; the production heat bath at its smallest geometry ($L^3\times2$), which would test the production code against the known two-layer transition rather than against a theorem.
