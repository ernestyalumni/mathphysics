# YM-R109v. The layer model does not cluster uniformly in the external field: a registered falsifier

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 9, 2026. Step 3 of [YM-R109](../tasks/YM-R109.md). Registration: [ledger/evidence/YM-R109v/design.md](../ledger/evidence/YM-R109v/design.md), committed and pushed at `8c2b9c8` before any run. DF is Durhuus and Fröhlich, Commun. Math. Phys. 75 (1980) 103–151; the digest is [YM-R109-layer-reduction.md](YM-R109-layer-reduction.md).

## Result

For $SU(2)$ spins on a $16\times16$ periodic lattice with weight $\prod_{\langle ij\rangle}\exp(\beta a_0(g_i^{-1}b_{ij}g_jt_{ij}^{-1}))$, in the diagonal external field $b=t=U$ with $U$ one fixed draw of independent Haar elements on the bonds:

1. **The two-point inequality fails.** $C(x)=\langle a_0(g_0g_x^{-1})\rangle$ at $x=(8,8)$ is $0.374$, $0.712$, $0.810$ at $\beta=2,4,6$, against $0.167$, $0.594$, $0.729$ in the flat field: larger by more than a hundred standard errors at each coupling and in both replicas. So $|\langle\chi(g_0g_x^{-1})\rangle(\beta,b,t)|\le\langle\chi(g_0g_x^{-1})\rangle(\beta,1,1)$, which DF (p. 127) call "hardly the case" for non-abelian groups, is false for $SU(2)$ in two dimensions at these couplings.
2. **No decay up to the largest distance.** $E(x)=\langle a_0(g_0)a_0(g_x)\rangle$, one matrix element of the two-point function of DF's hypothesis (1.35), is constant along the diagonal from distance 2 on: $0.374$, $0.712$, $0.810$ at $\beta=2,4,6$ (its value at distance one is $0.386$, $0.713$, $0.810$). The spins are pinned near $\pm1$, as in the proof of DF's Theorem 2.2. In the flat field $E$ falls from $0.118$ to $0.042$ at $\beta=2$.
3. **Control fields.** In the field $b=U$, $t=1$, where right multiplication by $SU(2)$ remains a symmetry, both two-point functions are small at every distance ($C(8,8)=0.0001$, $0.004$, $0.013$). For this field and for the flat one the identity $E=C/4$ forced by the symmetry is reproduced within two standard errors.
4. **Exact control.** On a cycle of eight sites the program reproduces the exact character formulas within four standard errors in all fifteen comparisons (flat at $\beta=2,4$; one bond with holonomy $e^{i\pi\sigma_3/2}$ at $\beta=4$).

All three registered readings hold at all three couplings. **Consequence:** the hypothesis of DF's Theorem 1.2, decay of the layer two-point function uniformly in the external field, fails for $SU(2)$ in two dimensions already at $\beta=2$, by an explicit field. The first mechanism of DF cannot give confinement in three dimensions in this form, as DF themselves say (pp. 114, 144). The form of the lead written in the first version of the packet YM-R109, and the inequality proposed in YM-R108, Section 4, are closed. What remains of the lead is DF's second mechanism: the two-point function at fixed fields has long-range order with a value that depends on the fields, and the decay of the Wilson loop must come from the integration over the horizontal fields.

## Labels

Monte Carlo values are **exploratory statistics**, read by a rule registered before the runs; the control is an agreement with exact formulas within statistical errors. A finite lattice does not show long-range order; item 2 is a statement about distances up to $(8,8)$ on $16\times16$. Nothing here bears on confinement or on four dimensions.

## Numbers

Two replicas per cell (hot start, then cold start); one standard error in parentheses; 100,000 sweeps after 3,000.

| $\beta$ | start | $C_{\rm flat}(8,8)$ | $C_{\rm diag}(8,8)$ | $C_{\rm left}(8,8)$ | $E_{\rm diag}(8,8)$ | $E_{\rm diag}(1,0)$ |
|---|---|---|---|---|---|---|
| 2 | hot | 0.1668(17) | 0.3744(4) | 0.0001(2) | 0.3744(4) | 0.3975(3) |
| 2 | cold | 0.1662(20) | 0.3738(3) | 0.0004(2) | 0.3737(3) | 0.3970(2) |
| 4 | hot | 0.5941(7) | 0.7123(1) | 0.0036(5) | 0.7123(1) | 0.7146(1) |
| 4 | cold | 0.5945(7) | 0.7124(1) | 0.0037(6) | 0.7124(1) | 0.7147(1) |
| 6 | hot | 0.7292(6) | 0.8102(1) | 0.0136(8) | 0.8102(1) | 0.8111(1) |
| 6 | cold | 0.7295(5) | 0.8102(1) | 0.0125(12) | 0.8102(1) | 0.8111(1) |

In the diagonal field $C$ and $E$ coincide to the digits shown: the spins sit near $\pm1$, where $a_0(g_0g_x^{-1})\approx a_0(g_0)a_0(g_x)$. Full output: `ledger/evidence/YM-R109v/readings.txt`.

## Predictions

Registered: all three readings hold at $\beta=4$ and $6$ (0.9): they do. Reading 2 holds at $\beta=2$ (0.6): it does, and reading 3 as well, which was not predicted.

## Deviations from the registration

For the two flat cycle controls the program prints $C(m)$ for $m=1,\dots,4$ only; $m=5,6,7$ are equal to $m=3,2,1$ by the symmetry of the flat cycle. The control with holonomy has all seven. The comparison script `compare_cycle.py` was written after the registration; it only evaluates the registered formulas.

## Commands

    cd Rust/lattice-gauge && cargo build --release --offline --example layer_falsifier
    # controls (ledger/evidence/YM-R109v)
    layer_falsifier 8 1 2 flat 1099001 3000 200000 hot      > control-cycle-flat-b2.txt
    layer_falsifier 8 1 4 flat 1099002 3000 200000 hot      > control-cycle-flat-b4.txt
    layer_falsifier 8 1 4 ring 1099003 3000 200000 hot 0.5  > control-cycle-ring-b4.txt
    uv run --with mpmath python3 compare_cycle.py control-cycle-ring-b4.txt 8 4 0.5
    # study: one line of jobs.txt per run (the last field is the output file), then
    python3 reduce.py > readings.txt

Thirteen seconds on four threads. A rerun on the same machine reproduces the files; on another architecture the chains differ and the readings are an independent realization.

## Not done

Other fields (smooth fields of small curvature, pairs of adjacent slices of an equilibrated three-dimensional configuration) were not run; one field suffices for a falsifier of a statement about all fields. The dependence on the lattice size was not studied. No review.
