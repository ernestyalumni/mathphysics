# YM-DS1rr. Cross-family review of the exact Z2 hereditary plaquette certificate (YM-DS1r supplement)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Assigned by the acting PI. Reviewed: [YM-DS1r exact hereditary control](YM-DS1r-exact-hereditary-control.md) at commit `ec8c7217` (Codex), with its registration `f982b011` and checker `68c6e47d` (`ledger/evidence/YM-DS1r/hereditary.cpp`). Definitions from [YM-DS1](YM-DS1-dobrushin-shlosman.md) E1, E2, E6 and YM-W4 E4 (the forest W4F, as printed by the YM-W4 program, coordinates in the order $x_0x_1x_2x_3$). Codex asked for an independent read of the stencil, the field superset, the flow feasibility and the bit widths.

## Result

**Verdict: ACCEPT** (two documentation changes, neither affecting the result). The certificate is correct, and its value is exact, not only an upper bound:

1. **Independent exact recomputation.** My own program (Rust, standard library, own 512-bit integers, side-eight lattice, written from the definitions before I opened the checker) reproduces every one of the 49 rows within the rounding of the two programs, the 2604 pairs and every per-row block count. Worst class 13: $\sum_B C/6=5923256567364/6\times10^{12}=0.987209427894\ldots<1$ (blocks rounded up to $10^{-12}$), against the reviewed $59232565708/6\times10^{10}=0.98720942847$ (rounded up to $10^{-10}$).
2. **Every transport is an exact optimum.** Each of my 1,275,718 distinct transport problems closes with an exact dual certificate (potentials with $\lvert\varphi_u-\varphi_v\rvert\le w$ on every edge and dual value equal to the primal cost). So the numbers are the exact hereditary maxima over the stated superset of boundary data, and the reviewed feasible-flow costs agree with them to within rounding.
3. **Stencil, superset, flow, bit widths**: all four hold (E2–E5).

Scope, as the reviewed note states: the abstract Z2 specification in the W4F gauge at the single point $e^{2\beta}=47/40$. Nothing about SU(2), the dictionary of the block variables in a forest gauge (Lemma 116 for a forest), or the frozen-set closure needed by Corollary 2 of YM-DS1.

Changes requested: (a) record the compile command and state that `NDEBUG` was not defined, since every feasibility check in the checker is an `assert`; (b) the checker depends on Boost.Multiprecision, which should be named with its version in the note. Optional: assert $a_i\le1$ in `field()`; it holds (E3), but the code does not check it.

## Labels

- **verified** (pending the PI's reading of this review): the Z2 statement of the reviewed note: for every free class $k$ and every frozen subset, $\sum_{B\not\ni k}C^{w,P}(B,k)/6\le0.98720942847<1$ at $e^{2\beta}=47/40$ with the printed weights; two implementations in two languages by two model families, both exact.
- **reproduced**: the class-ceiling ratio $188790/186641$, the free-partner histogram $10{:}1,11{:}6,12{:}5,13{:}13,14{:}11,15{:}13$, the fixed-class list.
- **conjectured** (unchanged): the use of this certificate in YM-DS1 Proposition 1 and Corollary 2.

## Claims checked

| # | Claim of the reviewed note | Status |
|---|---|---|
| 1 | $e^{2\beta}=47/40$, $\tanh2\beta=609/3809$, $(620/49)\tanh(2\beta)/2=188790/186641>1$ | verified by an independent computation |
| 2 | 49 free classes, six plaquettes and eighteen partner incidences per link, histogram as above | verified by an independent computation (side 8) |
| 3 | 2604 pairs (free class, plaquette not containing it with a free partner of it) | verified; per row identical (47, 47, 42, ...); 3234 pairs if fixed partners are counted, the extra 630 have zero response |
| 4 | Side-four stencil suffices | verified on paper (E2) and by agreement with side eight |
| 5 | Field superset $h_i=f+u+v$ before, $f+u-v$ after, central sign free when truncated | verified on paper (E3); same model reimplemented |
| 6 | Weights $47^{(M+E)/2}40^{(M-E)/2}$, $M=5m+1$, parity | verified; asserted on every state |
| 7 | Feasible transport by exhausting supply and demand | verified by reading the code (E4); my flows checked by conservation against the original supplies |
| 8 | Bit widths: $47^{21}<2^{117}$, sums $<2^{121}$, $AB<2^{242}$, products $<2^{506}$ | verified (E5); asserted at run time in my program |
| 9 | Worst row $59232565708/6\times10^{10}<1$, class 13 | verified by an independent computation |
| 10 | 637,923 solves, 2219 cached patterns | not compared: my cache has a different key (E6) |

No error found; there is no counterexample to give.

## Evidence

### E1. The independent program

Registration `1e6b3076` (committed before the program existed; it records that I had read the note, the registration and the output, and not the checker). Program `Rust/exact-transfer/examples/ym_ds1rr_z2_exact_check.rs`, committed at `25bb3426` before its first run. Command, from `Rust/exact-transfer`: `cargo build --release --offline --example ym_ds1rr_z2_exact_check`, then run the binary. Output [output.txt](../ledger/evidence/YM-DS1rr/output.txt): 26 s, 0.6 GB, one core at nice 19; 12 top-level checks, 0 failures; all 49 rows agree in the registered sense; 0 dual failures; at most 15 augmentations per transport.

Differences of method from the checker: periodic side 8 (checker: 4); exact flows in my own fixed-width integers (checker: Boost `uint256_t`/`int512_t`); multi-source Bellman–Ford successive shortest paths on the undirected hypercube with signed edge flows (checker: Dijkstra with potentials on a source/sink network); an exact dual certificate on every solve (checker: feasibility only); round-up grid $10^{-12}$ (checker: $10^{-10}$); the maximum over sub-blocks and boundary data taken by exact cross-multiplication before one rounding per block; no use of the $v\to-v$ symmetry. Shared with the checker, by design: the weights (any positive weights are admissible, and the certificate is for these), the model of E3, and the forest list.

Agreement rule (registered): for each row, $100\times$(reviewed sum) $-$ (my sum) lies in $(-b,100b)$, $b$ the number of blocks of the row, which is what rounding the same exact block values up to $10^{-10}$ and to $10^{-12}$ allows. Observed: between $1589$ and $3436$ in units of $10^{-12}$ in every row, about $50$ per block, the mean rounding gap. The registered prediction "my sum/100 is at most the reviewed sum" is the same statement up to the $(-b,0]$ end, which did not occur.

### E2. Stencil

Relative to the base point of $k$, a free partner $e$ has base offset in $[-1,1]$ per coordinate, a plaquette $p\ni e$ has base offset in $[-2,1]$ and links in $[-2,2]$, an active link $i\in p$ is in $[-2,2]$, an other plaquette $q\ni i$ has links in $[-3,3]$. The tests "$k\in p$" and "$k\in q$" therefore never meet an offset $\pm4$, and the candidate plaquettes have four distinct offsets per coordinate. On a torus of side four no two relevant links or plaquettes are identified, and fixedness is a property of the class mod 2. So side four suffices, as the note says; side eight gives the same rows.

### E3. The field model and its superset

For $Q\subseteq B_p$ active and the other links fixed or frozen, the conditional density of $\sigma_Q$ is $\propto\exp(\beta\sum_{q\cap Q\ne\emptyset}\sigma_q)$. The plaquettes meeting $Q$ are $p$ and, for each $i\in Q$, the five other plaquettes of $i$. Two distinct links share at most one plaquette, so an other plaquette $q$ of $i$ meets $p$ only in $i$, contains no other link of $B_p$, and $k$ lies in at most one of them ($a_i\le1$). I asserted all three for every case; all hold. Hence the exponent is $\beta(s\prod_{i\in Q}y_i+\sum_ih_iy_i)$ with $s$ the product of the frozen links of $p$ ($+1$ if $Q=B_p$, since the other links of $p$ are then fixed), $k\notin p$ so $s$ does not depend on $k$, and $h_i$ the sum of the five signs. A sign with three fixed links is $+1$; a sign whose plaquette contains $k$ is negated by the flip of $k$; the others are $\pm1$. Treating all the latter as independent enlarges the set of boundary data, so the supremum over it bounds the true supremum from above. The maximum over $Q$ block by block covers every frozen set $P$ at once, and $\sum_{B\ni k}1=6$.

### E4. The checker's flow

`transport()` builds source arcs of capacity $a_iB-b_iA$ and sink arcs of capacity $b_iA-a_iB$, hypercube arcs in both directions with cost $w_j$ and capacity equal to the total supply, and augments along shortest paths (Dijkstra on reduced costs, potentials updated by the distances) until the supply is exhausted; it then asserts that all source and sink arcs are saturated and that $0\le\text{cost}\le AB\sum w$. The cost accumulated along the paths, including the negative cost of reversed arcs, is the cost of the final net flow; a flow that meets all supplies and demands decomposes into paths whose lengths are at least the weighted Hamming distance of their endpoints, so cost$/(AB)\ge W_1$. This is correct. All the checks are `assert`s, hence change (a).

### E5. Bit widths

$\log_2(47^{21})=116.65$; a normalizer is at most $16\cdot47^{21}<2^{120.7}$; a supply is below $2^{238}$ and the product $AB$ below $2^{242}$; the optimal cost is at most $AB\sum_iw_i<2^{242+22}$; cross products $<2^{506}$; the numerator of the rounding $<2^{298}$. The checker's types (`uint256_t` for capacities, `int512_t` for the signed running cost, `uint512_t` for comparisons) have room. My program asserts weights $<2^{117}$, normalizers $<2^{121}$, supplies $\le2^{242}$, costs $\le2^{300}$, and every multiplication against overflow; none fired.

### E6. Counts

My 1,275,718 solves are distinct keys (central sign, sorted triples of field before, field after, weight), without the $v\to-v$ symmetry; the checker caches per pattern of (weight, $f$, $a$) and halves by that symmetry. The two counts measure different things and were not compared.

## Conditions under which the claim holds

Z2 gauge theory with weight $\exp(\beta\sum_p\sigma_p)$ at $e^{2\beta}=47/40$; the W4F forest fixed to $+1$; plaquette blocks with unit weights; the printed positive link weights; the discrete metric. The result is a statement about this abstract specification. Its use for block variables needs Lemma 116 for a forest and the locality of the dictionary (YM-W4 E6), and its use in YM-DS1 Corollary 2 needs the frozen-set closure that the Codex review of YM-DS1 asks for; hereditary blocks over all frozen subsets, as certified here, are the sufficient hypothesis that review names.

## Not done / not checked

- The power iteration that produced the weights (irrelevant to validity) and the cache bookkeeping of the checker.
- No threshold in $\beta$: one point only, as registered. No monotonicity in $\beta$ is claimed.
- No SU(2) statement; DS2 is a separate review.

## Resume here

Done. If the PI wants a second point (for example the DS1 floating-point threshold 0.081607 bracketed exactly), the program takes the coupling through the two powers in `p47`, `p40` and runs in under a minute.
