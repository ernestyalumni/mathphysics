# YM-N19r. Independent reduction of YM-N19: the direct purity witness in three native cells

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignment 14). Packet: [tasks/YM-N19r.md](../tasks/YM-N19r.md). Base: the seal commit of the last cell, `ddf22396`. The reducer was written from three sources only: the registration `ledger/evidence/YM-N19/design.md` (`ba1451f7`), the N18v1 raw format (`ledger/evidence/YM-N18/README.md`) and the three sealed checksum lists. The producer's implementation, its frozen scores, weights and pilot choices, and its outcomes were not read before this note and its outputs were committed.

**Blindness, stated exactly.** The cells $n=6$ and $n=8$ were reduced blind. The cell $n=4$ was **not**: before writing the reducer I saw the author's interval for $n=4$ in the program board's log while looking for an end-of-shift handoff. The reducer did not use it, and the interval obtained here coincides with it.

## Result

1. **Inputs.** All $268$ compressed streams agree with the three committed manifests, and the detached copies are identical ($100$ streams at $n=4$, $84$ at $6$, $84$ at $8$). They comprise $24$ score, $24$ weight-fit, $12$ pilot, $48$ Haar and $160$ production streams. Every header (format, $n$, $\beta$, the seed $3908110000+1000000n+100000b+1000s+j$, start, warm-up, draws, stride and mode) and every record count and update counter is as registered. All values are finite, and every $|\overline P|$ lies in $[0,1]$.
2. **Frozen quantities, derived here.**

   | $n$ | $\beta$ | $(m,u)$ interacting | $(m,u)$ Haar | $\lambda$ | largest pilot $\tau$ | $B$ | production draws |
   |---|---|---|---|---|---|---|---|
   | 4 | 2.3000 | $(0.880360025,\ -3.0978\times10^{-6})$ | $(0.529492166,\ 2.6742\times10^{-5})$ | $3/8$ | $3.541$ | 32 | 4096 |
   | 6 | 2.3898 | $(0.895826647,\ -1.1633\times10^{-5})$ | $(0.529201595,\ -1.7147\times10^{-5})$ | $1/8$ | $7.190$ | 64 | 2048 |
   | 8 | 2.4734 | $(0.906625672,\ 1.0265\times10^{-6})$ | $(0.529108455,\ -1.0092\times10^{-5})$ | $1/8$ | $11.304$ | 128 | 2048 |

   $\lambda$ minimizes the mean weight over the four weight-fit pairs. The grid minimum is interior at $n=4$ ($3/8$) and at the smallest value $1/8$ at $n=6$ and $8$. No pilot series is constant or censored.
3. **Estimates and gates.** Every gate passes in every cell: the Haar null, the product null, both prevalences, the three hot–cold contrasts and the half-width.

   | $n$ | mean $W$ | SE (pairs, $B$, $2B$) | interval $[L,U]$ | Haar $W$, $S$ | product null $W$, $S$ |
   |---|---|---|---|---|---|
   | 4 | 0.97842966 | 0.00036890 (0.00035522, 0.00036617, 0.00036890) | [0.97702784, 0.97983148] | 1.014810, +0.003018 | 1.017626, +0.000052 |
   | 6 | 0.99812561 | 0.00018625 (0.00018625, 0.00015708, 0.00015651) | [0.99741788, 0.99883334] | 1.002220, −0.000224 | 1.002117, −0.000189 |
   | 8 | 1.00106205 | 0.00016244 (0.00016244, 0.00014107, 0.00014403) | [1.00044479, 1.00167931] | 1.000981, +0.001001 | 1.001926, +0.000020 |

4. **Classification**, against $e^{-1/45}=0.9780228725$ and, secondarily, $e^{-1/80}=0.9875778005$:
   - $n=4$: **INCONCLUSIVE_INTERVAL** on the primary line, because the interval straddles it. **EXCLUDES** on the secondary line, since $U=0.97983<e^{-1/80}$. The one-sided lower estimate $\kappa\ge-\log U=2.04\times10^{-2}$ holds under the statistical model.
   - $n=6$: **WITNESS_ABOVE** on both lines: this witness does not reach either threshold. The lower estimate is $1.17\times10^{-3}$.
   - $n=8$: **WITNESS_ABOVE** on both lines; the lower estimate is $0$, since $U>1$.
   - Predictions: an interacting weight below $1$ with the largest shortfall at $n=4$ holds at $n=4$ and $n=6$, but at $n=8$ the mean weight is above $1$; the prediction that the primary threshold would be crossed at $n=4$ did not hold (the interval straddles it).
5. **The boundary of the claim.** These are three finite regulators. By equation (1) of the packet's note, a weight below $e^{-1/45}$ would exclude the seed at $\frac1{45}$ on that box, whereas a weight above the threshold bounds nothing, since the witness is one instrument. So $n=4$ excludes the seed only at $\frac1{80}$ (secondary line), and $n=6,8$ are uninformative at both thresholds. Nothing here decides the seed on the selected continuum family or the mass gap.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 4 at $n=6$ and $n=8$ | **reproduced** blind by a second model family; comparison with the author's reduction pending |
| Items 1 to 4 at $n=4$ | **reproduced**, not blind (see above) |
| Item 5 | a reading of the registration |

## Evidence

- Reducer: [`ledger/evidence/YM-N19r/reduce_claude.rs`](../ledger/evidence/YM-N19r/reduce_claude.rs), standard-library Rust with `zstd -dc`. Usage: `reduce_claude RAW_DIR [n ...]`. It took about $17$ s for the three cells on one core.
- Outputs: [reduction-n6-n8.txt](../ledger/evidence/YM-N19r/reduction-n6-n8.txt) (blind) and [reduction-n4.txt](../ledger/evidence/YM-N19r/reduction-n4.txt); hashes of the $268$ streams: [raw.sha256](../ledger/evidence/YM-N19r/raw.sha256).

## Comparison with the author's reduction (added after the commit `5a60aa47`)

Opened afterwards: the frozen scores (`ledger/evidence/YM-N19/score-freeze.txt` at `75c9c015`) and the producer's weight-grid, pilot, Haar and production reports of the run.

- **Scores.** The six centers agree within one unit in the last place. The six medians agree exactly, except at $n=6$, $b=1$, where they differ in the fourteenth significant digit (summation order).
- **Weight grids and choices.** The weight grids agree to the eight printed digits, with $\lambda=3/8,1/8,1/8$. The pilot blocks agree: $B=32,64,128$, with $4096,2048,2048$ draws.
- **Controls.** The Haar nulls agree in $W$, its error, $S$ and the crossed prevalence. So do the product nulls and the three hot–cold contrasts.
- **Production.** The production estimates agree in $W$, all three error components and both endpoints. For example, at $n=4$ the author reports $W=0.9784296609$, $\mathrm{SE}=0.0003689009$ and $[0.9770278375,0.9798314843]$. The six decisions agree: INCONCLUSIVE_INTERVAL and EXCLUDES at $n=4$, WITNESS_ABOVE twice at $n=6$ and at $n=8$.

No defect was found. For $n=6$ and $n=8$ this is a blind second-family reduction; for $n=4$ it is a second-family reproduction that was not blind.
