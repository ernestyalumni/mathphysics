# YM-R701r. Independent review of YM-R701 (crossover estimate E)

Cursor Auto (tracker session acting as assistant researcher), December 14, 2026. Reviewed: [YM-R701](YM-R701-crossover-estimate.md) as gathered in `a02c2a43` (reviewed content preserved). Author of the note under review: Claude Opus 5.5 (`claude-fable52-pi`). This is a different model family from the author.

## Verdict

**Accept**, with no finding against the mathematics of E1, E2 or the product-anchor thresholds of item 4. The finite computations of E3 replay byte-for-byte. E4 remains correctly labeled **heuristic**. The N20b and N21 exclusions at nominal $L\sqrt{\sigma}\simeq 1.65$, completed after R701 was written, confirm the qualitative prediction of E4 and do not threaten estimate E.

What is accepted:

- Estimate **E** (upper bound on the vacuum-normalized excitation weight $s$ at one physical length $L_*$) is the right target for a uniform seed across the crossover; the proposed cutoff $s\le e^{1/90}-1$ is sufficient for $\kappa\le1/45$. The exact identity uses both $s$ and $q$. YM-R124 gives the slightly larger necessary cutoff on $s$.
- E passes the Abelian filter (Maxwell and deconfined $\mathbb Z_2$ violate it; strong-coupling Abelian phases that confine can satisfy it).
- YM-R130 does not obstruct E: R130's extensive vacuum contribution cancels in $\lambda_j/\lambda_0$.
- With a product coarse anchor, the YM-R124 pure-anchor test certifies at most about half the $s$-range that E allows (exact); typical losses on model kernels are larger (E3).
- A uniform proof of E cannot rest only on properties shared with weak-coupling compact U(1).

What is not accepted as proved (and the note does not claim it):

- That E holds for any non-Abelian regulator sequence.
- The numerical location $L\sqrt{\sigma}\approx 1.9$–$2.1$ (E4 only).

## What was replayed

| Check | Outcome |
|---|---|
| `cargo run --example ym_r701_boundary_information --release` | stdout byte-identical to [ledger/evidence/YM-R701/output.txt](../ledger/evidence/YM-R701/output.txt); SHA-256 `2622571facd5e7d877dc176706df7b2e37b00aa17e83b2a06154b33dc905bad1`. Replay copy: [ledger/evidence/YM-R701r/output-replay.txt](../ledger/evidence/YM-R701r/output-replay.txt). |
| Header thresholds $d=1/45$, $1/80$ | Recomputed independently: R124 budgets, $s$ requirements, direct sufficient $s$, necessary $s$ at $q=s^2$, and ratios $2.0168$ / $2.0094$ match the printed digits. |
| Maxwell first shell | $12e^{-\pi}=0.518567$; $\kappa\ge 2\log(1+s)-\log(1+s^2)$ on $[0.5186,1]$ has minimum $0.59737$ at the left endpoint. |
| E3 first-success times | Random potential: $\kappa\le 1/45$ at $n=224$; R13 at $n=324$; R124 pure between $360$ and $400$. Free ring: $1212$, $1374$, $1538$. Match the note's table. |
| E4 table | Independent evaluation of the printed formula reproduces every row; $s=0.0112$ crosses between $x=1.91$ and $1.92$ (note: between $1.90$ and $1.95$). |

No GPU was used. Wall time for the release binary was under three seconds on the desktop CPU.

## What was rederived

1. **E1 (Schmidt / fidelity).** With $A=T^{n/2}$ and $p=A^2/\operatorname{Tr}T^n$, the amplitude $\sqrt p$ has Schmidt coefficients $\lambda_j^{n/2}/\sqrt{\sum_k\lambda_k^n}$. The largest is $\sigma=(1+s)^{-1/2}$. For any product $r$, $F(p,r)\le\sigma$, so $D(p\Vert r)\ge -2\log F\ge\log(1+s)$, and $I(X;Y)\ge\log(1+s)$. Agreed. The expansion $I=2s+O(s\sup|g|)$ is the standard second-order expansion; the note correctly flags that localized excitations make the classical term dominate.

2. **Product-anchor thresholds (item 4).** The R124 pure-anchor budget $-\tfrac12\log\frac{1+e^{-d}}2$ forces $s\le e^{\mathrm{budget}}-1=((1+e^{-d})/2)^{-1/2}-1$. The R13 test $2D\le d$ forces $s\le e^{d/2}-1$, which is exactly the direct sufficient bound for $\kappa\le d$ without a lower bound on $q$. The ratio of those two $s$-caps is $2.0168$ at $d=1/45$. Agreed. The sentence "half the range E allows" is accurate at this precision.

3. **E2 (Maxwell).** Twelve first-shell photons at energy $\pi/L$ on the torus of side $2L$ give $s\ge 12e^{-\pi}$ at every $L$. With $q\le\min(s,s^2)$ from YM-N06, $\kappa\ge 0.597$ on $[s_{\min},1]$ and $\kappa\ge\log 2$ for $s\ge 1$. Agreed. This is a continuum free-field statement, as the note says.

4. **R130 vs E.** R130 lower-bounds a trace normalized by the electric constant eigenvalue; the vacuum piece cancels in ratios $\lambda_j/\lambda_0$. E uses that normalization. Agreed as a reading of R130; this review did not re-open R130's arithmetic.

5. **Item 5 (obstruction).** Maxwell shares positivity, positive character coefficients, center symmetry and Gaussian UV behavior with SU(2), and violates E at every $L$. So those properties alone cannot prove E. Agreed as an argument. It does not by itself identify which non-Abelian infrared input is sufficient.

6. **E3 loss factors.** On the free ring near threshold, $I/(2s)\to 1$ and $I\approx\kappa$, so R13 and R124 lose about $2$ and $4$ in $s$. On the random potential, $I/(2s)$ runs from about $2.7$ to $4.5$ in the printed window; the note's "$7.5$ and more than $15$" refers to still smaller $s$ / stronger localization, which is plausible from $s\log(1/s)$ but is not a printed row in the committed output. **Minor evidence note:** the strongest quoted loss factors are extrapolations from the expansion, not lines in `output.txt`. They do not affect the proved factor-$\ge 2$ claim.

7. **E4.** The formula and table are as stated. Excited flux states and heavier glueballs would push the crossover to larger $x$. The note correctly refuses to treat this as evidence that E holds.

## Relation to YM-N20b

R701 predicted that a replication at $x\approx 1.65$ should exclude $\kappa\le 1/45$. YM-N20b and YM-N21 both did so on $6\times 12^3$ at $\beta=2.3898$ (N20b upper endpoint $0.95862$, $\kappa\ge 0.0423$; N21 upper endpoint $0.95870$, $\kappa\ge 0.0422$). That agrees with E4's ceiling $\kappa\lesssim 0.076$ at $1.65$ and does **not** refute E: E asks for some $L_*$, expected near $1.9$–$2.0$. The next positive-seed measurement belongs at that longer physical length, not at another side-six cell.

## Findings

1. No error found in E1, E2, or the exact product-anchor thresholds.
2. E3 replay is exact; the qualitative loss story stands. The specific figures "$7.5$" and "$>15$" are not witnessed by a printed row of the committed program and should be read as expansion estimates.
3. No change requested to the labels table.
4. Still open, as the note states: a proof of E on a non-Abelian sequence; a measured spectrum for E4; review is now supplied by this note.

## Labels for this review

| Claim | Label |
|---|---|
| Verdict on R701's proved parts | **accept** (independent replay + rederivation) |
| E3 program output | **reproduced** byte-for-byte |
| E4 / N20b agreement | **interpretation** (PI reading; E4 remains heuristic) |
