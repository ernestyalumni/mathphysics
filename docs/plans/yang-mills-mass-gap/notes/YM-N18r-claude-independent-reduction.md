# YM-N18r. Independent reduction of YM-N18: neutral boundary information at $\beta=2.3$

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-N18r.md](../tasks/YM-N18r.md). Base: the sealed manifest commit `c2b46188` (registration `815a563f`, score freeze `7b2fb292`, pilot and block freeze `f087f54d`, sampler `78387021`). Only `design.md`, the raw format (`README.md`) and the raw checksums were read before the reducer was written and run. The frozen score parameters and pilot choices were read after the reducer had derived its own. The producer's reducer, production numbers and disposition were not read before this note and its output were committed (the blind version is commit `12be54b8`). Status: the comparison with the author's reduction, added afterwards in the last section, finds agreement in every number and in both classifications.

## Result

1. **Inputs.** All $120$ compressed streams agree with the committed manifest `raw-manifest.sha256`. The detached manifest is identical, with SHA-256 `575b395a0894d15232afc30230c908c1dbec5060f4b59bcd8a6b98fe7c0e42b5`. The streams are: $16$ training, $8$ pilot, $32$ Haar control and $64$ interacting production chains. Every header has the registered seed $3402110000+1000000n+100000b+1000s+j$, start, warm-up, draw count, stride and mode. Every record count and cumulative update count is as registered, every feature is finite, and every $|\overline P_{\rm time}|$ lies in $[0,1]$, or is the sentinel $-1$ in training.
2. **The frozen score.** It was derived here from the training chains, with $m$ the mean over all observations and blocks of chains 0 and 1 and $u$ the midpoint of the two central synchronized products of chains 2 and 3. It agrees with the frozen decimals. The centers agree within one unit in the last place. The medians agree within a relative $4\times10^{-13}$, which is summation order: $u=-1.51999867452632619\times10^{-5}$ ($n=4$) and $2.8138195172341\times10^{-6}$ ($n=6$) at $\beta=2.3$, with $m=0.880849855540873$ and $0.879405394417753$. The analysis below uses the frozen decimals. Every printed result is identical with the derived parameters.
3. **The pilots.** All twenty autocorrelation estimates agree with the frozen pilot record to the six printed digits. They use the biased covariance and pairs of lags up to lag $256$. At $n=4$ the largest is $3.215$, so $B=32$; at $n=6$ the largest is $1.082$, so $B=16$. Both sizes are eligible, with $M=1024$ draws and $2048$ warm-up units.
4. **The estimates and the gates** (pair means of $D$ averaged over all time origins; standard error the largest of the pair, $B$ and $2B$ estimates; multiplier $3.5$):

   | | $n=4$ | $n=6$ |
   |---|---|---|
   | $\hat v$ | $+0.106613$ | $+0.030497$ |
   | SE (pairs, $B$, $2B$) | $0.003538$ ($0.003538$, $0.002782$, $0.002839$) | $0.002443$ ($0.002022$, $0.002406$, $0.002443$) |
   | interval | $[+0.094229,+0.118997]$ | $[+0.021947,+0.039047]$ |
   | half-width $\le0.025$ | $0.012384$: passes | $0.008550$: passes |
   | Haar control $\hat v_0$ (SE$_0$), crossed prevalence | $-0.005981$ ($0.008056$), $0.4622$: passes | $-0.007406$ ($0.007187$), $0.4898$: passes |
   | product null $\hat v_{\rm null}$ (SE) | $+0.000641$ ($0.003059$): passes | $+0.000224$ ($0.002793$): passes |
   | matched / crossed prevalence | $0.6281$ / $0.5215$: passes | $0.5178$ / $0.4873$: passes |
   | hot–cold: $D$, block feature, $\lvert\overline P\rvert$ | $-0.0122$, $-0.0001$, $-0.0014$: pass | $-0.0020$, $-0.0000$, $-0.0001$: pass |

5. **Classification** (every gate passes at both sizes). The primary threshold is $\sqrt{B(d,0)/2}=0.0525580$ at $d=\frac1{45}$, with $B(d,0)=-\frac12\log\frac{1+e^{-d}}2$.
   - $n=4$: the lower endpoint $0.0942$ exceeds the threshold. *The registered event statistically exceeds the largest swap-based allowance on this box.* It also exceeds the secondary thresholds: the product-reference allowance $\sqrt{d/4}=0.0745$ at $d=\frac1{45}$, and both allowances at $d=\frac1{80}$ ($0.0395$ and $0.0559$). The one-sided lower estimate of the discarded relative entropy is $2v_{\rm low}^2=1.776\times10^{-2}$, more than three times $B(\frac1{45},0)=5.52\times10^{-3}$.
   - $n=6$: the upper endpoint $0.0390$ lies below the threshold. *The registered positive-direction event did not reach the budget.* It is also below all three secondary thresholds, the closest being $0.0395$ at $d=\frac1{80}$. The one-sided lower estimate is $9.63\times10^{-4}$. This is no upper bound on the discarded entropy.
   - The prediction of a larger $v$ at $n=4$ than at $n=6$ holds.
6. **The boundary of the claim.** These are two finite boxes, $8^3\times4$ and $12^3\times6$, at one bare coupling, $\beta=2.3$, with boundaries a half-period apart. The class tested is reconstruction conditioned only on the three spatial winding signs, the center sectors. On the box $n=4$ the neutral, center-invariant information in one frozen event between the two boundaries already exceeds the budget that such a reconstruction would have to meet; a reconstruction retaining neutral information is not tested. On the box $n=6$ the event does not show an excess, and a small score bounds nothing from above. Neither result establishes or refutes the seed, as the design states.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 5 | **reproduced**: an independent reduction from the design and the raw streams, by a second model family, with the frozen parameters and pilot choices rederived, in agreement with the author's reduction (last section) |
| Item 6 | a reading of the design |

## Evidence

- Reducer: [`ledger/evidence/YM-N18r/reduce_claude.rs`](../ledger/evidence/YM-N18r/reduce_claude.rs), standard-library Rust, compiled with `rustc -O --edition=2021`; it calls the external `zstd -dc`. Usage: `reduce_claude RAW_DIR [FROZEN_PARAMETERS]`.
- Outputs: [with the frozen parameters](../ledger/evidence/YM-N18r/reduction-frozen-parameters.txt) (the registered analysis; the parameter file is [frozen-parameters.txt](../ledger/evidence/YM-N18r/frozen-parameters.txt)) and [with the derived parameters](../ledger/evidence/YM-N18r/reduction-derived-parameters.txt); hashes of the $120$ streams: [raw.sha256](../ledger/evidence/YM-N18r/raw.sha256).
- Runtime: under two seconds on one core.

## Comparison with the author's reduction, and the claim (added after the blind commit)

Opened after `12be54b8`: the author's production and control reports of the run (`production-4.txt`, SHA-256 `20b3a9124d41de7cf5c70f31ce65b065dd140278819ee2bbafc2abb59e190c31`; `production-6.txt`, `f082b7fe2d66533d39dc4f46292cef79112e27ff8c754f5c29208e64eee1f51c`; `haar-4.txt`, `haar-6.txt`), the results note of commit `63d9331b`, and the claim in `notes/YM-N18-neutral-information.md` at `c2b46188`.

- **Every number agrees.** $\hat v=0.106613159$ and $0.030497233$; the three error components ($0.003538195$, $0.002781620$, $0.002839212$ and $0.002022364$, $0.002406298$, $0.002442888$); the intervals; the crossed prevalences $0.521484375$ and $0.487314860$; the Haar controls ($-0.005981445$ with $0.008055980$, $-0.007405599$ with $0.007186713$); the product nulls ($0.000640869$ with $0.003058852$, $0.000223796$ with $0.002792528$); the hot–cold contrasts; the four comparisons per size (all exceed at $n=4$, all below at $n=6$); and the entropy lower estimates $0.0177583888$ and $0.0009633526$. The author's product-reference allowance is $d/2$, as read here.
- **The claim is correctly bounded.** The argument of the note was checked. The center cuts act transitively on the three winding signs, are symmetries of the full law and leave center-neutral measurements unchanged, so $A$ is independent of $U$ in the one-boundary marginal. The chain rule shows that the true coarse law with the true sign-conditional marginals minimizes the forward entropy among separate sign-fiber reconstructions; the residual terms are nonnegative. That minimizer induces $p_Ap_B$ on $(A,B)$. Data processing and Pinsker ($D\ge2\,\mathrm{TV}^2\ge2v^2$) give the lower bound. The results note restricts the conclusion as item 6 here does. On the box $n=4$ it constrains only reconstructions conditioned solely on the three winding signs. An event below its threshold bounds nothing from above. The seed is not decided.

No defect was found in the data, the reduction or the statement of the claim. With this second-family reduction, the result of YM-N18 is established in the sense of the program's measurement rule.
