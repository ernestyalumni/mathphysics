# YM-N20r. Independent reduction of YM-N20 at the native cell $n=6$

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 12, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignment 17 and the update of 19:39 UTC; local tracker 131). Packet: [tasks/YM-N20r.md](../tasks/YM-N20r.md). Base: the manifest anchor `ce26f460`. The reducer was written from three sources only: the registration `ledger/evidence/YM-N20/design.md` (`d9209483`), the frozen record format `format.md` (`f97c077a`) and the sealed blind list of the $80$ streams (SHA-256 `dbf3dea257a45627250912cc5ebab4be7ee40271e2b5b2a65e8129d6ac9bb767`). No producer reducer, frozen marginal, fit, pilot record or outcome of N20 was read before this note and its output were committed. The reduction is blind.

## Result for $n=6$, $\beta=2.3898$

1. **Inputs.** All $80$ streams agree with the blind list. They comprise stage 1 ($8$ Haar and $8$ interacting), stage 2 ($8$), stage 3 ($8$), stage 4 ($16$ Haar) and stage 5 ($32$). Every header has the registered seed $6202600000+10^6n+10^5c+1000s+j$, start, warm-up, draw count and stride. Every record has $76+8n^3$ bytes and its registered update counter, and every value is finite.
2. **Marginals.** Interacting: $m=0.8958846177$, $u=-6.615\times10^{-6}$, $v_s=18.8247$. Haar: $m=0.5293577763$, $u=-3.610\times10^{-6}$, $v_s=9.2494$.
3. **Fits** on the four stage-2 pairs, in the registered grid order:
   - joint instrument: clipped winding, $a=\frac32$, $b=\frac18$, training mean $W=0.93836$;
   - winding-only comparator: clipped, $a=\frac32$, $b=0$, training mean $W=0.94088$.

   Neither is trivial.
4. **Pilot.** There are $32$ estimates: the joint and comparator weights per pair, and three diagnostics per chain. None is constant or censored at lag $128$. The largest is $3.03$, a diagnostic, so $B=32$, with $1024$ production draws and $4096$ warm-up units. The cell is eligible.
5. **Nulls and diagnostics.** All of these pass:
   - Haar null: joint $\bar W=1.0519$ ($0.0094$), $\bar S=+0.0084$ ($0.0087$); comparator similar; crossed prevalence $0.506$;
   - product null: joint $\bar W=1.0597$ ($0.0049$), $\bar S=+0.0038$ ($0.0053$); crossed prevalence $0.524$;
   - all five hot–cold contrasts.
6. **The primary estimate.** The joint mean weight is $0.95568064$, with $\mathrm{SE}=0.00355026$, so the interval is $[0.94218964,0.96917164]$. The half-width $0.01349$ exceeds the registered $0.006$: **the precision gate fails.**
7. **Classification: INCONCLUSIVE (gates)**, on the primary line and on the descriptive $\frac1{80}$ line. The whole interval lies below $e^{-1/45}=0.97802287$; its upper end is $0.00885124$ below the line, that is $2.49$ reported standard errors, and the central estimate is $6.29$ standard errors below it. (Corrected on December 12, 2026: the first version of this item gave the distance of the upper end as $2.5\times10^{-3}$, an arithmetic error found by the author's closeout; the classification is unchanged.) The design says that a gate failure gives an inconclusive result "even when a central estimate crosses the line", so no exclusion is declared.
8. **Descriptive comparisons.** The winding-only comparator gives $\bar W=0.95776$ with interval $[0.94523,0.97029]$. The paired difference, joint minus winding, is $-0.00208$ with interval $[-0.00419,+0.00003]$. The prediction that the joint weight lies below one holds. The training fit is at least as good for the joint instrument ($0.93836$ against $0.94088$), as predicted.

## Reading

The registered sample at $B=32$ (16 pairs of $1024$ draws) was too small for the registered precision. With $\mathrm{SE}\approx0.0036$, the gate $0.006$ would need roughly $(0.0135/0.006)^2\approx5$ times as many draws. The data point strongly toward a weight below $e^{-1/45}$ on this box. If confirmed with the registered precision, that would exclude the seed at $\frac1{45}$ on this finite regulator under the statistical model. That is a prospective question for a new registration. This reduction does not reclassify the cell.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 8 | **reproduced** blind by a second model family; comparison with the author's reduction pending |
| The reading | a reading; the sample-size estimate is arithmetic, not a registration |

## Evidence

- Reducer: [`ledger/evidence/YM-N20r/reduce_claude.rs`](../ledger/evidence/YM-N20r/reduce_claude.rs), standard-library Rust with `zstd -dc`. Usage: `reduce_claude RAW_DIR 6`. It runs in under one second.
- Output: [reduction-n6.txt](../ledger/evidence/YM-N20r/reduction-n6.txt); hashes of the $80$ inputs: [raw-n6.sha256](../ledger/evidence/YM-N20r/raw-n6.sha256).

## Comparison with the author's reduction (added after the commit `31ba663e`)

Opened afterwards: the author's primary output `primary-n6.txt` of the run.

- **Every estimate agrees.** The joint mean weight $0.955680639926$, its error $0.003550262477$ and the interval $[0.942189642513,0.969171637339]$ agree, and so do the winding-only comparator, the paired difference, both product nulls, the crossed prevalence $0.523620605469$, the five hot–cold differences, the gate outcomes (Haar passes, precision fails) and the classification INCONCLUSIVE_GATES on both lines.
- **One difference of reading, without effect.** The hot–cold limits of the author are slightly larger ($0.02859$ against $0.02790$ for the joint weight, $0.02713$ against $0.02593$ for the comparator). The author applies the error envelope of the design (the largest of the pair and batch errors) to each start group; this reduction used the standard error of the group's pair means. The design's words "combined independent-group standard errors" admit either reading. Both pass by a factor of more than twenty.

No defect was found.
