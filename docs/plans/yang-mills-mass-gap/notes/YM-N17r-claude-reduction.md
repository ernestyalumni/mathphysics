# YM-N17r. Independent reduction of the two-layer pilots

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-N17r.md](../tasks/YM-N17r.md). Base: the registered design of [YM-N17](../ledger/evidence/YM-N17/design.md), commit `9ec9e1c3`. The design and the two raw pilot files were read, and this reduction was written and committed, before any reduction, verdict or post-run note of the author was opened (the blind version is commit `5ebf3800`). Status: the comparison with the author's reduction, added afterwards in the last section, finds agreement in every number and in the decision.

## Result

1. **Metadata, lengths and contiguity agree with the design.** Both files have $L=16$, $N_t=2$, $\beta=1.87331$, seeds $17001601$ (hot) and $17001602$ (cold), $2{,}048$ discarded updates, stride $4$ and $4{,}096$ readings; the indices run from $1$ to $4{,}096$ in order, and every value is finite with $|P|\le1$. The SHA-256 of both raw files agree with the run's manifest and with the hashes that the run script wrote after each run.
2. **The eight windows**, in readings, by the registered rule (paired normalized lags with covariances normalized by the number of pairs, closing before the first nonpositive pair or after a positive pair with upper lag at least $8\tau$, searched to lag $1{,}024$):

   | Start | $P$ | $\lvert P\rvert$ | $P^2$ | $P^4$ |
   |---|---|---|---|---|
   | hot | 57.32 (lag 172) | 6.87 (lag 32) | 5.84 (lag 28) | 4.08 (lag 26) |
   | cold | 31.66 (lag 102) | 5.54 (lag 26) | 5.33 (lag 26) | 4.31 (lag 26) |

   The lag in parentheses is the last lag included. Every window closes before a nonpositive pair and none on the condition on the upper lag, so the two readings of that condition (with the running estimate before or after the pair) give the same numbers. All eight are conclusive.
3. **The block length.** $\tau^*=57.32$ (the hot start's $P$), $16\tau^*=917.2$, so $B=1024>512$. By the design, production is not run.
4. **The two moment comparisons pass.** In eight contiguous blocks of 512 readings per start: $\langle P^2\rangle$ is $0.021914\pm0.000635$ (hot) and $0.021632\pm0.000759$ (cold), a difference of $0.28$ combined block standard errors; $\langle P^4\rangle$ is $0.000787\pm0.000029$ and $0.000771\pm0.000043$, a difference of $0.31$. Neither exceeds $4$; this gate gives no pilot hold.
5. **Capacity** (not reached, because the block gate fails first). Each pilot of $18{,}432$ updates took $22$ to $23$ s, $1.248$ ms per update. At $B=1024$ production would need $12\times(32{,}768+4\times32{,}768)=1{,}966{,}080$ updates, about $41$ minutes with the rate of $L=16$ applied to $L=10$ as well, so the deadline (with its reserve) would bind only for a start after 23:04 UTC.
6. **Branch decision: no production, because $B>512$.** The study stops at the pilot stage. No $g_4$ was computed from the pilots: the design excludes pilot readings from the estimate and does not use $g_4$ in its gates.

## Observations for a follow-on registration

The follow-on registration belongs to the principal investigator; these are observations, not a request to change the registered decision.

- The large time belongs to $P$ alone: $\tau(P)$ is five to ten times $\tau(|P|)$, $\tau(P^2)$ and $\tau(P^4)$. This is what slow flips of the sign of $P$ between the two center sectors would produce near the transition at $L=16$ (an interpretation, not tested here). The moment ratio $g_4=1-\langle P^4\rangle/(3\langle P^2\rangle^2)$ does not depend on that sign. A rule based on the observables that enter $g_4$, with $|P|$, would give $\tau^*=6.87$ and $B=128$ on these pilots; it was not the registered rule.
- An unregistered cross-check with the automatic window of Madras and Sokal ($c=8$, the routine `tau_int` of the crate) gives $\tau(P)=42.2$ (hot) and $22.9$ (cold), and again $B=1024$: the decision does not depend on the choice between the two estimators.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 6 | **reproduced** from the raw files by the registered rules, independently of the author, and in agreement with the author's reduction (last section) |
| The interpretation of $\tau(P)$ by sign flips | **conjectured** |

## Evidence

- Reducer: [`Rust/lattice-gauge/examples/n17_pilot_reduce.rs`](../../../../Rust/lattice-gauge/examples/n17_pilot_reduce.rs). The window, the block means and the block standard error are added to the crate's shared module `Rust/lattice-gauge/src/stats.rs` (`autocovariance`, `tau_int_paired`, `block_means`, `mean_and_standard_error`; `tau_int` now uses `autocovariance`, with the same arithmetic), with an oracle test on an AR(1) process in `Rust/lattice-gauge/tests/stats.rs` (both tests pass).
- Command, from `Rust/lattice-gauge`: `cargo run --release --example n17_pilot_reduce -- HOT_RAW COLD_RAW HOT_TIMING COLD_TIMING`, with the two raw files and the two timing logs of the run, which are kept outside the repository.
- Output: [ledger/evidence/YM-N17r/reduction.txt](../ledger/evidence/YM-N17r/reduction.txt). Hashes of the four inputs: [ledger/evidence/YM-N17r/raw.sha256](../ledger/evidence/YM-N17r/raw.sha256).

## Not done

- No production run and no $g_4$; nothing here bears on the seed.

## Comparison with the author's reduction (added after the blind commit)

Opened after `5ebf3800`: the author's pilot reduction of the run (produced by the reducer of commit `c9678777`) and the post-run note `notes/YM-N17-two-layer-pilot.md` of commit `adce7dd0` on the author's branch `ym/YM-N17-codex-two-layer`.

- **The eight windows agree to every printed digit**: hot $57.322122$, $6.871479$, $5.838104$, $4.077655$; cold $31.659649$, $5.540136$, $5.331195$, $4.313715$ (for $P$, $|P|$, $P^2$, $P^4$). The author's direct check of the first nonpositive pairs of $P$, lags $173$–$174$ (hot) and $103$–$104$ (cold), agrees with the last lags included here, $172$ and $102$.
- **The block length agrees**: $16\tau^*=917.15$, $B=1024$.
- **Both moment comparisons agree** in the means, the block standard errors and the differences: $P^2$ $0.02191369\,(0.00063473)$ and $0.02163213\,(0.00075880)$; $P^4$ $0.00078699\,(0.00002851)$ and $0.00077105\,(0.00004330)$; the author's four-combined-error limits, $0.00395710$ and $0.00020736$, are four times the combined errors here.
- **The raw hashes agree.**
- **The decision agrees**: no production. One point of wording only: the author's note calls the outcome a "HOLD at the preregistered pilot gate". The design reserves "pilot hold" for the moment comparison and states the block gate as "Do not run production if $B>512$"; the note itself says that the moment comparisons passed and that the block of $1{,}024$ readings exceeded $512$, so the record is accurate, and the label could name the block gate.
