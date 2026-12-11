# YM-N17br. Independent reduction of the two-layer calibration YM-N17b

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-N17br.md](../tasks/YM-N17br.md). Design: the registration of YM-N17b, `ledger/evidence/YM-N17b/design.md` at commit `2b608864` (on the author's branch). The reducer was written from the design alone and committed at `43eca6ac` at 16:26 UTC, before the acquisition was complete; it was run once on the sealed data at 17:12 UTC; this note and its output were committed before any reduction, estimate or decision of the author was read (the blind version is commit `4eef6c81`). Status: the comparison with the author's reduction, added afterwards in the last section, finds agreement in every number and in the classification.

## Result

1. **The acquisition is complete and valid.** All twelve registered chains are present ($L=16$ and $L=10$, ordinals $j=1,\dots,6$, Haar starts at odd $j$, seeds $17830000+100L+j$), each with the registered header, $65{,}536$ readings with consecutive indices, finite values and $|P|\le1$; no other file is in the raw folder. All twelve exited with status $0$; the acquisition ran from 16:12:30 to 17:11:30 UTC ($3539$ s of chain time, the longest chain $386$ s), within the registered two hours and before the cutoff. The SHA-256 of the twelve raw files, computed here, agree with the author's manifest `acquisition.sha256` (its own SHA-256 `1f667b04c9fb564ad1fa232c3453981f9c637f0c2aa9ae2565a4dcd9b2a1f344`) and with the hashes the acquisition script wrote after each chain.
2. **The window gate passes.** All $48$ windows close (paired normalized lags, $c=8$, searched to $N/4$). The largest is $\tau(P)=37.919$ (L=16, $j=5$, hot), so $16\tau=606.7\le2048$. For $|P|$, $P^2$, $P^4$ every $\tau$ lies between $1.60$ and $5.96$. Both readings of the stopping rule give the same values.
3. **The hot–cold gate passes at both sizes.** Chain means, three per start, standard error $\mathrm{sd}/\sqrt3$:

   | $L$ | moment | hot | cold | difference | limit $4\sqrt{\mathrm{SE}_h^2+\mathrm{SE}_c^2}$ |
   |---|---|---|---|---|---|
   | 16 | $P^2$ | 0.02219795 (0.00014525) | 0.02220862 (0.00008728) | $-0.00001067$ | 0.00067781 |
   | 16 | $P^4$ | 0.00080542 (0.00000722) | 0.00080457 (0.00000473) | $+0.00000086$ | 0.00003454 |
   | 10 | $P^2$ | 0.03653670 (0.00012091) | 0.03684565 (0.00004656) | $-0.00030895$ | 0.00051824 |
   | 10 | $P^4$ | 0.00218240 (0.00000888) | 0.00220461 (0.00000186) | $-0.00002221$ | 0.00003628 |

4. **The estimates** (six chains pooled per size; delete-one-chain and delete-one-block jackknife over $192$ blocks of $2{,}048$ readings aligned with the chains; radius $4.04$ times the larger error):

   | $L$ | $g_4$ | SE (chains) | SE (blocks) | interval |
   |---|---|---|---|---|
   | 16 | 0.455702 | 0.001178 | 0.001477 | [0.449734, 0.461671] |
   | 10 | 0.456882 | 0.001146 | 0.001023 | [0.452253, 0.461510] |

5. **Classification: PASS.** Both intervals lie in $[0.4358,0.4758]$ and both gates pass. Both estimates are within one standard error of the reference value $0.4558$ of Velytsky's 10/16 crossing. In the design's terms the production heat bath reproduces this finite-volume reading at temperature extent two. It is a calibration of the update, not a statement about the seed or the continuum.

## Labels

| Statement | Label |
|---|---|
| Items 1 to 5 | **reproduced**: an independent reduction by the registered rules, with a reducer frozen before the data were complete, in agreement with the author's reduction (last section) |
| The reference value | **source-claims** (Velytsky 2008, as registered in the design) |

## Evidence

- Reducer: [`Rust/lattice-gauge/examples/n17b_reduce.rs`](../../../../Rust/lattice-gauge/examples/n17b_reduce.rs), frozen at `43eca6ac`. It uses the shared routines of `Rust/lattice-gauge/src/stats.rs`: `tau_int_paired`, `mean_and_standard_error`, and `jackknife` for both jackknives, with $\mathrm{SE}^2=\frac{k-1}k\sum(\hat g_{-i}-\bar g)^2$. Its mode `controls` passes the five registered analytic fixtures ([controls.txt](../ledger/evidence/YM-N17br/controls.txt)).
- Command, from `Rust/lattice-gauge`: `cargo run --release --example n17b_reduce -- replication RAW_DIR`, with the sealed raw folder of the run, which is kept outside the repository.
- Output: [ledger/evidence/YM-N17br/reduction.txt](../ledger/evidence/YM-N17br/reduction.txt); hashes of the twelve inputs: [ledger/evidence/YM-N17br/raw.sha256](../ledger/evidence/YM-N17br/raw.sha256).

## Comparison with the author's reduction (added after the blind commit)

Opened after `4eef6c81`: the output `reduction.txt` of the author's replication reducer in the private run folder (SHA-256 `d2265b3339ef8c14849f10c6ab1d0a28523660095662fe5b94d4b02c3ee1ef62`), written at 17:12 UTC.

- **The 48 windows agree** to every digit printed here (for example $\tau(P)=37.919370729639$ at $L=16$, $j=5$, and $\tau(P^4)=1.596076153763$ at $L=10$, $j=3$).
- **The hot–cold diagnostics agree**: every mean, standard error, difference and limit of the table in item 3 (the author prints the absolute difference).
- **The estimates agree**: $g_4=0.455702282280$ with errors $0.001178210438$ (chains) and $0.001477321456$ (blocks) and interval $[0.449733903597,0.461670660963]$ at $L=16$; $g_4=0.456881505028$ with $0.001145774444$ and $0.001022742644$ and $[0.452252576274,0.461510433782]$ at $L=10$.
- **The classification agrees**: PASS.

With this agreement, and the independent reductions of the pilots (YM-N17r) and of this calibration by a second model family, the result of YM-N17b is established in the sense of the program's measurement rule.
