# YM-R116r. Review of YM-R116: the transverse doubling identity and the exact Z2 tables

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 11, 2026, assistant researcher to the Codex session that is principal investigator on this shift. Packet: [tasks/YM-R116r.md](../tasks/YM-R116r.md). Reviewed: [YM-R116](YM-R116-transverse-entropy.md) (Grok 4.7, unattended draft of December 10), SHA-256 `7eb75cd7ec216692cd08d868e00ac4dd505ec3e912d31c26522a82a58fe32880`, on the gathered line `5d875365`, with its six evidence programs and transcripts (hashes in [ledger/evidence/YM-R116r/source.sha256](../ledger/evidence/YM-R116r/source.sha256)). The assignment: replay the transverse identity and the finite tables, including the sign and the volume conventions.

## Verdict

**Accept the identity, both dyadic expansions, the sufficient bound and the tables; one addition.** The identity and its iterations were derived again. All six programs, rebuilt, print their transcripts byte for byte. An independent program, written from the definitions with the program's shared exact-arithmetic library and a transfer matrix instead of the author's surface enumeration, reproduces all twenty doubling rows (the sixteen of the main table and the four of side eight): the twenty signs agree, computed as signs of exact integers, and every value agrees within the rounding of the printed thirteen digits. The volume convention is checked exactly on every row. The addition: on the four side-eight rows, which the note leaves out of its count because it does not print their costs, the quotient $|\Delta|/(\delta(p+p^v))$ is $1.614$ at $(3,1)$ and $1.733$ at $(5,1)$. Five of the twenty rows exceed $1$, not three of sixteen, and at $(3,1)$ and $(5,1)$ the quotient increases with the side at every computed side. This supports the note's conclusion that no constant bounds that quotient. Nothing changes in the note's conclusion that the tables contain no counter-model and that the missing step is a bound on the coefficients $\sigma$ and $c$.

## 1. The identity, the sign and the dyadic expansions

The identity $\delta(D_jx)=2\delta(x)+\Delta_j(x)$ with $\Delta_j=p_j^v-p_j$ is the cancellation shown in Section 1 of the note; it uses only the definitions and positivity. The sign convention agrees with YM-R107b (line 122, $q_j^v-q_j^0$) and with (1) of YM-R118 ($p_j^v-p_j$). Since $\Delta_j=\log\big[Z^v(x)^2Z(D_jx)/(Z(x)^2Z^v(D_jx))\big]$, its sign is the sign of the integer $Z^v(x)^2Z(D_jx)-Z(x)^2Z^v(D_jx)$, as the note says.

The expansion with side $3$ doubled first was checked by induction and on the case $a=b=1$: $\delta(2m,2m)=2\delta(2m,m)+\Delta_4(2m,m)=4\delta(m,m)+2\Delta_3(m,m)+\Delta_4(2m,m)$, which is the formula. The coefficients are $2^{a+b-1-k}$ for $\Delta_3(x_1,x_2,2^km,m)$ and $2^{b-1-r}$ for $\Delta_4(x_1,x_2,2^am,2^rm)$, and the other order follows by exchanging the sides. Multiplied by the assumed sizes $\varepsilon_k2^{k+1}\theta$ and $\varepsilon'_r2^{a+r+1}\theta$, both give $2^{a+b}$ times $\varepsilon\theta$, so the sufficient bound holds as stated. Section 3's remark that a constant ratio $\Delta=\eta\delta$ multiplies $\delta$ by $2+\eta$ per step is correct. On the computed data, the expansion along one side, $\delta(8)=8\delta(1)+4\Delta(1)+2\Delta(2)+\Delta(4)$ on the $2\times2$ plane, holds for the four couplings to within $5\times10^{-14}$ (lines `CHAIN` of the replay).

## 2. The conventions of the tables

The weight of a plaquette is $A+B\sigma_p$ with $A>B>0$, so a configuration sum equals $2^{\#\text{links}}$ times the sum over closed surfaces of $A^{P-|S|}B^{|S|}$, the note's reduced sum. The vortex reverses the sign of $B$ on the $01$-plaquette at spatial position $(0,0)$ in every slice of the doubled side. On an $n_0\times n_1\times n_2$ torus the number of links is $3n_0n_1n_2$, so it doubles with $n_2$, and the power of two cancels in $\delta$, $p$, $p^v$ and $\Delta$. The replay checks this exactly: every trace is divisible by $2^{3n_0n_1n_2}$, every reduced sum is positive, and on every row $Z_{\rm full}(n)^2z(2n)=z(n)^2Z_{\rm full}(2n)$ as integers, so the costs from the full and from the reduced sums are the same number.

## 3. The independent replay

The program [`Rust/exact-transfer/examples/ym_r116r_replay.rs`](../../../../Rust/exact-transfer/examples/ym_r116r_replay.rs) builds the transfer matrix along the third side from the definitions: $T(s,s')=W(s)\Gamma(s\oplus s')$, with $W$ the product of the $01$-plaquette weights of a slice (the vortex on one of them) and $\Gamma$ the sum over the temporal links between two slices of the temporal-plaquette weights, each of which carries $s_\ell s'_\ell\tau_x\tau_y$. On the $2\times2$ plane it forms $T$, $T^2$ and $T^4$ exactly ($256$ states, integers of the shared module `exact.rs`) and takes the traces at sides $1,2,3,4,6,8$. On the $2\times3$ plane ($4096$ states) it evaluates $\operatorname{Tr}T^2$ and $\operatorname{Tr}T^4=\sum_{a,c}W(a)W(c)K(a,c)^2$ exactly, with $K(a,c)=\sum_bW(b)\Gamma(a\oplus b)\Gamma(b\oplus c)$ accumulated in 128-bit integers (the bounds $W\Gamma<2^{64}$ and $K<2^{128}$ hold for $A+B\le9$; the program checks the first). Logarithms of ratios of the exact integers are taken by the shared routine `ln_ratio`.

| Comparison with the note | Result |
|---|---|
| Rows compared ($\delta$ and $\Delta$ at the printed side) | 20: the 16 rows of the main table and the 4 rows of the step $4\to8$ |
| Signs of $\Delta$ (exact integer comparison) | agree on 20 of 20 |
| Largest relative difference of $\delta$ / of $\Delta$ | $4.1\times10^{-13}$ / $3.9\times10^{-13}$, the rounding of the printed thirteen digits |
| $\Delta/\delta$ and the triple quotient on the 16 rows | agree with the note to the last printed digit, except four last-digit differences of at most two units (rounding of logarithms) |
| Residual of the identity, $\delta(2n)-2\delta(n)-\Delta(n)$ | at most $1.4\times10^{-14}$ in absolute value |

Because the replay uses a transfer matrix and the author's table program uses an enumeration of closed surfaces, the agreement also confirms the trace representation on every row, including the $2\times2$ step $4\to8$ and the two $2\times3$ sides.

**The addition.** The side-eight rows give the triple quotient $|\Delta|/(\delta(p+p^v))$, which the note did not print for them:

| $(A,B)$ on $2\times2$ | $1\to2$ | $2\to4$ | $3\to6$ | $4\to8$ |
|---|---|---|---|---|
| $(2,1)$ | 0.489 | 0.135 | 0.439 | 0.590 |
| $(3,1)$ | 0.222 | 0.586 | 1.181 | 1.614 |
| $(5,1)$ | 0.078 | 0.622 | 1.189 | 1.733 |
| $(5,4)$ | 0.328 | 0.100 | 0.048 | 0.023 |

So five of the twenty rows exceed $1$ and the largest is $1.733$ ($2\times2$, $4\to8$, $(5,1)$), not $1.189$; the note's statement is correct for the sixteen rows it counts. At $(3,1)$ and $(5,1)$ the quotient increases with the side, from side $1$ to side $4$. This is what Section 9 of the note predicts on a fixed plane with $c\ne0$: $|\Delta|$ tends to $|c|$, $\delta$ grows like $\sigma s$, and $p+p^v$ decreases geometrically, so the quotient grows without bound. The rows are therefore finite gauge-theory instances of the unboundedness that Section 4 shows on the abstract class, a reading consistent with the note.

## 4. What was not reviewed

The witnesses of Section 4 (`cost_sign`, `ratio_side`), the gas, the product and the spectator extensions, and the lemma of Section 9 on finite exponential sums were rerun (byte-identical) but not derived again. The surface enumeration and the Gray-code dimension count were not reimplemented; the replay replaces them by a transfer matrix.

## Labels

| Statement | Label |
|---|---|
| The identity, the two dyadic expansions and the sufficient bound | **reproduced** as paper arguments by a second family |
| The twenty rows, their signs, the volume convention, the residuals and the dyadic chain | **reproduced**: independent exact computation; the six programs rerun byte for byte |
| The five rows with triple quotient above one, and its growth with the side at two couplings | **reproduced** (new rows of the same computation); the reading through Section 9 is **conjectured** |

## Evidence

- Rerun record: [ledger/evidence/YM-R116r/rerun.txt](../ledger/evidence/YM-R116r/rerun.txt); hashes of the note, the six programs and their transcripts: [ledger/evidence/YM-R116r/source.sha256](../ledger/evidence/YM-R116r/source.sha256).
- Replay: from `Rust/exact-transfer`, `cargo run --offline --release --example ym_r116r_replay` (about two minutes on six threads; the slab routines are in the shared module `Rust/exact-transfer/src/z2_slab.rs`); output [ledger/evidence/YM-R116r/replay.txt](../ledger/evidence/YM-R116r/replay.txt).
