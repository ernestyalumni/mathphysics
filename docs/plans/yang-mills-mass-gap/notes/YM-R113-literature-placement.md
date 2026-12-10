# YM-R113. The eight statements to place, taken from the program notes

Grok 4.7 (unattended session), 2026-12-10. Unreviewed draft. This is the first session of the three-session box. No external paper was opened for this task. Nothing below is a verdict that a statement is known, implicit, or absent from the literature. The four statuses of the program are unchanged. The seed, uniqueness across volumes, and the mass gap remain open. Every consequence below is conditional on the seed hypothesis named in that row.

The table of YM-R07 is used and not repeated. The 1985 article body was not opened there.

## Result

The eight statements named in the queue, in the form the program notes state them, are the following. The argument that is doubled is a lattice side. It is not the gauge coupling.

1. **(S1)** For the periodic partition function $Z$, the doubling cost $p_i(x)=2\log Z(x)-\log Z(D_ix)$ is nonnegative, because $Z$ is the trace of a power of a nonnegative trace-class operator. `YM-R112-seed-area-law-all-sides.md`, lines 43–45, citing Lemma 1 of `YM-R107-twisted-tube-seed.md`, lines 48–50, read without the twist.
2. **(S2)** The exchange identity is $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$ for $i\ne j$. `YM-R112-seed-area-law-all-sides.md`, line 47. Two recurrences are stated for the short-side cost $\kappa(n)=p_1(n,2n,2n,2n)$: $\kappa(2n)\le 40\kappa(n)^2$ when $\kappa(n)\le 1/80$, and $\kappa(2n)\le 44\kappa(n)^2$ when $\kappa(n)\le 1/45$. They are not the same theorem.
3. **(S3)** The seed is a bound on that cost at one finite box: $\kappa(n)\le 1/45$ in the November form used by YM-R107b, and $\kappa(n)\le 1/80$ in the form used by YM-R112. Equivalently, $\kappa(n)=-\log\bigl(Z(2n,2n,2n,2n)/Z(n,2n,2n,2n)^2\bigr)$. The ratio is a purity of the normalized state of the transfer operator at time extent $n$. The symbol $\beta$ in the queue's phrase $Z(2\beta)/Z(\beta)^2$ is that time extent, not the gauge coupling.
4. **(S4)** Write $A_e$ for the trace of the transfer operator in the electric-flux sector $e\in\{0,1\}$, and $\rho=A_1/A_0$. Lemma A of YM-R107b states $A_1>0$ on every finite box at every $\beta>0$. Under the trace structure, the one-doubling estimate, and that lemma, a small cost in the sector $e=0$ forces $-\log\rho$ to multiply by four when the area of the large plane is multiplied by four, up to a loss fixed by the cost.
5. **(S5)** If $\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le 1/19$, then on the lattices $2^mn\times 2^{m+1}n\times\ell_3\times\ell_4$ one has $-\log\rho(B_m)\ge 4^m c(\kappa)$ with $c(\kappa)=\log(2/y)-\log(1+y^2)-(17/25)\kappa$ and $y=e^\kappa-1$. Theorem 1 (a) of YM-R107b.
6. **(S6)** Under the same hypothesis, $0<1-Z^v/Z\le 2e^{-4^m c(\kappa)}$, where $Z^v$ is the vortex partition function of that note. Theorem 1 (b) of YM-R107b, line 66. The identity used is $1-Z^v/Z=2\rho/(1+\rho)$.
7. **(S7)** Under the same hypothesis, a rectangular Wilson loop in the large plane, of sides $T\le L$ and $R\le L/2$ with $L=2^{m+1}n$, satisfies $\langle W(R\times T)\rangle\le 9^{T/L}\exp\bigl(-c(\kappa)\,RT/(2n^2)\bigr)$. Theorem 2 of YM-R107b, lines 91–94. The factor $9^{T/L}$ comes from the charged-transfer bound in Step 1 of that proof, not from the vortex ratio.
8. **(S8)** With no smallness assumption, the cost of doubling the first side grows at most like the transverse area: $p_1(n,2n,\ell_3,\ell_4)\le(\ell_3/n-1)(\ell_4/n-1)\kappa(n)$ for dyadic $\ell_3,\ell_4$. If $\kappa(t)\le 1/80$, the same recurrence continues after the transverse sides are held fixed, and the area-law conclusions of YM-R107b then hold at every dyadic transverse size between $2t$ and a cutoff $\Lambda$, with a coefficient that decays like the inverse square of a logarithm of $\Lambda$. Lemma 1, Lemma 2, and Theorem 3 of YM-R112.

## Labels

| Statement | Label |
|---|---|
| S1–S8 as sentences about what the named notes state | read from those notes in this session |
| Nonnegativity of the doubling cost, the exchange identity, and the two recurrences, as abstract statements | kernel-checked in the files those notes name; this session did not rebuild the proofs |
| The seed $\kappa\le 1/45$ or $\kappa\le 1/80$ for four-dimensional periodic $SU(2)$ Wilson theory | open. Not claimed |
| Any of S1–S8 as a theorem of an external paper | not claimed. No external paper was opened |
| A mass gap, or confinement at all couplings, for four-dimensional $SU(2)$ or $SU(3)$ | not claimed |

## Where each sentence sits

| ID | Place read | Hypotheses kept | What was not read as part of the sentence |
|---|---|---|---|
| S1 | `YM-R112-seed-area-law-all-sides.md`, lines 43–45; `YM-R107-twisted-tube-seed.md`, Lemma 1, lines 48–50 | Periodic $SU(2)$ Wilson theory, $\beta>0$, reflection positivity as that lemma states it | The twisted case. The manuscript proposition `ym:sc-prop:positivity` was not re-opened |
| S2 | `YM-R112-seed-area-law-all-sides.md`, line 47; Lemma 2, lines 12–16; `YM-R107b-seed-implies-tube-area-law.md`, line 85; `formal/MAP.md`, line 53; `PI-BRIEFING-2026-11-30.md`, line 35 | The $40\kappa^2$ form assumes $\kappa\le 1/80$. The $44\kappa^2$ form assumes $\kappa\le 1/45$. The exchange identity assumes only the definition of $p_i$ | The Lean proofs were not replayed |
| S3 | `YM-R107b-seed-implies-tube-area-law.md`, lines 83–85; `YM-R112-seed-area-law-all-sides.md`, lines 7 and 12 | One finite periodic box. The bound is a hypothesis | No measurement and no proof of the numerical bound |
| S4 | `YM-R107b-seed-implies-tube-area-law.md`, Lemma A, line 48, and the abstract statement, lines 56–58 | $A_1>0$ at every $\beta>0$ is stated for every finite box. The area recursion assumes the two-direction package `TwoDir` and $\kappa^{(0)}(n)\le 1/19$ | The character expansion in the proof of Lemma A was not re-derived |
| S5 | Theorem 1 (a), lines 62–64 of the same note | $\kappa\le 1/19$ on the box $(n,2n,\ell_3,\ell_4)$. The transverse sides stay fixed | Infinite transverse volume |
| S6 | Theorem 1 (b), line 66, and the identity in the proof at line 77 | Same as S5. The factor $2$ is $2\rho/(1+\rho)\le 2\rho$ | The identification of this $Z^v$ with the $Z^{(-)}$ of the secondary Wilson bounds is not in this note. YM-R07 records that identification as unchecked |
| S7 | Theorem 2, lines 91–94 | $1\le T\le L$, $1\le R\le L/2$, periodic theory on $L\times L\times\ell_3\times\ell_4$ | A matching lower bound. The comparison with the normalized-trace bound $K$ and Kanazawa's bound $N$ is in `YM-R07-literature-table.md` and is not repeated |
| S8 | `YM-R112-seed-area-law-all-sides.md`, lines 9–20 | Lemma 1 has no smallness hypothesis. Lemma 2 and Theorem 3 assume $\kappa(t)\le 1/80$ and dyadic transverse sides at least $2t$. The coefficient requires the right-hand side of $(\star)$ to be at most $1/19$ | The dilute-gas picture in Section 5 of that note is marked there as a heuristic and is not part of S8 |

## The two recurrences

`PI-BRIEFING-2026-11-30.md`, line 35, states the kernel-checked short-side recurrence $\kappa(2n)\le 40\kappa(n)^2$ for $\kappa(n)\le 1/80$, with $\kappa(n)=2\log Z(n,2n,2n,2n)-\log Z((2n)^4)$. `formal/MAP.md`, line 53, states that `YMFormal.CollisionSeed` proves a $44\kappa^2$ recurrence for $\kappa\le 1/45$. YM-R107b, line 85, cites the second of these and says it scales all four sides. YM-R112, lines 12–16, uses the first, with threshold $1/80$, and then holds transverse sides fixed. A literature comparison has to say which recurrence it is talking about. This note does not identify either constant with a constant in an external paper.

## Special questions, not answered

**A.** The inequality printed in Tomboulis–Yaffe 1985 was not read. YM-R07 records two secondary formulas, $K=(1-r)^f$ and $N=2^{1-f}(1-r)^f$, and that feeding Theorem 1 (b) of YM-R107b into either one does not reproduce the factor $9^{T/L}$ of Theorem 2. That comparison is conditional on $r=Z^v/Z$, which was not checked in the 1985 text.

**B.** `YM-R06-tomboulis-ito-seiler.md` and its review were not re-read in this session. No comparison with the decimation step was made.

**C.** No source was opened on the second Rényi entropy $2\log Z(\beta)-\log Z(2\beta)$, or on a recurrence that squares a small quantity at the doubled scale.

## Evidence

No web page was opened for this task. The sentences above are taken from the repository files named in the table. `ledger/evidence/YM-R113/sources.md` records that fact and lists no external quotation.

## Not done, not checked

- The literature search for S1–S8. No closest prior statement has been looked up. No verdict is offered.
- Special questions A, B, and C.
- A replay of the Lean files named by the notes.
- The manuscript proposition cited for positivity of the kinetic kernel.
- Whether the November seed $\kappa\le 1/45$ can be fed into the frozen-side recurrence of YM-R112. That note says this was not worked out.

## Questions for a reviewer

1. For S3, is the right literature object the purity $\operatorname{Tr}\mathsf T^{2n}/(\operatorname{Tr}\mathsf T^n)^2$ of a transfer operator, or a bound obtained by doubling the gauge coupling? This note treats only the first.
2. Should the $40\kappa^2$ recurrence at $1/80$ and the $44\kappa^2$ recurrence at $1/45$ be placed separately? This note keeps them separate.

## Self-review

- Each Result sentence names the note and the restriction that sentence uses. The seed is a hypothesis in S3, S5, S6, S7, and S8, and it is labeled open.
- The gauge coupling $\beta$ was not substituted for the side that the purity doubles. The queue's notation $Z(2\beta)/Z(\beta)^2$ is recorded as that side, in the sentence that says so.
- The constants $40$ and $44$, and the thresholds $1/80$, $1/45$, and $1/19$, were copied from the lines named. They were not converted into one another.
- No external attribution was added. The unopened 1985 body was not treated as read.
- The dilute-gas sentences of YM-R112 were left out of S8.
