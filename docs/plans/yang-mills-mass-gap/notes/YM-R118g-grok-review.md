# YM-R118g. Review of the wide-tori area law

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R118g.md](../tasks/YM-R118g.md). Status: an unreviewed draft. This note reviews [YM-R118](YM-R118-wide-tori-area-law.md) (second version). Section 1 is the attempt on Lemma 1, written before that proof was read. Section 2 is the check after the proof was read. Everything that assumes the seed is conditional on the seed. The seed is open, and nothing here is a mass gap.

## Result

Items 1 to 3 are the attempt, written before the proof. Items 4 and 5 are the check of that proof. Item 6 is the transverse transfer representation. Item 7 is the cost conditions. Item 8 is the check of the inputs (B), (F), and (W). Item 9 is the induction on the grid and its arithmetic. Item 10 is Theorem 3, Corollary 4, and the threshold $\frac1{45}$. Item 11 is Proposition 5. Item 12 is the comparison with `WideTori.lean`. Item 13 is the three-dimensional $\mathbb Z_2$ test. Item 14 is the verdict.

Lemma 1, as copied from the Result of YM-R118, says: let $j\in\{3,4\}$ and let $x$ be a box with $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every integer $i\ge1$,
$$
\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}\,Q^2\Big).
$$
The same Result says that the proof uses only that $Z^v$, like $Z$, is the trace of the powers of a nonnegative operator in the transverse direction. The line that defines $\delta$ also writes $\delta>0$.

1. **Without a sign hypothesis, the bound is false for traces.** Take one positive eigenvalue, with multiplicity $1$ in $Z$ and multiplicity $2$ in $Z^v$. Then $Z(s)=1$, $Z^v(s)=2$, $p=0$, $p^v=\log2$, and $\delta(s)=-\log2$ at every side. Here $Q=-\log2$. Since $e<3<2^9$, one has $\frac19<\log2$, so $Q\le\frac19$. The case $i=2$ of the bound is equivalent to $5\le3\log2$, hence to $e^{5/3}\le2$. The partial sum $e>1957/720>2$ makes this false. Both functions are traces of nonnegative finite-rank operators. This pair has $\delta<0$, so it does not meet the global line $\delta>0$. It does show that nonnegativity, the trace property, and $Q\le\frac19$ do not imply the bound.
2. **With $\delta(s)\ge0$ at the starting side, the bound follows from the sharp doubling estimate.** Let $s$ be the transverse side of $x$, and assume $\delta(s)\ge0$, $Q\le\frac19$, both functions are traces of powers of nonnegative operators, and the estimate (S) of Section 1 of YM-R118 holds for the vortex trace: if $p^v(t)\le\frac19$ then $p^v(2t)\le\frac{29}{50}p^v(t)^2$. Then the displayed bound holds for every $i\ge1$. The constant $\frac3{10}$ is large enough for (S) because $\frac{29}{100}<\frac3{10}$ and the tail after the first doubling fits in the difference. The same constant would leave no room for that tail if $\frac{29}{50}$ were replaced by $\frac35$. Estimate (S) is assumed here; it is not re-proved in this attempt.
3. **The witnesses of YM-R116 do not refute the bound.** For $Z(s)=1+2\gamma^s$ and $Z^v(s)=1$, one has $p^v=0$ and $Q=2\log(1+2\gamma^s)$. At $\gamma=\frac12$ and $s=6$, $(33/32)^{18}\le1957/720<e$, so $Q\le\frac19$, and the bound holds at every $i\ge1$. The weights $(200,2)$ and $(200,0)$ on the eigenvalues $1$ and $100$ give $Q=\log800>1>\frac19$, so that pair is outside the hypothesis.
4. **The written proof is correct once $\delta(x)\ge0$ is assumed.** Let $p_j(x)\ge0$, $p_j^v(x)\ge0$, $\delta(x)\ge0$, $Q\le\frac19$, and let the vortex cost obey (S$^v$): a vortex cost at most $\frac19$ doubles to at most $\frac{29}{50}$ times its square. Then the bound of Lemma 1 holds for every $i\ge1$. The bookkeeping constant is exact: $\frac{15}{29}\cdot\frac{29}{50}=\frac{3}{10}$. The displayed lemma, and the Result sentence that the proof uses only the trace property, do not state $\delta(x)\ge0$. The proof uses it in its first sentence. For the Wilson theory that sign is input (A), $Z^v<Z$ on every box, and it has to be in hand at the box where Lemma 1 is applied.
5. **Inside $Q\le\frac19$, the ordered scan finds no violation.** On $126839$ ordered samples (vortex weight at most the untwisted weight on each listed eigenvalue, or, for the rank-one and two-point families, $Z^v\le Z$ as values), no sample with $Q\le\frac19$ breaks the bound, through eight doublings, and through sixteen for the two-point family. The largest ratio of the two sides on $0.05\le Q\le\frac19$ is $0.99791638$, at the two-point sample with $Q=0.111$. The printed maximum $1$ for all $Q\le\frac19$ is the program's convention when both sides are below the tolerance; it sits at $Q=0$. The smallest $Q$ at which this scan finds a violation is $0.1674$, on a two-level vortex trace against a rank-one untwisted trace, first at the third doubling. The largest clean $Q$ in the scan is $27.55$. That number is not a threshold: easy spectra remain inside the bound at large $Q$. No integer-multiplicity sample in the scan breaks (S) at a cost of at least $10^{-4}$. A coefficient $\frac1{100}$, which is not a multiplicity, does break (S) at a cost below $\frac19$.
6. **Transverse transfer representation, conditional on the untwisted temporal kernel.** For $\beta>0$ and $j\in\{3,4\}$, with the other three sides fixed, $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{x_j}$. The operator $\mathsf T_{j,v}$ does not depend on the time slice. It is $\mathsf M_v\mathsf K\mathsf M_v$, where $\mathsf K$ is the temporal kernel of the theory with every sign $+1$ and $\mathsf M_v$ multiplies by a positive continuous function. Positive-semidefiniteness and the continuous kernel are inherited from $\mathsf K$. Trace class is the Mercer sentence in the proof of Lemma 1 of YM-R107, applied to this product; that sentence was not re-proved. The same product with time along direction $1$ or $2$ puts the reversed signs into $\mathsf K$, and the character coefficients of $e^{-\beta a_0}$ alternate if those of $e^{\beta a_0}$ are positive. This representation holds for compact $U(1)$ by the same slicing, so it does not distinguish $SU(2)$ from $U(1)$.
7. **Cost conditions, conditional on the seed.** Assume $(\star)$ of YM-R112 and estimate (S), with $\theta\le\frac12$. Then (C1), (C2), and (C3) hold for every $k\ge0$, and (C4) holds for every $k\ge0$ in the form stated in the proof of Proposition 5. (C4) is not in the list in Section 3 of YM-R118. The boxes $(N,2N,N,b)$ for $b\in I_k$ and $(N,2N,a,N)$ for $a\in I_{k+1}$ meet Lemma 2 of YM-R112 at index $K=k+4$. The use of (C4) inside the proof of Proposition 5 is not part of this item.
8. **The inputs (B), (F), and (W), as used.** (B) is inequality (1) of Theorem 1 of YM-R107b. At $\kappa\le\frac1{200}$ it gives $\rho\le\frac1{300}$. (F) is the abstract statement of that note at $m=1$ with $v$ equal to the actual $-\log\rho$. The one-step loss is at most $\frac{1929}{950}\kappa$, which is below $\frac{68}{25}\kappa$, and $e^{(68/25)/200}<1.0137<\frac{102}{100}$. (W) is used at $m=0$. There $X<1$ follows from $\rho\le\frac1{300}$ and $\kappa\le\frac1{200}$, without the value $3.57$, and $4\big(1+e^{1/19}\big)e^{1/19}<9$. The Hölder step is not re-proved.
9. **The grid induction and its arithmetic, conditional on the seed.** Assume (C1), (C2), (C3), display (2), the comparison of $\delta$ with $\rho$ for $\rho\le\frac1{100}$, and Lemma 1 with $\delta\ge0$ at the starting box. Then steps (i), (ii), and (iii) of the proof of Theorem 2 close for two old widths, for one old width and one new width, and for two new widths. Each application of Lemma 1 has $\delta$ at the doubled box from the previous step. The arithmetic gives $\rho<19.5\,R_k^4\le27\,R_k^4=R_{k+1}$. The sign $\delta\ge0$ is input (A), not a consequence of the previous step.
10. **Theorem 3, Corollary 4, and the threshold $\frac1{45}$, conditional on the seed.** Assume Theorem 2, (C1), (W) at $m=0$, and (A). Then (a) is $2\rho/(1+\rho)\le2\rho\le2R_k$. For (b) and (c), both $n_k\epsilon(L)\ge-\log\rho-\kappa$ and the Wilson exponent reduce to $\log100/128\ge\frac1{28}$, which is $e^{32/7}<100$, together with $\log3>\frac1{200}$. Part (d) uses $L\in I_k$ and the symmetry of the periodic cube. That symmetry moves loops; it does not create a second seed. For fixed $T$ the factor $9^{T/L}$ tends to $1$, which is the limsup in Corollary 4. Compactness of the limit points was not re-proved. The statement `short_seed_after_five` was read and not reworked. Its five ceilings hold, and $32=2^5$. With (P), one bound of $\frac1{45}$ on the box $(t,2t,2t,2t)$ is a bound on every axis, so the conclusions that assume $\frac1{80}$ at scale $t$ apply at scale $32t$, with tension $1/(28\cdot(32t)^2)$, once the two trace estimates of that statement are granted. The factor $44$ and the estimate with $\frac58$ were not re-proved.
11. **Proposition 5, conditional on the seed.** Assume Theorem 2, (C4) as derived in Section 4, Lemma 1 with $\delta\ge0$ at the box where it is applied, estimate (S$^v$), nonnegativity of $p_j$ and of $p_j^v$, the exchange identity, and the symmetry of $F$ and of $F^v$ in the two transverse sides. The three cases close. Inside $I_k^2$ the constant is $2.01$. One side above $2w_k$ produces $2.02$. Both sides above $2w_k$ produce $2.04$, which is the constant in the statement. The comparison $c(w)\le Q$ drops $-2\delta(w,2w)$ and needs $\delta\ge0$ there. That sign is (A). The printed line does not name it. The bound $0.51\,R_k/w_k^2$ on $\delta/a^2$ is the same arithmetic and does not need convergence. Along the squares $a=2^jw_k$, $j\ge1$, the sequence $\delta(a,a)/a^2$ converges, and the limit is at most that number, only under the further hypotheses of Section 8.5: estimate (S) for the untwisted costs, identity (1), and $\delta\ge0$ at every transverse box. The numerator bound starts at the plain cost $p_3(w,2w)\le Q$, which uses $\delta(2w,2w)\ge0$. The sign $\delta(w,2w)\ge0$, used for the vortex cost $c(w)\le Q$, does not give that comparison. Section 8.5 is the telescoping estimate. An alternating pattern that stays under the same number forces a cost above $\frac19$ at $j=4$, so it is not a counterexample inside (S).
12. **What `WideTori.lean` states.** The copy read in Sections 2 and 9 is the file at `9cc1650c`, the parent of this branch. That file contains `transverse_growth`, `two_step`, `closing`, and `wide_induction`. It does not contain `grid_step` or `all_widths`. `wide_induction` concludes $\rho\le R_k$ only at the transverse sides $w_k$ and $2w_k$. That is the first version. The fields of `Hyp` are inequalities. None was shown false for the Wilson theory. `Tr.sharp`, the nonnegativity of $p_3$ and $p_4$, and $F^v\le F$ are inputs; they are not derived from the action in this note. The abstract statement of the whole-grid induction is written in Section 9. It is not the statement of `wide_induction`. The tip of `ym/YM-R118-claude-wide-tori` is `6255aa9b`, which is not on this branch. That commit adds `grid_step` and `all_widths`. Section 9.4 records what their statements say. Section 9.5 reads the proof of `grid_step` and the successor case of `all_widths`. Section 9.6 expands the final comparison in the new-fourth-side branch, the two slacks in the other branches, and the potential step inside `step`. For $g=2$ that comparison with $E$ is an equality. For $g=1$ the replacement of $2^g$ by $4$ is slack, including on a new fourth side at the first new width. Section 9.7 expands the successor `linarith` in `all_widths`. It is the third conjunct of `closing`, composed with $\rho\le\delta/2$ and with $(R_k^2)^2=R_k^4$. The factor $\frac12$ is applied once. The file was not built.
13. **Three-dimensional $\mathbb Z_2$ tests, on cases absent from `transverse_z2.txt`.** The even and odd area counts come from the closed-surface enumeration in the YM-R116 programs. At $t=\tanh\beta$, $\delta=\log(1+r)-\log(1-r)$ with $r$ the ratio of those counts, and the factor $2^{3V}(\cosh\beta)^{3V}$ cancels in $\delta$, in a doubling cost, and in $\kappa$. Five archived values of $\delta$, each at least $4.8\times10^{-4}$, agree to the seven printed digits. On $3\times3\times2$ at $\beta=0.10$, the archived $3.889161\times10^{-9}$ exceeds the recomputation $3.889127\times10^{-9}$ by the relative amount $8.706540\times10^{-6}$. On six new rows with $Q\le\frac19$, Lemma 1 holds, and the largest ratio of the two sides is $0.884379$. On three new rows with $\kappa\le\frac1{19}$, (B) holds and $\rho(2,4)$ is at most $0.117702$ of the bound in (F). The two-step test inside the hypothesis uses a torus with a side of length $1$. No step distinguishes $SU(2)$ from $U(1)$. The seed is not tested.
14. **Verdict: accept with corrections.** Conditional on the seed. The repairs are the seven findings of Section 11. The omitted sign $\delta(x)\ge0$ goes into the displayed Lemma 1 and into the Result sentence that the proof uses only the trace property. The line $c(w)\le Q$ names (A) at $(w,2w)$. For the file at `9cc1650c`, the statement to compile is Section 9 of this note, not a renaming of `wide_induction`. The later commit `6255aa9b` adds `grid_step` and `all_widths`. This review has read those statements. Section 9.6 expands the `linarith` steps in `grid_step`. Section 9.7 expands the successor comparison in `all_widths`: it is the third conjunct of `closing`, and the factor $\frac12$ is applied once. The file was not built. The bound $0.51\,R_k/w_k^2$ is an upper bound without convergence. It is the limit of $\delta(a,a)/a^2$ along dyadic squares only under Section 8.5, which uses estimate (S) for the untwisted costs and $\delta(2w_k,2w_k)\ge0$ in addition to the hypotheses of the three cases. YM-R118 names the two ingredients of that estimate and does not write the sum. The limsup in Corollary 4 is kept, and the sentence about every limit point is marked as depending on compactness that the written proof does not re-prove. The parenthetical that `Hyp` is (A), (T), (T$^v$), the two comparisons of $\rho$ with $\delta$, and display (2) is read as a gloss, not as a derivation of `Tr.sharp`, of the signs of $p_3$ and $p_4$, or of $F^v\le F$. The digit excess on $3\times3\times2$ at $\beta=0.10$ is the excess YM-R118 already records, and it needs no further repair. The prose theorems are not withdrawn. `wide_induction` remains the first version. No step distinguishes $SU(2)$ from $U(1)$. The seed, uniqueness, and the mass gap stay open.

## Labels

| Statement | Label |
|---|---|
| The multiplicity pair $(1,2)$ violates the $i=2$ bound, by the reduction to $e^{5/3}\le2$ | **conjectured**: a paper proof; the integer comparisons in `lemma1_attempt.rs` are **reproduced** |
| The bound under $\delta(s)\ge0$ and estimate (S) | **conjectured**: a paper proof; the budget comparisons are **reproduced** |
| The witness $Z=1+2\gamma^s$, $Z^v=1$ at $\gamma=\frac12$, $s=6$ meets $Q\le\frac19$ and the bound | **conjectured**: a paper proof; the integer comparisons are **reproduced** |
| The weight pair $(200,2)$ against $(200,0)$ has $Q=\log800>\frac19$ | **conjectured**: a paper proof; $800>3$ is **reproduced** |
| The proof of Lemma 1, given $\delta(x)\ge0$, $p_j\ge0$, $p_j^v\ge0$, and (S$^v$) | **conjectured**: a paper check of the written argument; the identities $\frac{15}{29}\cdot\frac{29}{50}=\frac3{10}$, $\frac{841}{202500}<\frac1{15}$, and $\frac{29}{4050}<\frac19$ are **reproduced** |
| No ordered sample in the scan with $Q\le\frac19$ violates the bound | **reproduced** by `lemma1_scan.rs` (floating-point log-sums; eight doublings, sixteen for the two-point family) |
| The two-point family first violates the bound at $Q=0.1674$, at the third doubling | **reproduced** on that grid (steps $0.001$, and steps $0.00002$ on $[0.166,0.172]$) |
| A weight $\frac1{100}$ on the eigenvalue $\frac12$ breaks (S) while the cost is below $\frac19$ | **conjectured**: a paper comparison; the integers $56360750500000>422493210629$ and $301\cdot9<40100$ are **reproduced**. This weight is outside `Spectrum` |
| `doubling_cost_sharp` for a genuine spectrum | not re-proved here; the statement was read in `formal/YMFormal/ShortSide.lean` |
| $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{x_j}$ for $j\in\{3,4\}$, with $\mathsf T_{j,v}$ independent of the slice | **conjectured**: a paper argument in Section 3; positive-semidefiniteness is conditional on claim C23 as used in Lemma 1 of YM-R107; the Mercer sentence was not re-proved |
| The character coefficients of $e^{-\beta a_0}$ alternate if those of $e^{\beta a_0}$ are positive | **conjectured**: a paper argument (the substitution $\varphi=\pi-\theta$) |
| (C1), (C2), (C3), and (C4) for every $k\ge0$ and every $\theta\le\frac12$, assuming $(\star)$ and (S) | **conjectured**: a paper argument in Section 4; the exponent comparisons for $k\le40$ and the corner $5\cdot49<256$ are **reproduced** |
| (B) at $\kappa\le\frac1{200}$, (F) at $m=1$ with the actual $\rho$, and (W) at $m=0$ with $X<1$ | **conjectured**: a paper check in Section 5; the comparisons $e^{1/19}<2$, $\frac y2(1+y^2)<0.0025064<\frac1{300}$, $e^{(68/25)/200}<1.0137<\frac{102}{100}$, $\frac{1929}{950}<\frac{68}{25}$, and $4(1+e^{1/19})e^{1/19}<9$ are **reproduced** |
| Steps (i), (ii), and (iii) of Theorem 2, and the arithmetic $D=2.0502\,x^2$ through $\rho<19.5\,r^4\le27\,r^4$ | **conjectured**: a paper check in Section 6; the decimal comparisons are **reproduced** |
| Theorem 3 (a) through (d), the comparison $-\log\rho\ge\log3+(\log100)\,x_1x_2/(128t^2)$ in Theorem 2, and the limsup in Corollary 4 | **conjectured**: a paper check in Section 7; $e^{32/7}<100$ and $200<2\cdot199$ are **reproduced** |
| The five ceilings in `short_seed_after_five`, and $32=2^5$ | **reproduced** by `theorem3_arith.rs`. The recurrence, the factor $44$, and the estimate with $\frac58$ were not re-proved. The substitution of $32t$ is **conjectured**, conditional on (P) and on those two estimates |
| Proposition 5, with constant $2.04$, in the three cases $a,b\le2w_k$, one side above $2w_k$, and both sides above $2w_k$ | **conjectured**: a paper check in Section 8; the comparisons $180000/89999\le2.01$, $(29/50)(1929/950)^2\le12/5$, and $2.01+0.021\le2.04$ are **reproduced**. The sign in $c(w)\le Q$ is (A). Nonnegativity of the costs and the exchange identity are hypotheses |
| The limit of $\delta(2^jw_k,2^jw_k)/(2^jw_k)^2$ exists and is at most $0.51\,R_k/w_k^2$ | **conjectured**: the telescoping estimate in Section 8.5, conditional on the seed, on the hypotheses of the three cases, on (S) for the untwisted costs, and on $\delta(2w_k,2w_k)\ge0$. The sums $\sum_{j\ge1}4^{-j}=1/3$ and $6/4=3/2$ are **reproduced**. The trace $Z=2^{ab}+1$, $Z^v=2^{ab}$ is **reproduced** and converges; it does not satisfy the seed |
| `wide_induction` at `9cc1650c` states the first version, at the widths $w_k$ and $2w_k$ only; `grid_step` and `all_widths` are absent from that file | read from `ledger/evidence/YM-R118/WideTori.lean` on this branch; not rebuilt. The whole-grid statement in Section 9 is **conjectured** |
| The statements of `grid_step` and `all_widths` at `6255aa9b`, and the proof of `grid_step` | read in Sections 9.4, 9.5, and 9.7; not rebuilt. `grid_step` bounds $\delta$. `all_widths` concludes $\rho\le R_k$ for $1\le i,j\le 2k+6$. The two ceilings in `closing` are the integer comparisons of Section 9.5. Section 9.6 expands the final `linarith` and the potential step. For $g=2$ the comparison with $E$ is an equality; for $g=1$ it is slack. Section 9.7 identifies the successor comparison with the third conjunct of `closing`. The coefficient identities are **reproduced** by `linarith_tail.rs`. The author's transcript was read and was not reproduced |
| Five archived values of $\delta$, each at least $4.8\times10^{-4}$, agree to seven printed digits; on $3\times3\times2$ at $\beta=0.10$ the archived value is high by the relative $8.706540\times10^{-6}$ | **reproduced** by `z2_lemma_plane.rs` |
| Lemma 1 on the six new rows with $Q\le\frac19$, largest ratio $0.884379$ | **reproduced** by `z2_lemma_plane.rs`. The two-step row has a side of length $1$ |
| (B) and the plane step on the three new rows with $\kappa\le\frac1{19}$, largest ratio $0.117702$ | **reproduced** by `z2_lemma_plane.rs` |
| Verdict: accept YM-R118 with the corrections in Section 11 | judgment of this unreviewed draft. The underlying paper checks are **conjectured**, conditional on the seed. The seed is not accepted |
| The seed; a mass gap; uniqueness of the Gibbs state | not addressed (open) |

## 1. The attempt, before the proof was read

The Result of YM-R118 was read through the Labels table, and Section 1 of that note was read with it, because it stands between the Labels and the proof. Section 2 of that note, which contains the proof of Lemma 1, had not been read when this section was written. The identity used here is the one in Section 1 of [YM-R116](YM-R116-transverse-entropy.md):
$$
\delta(D_jx)=2\delta(x)+\Delta_j(x),\qquad\Delta_j(x)=p_j^v(x)-p_j(x).
$$
It is algebraic. Expanding the right-hand side cancels $2\log Z(x)$ against $-2\log Z(x)$ and $2\log Z^v(x)$ against $-2\log Z^v(x)$. No sign of $\delta$ enters.

### 1.1. A pair of traces with $Q\le\frac19$ and a negative cost

Let $T$ be the rank-one operator with eigenvalue $1$, and let $T_v$ be the sum of two copies of the same eigenvalue. For every positive integer side $s$,
$$
Z(s)=\operatorname{Tr} T^s=1,\qquad Z^v(s)=\operatorname{Tr} T_v^s=2.
$$
The costs are independent of $s$:
$$
p(s)=2\log1-\log1=0,\qquad p^v(s)=2\log2-\log2=\log2,
$$
and $\delta(s)=\log(1/2)=-\log2$. The doubling identity gives
$$
2\delta(s)+p^v(s)-p(s)=-2\log2+\log2=-\log2=\delta(2s),
$$
so the pair is consistent with the identity. Then
$$
Q=p(s)+\delta(2s)=-\log2.
$$

The series $e=\sum_{k\ge0}1/k!$ is larger than its sixth partial sum,
$$
e>\frac{720+720+360+120+30+6+1}{720}=\frac{1957}{720}.
$$
Since $1957>1440$, one has $e>2$. For the upper bound, $k!\ge2^{k-1}$ when $k\ge2$, because $2!=2$ and the inductive step multiplies by $k\ge2$. Therefore
$$
e<1+1+\sum_{j\ge1}\frac1{2^j}=3.
$$
Combined with $3<2^9$, this yields $e<2^9$, so $e^{1/9}<2$ and $\log2>\frac19$. Hence $Q=-\log2<-\frac19\le\frac19$. The hypothesis on $Q$ holds, and $\delta$ is negative.

The case $i=1$ of the claimed bound is $-\log2\le-\log2+\frac3{10}(\log2)^2$, which is true. The case $i=2$ is
$$
-\log2\ \le\ 2\Big(-\log2+\frac3{10}(\log2)^2\Big).
$$
Moving terms gives $\log2\le\frac35(\log2)^2$. Since $\log2>0$, this is $\frac53\le\log2$, hence $e^{5/3}\le2$. But $e^{5/3}>e>2$, so the inequality is false. Explicitly, $\delta$ is the constant $-\log2$ at side $4s$ as well, and the right-hand side is strictly more negative than $-\log2$.

The same pair lies outside the class in which each exponential weight of $Z^v$ is at most the corresponding weight of $Z$: the multiplicity $2$ exceeds the multiplicity $1$. It is a counterexample only to the reading that drops every hypothesis except the trace property and the bound on $Q$.

### 1.2. The bound if $\delta(s)\ge0$ and estimate (S) holds

Write $\delta_k=\delta(2^ks)$, $p_k=p(2^ks)$, and $p^v_k=p^v(2^ks)$, with $s$ the transverse side of the starting box $x$. Costs are nonnegative because both partition functions are traces of powers of nonnegative operators. The identity iterates to
$$
\delta_k=2^{k-1}\delta_1+\sum_{m=1}^{k-1}2^{k-1-m}(p^v_m-p_m)\qquad(k\ge1).
$$
An empty sum is zero, so the case $k=1$ is the identity $\delta_1=\delta_1$. Dropping $-p_m\le0$ gives
$$
\delta_k\le2^{k-1}\delta_1+\sum_{m=1}^{k-1}2^{k-1-m}\,p^v_m.
$$
The claimed bound follows once
$$
\sum_{m\ge1}\frac{p^v_m}{2^m}\ \le\ \frac3{10}\,Q^2,
$$
because the partial sum up to $k-1$ is no larger, and dividing by $2^{k-1}$ produces the factor $\frac3{10}Q^2$.

The identity at the first step rearranges to $Q=p^v_0+2\delta_0$. The hypothesis $\delta_0=\delta(s)\ge0$ therefore yields $p^v_0\le Q\le\frac19$. Estimate (S), applied to the vortex trace, gives $p^v_1\le\frac{29}{50}(p^v_0)^2\le\frac{29}{50}Q^2$, and then $p^v_{m+1}\le\frac{29}{50}(p^v_m)^2$ for every later step: the input stays at most $\frac19$ because
$$
p^v_1\le\frac{29}{50}\cdot\frac1{81}=\frac{29}{4050}<\frac19.
$$
In particular $p^v_m\le p^v_1$ for every $m\ge1$.

Let $\alpha=\frac{29}{50}$ and $q_m=p^v_m$. Then $\alpha q_1\le\alpha^2/81=841/202500$. Since $841\cdot200=168200<202500$, one has $\alpha q_1<\frac1{200}$, and the same bound holds for every later $q_m$. Thus $q_{m+1}\le q_m/200$ for every $m\ge1$, so $q_m\le q_1/200^{m-1}$. The tail is
\begin{align*}
\sum_{m\ge2}\frac{q_m}{2^m}
&\le\sum_{m\ge2}\frac{q_1}{200^{m-1}\,2^m}
=\frac{q_1}{2}\sum_{j\ge1}\frac1{400^j}
=\frac{q_1}{2}\cdot\frac{1/400}{1-1/400}
=\frac{q_1}{798}.
\end{align*}
With $q_1\le\alpha Q^2$,
$$
\sum_{m\ge1}\frac{q_m}{2^m}
\le\frac{\alpha}{2}Q^2+\frac{\alpha Q^2}{798}
=\frac{29}{100}\cdot\frac{400}{399}\,Q^2
=\frac{116}{399}\,Q^2.
$$
And $116\cdot10=1160<1197=399\cdot3$, so $\frac{116}{399}<\frac3{10}$. This is the bound.

The first term alone is $\frac{29}{100}Q^2$. The allowance in the lemma is $\frac{3}{10}Q^2=\frac{30}{100}Q^2$. The gap $\frac1{100}Q^2$ is what pays for every doubling after the first. If the quadratic estimate had the constant $\frac35$ in place of $\frac{29}{50}$, the first term would be $\frac{3}{10}Q^2$ and the same argument would give no positive allowance for the tail.

### 1.3. The two witnesses of YM-R116

**Negative cost difference.** For $0<\gamma\le\frac12$ set $Z(s)=1+2\gamma^s$ and $Z^v(s)=1$. These are traces: eigenvalue $1$ with multiplicity $1$ and eigenvalue $\gamma$ with multiplicity $2$, against a rank-one operator of eigenvalue $1$. The vortex cost vanishes. Since $Z^v(2s)=1$ as well,
$$
Q=p(s)+\delta(2s)=\log\frac{Z(s)^2}{Z(2s)}+\log Z(2s)=2\log Z(s)=2\log(1+2\gamma^s).
$$
The hypothesis $Q\le\frac19$ is $(1+2\gamma^s)^{18}\le e$. At $\gamma=\frac12$ and $s=6$, one has $1+2\gamma^s=\frac{33}{32}$. The program compares
$$
33^{18}\cdot720=1550898636762763165010554230480
$$
with
$$
2^{90}\cdot1957=2422648656881489197977586106368.
$$
The first integer is smaller, and $1957/720<e$, so $\big(\frac{33}{32}\big)^{18}<e$ and $Q\le\frac19$. Also $\delta(s)=\log(1+2\gamma^s)>0$, and the weight $2$ of the eigenvalue $\gamma$ in $Z$ is at least its weight $0$ in $Z^v$.

On this pair the left side of the bound is $\delta(2^i\cdot6)=\log(1+2^{1-6\cdot2^i})$, which decreases as $i$ grows. The case $i=1$ holds because $\frac3{10}Q^2\ge0$. For $i\ge2$ it is enough that the right-hand side is at least $2^{i-1}\delta(12)$, and
$$
\delta(12)=\log\Big(1+2^{-11}\Big)=\log\frac{2049}{2048}\ge\frac{2^{-11}}{1+2^{-11}}=\frac1{2049},
$$
because $\log(1+u)=\int_0^u dt/(1+t)\ge\int_0^u dt/(1+u)=u/(1+u)$ for $u>0$. Thus
$$
2^{i-1}\delta(12)\ge\frac{2^{i-1}}{2049}\ge\frac2{2049}>2^{-11}>2^{-23}\ge\log\big(1+2^{-23}\big)\ge\delta(2^i\cdot6),
$$
the last step because $6\cdot2^i\ge24$ for $i\ge2$, so $2^{1-6\cdot2^i}\le2^{-23}$, and $\log(1+v)=\int_0^v dt/(1+t)\le v$. The integer $2049^2=2^{22}+2^{12}+1$ is the comparison used for the square $(2049/2048)^2=1+2^{-10}+2^{-22}$, which is recorded in the program and is a second way to see the case $i=2$: $\log(1+2^{-23})\le2\log(2049/2048)$ because $1+2^{-23}\le1+2^{-10}+2^{-22}$.

The bound holds on this witness. The ratio $|\Delta|/(\delta(p+p^v))$ of YM-R116 is large when $\gamma$ is small, but that is a statement at sides where $Q=2\log(1+2\gamma^s)$ need not be as small as $\frac19$. The two statements do not meet.

**Positive cost difference.** Eigenvalues $1$ and $100$, weights $(200,2)$ for $Z$ and $(200,0)$ for $Z^v$, at side $1$. Then $Z(1)=400$, $Z(2)=20200$, and $Z^v(1)=Z^v(2)=200$. Hence
$$
Q=\log\frac{Z(1)^2}{Z(2)}+\log\frac{Z(2)}{Z^v(2)}=\log\frac{Z(1)^2}{Z^v(2)}=\log\frac{160000}{200}=\log800.
$$
Since $e<3<800$, one has $\log800>1>\frac19$. The hypothesis of Lemma 1 fails. YM-R116 uses this pair only to show that $\Delta$ can be positive. That sign is the direction an upper bound on $\delta$ must absorb, and it is absorbed in Section 1.2 only after $Q\le\frac19$ has forced $p^v(s)\le\frac19$.

## 2. The proof of Lemma 1, line by line

Section 2 of YM-R118 was read after Section 1 of this note had been written. The identity (1) there is the doubling identity of Section 1.1 here. The proof is the paragraph that begins "By (1) at $y=x$ and $\delta(x)\ge0$".

The first sentence rearranges (1) to $p_j^v(x)=Q-2\delta(x)$. The inequality $p_j^v(x)\le Q$ is exactly the hypothesis $\delta(x)\ge0$. Nothing earlier in the displayed lemma supplies it. Two independent traces can have $\delta(x)<0$ and $Q\le\frac19$ at once: that is the multiplicity pair of Section 1.1, and the scan records it with $Q=-0.693147$ and a positive excess $3.698943$ at the fourth doubling. The $i=2$ failure proved in Section 1.1 is the comparison $e^{5/3}\le2$; the scan reports the doubling of largest excess, which is not $i=2$.

Set $a_m=p_j^v(D_j^m x)$ and $d_m=\delta(D_j^m x)$ for $m\ge1$. Estimate (S$^v$) at the box $x$, using $0\le p_j^v(x)\le Q\le\frac19$, gives $a_1\le\frac{29}{50}(p_j^v(x))^2\le\frac{29}{50}Q^2\le\frac{29}{4050}$. The last step is $\frac{29}{50}\cdot\frac1{81}=\frac{29}{4050}$, and $50\cdot81=4050$. If $0\le a_m\le\frac{29}{4050}$, then $a_m\le\frac19$, so (S$^v$) applies again and
$$
a_{m+1}\le\frac{29}{50}a_m^2\le\frac{29}{50}\cdot\frac{29}{4050}\,a_m=\frac{841}{202500}\,a_m.
$$
Since $841\cdot15=12615<202500$, the coefficient is strictly less than $\frac1{15}$, and the proof's $\le\frac1{15}a_m$ is valid. Nonnegativity of $a_m$ is the trace property of $Z^v$. Starting from $a_1$, every later $a_m$ stays at most $\frac{29}{4050}$.

Identity (1) at $D_j^m x$, together with $p_j\ge0$, is $d_{m+1}\le2d_m+a_m$. The dropped term is the untwisted cost, so this step is the trace property of $Z$, not of $Z^v$. Define $\Phi_m=d_m+\frac{15}{29}a_m$. Then
$$
\Phi_{m+1}\le2d_m+a_m+\frac{15}{29}\cdot\frac1{15}a_m=2d_m+\frac{30}{29}a_m=2\Phi_m,
$$
because $\frac{15}{29}\cdot\frac1{15}=\frac1{29}$ and $1+\frac1{29}=\frac{30}{29}=2\cdot\frac{15}{29}$. Hence $\Phi_i\le2^{i-1}\Phi_1$. The vortex cost $a_i$ is nonnegative, so $d_i\le\Phi_i$. The first potential is at most $\delta(D_jx)+\frac{15}{29}a_1$, and $\frac{15}{29}\cdot\frac{29}{50}=\frac{15}{50}=\frac{3}{10}$, which the program checks as $15\cdot10=50\cdot3$. The proof stops at the unreduced product $\frac{15}{29}\cdot\frac{29}{50}Q^2$. The lemma states the reduced constant $\frac{3}{10}$. The two are equal. One sentence of the proof is missing, and the inequality is the one claimed.

The same arithmetic shows why $\frac{3}{10}$ is tight for this bookkeeping. The first doubling spends $\frac{29}{100}Q^2$, and the allowance is $\frac{30}{100}Q^2$. Replacing $\frac{29}{50}$ by $\frac{3}{5}$ would spend the whole allowance on $a_1$ and leave nothing for $a_m$ with $m\ge2$. The looser budget of Section 1.2, $\frac{116}{399}<\frac{3}{10}$, is a different proof of the same bound; it is not the proof in YM-R118.

### 2.1. What the Lean statement assumes

`YMR118.transverse_growth` in `ledger/evidence/YM-R118/WideTori.lean` takes `Tr g` (nonnegative cost of $g$, and the sharp estimate), a nonnegative cost of $f$ at every length, and $g\le f$ at every length. The conclusion is
$$
(f-g)(2^{i+1}\ell)\le 2^i\Big((f-g)(2\ell)+\tfrac3{10}Q^2\Big)
$$
for every natural number $i$, including zero. The note's index $i$ is this index plus one: the note's first doubling is the Lean statement at $i=0$, and the factors $2^{i-1}$ and $2^i$ agree. The proof of the Lean theorem uses $g\le f$ only at the starting length. The hypothesis is quantified over every length. For the Wilson theory the stronger form is input (A), if that input has already been established on the boxes in the induction. `Hyp.le` is passed into `grow3` and `grow4` at every transverse length.

`doubling_cost_sharp` in `formal/YMFormal/ShortSide.lean` is the estimate (S) for a `Spectrum`: a summable sequence $\lambda_0\ge\lambda_1\ge\cdots\ge0$ with $\lambda_0>0$, each term contributing once to $Z(n)=\sum_j\lambda_j^n$ (`formal/YMFormal/Purity.lean`). Multiplicity is repetition of an equal eigenvalue. A coefficient that is not a positive integer is outside that statement. The statement and the opening of its proof were read; the proof was not finished, and it was not rebuilt.

### 2.2. Remark (b), remark (c), and the constant $\frac{29}{50}$

Remark (b) is right when $\delta(x)\ge0$. If the leading vortex eigenvalue $\lambda$ has multiplicity $m\ge2$ and every eigenvalue is at most $\lambda$, then $Z^v(2s)\le\lambda^s Z^v(s)$, so
$$
p_j^v(x)=\log\frac{Z^v(s)^2}{Z^v(2s)}\ge\log\frac{Z^v(s)}{\lambda^s}\ge\log m\ge\log2.
$$
Identity (1) gives $Q=p_j^v(x)+2\delta(x)\ge p_j^v(x)\ge\log2>\frac19$. A degenerate leading vortex eigenvalue cannot enter the hypothesis. The multiplicity pair of Section 1.1 has $p^v=\log2$ and $\delta<0$, so $Q$ is negative and the remark does not apply to it.

Remark (c) says that the constant $\frac{3}{10}$ survives up to about $Q=0.1674$ and fails at $Q=0.17$ for a spectrum with two levels. On the family used here the onset agrees with $0.1674$, and the failure at $0.17$ is real and later than the onset. The family is a vortex trace with eigenvalues $1$ and $\gamma$, each of multiplicity one, against the rank-one untwisted trace of eigenvalue $1+\gamma$. Then $Z^v(1)=Z(1)$, so $\delta(1)=0$ and $Q$ equals the vortex cost at side $1$. The ratio $\gamma$ is chosen so that this cost equals a prescribed $p$. The scan follows that family from $p=0.101$ to $p=0.220$ in steps of $0.001$, and from $0.166$ to $0.172$ in steps of $0.00002$, through sixteen doublings. The first positive excess is at $p=0.1674$ ($\gamma=0.091883$), at the third doubling; the largest excess on that sample is at the sixteenth. The preceding grid point $0.16738$ has no positive excess. At this onset the next cost is still below $\frac{3}{5}p^2$: the table gives $0.016743<0.016814$ at $p=0.1674$, and $0.017318<0.017340$ at $p=0.17$. The single comparison of the next cost with $\frac{3}{5}Q^2$ is not what fails. The third doubling is.

The same table tests (S) on this density. At $p=\frac19$ the next cost is $0.006929$ and $\frac{29}{50}p^2=0.007160$, so (S) holds. At $p=0.15$ the next cost is $0.013182$ and $\frac{29}{50}p^2=0.013050$, so the constant $\frac{29}{50}$ is already too small. That cost is outside the hypothesis of (S). It is not a counterexample to `doubling_cost_sharp`.

A coefficient that is not a multiplicity does break (S) inside the hypothesis. Take $Z(s)=1+\frac1{100}\cdot(\frac12)^s$. Then
$$
p(1)=\log\frac{40401}{40100},\qquad p(2)=\log\frac{160801}{160100}.
$$
The numerator gap at the first logarithm is $\frac{301}{40100}$, and $301\cdot9=2709<40100$, so $p(1)<\frac{301}{40100}<\frac19$. The second logarithm is $\log(1+v)$ with $v=\frac{701}{160100}$, hence greater than $\frac{701}{160801}$. And $\frac{29}{50}p(1)^2$ is smaller than $\frac{29}{50}(\frac{301}{40100})^2$. The cross-multiplication
$$
701\cdot50\cdot40100^2=56360750500000>422493210629=160801\cdot29\cdot301^2
$$
is the comparison of those two fractions. Thus $p(2)>\frac{29}{50}p(1)^2$ while $p(1)<\frac19$. The scan's $1808$ sharp failures, the largest with ratio $40.490280$, are samples with a real weight. The integer-multiplicity count is $0$, on the samples whose labels are `integer-two`, `integer-three`, `rank-one`, and `two-point`, and only when the vortex cost is at least $10^{-4}$. A smaller integer cost is not certified by that count.

### 2.3. The ordered scan

A sample is ordered when each vortex weight is at most the corresponding untwisted weight, or, for the two families that put the two traces on different eigenvalues, when $Z^v(s)\le Z(s)$ at every side tested. The families are: two and three eigenvalues with integer weights up to $6$ and $3$; forty rank-one pairs; a coarse real-weight grid; a dense real-weight grid (eigenvalue ratio $0.05,0.095,\ldots$, weights in twentieths); and the two-point family of Section 2.2. Integer families are doubled eight times from sides $1$, $2$, and $4$. The program counts $126839$ ordered samples. None with $Q\le\frac19$ has left side larger than the right side by more than $10^{-8}$.

The largest ratio on $Q\le\frac19$ is printed as $1.00000000$ at $Q=0$. The program sets the ratio to $1$ when the right side is at most $10^{-15}$ and the left side is within the tolerance. The largest ratio on the window $0.05\le Q\le\frac19$ is $0.99791638$, at the two-point sample with $Q=0.111$, where the excess is negative. That is the closest the scan comes to the bound while both sides are large enough to divide.

The smallest $Q$ with a positive excess is $0.1674$, the two-point sample above. The largest $Q$ with no positive excess is $27.54938963$. Samples with a large gap pass the bound at a large $Q$, so this last number does not say how far the hypothesis can be relaxed. The informative threshold in this scan is the smallest violating $Q$.

## 3. The transfer representation of $Z^v$ in a transverse direction

The action is the one in Section 3 of YM-R107 and in the setting of YM-R107b. For $G=SU(2)$, $a_0(U)=\frac12\operatorname{tr}U$, and normalized Haar measure,
$$
Z_\varepsilon=\int\prod_{\mathrm{links}}dU\ \exp\Big(\beta\sum_p\varepsilon_p\,a_0(U_p)\Big).
$$
The vortex partition function of YM-R107b is the case $\varepsilon=-1$ on the stack $\Sigma_{12}$ and $\varepsilon=+1$ on every other plaquette. The stack $\Sigma_{12}$ is the set of plaquettes of the plane $(1,2)$ based at $(x_1,x_2)=(0,0)$, one for each $(x_3,x_4)$. This is the parenthetical description in the Result of YM-R118. YM-R107b, Section 6, states that in a transverse direction this $Z^v$ is the trace of the powers of one transfer operator and that the operator differs from the untwisted one. The derivation below is from the action. It does not use the seed.

### 3.1. The operator is the same in every slice

Fix $j=3$ and fix the other three sides. Take direction $3$ as time. A plaquette of $\Sigma_{12}$ uses only directions $1$ and $2$, so it lies in a single time slice and contains no time link. The slice at time $t$ carries the reversed signs on the plaquettes of the plane $(1,2)$ based at $(x_1,x_2)=(0,0)$, one for each $x_4$. That set does not depend on $t$. The periodic identification in time adds no further sign: every layer of the stack is already the layer of its own slice.

Split the action as in the proof of Lemma 1 of YM-R107. Let $\mathcal H=L^2$ of the links of one slice. Let $\mathsf M_v$ multiply by
$$
\exp\Big(\frac\beta2\sum_{p\ \mathrm{spatial}}\varepsilon_p\,a_0(U_p)\Big),
$$
and let $\mathsf K$ be the integral operator whose kernel is the integral, over the time links, of the weights of the plaquettes that contain a time link. Those plaquettes lie in the planes $(1,3)$, $(2,3)$, and $(3,4)$. None of them belongs to $\Sigma_{12}$, so every one has $\varepsilon=+1$, and $\mathsf K$ is the temporal kernel of the theory with all signs positive. The operator of one step is $\mathsf T_{3,v}=\mathsf M_v\mathsf K\mathsf M_v$. It does not depend on which slice the step starts from.

A spatial plaquette belongs to exactly one slice. In $\operatorname{Tr}\mathsf T_{3,v}^{x_3}$ the factors $\mathsf M_v$ stand in pairs between the kernels, and $\mathsf M_v^2$ is multiplication by the full spatial weight of that slice, reversed signs included. The temporal weights sit in $\mathsf K$. Therefore $\operatorname{Tr}\mathsf T_{3,v}^{x_3}=Z^v$. The same construction with direction $4$ as time gives $\mathsf T_{4,v}$. Exchanging the coordinates $3$ and $4$ preserves $\Sigma_{12}$ as a set, so $F^v$ is symmetric in those two sides, which is the symmetry stated after (T$^v$) in YM-R118.

### 3.2. Nonnegative, and trace class if the untwisted kernel is

The configuration space of a slice is a power of $SU(2)$, hence compact, and $a_0$ is continuous, so the multiplier of $\mathsf M_v$ is continuous. It is positive for every choice of signs and every real $\beta$, because it is an exponential of a real number. YM-R107 uses "nonnegative" to mean positive semidefinite. Its Lemma 1 records that $\mathsf K$ is nonnegative because $U\mapsto e^{\beta a_0(U)}$ has positive character coefficients, the manuscript's Proposition `ym:sc-prop:positivity`, claim C23. That claim was not opened and is not re-proved here. Granting it at the same $\beta>0$,
$$
\langle\psi,\mathsf M_v\mathsf K\mathsf M_v\psi\rangle=\langle\mathsf M_v\psi,\mathsf K\,\mathsf M_v\psi\rangle\ge0,
$$
so $\mathsf T_{3,v}$ is nonnegative. If the kernel of $\mathsf K$ is continuous, the kernel $(U,U')\mapsto m(U)\,K(U,U')\,m(U')$ is continuous as well. The proof of Lemma 1 of YM-R107 then quotes Mercer's theorem: a self-adjoint positive-semidefinite operator with a continuous kernel on a compact space is trace class. The hypotheses of that sentence hold for $\mathsf T_{3,v}$ exactly when they hold for the untwisted operator built with the same $\mathsf K$. Mercer was not re-proved. The manuscript was not opened, so this note does not confirm that C23 is stated there for every $\beta>0$; it confirms only that YM-R107 invokes it for the untwisted kernel.

### 3.3. Why the slicing has to be transverse

If time is direction $1$, a plaquette of $\Sigma_{12}$ contains a time link, and the reversed sign sits in $\mathsf K$ rather than in $\mathsf M_v$. The character computation that follows shows that C23 does not pass to that kernel.

On $SU(2)$ the conjugacy class is the angle $\theta\in[0,\pi]$, with $a_0=\cos\theta$ and $\chi_n(\theta)=\sin((n+1)\theta)/\sin\theta$ for $n\ge0$. Then $\chi_0=1$ and $\chi_1(\theta)=2\cos\theta$. For $\varphi=\pi-\theta$,
$$
\chi_n(\pi-\theta)=\frac{\sin((n+1)\pi-(n+1)\theta)}{\sin\theta}=(-1)^n\chi_n(\theta),
$$
because $\sin((n+1)\pi-(n+1)\theta)=-(-1)^{n+1}\sin((n+1)\theta)=(-1)^n\sin((n+1)\theta)$. Also $\cos(\pi-\theta)=-\cos\theta$ and $\sin(\pi-\theta)=\sin\theta$. The class integral of $e^{-\beta a_0}\chi_n$ against $\sin^2\theta$ is therefore $(-1)^n$ times the class integral of $e^{\beta a_0}\chi_n$. If the character coefficients of $e^{\beta a_0}$ are positive, those of $e^{-\beta a_0}$ alternate. A temporal kernel built from the reversed weight is not nonnegative by the argument of C23.

### 3.4. The abelian filter

For compact $U(1)$, write $e^{\beta\cos\theta}=\exp\big(\frac\beta2(e^{i\theta}+e^{-i\theta})\big)$ and expand the exponential. Every Fourier coefficient is a sum of nonnegative terms when $\beta>0$. A product of such functions has nonnegative Fourier coefficients, and integrating out a time-link angle keeps the coefficients of the remaining angles nonnegative, so the temporal kernel is a nonnegative operator. A stack of spatial plaquettes again enters only through a positive multiplication operator. The representation of Section 3.1 is true for $U(1)$. It is not a step that distinguishes $SU(2)$ from $U(1)$, and YM-R118 does not use it as one: the seed remains the hypothesis.

## 4. The cost conditions

Conditional on the seed $\kappa(t)\le\kappa_0\le\frac1{80}$. Let $\theta=40\kappa_0\le\frac12$, $n_k=2^{k+3}t$, $w_k=2^{2k+5}t$, $N=n_{k+1}=2^{k+4}t$, and $R_k=\frac13100^{-4^k}$. The sets $I_k$ are those of Theorem 2 of YM-R118. Lemma 2 of YM-R112 is the statement $(\star)$ read in that note: for $\ell_3,\ell_4$ dyadic multiples of $t$, each at least $2t$, and for $n=2^Kt$,
$$
p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\frac{\theta^{2^K}}{40}.
$$
The factor $\max\{1,\ell/n-1\}$ is nondecreasing in $\ell$. Estimate (S) is used as stated in Section 1 of YM-R118 and is not re-proved here. The decimal logarithms in the proof of (C2) and (C3) in YM-R118 (the terms $-4.1$, $0.8$, $-13.29$, $-3.17$, and the phrase "19 binary orders") are not reused. The bound below is coarser and is enough.

### 4.1. Where (C4) is, and which boxes meet Lemma 2

Section 3 of YM-R118 states (C1), (C2), and (C3). It does not state (C4). The fourth condition is in the proof of Proposition 5: for $b\in I_k$, $p_3(n_k,2n_k,w_k,b)\le R_k^2$, and likewise $p_4(n_k,2n_k,a,w_k)\le R_k^2$ for $a\in I_k$.

The box $(N,2N,N,b)$ with $b\in I_k$ is the box at which (C2) calls $(\star)$. Here $N=2^{k+4}t$, so the index in Lemma 2 is $K=k+4$. The transverse sides are $N$ and $b$. Both are dyadic multiples of $t$. Since $k\ge0$, $N\ge2t$, and $b=2^jt$ with $1\le j\le2k+6$, so $b\ge2t$. Lemma 2 applies. The side $N$ contributes $\max\{1,N/N-1\}=1$. The side $b$ contributes at most $2^{k+2}-1$, because $2w_k/N=2^{k+2}$ and $2w_k$ is the largest element of $I_k$.

The box $(N,2N,a,N)$ with $a\in I_{k+1}$ is the box at which (C3) calls $(\star)$. The same index $K=k+4$ applies. The side $a$ is a dyadic multiple of $t$ and at least $2t$, and the largest element of $I_{k+1}$ is $8w_k$, with $8w_k/N=2^{k+4}$. The side $N$ again contributes the factor one. Lemma 2 applies.

The width identities used here are $2w_k/n_k=2^{k+3}$, $w_k/N=2^{k+1}$, $2w_k/N=2^{k+2}$, $w_k/n_k=2^{k+2}$, and $8w_k/N=2^{k+4}$. Each is an equality of exponents.

### 4.2. (C1)

For $a,b\in I_k$, $(\star)$ at $n=n_k$ gives
$$
p_1(n_k,2n_k,a,b)\le(2^{k+3}-1)^2\,\frac{\theta^{2^{k+3}}}{40}\le(2^{k+3}-1)^2\,\frac{1}{40\cdot2^{2^{k+3}}},
$$
the second step because $\theta\le\frac12$. This is at most $\frac1{200}$ once $5(2^{k+3}-1)^2\le2^{2^{k+3}}$. At $k=0$ the inequality is $5\cdot49=245<256=2^8$. For $k\ge1$, $(2^{k+3}-1)^2<2^{2k+6}$ and $5<8$, so it is enough that $2k+9\le2^{k+3}$. At $k=1$ this is $11\le16$. If it holds at $k$, then $2(k+1)+9=2k+11\le2^{k+3}+2\le2^{k+4}$. Thus (C1) holds for every $k\ge0$ and every $\theta\le\frac12$.

### 4.3. The iteration of (S)

Let $0\le e_0\le\frac19$ and $\alpha=\frac{29}{50}$. If a cost is at most $e_0$, then $m$ applications of (S) produce a cost at most $\alpha^{2^m-1}e_0^{2^m}$. The exponent of $\alpha$ is $1+2+\cdots+2^{m-1}=2^m-1$. Since $\alpha<1$ and $m\ge1$, this is strictly less than $e_0^{2^m}$. Each intermediate upper bound is at most $e_0$, so (S) may be applied at every step as soon as $e_0\le\frac19$.

For (C2) one has $m=k+1$ and $e_0\le(2^{k+2}-1)/(40\cdot2^{2^{k+4}})$. For (C3), $m=k+1$ and $e_0\le(2^{k+4}-1)/(40\cdot2^{2^{k+4}})$. For (C4), $m=k+2$ and $e_0\le(2^{k+3}-1)/(40\cdot2^{2^{k+3}})$. In all three cases $e_0<\frac19$. Indeed $9(2^{q}-1)<2^{q+4}$ and $40\cdot2^{E}>2^{E+3}$, so the comparison reduces to $q+1\le E$ with room: for (C2), $k+3\le2^{k+4}$; for (C3), $k+5\le2^{k+4}$; for (C4), $k+4\le2^{k+3}$. Each holds at $k=0$ and passes to $k+1$ because the right side at least doubles.

### 4.4. The comparison with $R_k^2$

Write $R_k^2=1/(9\cdot100^{2\cdot4^k})$ and $100^{2^{2k+1}}=2^{2^{2k+2}}5^{2^{2k+2}}$. Dropping the factor $\alpha^{2^m-1}<1$, it is enough to show $e_0^{2^m}\le R_k^2$. Replace $2^{k+r}-1$ by $2^{k+r}$, $9$ by $2^4$, and $5$ by $2^3$, and drop the positive power of $5$ that $40^{2^m}$ contributes on the other side. The resulting comparison of powers of two is
\begin{align*}
\text{(C2)}\quad&(k-1)2^{k+1}+4\le2^{2k+4},\\
\text{(C3)}\quad&(k+1)2^{k+1}+4\le2^{2k+4},\\
\text{(C4)}\quad&k\cdot2^{k+2}+4\le2^{2k+4}.
\end{align*}
At $k=0$ these are $2\le16$, $6\le16$, and $4\le16$. For (C3), the step from $k$ to $k+1$ has nonnegative slack $k\cdot2^{k+2}+12$. For (C4), the slack is $(k-1)2^{k+3}+12$, which is positive for $k\ge0$ (at $k=0$ it is $4$). For (C2), the bases $k=0,1,2$ are $2\le16$, $4\le64$, and $12\le256$, and for $k\ge2$ the step has slack $(k-2)2^{k+2}+12\ge12$. Therefore $e_0^{2^m}<R_k^2$ is more than enough, and the iterated cost is strictly below $R_k^2$, for every $k\ge0$ and every $\theta\le\frac12$.

The same argument gives (C2) and (C3) as stated in YM-R118, and (C4) as stated in the proof of Proposition 5. It does not check the use of (C4) inside that proof. That use is item 8 of the packet.

## 5. The inputs (B), (F), and (W)

The three inputs are checked against YM-R107b at the values of $m$ and $\rho$ that YM-R118 uses. The trace bound $b_e\le a_e^2$, the sharp doubling estimate, and the Hölder step of Theorem 2 there are not re-proved. The coefficient $\frac{17}{25}$ in the abstract statement, as a sum over later scales, is not re-derived. YM-R118 uses (F) only at $m=1$, and that one step is derived below.

### 5.1. (B), on the box $(n,2n)$

(B) is the display tagged (1) in the proof of Theorem 1 of YM-R107b:
$$
\rho(n,2n)\le\frac y2(1+y^2),\qquad y=e^\kappa-1,
$$
under $\kappa\le\frac1{19}$ and $0<\rho<1$. From $b_e\le a_e^2$,
$$
e^{-\kappa}=\frac{b_0+b_1}{(a_0+a_1)^2}\le\frac{1+\rho^2}{(1+\rho)^2},
$$
so $2\rho\le y(1+\rho^2)$. If $0\le\rho\le1$, then $\rho^2\le\rho$, hence $2\rho\le y(1+\rho)$ and $\rho\le y/(2-y)$ as soon as $y<2$. The bound $e^{1/19}<2$ gives $y<1$ throughout $\kappa\le\frac1{19}$, and then $y/(2-y)<y$, so $\rho\le y$. Therefore $1+\rho^2\le1+y^2$ and $\rho\le\frac y2(1+y^2)$.

YM-R118 applies this when $\kappa\le\frac1{200}$. At that value
$$
\frac y2(1+y^2)<0.0025064<\frac1{300}.
$$
Both comparisons are integer cross-multiplications in `inputs_bfw.rs`. Since $R_0=\frac1{300}$, the first half of display (2) in YM-R118 follows: $\rho\le\frac1{300}$ on every box $(n,2n,c,d)$ with $p_1\le\frac1{200}$. The transverse sides are the fixed sides of Theorem 1 of YM-R107b. The box is $B_0$, so this is $m=0$.

Inequality (2) of that theorem, $\kappa^{(0)}(n)\le\kappa$, is the hypothesis YM-R118 cites for (F). Its last step is $e^{-\kappa}(2+\rho)\ge\rho$. After $\rho\le y$ this is $\rho\le2/y$, and $y<1$ gives $2/y>2>y$. The same bound $e^{1/19}<2$ closes it.

### 5.2. (F), at $m=1$, with the actual $\rho$

The abstract statement in Section 3 of YM-R107b says that if $\kappa^{(0)}(n)\le\kappa\le\frac1{19}$ and $v\le F_0(n,2n)-F_1(n,2n)$, then for every $m\ge0$
$$
F_0(B_m)-F_1(B_m)\ge4^m\Big(v-\frac{17}{25}\kappa\Big),
$$
with $B_m=(2^mn,2^{m+1}n)$. At $m=1$ the value $v=-\log\rho(n,2n)$ equals $F_0-F_1$, so it is admissible, and $4\cdot\frac{17}{25}=\frac{68}{25}$ gives
$$
-\log\rho(2n,4n)\ge4\big(-\log\rho(n,2n)\big)-\frac{68}{25}\kappa.
$$
That is (F). The factor $4$ is one step, from $(n,2n)$ to $(2n,4n)$. It is not two successive applications of the same bound. The words "doubled twice" in step (i) of the induction name this one step.

The one-step identity does not use the packaging of later scales. Doubling side $1$ and then side $2$,
$$
F_e(2n,4n)=4F_e(n,2n)-2p_1^{(e)}(n,2n)-p_2^{(e)}(2n,2n).
$$
The costs of the flux sector are nonnegative, so with $U=F_0-F_1$, $\kappa^{(e)}=p_1^{(e)}(n,2n)$, and $s^{(0)}=p_2^{(0)}(2n,2n)$,
$$
U(2n,4n)\ge4U(n,2n)-2\kappa^{(0)}-s^{(0)}.
$$
Symmetry under the exchange of the two large sides is the statement labeled (S) in Section 3 of YM-R107b, so $s^{(0)}=p_1^{(0)}(2n,2n)$. The sharp estimate, which YM-R118 calls (S), then gives $s^{(0)}\le\frac{29}{50}(\kappa^{(0)})^2$ once $\kappa^{(0)}\le\frac19$. Inequality (2) and $\kappa\le\frac1{19}$ provide that smallness. Hence
$$
U(2n,4n)\ge4U(n,2n)-2\kappa-\frac{29}{50}\kappa^2.
$$
For $\kappa\le\frac1{19}$ the loss coefficient is at most $2+\frac{29}{50}\cdot\frac1{19}=\frac{1929}{950}$, and $\frac{1929}{950}<\frac{68}{25}$. Thus (F) holds on the hypothesis of the abstract statement. At the value used in YM-R118, $\kappa\le\frac1{200}$, the same loss is at most $\frac{20029}{10000}\kappa$, still below $\frac{68}{25}\kappa$.

Exponentiating gives $\rho(2n,4n)\le\rho(n,2n)^4\,e^{(68/25)\kappa}$. The program gives $e^{(68/25)/200}<1.0137<\frac{102}{100}$. Therefore, on every box with $p_1\le\frac1{200}$,
$$
\rho(2n,4n)\le\frac{102}{100}\,\rho(n,2n)^4.
$$
The fourth power is the actual $\rho$, not the floor $\log(2/y)-\log(1+y^2)$. This is the second half of display (2).

For $0\le\rho\le\frac1{100}$, $\delta=2\operatorname{artanh}\rho=\log\frac{1+\rho}{1-\rho}$. The integral $\operatorname{artanh}\rho=\int_0^\rho(1-t^2)^{-1}\,dt\le\rho/(1-\rho^2)$, so $\delta\le2\rho/(1-\rho^2)$. The quotient $2/(1-\rho^2)$ increases with $\rho$, and $(1/100)^2\le1/201$, so on this interval it is at most $20000/9999\le201/100$. Hence $\delta\le\frac{201}{100}\rho$. Also $\rho=\tanh(\delta/2)\le\delta/2$ for $\delta\ge0$: the derivative of $u-\tanh u$ is $\tanh^2 u$, and the value at $0$ is $0$.

The base bound $\rho\le\frac1{300}$ lies inside $\rho\le\frac1{100}$. After the step, $\frac{102}{100}(1/300)^4\le\frac1{100}$ because $102\le300^4$. The comparison of $\delta$ with $\rho$ applies on $(2n,4n)$ whenever the input $\rho$ was at most $\frac1{300}$. Smaller values produced by the induction stay in the same interval.

### 5.3. (W), at $m=0$, with the actual $\rho$

(W) quotes two statements from YM-R107b.

The Wilson bound is the first inequality of Theorem 2 there. On $L\times L\times\ell_3\times\ell_4$, with $L=2^{m+1}n$, $1\le T\le L$, and $1\le R\le L/2$,
$$
\langle W(R\times T)\rangle\le9^{T/L}\,\rho(B_m)^{2RT/L^2}.
$$
Theorem 3 (b) and (c) of YM-R118 use it with $n=n_k$ and $m=0$, so $L=2n_k$, and the rectangle lies in a plane parallel to $(1,2)$. The ranges match Theorem 3 (c). The hypothesis $\kappa\le\frac1{19}$ is (C1), which supplies $\kappa\le\frac1{200}$.

In the printed proof of Theorem 2 of YM-R107b, the bound $c\ge3.57$ is used once: to obtain $X=(1+u_0)\rho(B_m)<1$. Together with $R\le L/2$, that comparison replaces the exponent $2(L-R)/L$ by $2R/L$. No other step of that proof cites $3.57$. In the application, $\rho(B_0)\le\frac1{300}$ already from (B) at $\kappa\le\frac1{200}$, and $1+u_0\le e^\kappa\le e^{1/200}$ by the argument in the proof of Theorem 1 (c) at $m=0$. The iteration is not needed there: inequality (2) gives $\kappa^{(0)}(n)\le\kappa$. Thus $X\le e^{1/200}/300<1$. This does not use $3.57$. The bound $1+u_0\le e^{\kappa^{(0)}}$ is taken from that proof and is not re-derived. There is no circle: (B) does not use (W), and Theorem 2 of YM-R118, which later gives the stronger $\rho\le R_k$, does not use (W) either.

The constant $9$ is the inequality $4(1+e^{1/19})e^{1/19}<9$ in the same proof. The program checks it. At $\kappa\le\frac1{200}$ the same algebra gives a smaller product, and YM-R118 keeps $9$. The Schatten bound that produces the factor $4$ was not re-proved.

The flux inequality in (W) is the intermediate line in the proof of Theorem 1 (c): $\rho(B_m)\ge e^{-2^mn\,\epsilon(L)}e^{-\kappa}$. At $m=0$ this is $\rho(n,2n)\ge e^{-n\epsilon(L)}e^{-\kappa}$, hence $n\,\epsilon(L)\ge-\log\rho-\kappa$. Theorem 3 (b) writes that line with $n=n_k$. The rearrangement uses the actual $\rho$. The comparison of $-\log\rho-\kappa$ with $4^k\log100$ belongs to Theorem 3 and is not checked here.

No use of (W) at $m\ge1$ appears in the induction or in Theorem 3. The part of Proposition 5 after the sentence that introduces (C4) was not used for this check.

## 6. The induction on the grid

The claim is $\rho(n_k,2n_k,a,b)\le R_k$ for $a,b\in I_k$. Here $I_{k+1}=I_k\cup\{4w_k,8w_k\}$, $N=n_{k+1}=2n_k$, and $R_0=\frac1{300}$. The sequence defined by $R_{k+1}=27R_k^4$ stays at most $\frac1{300}$: $27<300^3$, so $0<r\le\frac1{300}$ implies $27r^4<r$.

The base $k=0$ is (C1) and the first half of display (2): $\rho\le\frac1{300}$ on $I_0^2$. No new width exists yet.

Write $r=R_k$, $x=r^2$, $w=w_k$, and $D=\frac{201}{100}\cdot\frac{102}{100}\,r^4$. The product of the two fractions is $\frac{20502}{10000}=2.0502$, so $D=2.0502\,x^2$.

### 6.1. Two old widths

For $a,b\in I_k$, (C1) at the old plane gives $p_1(n_k,2n_k,a,b)\le\frac1{200}$. Display (2), which is (F) at $m=1$, and the induction hypothesis then give
$$
\rho(N,2N,a,b)\le\frac{102}{100}\,r^4.
$$
Since $r\le\frac1{300}$ and $102\le300^4$, this is at most $\frac1{100}$. Section 5 then gives $\delta\le D$ on $I_k^2$. The input of (F) is the old plane. Lemma 1 is not used.

### 6.2. One new third side, and an old fourth side

Let $b\in I_k$ and $x=(N,2N,w,b)$. (C2) gives $p_3(x)\le r^2$. The doubled box in direction $3$ is $(N,2N,2w,b)$. The pair $(2w,b)$ lies in $I_k^2$, so step 6.1 gives $\delta\le D$ there. Thus
$$
p_3(x)+\delta(D_3x)\le Q:=r^2+D.
$$
For $x\le\frac1{90000}$, $D\le x/40000$, because $82008\le90000$. Hence $Q\le1.000025\,x$, and $1.000025/90000<\frac19$.

Lemma 1, applied with this $Q$, needs $\delta(x)\ge0$. The pair $(w,b)$ is old, so step 6.1 bounds $\delta(x)$ from above. The sign is input (A), $Z^v<Z$ on every box, and it is not produced by step 6.1. With that sign, both costs nonnegative, and (S$^v$), the lemma gives
$$
\delta(N,2N,4w,b)\le2\Big(D+\tfrac3{10}Q^2\Big),\qquad\delta(N,2N,8w,b)\le4\Big(D+\tfrac3{10}Q^2\Big).
$$
These are the second and third iterates: the third side runs $w\to2w\to4w\to8w$. Put $H=4\big(D+\frac3{10}Q^2\big)$. Then $H\ge D$, the old pairs remain under $H$, and $\delta\le H$ on $I_{k+1}\times I_k$.

The same bound $Q\le1.000025\,x$ gives
$$
H\le\Big(\frac{4\cdot20502}{10000}+\frac65\Big(\frac{40001}{40000}\Big)^2\Big)x^2=\frac{75206880006}{8000000000}\,x^2.
$$
Hence $H\le x/1000$ for every $x\le\frac1{90000}$.

### 6.3. A new fourth side, including two new widths

Let $a\in I_{k+1}$ and $x=(N,2N,a,w)$. (C3) gives $p_4(x)\le r^2$. The doubled box in direction $4$ is $(N,2N,a,2w)$. The pair $(a,2w)$ lies in $I_{k+1}\times I_k$, so step 6.2 gives $\delta\le H$ there, whether $a$ is old or new. Thus $p_4(x)+\delta(D_4x)\le Q':=r^2+H\le1.001\,x$, and $1.001/90000<\frac19$.

The sign $\delta(x)\ge0$ is again (A). Lemma 1 then gives, for both $b\in\{4w,8w\}$,
$$
\delta(N,2N,a,b)\le4\Big(H+\tfrac3{10}Q'^2\Big)=16D+\tfrac{24}5Q^2+\tfrac65Q'^2=:E.
$$
The fourth side runs $w\to2w\to4w\to8w$, and the bound at the third iterate covers the second. Since $E=4\big(H+\frac3{10}Q'^2\big)\ge H$, the pairs already bounded in step 6.2 remain under $E$. Therefore $\delta\le E$ on $I_{k+1}^2$.

The three pair types sit in this order. Two old widths are step 6.1. One new third side and one old fourth side are step 6.2. One old third side and one new fourth side are step 6.3 with $a\in I_k$. Two new widths are step 6.3 with $a\in\{4w,8w\}$; their input $(a,2w)$ is one new side and one old side, already obtained in step 6.2. No application reads a bound that the same application is producing.

### 6.4. The arithmetic

With $x\le\frac1{90000}$,
$$
16D=32.8032\,x^2\le32.81\,x^2,
$$
$$
\tfrac{24}5Q^2\le4.81\,x^2,\qquad\tfrac65Q'^2\le1.21\,x^2,
$$
so $E\le(32.81+4.81+1.21)\,x^2=38.83\,x^2\le38.9\,r^4$. Since $\rho=\tanh(\delta/2)\le\delta/2$,
$$
\rho(N,2N,a,b)\le\tfrac12 E<19.5\,r^4\le27\,r^4.
$$
The last comparison is $19.5\le27$. The identity $27\cdot(\frac13)^4=\frac13$ is $27\cdot3=81$, so $27r^4=R_{k+1}$. Thus $\rho\le R_{k+1}$ on $I_{k+1}^2$.

The inequalities are strict at $x=\frac1{90000}$ except the final comparison with $27$, which has room. The program checks each cross-multiplication. It does not recompute the decimal logarithms in the proofs of (C2) and (C3).

## 7. Theorem 3, Corollary 4, and the threshold $\frac1{45}$

Conditional on the seed. This section assumes Theorem 2 in the form $\rho\le R_k$ on $(n_k,2n_k,a,b)$ for $a,b\in I_k$, the cost condition (C1), input (A), and input (W) at $m=0$ as checked in Section 5. The Hölder step in Theorem 2 of YM-R107b is not re-proved. The bound $1+u_0\le e^{\kappa^{(0)}}$ is not re-derived. The three cases of Proposition 5 are not checked here.

### 7.1. The vortex ratio

For $\rho\ge0$,
$$
1-\frac{Z^v}{Z}=\frac{Z-Z^v}{Z}=\frac{2\rho}{1+\rho}.
$$
The second equality is the one in the proof of Theorem 1 (b) of YM-R107b. Since $1+\rho\ge1$, the quotient is at most $2\rho$. Theorem 2 gives $\rho\le R_k$, and (A) gives $\rho>0$. Therefore $0<1-Z^v/Z\le2R_k$. This is Theorem 3 (a).

### 7.2. The flux energy

(W) quotes the intermediate line in the proof of Theorem 1 (c) of YM-R107b: $\rho(2^mn,2^{m+1}n)\ge e^{-2^mn\,\epsilon(L)}e^{-\kappa}$. At $m=0$ the time extent is $n$ and $L=2n$. With $n=n_k$ and transverse sides $a,b\in I_k$,
$$
n_k\,\epsilon(L)\ge-\log\rho-\kappa.
$$
Here $\kappa$ is the cost $p_1(n_k,2n_k,a,b)$. Condition (C1) gives $\kappa\le\frac1{200}$, which lies inside the hypothesis $\kappa\le\frac1{19}$ of that theorem. Theorem 2 gives $\rho\le R_k=\frac13\,100^{-4^k}$, so $-\log\rho\ge\log3+4^k\log100$ and
$$
-\log\rho-\kappa\ge4^k\log100+\log3-\tfrac1{200}.
$$
For $0<x<1$ the series gives $e^x=\sum x^k/k!<\sum x^k=1/(1-x)$. At $x=\frac1{200}$ this is $e^{1/200}<200/199$. The comparison $200<2\cdot199$ gives $200/199<2<3$, so $\log3>\frac1{200}$. Dropping that positive term leaves $n_k\,\epsilon(L)\ge4^k\log100$.

Now $n_k=2^{k+3}t$ and $L=2n_k=2^{k+4}t$, so $4^k/n_k=2^{k-3}/t$ and $L/(128t^2)=2^{k+4}t/(2^7t^2)=2^{k-3}/t$. The two quotients agree, and $\epsilon(L)\ge(\log100)\,L/(128t^2)$. The comparison $\log100/128\ge\frac1{28}$ is $e^{32/7}<100$, because $128/28=32/7$. Twenty terms of the series, plus the geometric majorant of the tail, give a strict rational upper bound for $e^{32/7}$. That bound truncates to $96.68212849$ and lies below $100$. Therefore $\epsilon(L)\ge L/(28t^2)$. This is Theorem 3 (b). The printed decimal $0.03597\ldots$ is not used.

The same comparison is the second half of the display in Theorem 2 of the Result of YM-R118. There $x_1x_2=n_k\cdot2n_k=2n_k^2=128\cdot4^kt^2$, so $(\log100)/128\cdot x_1x_2/t^2=4^k\log100$, and the comparison with $x_1x_2/(28t^2)$ is again $\log100/128\ge\frac1{28}$.

### 7.3. Wilson loops parallel to $(1,2)$

Theorem 2 of YM-R107b, at $m=0$, gives $\langle W(R\times T)\rangle\le9^{T/L}\rho^{2RT/L^2}$ for a rectangle with side $T$ along direction $1$ and side $R$ along direction $2$, on the lattice $L\times L\times a\times b$, with $1\le T\le L$ and $1\le R\le L/2$. The periodic theory is invariant under translations, so the same number bounds every axis-aligned rectangle of those side lengths in a plane parallel to $(1,2)$. The hypothesis $p_1\le\frac1{19}$ is (C1).

Since $\rho\le R_k=\frac13\,100^{-4^k}\le100^{-4^k}$,
$$
\rho^{2RT/L^2}\le100^{-4^k\cdot2RT/L^2}.
$$
Here $L=2n_k$, so $L^2=4n_k^2$ and $2RT/L^2=RT/(2n_k^2)$. Also $n_k^2=2^{2k+6}t^2=64\cdot4^kt^2$, hence $2n_k^2=128\cdot4^kt^2$ and $4^k/(2n_k^2)=1/(128t^2)$. The exponent is $RT/(128t^2)$. Thus
$$
\rho^{2RT/L^2}\le\exp\Big(-\frac{(\log100)\,RT}{128t^2}\Big)\le\exp\Big(-\frac{RT}{28t^2}\Big),
$$
by the same comparison $e^{32/7}<100$. The factor $9^{T/L}$ is kept. This is Theorem 3 (c).

### 7.4. The cube

The set $I_k$ is $\{2^jt:1\le j\le2k+6\}$. The side $L=2^{k+4}t$ has index $j=k+4$. For $k\ge0$ one has $k+4\ge1$, and $(2k+6)-(k+4)=k+2\ge2$, so $L\in I_k$. Part (c) applies with $a=b=L$, and the lattice is the cube $L^4$.

The periodic Wilson measure on a cube is invariant under permutations of the four axes. A permutation sends an axis-aligned rectangle to an axis-aligned rectangle in the image plane, and every side equals $L$, so the constraints $1\le T\le L$ and $1\le R\le L/2$ are the same in every plane. There are six coordinate planes. The bound of (c) therefore holds in every one of them. This is Theorem 3 (d).

The printed proof invokes that symmetry of the cube. It does not invoke (P) as a source of a second seed. Statement (P), the invariance of $F$ under permutations of the four sides, identifies $p_1(t,2t,2t,2t)$ with the short-side cost in every direction. Part (d) does not need that identification. The seed that enters (d) is the one seed already used to reach (c).

### 7.5. Corollary 4

Let $L_k=2^{k+4}t$. For fixed $T\ge1$, the quotient $T/L_k$ tends to $0$, so $9^{T/L_k}=\exp((T/L_k)\log9)$ tends to $1$. Parts (c) and (d) give
$$
\langle W(R\times T)\rangle_{C_k}\le9^{T/L_k}\exp\Big(-\frac{RT}{28t^2}\Big)
$$
in every coordinate plane. The exponential does not depend on $k$, so the limsup as $k\to\infty$ is at most $\exp(-RT/(28t^2))$. The same holds on the lattices $2n_k\times2n_k\times a_k\times b_k$ with $a_k,b_k\in I_k$, for the planes parallel to $(1,2)$, by (c) alone. If $T$ grows with $L$, the prefactor need not tend to $1$. The corollary is for fixed loops.

The limsup of the finite-volume expectations does not use compactness. The sentence that every limit point obeys the bound uses the existence of those limit points. That existence is compactness of a product of compact groups, and it was not re-proved. The remark that the limit points are Gibbs states is not used in the one-line proof of the corollary, and it was not checked.

### 7.6. The threshold $\frac1{45}$

The statement `short_seed_after_five` in `formal/YMFormal/CollisionSeed.lean` was read and was not built. The box `shortBox n i` has side $n$ in direction $i$ and sides $2n$ in the other three directions, and `shortCost` is the cost of doubling that short side. The theorem says that if this cost is at most $\frac1{45}$ on every axis, if every side cost is nonnegative, if a cost at most $\frac19$ doubles to at most $\frac{29}{50}$ times its square, and if a cost at most $\frac3{16}$ doubles to at most $\frac58$ times its square, then the short cost at $32n$ is at most $\frac1{80}$ on every axis.

The proof is five applications of `wide_box_short_recurrence`. Each concludes that a short cost at most $a\le\frac1{45}$ doubles to at most $44a^2$. The five ceilings are
$$
44\cdot\Big(\frac1{45}\Big)^2\le\frac{2173}{100000},\qquad
44\cdot\Big(\frac{2173}{100000}\Big)^2\le\frac{2078}{100000},
$$
$$
44\cdot\Big(\frac{2078}{100000}\Big)^2\le\frac{1901}{100000},\qquad
44\cdot\Big(\frac{1901}{100000}\Big)^2\le\frac{1591}{100000},
$$
$$
44\cdot\Big(\frac{1591}{100000}\Big)^2\le\frac1{80},
$$
and $32n=2\cdot(2\cdot(2\cdot(2\cdot(2n))))$. Those five ceilings and $32=2^5$ are the integer comparisons in `theorem3_arith.rs`. The recurrence, the factor $44$, and the terminal estimate with $\frac58$ were not re-proved.

The Lean hypothesis bounds every axis. The seed in YM-R118 is one cost, $\kappa(t)=p_1(t,2t,2t,2t)$. By (P), a permutation of the sides sends `shortBox t i` to `shortBox t 0` and preserves $F$, so one bound $\kappa(t)\le\frac1{45}$ is a bound on every axis. The two trace estimates remain hypotheses. Under them, `short_seed_after_five` gives $\kappa(32t)\le\frac1{80}$. Every conclusion of YM-R118 that assumes the seed at threshold $\frac1{80}$ and scale $t$ then applies at scale $32t$. In particular the tension $1/(28t^2)$ becomes $1/(28\cdot(32t)^2)$. This is the paragraph in Section 4 of YM-R118. The Lean proof was not reworked.

The program also checks the coefficient identities behind $n_k^2=64\cdot4^kt^2$, behind $4^k/(2n_k^2)=1/(128t^2)$, behind $4^k/n_k=L/(128t^2)$, and behind the index gap $k+2$. It does not loop over $k$. The transcript ends with `ALL CHECKS PASSED`.

## 8. Proposition 5

Conditional on the seed. This section assumes Theorem 2, condition (C4) as derived in Section 4, Lemma 1 with $\delta\ge0$ at the box where it is applied, estimate (S$^v$), nonnegativity of $p_j$ and of $p_j^v$, the exchange identity for a cost, and the invariance of $F$ and of $F^v$ under the exchange of sides $3$ and $4$. Write $w=w_k$, $r=R_k$, and suppress the plane $(n_k,2n_k)$. Section 6 gives $r\le\frac1{300}$. The three cases are both transverse sides at most $2w$, one side above $2w$, and both sides above $2w$.

### 8.1. Both sides at most $2w$

For $0\le\rho\le r<1$, $\delta=2\operatorname{artanh}\rho\le2\operatorname{artanh} r$. The integral $\operatorname{artanh} r=\int_0^r dt/(1-t^2)$ is at most $r/(1-r^2)$, because $1-t^2\ge1-r^2$ on the interval. The quotient $2/(1-r^2)$ increases with $r$. At $r=\frac1{300}$ it equals $180000/89999$, and $180000/89999\le201/100$. Thus $d:=2\operatorname{artanh} r\le2.01\,r$ for every $r\le\frac1{300}$. On $I_k^2$ one has $\delta\le d\le2.01\,r$. Both factors $\max\{1,a/(2w)\}$ and $\max\{1,b/(2w)\}$ equal $1$, and $2.01\le2.04$. This is the case $a,b\le2w$.

### 8.2. One side above $2w$

Let $a\in I_k$ and $b=2^iw$ with $i\ge2$. Apply Lemma 1 to $x=(a,w)$ in the fourth direction. Condition (C4) gives $p_4(x)\le r^2$. The doubled box is $(a,2w)$, which lies in $I_k^2$, so Theorem 2 gives $\delta(a,2w)\le d$. The input of the lemma is therefore at most $Q\le r^2+d$. For $r\le\frac1{300}$,
$$
r^2+\tfrac{201}{100}r\le\tfrac{151}{75}r<\tfrac{101}{50}r=2.02\,r,
$$
and $2.02\,r<\frac1{19}<\frac19$. The sign $\delta(a,w)\ge0$ is (A). Lemma 1, after $i$ doublings, contributes the factor $2^{i-1}=b/(2w)$, and
$$
\delta(a,b)\le\frac b{2w}\Big(d+\tfrac3{10}Q^2\Big).
$$
The quadratic term satisfies $\frac3{10}(2.02\,r)^2\le r/100$, so $d+\frac3{10}Q^2\le2.02\,r\le2.04\,r$. The factor of $a$ is $1$. The case $a>2w\ge b$ is the same after exchanging sides $3$ and $4$.

### 8.3. Both sides above $2w$

Put $Q:=p_3(w,2w)+\delta(2w,2w)$. The same bound gives $Q\le r^2+d<2.02\,r<\frac1{19}$. Let $c(a)=p_3^v(a,2a)$ and $c_j=c(2^jw)$.

Identity (1) at the box $(w,2w)$ reads $c(w)=\delta(2w,2w)-2\delta(w,2w)+p_3(w,2w)$. The term $-2\delta(w,2w)$ is at most zero only if $\delta(w,2w)\ge0$. That sign is (A), on a box already covered by Theorem 2. The printed sentence "By (1), $c(w)\le Q$" does not name it. With the sign, $c(w)\le Q$.

Suppose $c(a)\le\frac1{19}$. Symmetry on the square $(2a,2a)$ and (S$^v$) give $p_4^v(2a,2a)\le\frac{29}{50}c(a)^2$. The exchange identity, with the nonnegative cost dropped, gives $p_3^v(a,4a)\le2c(a)+\frac{29}{50}c(a)^2$. At $c(a)=\frac1{19}$ this quantity is strictly below $\frac19$. A second use of (S$^v$) gives
$$
c(2a)\le\frac{29}{50}\Big(2c(a)+\frac{29}{50}c(a)^2\Big)^2\le\frac{12}5c(a)^2.
$$
The second comparison is worst at $c(a)=\frac1{19}$, where it is $\frac{29}{50}(1929/950)^2\le\frac{12}5$. Also $\frac{12}5\cdot\frac1{19}<1$. Starting from $c_0\le Q<\frac1{19}$, one obtains $c_{j+1}\le\frac{12}5 c_j^2$ at every $j$. The coarser bound $c_j\le Q\big(\frac{12}5 Q\big)^j$ follows, because $\frac{12}5 Q\le1$ turns the square into a higher power of a number at most one. In particular $c_j\le Q$ and $c_1\le\frac{12}5 Q^2$.

Let $s(a)=p_3^v(a,a)$. For $j\ge1$, the box $(2^jw,2^jw)$ is one doubling of side $3$ from a box whose cost is $c_{j-1}\le Q<\frac19$, so $s(2^jw)\le\frac{29}{50}c_{j-1}^2$. Identity (1), with the untwisted cost dropped, applied once in each transverse direction, gives $\delta(2a,2a)\le4\delta(a,a)+2s(a)+c(a)$. Divide by the square of the side and start from $\delta(2w,2w)\le d$. For $a=2^iw$ with $i\ge1$,
$$
\delta(a,a)\le\frac{a^2}{4w^2}\Big(d+\sum_{m\ge0}4^{-m-1}\big(2s(2^{m+1}w)+c_{m+1}\big)\Big).
$$
The general term is at most $\frac{89}{25}c_m^2\cdot4^{-m-1}$, and $c_m\le Q\big(\frac{12}5 Q\big)^m$, so the series is at most
$$
\frac{89}{100}Q^2\sum_{m\ge0}\Big(\frac{(\frac{12}5 Q)^2}4\Big)^m.
$$
The ratio increases with $Q$. At the larger value $Q=\frac1{19}$ the sum of the series is $9025/8989$, and $\frac{89}{100}\cdot9025/8989<\frac9{10}$. The tail is therefore strictly below $0.9\,Q^2$ for the smaller $Q$ of this proof. Hence $\delta(a,a)\le(a^2/(4w^2))(d+0.9\,Q^2)$.

For $b=2^ma$ with $m\ge1$ and $a\ge2w$, double the fourth side $m$ times. After the exchange of the transverse sides, the cost that appears is $p_3^v(2^\ell a,a)$. That cost is the result of doubling side $3$, its own side, starting from $s(a)\le\frac{29}{50}Q^2\le\frac19$. A cost at most $\frac19$ does not increase under (S$^v$), because $\frac{29}{50}\cdot\frac19<1$. Each step therefore contributes at most $s(a)$, and
$$
\delta(a,b)\le\frac ba\big(\delta(a,a)+s(a)\big).
$$
Since $a\ge2w$, one has $a^2/(4w^2)\ge1$. The inequality $\frac{29}{50}\le\frac35$ then absorbs $s(a)$ into the room between $0.9$ and $1.5$:
$$
\delta(a,b)\le\frac{ab}{4w^2}\big(d+1.5\,Q^2\big).
$$
Finally $Q\le2.02\,r$ gives $Q^2\le4.1\,r^2$, and $4.1\,r\le0.014$ at $r\le\frac1{300}$, so $1.5\,Q^2\le0.021\,r$. Thus $d+1.5\,Q^2\le2.031\,r\le2.04\,r$, and
$$
\delta(a,b)\le\frac{ab}{4w^2}\cdot2.04\,r.
$$
For $a,b\ge2w$ the product of the two factors $\max\{1,a/(2w)\}$ and $\max\{1,b/(2w)\}$ is exactly $ab/(4w^2)$. The case $a>b$ is the symmetry of $\delta$.

The three cases give the stated bound. In the first case the constant $2.01$ is smaller than $2.04$, and in the second case $2.02$ is smaller than $2.04$.

### 8.4. The sentence after the proof

The same estimate gives $\delta(a,a)/a^2\le2.04\,r/(4w^2)$. The identity $2.04/4=0.51$ makes this $0.51\,r/w^2$. Any limit of $\delta(a,a)/a^2$ along dyadic $a$ is at most $0.51\,R_k/w_k^2$. The note names remark (a) after Lemma 1, and the recurrence of step (ii) applied to the costs of $F$, as the reason the limit exists. Those steps are not written out in YM-R118. Section 8.5 writes the sum.

No step of this argument is true for $SU(2)$ and false for compact $U(1)$. The bound remains conditional on the seed.

### 8.5. The limit along dyadic squares

Conditional on the seed, and on the hypotheses used in Section 8: Theorem 2, (C4), (S), (S$^v$), symmetry of $F$ and of $F^v$ in the two transverse sides, identity (1), and $\delta\ge0$ at every transverse box, which is (A). In particular $\delta(w,2w)\ge0$ and $\delta(2w,2w)\ge0$. Write $a_j=2^jw$, $u_j=\delta(a_j,a_j)/a_j^2$, and $Q=p_3(w,2w)+\delta(2w,2w)$. Section 8.3 has $Q<2.02\,r<\frac1{19}$.

Apply (1) once in each transverse direction. Symmetry gives $p_4(a,a)=p_3(a,a)$ and the same equality for the vortex costs, so
$$
\delta(2a,2a)=4\delta(a,a)+2s^v(a)+c^v(a)-2s(a)-p_3(a,2a),
$$
where $s(a)=p_3(a,a)$, $s^v(a)=p_3^v(a,a)$, and $c^v(a)=p_3^v(a,2a)$. Divide by $4a^2$:
$$
u(2a)-u(a)=\frac{2s^v(a)+c^v(a)-2s(a)-p_3(a,2a)}{4a^2}.
$$
The four costs are nonnegative. If each is at most $\frac19$, the numerator is at most $\frac23$ in absolute value, and
$$
\big|u(2a)-u(a)\big|\le\frac{1}{6a^2}.
$$
Along $a_j=2^jw$ the sum of these differences from $j\ge J$ is at most $\frac29\,4^{-J}/w^2$. The series converges, so $(u_j)$ converges whenever the four costs stay at most $\frac19$.

Under Proposition 5 they do. (C4) gives $p_3(w,2w)\le r^2\le\frac1{90000}$. The recurrence of step (ii) of the proof of Proposition 5, applied to $F$, uses symmetry, the exchange identity, and (S). Its first cost is $c^F_0=p_3(w,2w)$. Since $\delta(2w,2w)\ge0$, this cost is at most $Q$, and $Q<\frac1{19}$. The comparison $\frac{29}{50}\big(2c+\frac{29}{50}c^2\big)^2\le\frac{12}5 c^2$ is worst at $c=\frac1{19}$, because $\frac{29}{50}\big(2+\frac{29}{50}c\big)^2$ increases with $c$, and at that value the rectangle cost $2c+\frac{29}{50}c^2=1929/18050$ is still below $\frac19$. Thus $c^F_{j+1}\le\frac{12}5(c^F_j)^2$. The bound used below is $c^F_j\le Q\big(\frac{12}5 Q\big)^j$. It follows by induction from $c^F_0\le Q$ and from $\frac{12}5 Q\le1$: the second factor replaces one copy of $c^F_j$ by $Q$ and turns the square into the next power. The same induction with the looser start $c^F_0\le r^2$ gives $c^F_j\le r^2\big(\frac{12}5 r^2\big)^j$. That formula is also an upper bound. It is not the one used for the numerator, because the right-hand side need not be at most $Q$. For $j\ge1$, the square cost $s(a_j)$ is one doubling of $c^F_{j-1}\le Q<\frac19$. Then $s(a_j)\le\frac{29}{50}(c^F_{j-1})^2\le c^F_{j-1}\le Q$, because $\frac{29}{50}\cdot\frac19<1$. Section 8.3 gives the same bounds for the vortex costs, with the same $Q$. Each of the four costs at $a_j$, $j\ge1$, is at most $Q$.

Therefore $\big|u_{j+1}-u_j\big|\le 6Q/(4a_j^2)=3Q/(2\cdot4^jw^2)$. The sum from $j\ge1$ equals
$$
\frac{3Q}{2w^2}\sum_{j\ge1}4^{-j}=\frac{3Q}{2w^2}\cdot\frac13=\frac{Q}{2w^2},
$$
since $\sum_{j\ge1}4^{-j}=\frac13$. The numerator bound is $2Q+Q+2Q+Q=6Q$, and $6/4=\frac32$. The sequence is absolutely Cauchy. It converges. Section 8.4 already has $u_j\le0.51\,r/w^2$ for every $j\ge1$, so the limit is at most $0.51\,R_k/w_k^2$.

The sentence after Proposition 5 in YM-R118 names remark (a) after Lemma 1 and the recurrence of step (ii) applied to $F$. Those are the lower bound of the same shape and the decay of the untwisted costs. Neither is written there as a sum. The sum is the estimate above. The limit exists. Finding 4 asks for this estimate to be inserted. It does not ask for the sentence to be weakened to a limsup.

An alternating sequence does not give a counterexample inside the cost cap. Take $w=1$, $r=\frac1{300}$, and $\varepsilon=\frac{17}{30000}$, so that the values $2\varepsilon$ and $3\varepsilon$ stay at most $0.51\,r$. The identity would require the combination of the four costs to equal $\pm4^{j+1}\varepsilon$. Since $2s^v+c^v\le3\max(s^v,c^v)$, some cost is then at least $4^{j+1}\varepsilon/3$. That quantity exceeds $\frac19$ as soon as $4^{j+1}\cdot51>30000$, which first happens at $j=4$. At $j=3$ the same comparison still gives a cost of at most $\frac19$. The pattern is a relation among costs. It was not realized by a spectrum, and at $j=4$ it lies outside (S).

The pair $Z=2^{ab}+1$ and $Z^v=2^{ab}$ is a trace in each direction: the plain eigenvalues are $2^b$ and $1$ when the fourth side is $b$, and $2^a$ and $1$ when the third side is $a$. Then $\delta(a,b)=\log(1+2^{-ab})$, the vortex costs vanish, and the plain cost of doubling the third side is $2\delta(a,b)-\delta(2a,b)\ge0$. On the squares $a=2^j$ the ratio decreases through every positive printed value: $1.5156155454108710\times10^{-2}$ at $a=2$, then $9.5366704052265030\times10^{-7}$, then $8.4703294725430166\times10^{-22}$. From $a=4$ onward it lies below $0.51/300$. The value at $a=2$ lies above that comparison. At $a=64$ the power $2^{-a^2}$ underflows and the printed ratio is $0$. The symmetry $\delta(a,2a)=\delta(2a,a)$ prints as zero, and the residual of the identity at $a=2$ and $a=4$ is at most $10^{-9}$ times $\delta(a,a)$. This trace converges. It was not used to derive the Cauchy estimate. It does not satisfy the seed: the ratio at $a=2$ is already larger than $0.51/300$, and nothing in the pair is a short-side cost of a gauge theory.

No step of this estimate is true for $SU(2)$ and false for compact $U(1)$.

## 9. The Lean file and the whole grid

`ledger/evidence/YM-R118/WideTori.lean` was read at `9cc1650c`, the parent of this branch, and was not built. The declarations in that copy are `transverse_growth`, `grow3`, `grow4`, `two_step`, `closing`, and `wide_induction`, together with `R`, `R_zero`, `R_succ`, `R_pos`, and `R_le`. The names `grid_step` and `all_widths` do not occur in that copy. The note at `9cc1650c` says that they are not in the repository until they compile. That sentence is accurate for that commit. It is not accurate for the later commit `6255aa9b`, which Section 9.4 records.

### 9.1. What the compiled statements say

`transverse_growth` is Lemma 1 for two functions of one side. Section 2 records the index shift and the hypothesis $g\le f$ at every length. `grow3` and `grow4` are that statement in directions $3$ and $4$.

`two_step` bounds $\delta$ at third side $4w$ or $8w$ and fourth side $2w$, $4w$, or $8w$. Its hypotheses on $\delta$ and on $p_3$ quantify only over the fourth sides $w$ and $2w$. It is the step of the first version.

`closing` is the arithmetic of one scale, with $D=(20502/10000)x^2$, $Q=x+D$, and $Q'=x+4(D+(3/10)Q^2)$. The conclusion is $Q\le\frac19$, $Q'\le\frac19$, and
$$
\frac12\Big(16D+\frac{24}5Q^2+\frac65Q'^2\Big)\le27x^2
$$
for $0\le x\le\frac1{90000}$. Section 6 is the same arithmetic, with a tighter intermediate constant $19.5$ in place of the final $27$. The Lean proof uses the looser ceilings $(40001/40000)^2\le10001/10000$ and $(1001/1000)^2\le1003/1000$. Those two lines were not recomputed here.

`wide_induction` assumes $n(k+1)=2n(k)$ and $w(k+1)=4w(k)$, the cost $p_1\le\frac1{200}$ at the four pairs drawn from $\{w_k,2w_k\}$, the cost $p_3\le R_k^2$ at third side $w_k$ and fourth side $w_k$ or $2w_k$, and the cost $p_4\le R_k^2$ at third side $4w_k$ or $8w_k$ and fourth side $w_k$. It concludes $\rho\le R_k$ at the transverse sides $w_k$ and $2w_k$ only. The note's description of the first version matches this conclusion. Theorem 2 of the second version, which quantifies over all of $I_k$, is not this theorem.

### 9.2. The fields of `Hyp`

`Hyp` is a list of inequalities. It does not contain an operator.

| Field | What it says | Where this note meets it |
|---|---|---|
| `le` | $F^v\le F$ at every box | Input (A), weakened from the strict inequality $Z^v<Z$. Not re-proved |
| `f3`, `f4` | $p_3\ge0$ and $p_4\ge0$ at every box | Input (T) in directions $3$ and $4$. Not re-proved |
| `v3`, `v4` | In directions $3$ and $4$, $F^v$ has a nonnegative cost and obeys (S$^v$) | The representation is Section 3, conditional on the untwisted kernel. `doubling_cost_sharp` was not re-proved |
| `rho_nonneg` | $\rho\ge0$ | Follows from (A) for the Wilson ratio |
| `rho_le` | $\rho\le\delta/2$ | Section 5, for $\delta\ge0$ |
| `le_rho` | $\rho\le\frac1{100}$ implies $\delta\le\frac{201}{100}\rho$ | Section 5 |
| `base` | $p_1(n,2n)\le\frac1{200}$ implies $\rho\le\frac1{300}$ | Section 5, from (B) |
| `plane` | $p_1(n,2n)\le\frac1{200}$ implies $\rho(2n,4n)\le\frac{102}{100}\rho(n,2n)^4$ | Section 5, from (F) at $m=1$ |

No field was shown false for the Wilson theory. The three that are not derived from the action in this note are `le`, `f3` and `f4`, and the sharp half of `v3` and `v4`. Each is an input the note names. `Hyp` does not include nonnegativity of $p_1$, the symmetry (P), or a cost bound on a width below $w_k$. The statements quantify over every natural number, including zero. The extension by zero was not re-checked.

The parenthetical in Section 3 of YM-R118, that `Hyp` is (A), (T), (T$^v$), the two comparisons of $\rho$ with $\delta$, and display (2), is a gloss. The file contains the inequalities in the table, not the transfer operators.

### 9.3. The statement that would formalize the whole grid

Let $n(k+1)=2n(k)$, $w(k+1)=4w(k)$, and let $I_k$ be the dyadic widths from $2t$ through $2w_k$, with $w_k\in I_k$ and $I_{k+1}=I_k\cup\{4w_k,8w_k\}$. Assume `Hyp`. Assume (C1), (C2), and (C3): $p_1(n_k,2n_k,a,b)\le\frac1{200}$ for all $a,b\in I_k$; $p_3(n_{k+1},2n_{k+1},w_k,b)\le R_k^2$ for all $b\in I_k$; and $p_4(n_{k+1},2n_{k+1},a,w_k)\le R_k^2$ for all $a\in I_{k+1}$. Then $\rho(n_k,2n_k,a,b)\le R_k$ for every $k$ and all $a,b\in I_k$.

One step of that induction, the statement the note calls `grid_step`, is the following. If $0<r\le\frac1{300}$ and $\rho\le r$ on $I_k^2$, and if (C1) at scale $k$, (C2), and (C3) hold, then $\rho\le27r^4$ on $I_{k+1}^2$. The three pair types are the ones in Section 6: two old widths from `Hyp.plane` and `Hyp.le_rho`; one new width and one old width from `grow3` or `grow4`, with $\delta$ at the doubled box taken from the previous pair type; two new widths from the same lemma, with input $(a,2w_k)$ already bounded. The sign at each starting box is `Hyp.le`. The arithmetic is `closing`, or the tighter constants of Section 6.

`wide_induction` is the special case in which $I_k$ is replaced by $\{w_k,2w_k\}$. Its cost hypotheses are (C1), (C2), and (C3) only at those widths, and its call to `two_step` never sees a fourth side below $2w_k$ paired with a new third side. The whole-grid statement is not a renaming of `wide_induction`.

The base $k=0$ is `Hyp.base` on $I_0$, whose largest element is $2w_0$. Nothing in `wide_induction` supplies the widths in $I_k$ strictly below $w_k$. Section 6 carries them by `Hyp.plane` alone, because (C1) holds at every old pair and no transverse doubling is required.

The description of `grid_step` in this subsection is the statement this review would compile. Section 9.4 compares it with the declaration that was added later. That declaration bounds $\delta$. It does not conclude $\rho\le27r^4$.

### 9.4. The later commit on the source branch

This review was written from `9cc1650c`. The tip of `ym/YM-R118-claude-wide-tori` is now `6255aa9b`. That commit is not contained in this branch. It changes `WideTori.lean`, twelve lines of the note, and the transcript. The note at `6255aa9b` says the declarations were added to the file of the first version and that nothing else in the Lean file was changed. This review did not rebuild the file. The transcript at that commit prints an axiom line for `grid_step` and an axiom line for `all_widths`. Each names `propext`, `Classical.choice`, and `Quot.sound`. The transcript ends with `COMPILED WideTori.lean`. That transcript was read. It was not reproduced.

`wide_induction` at `6255aa9b` still assumes $i\le1$ and $j\le1$, and it still concludes $\rho\le R_k$ only at the widths $w_k$ and $2w_k$.

`grid_step` takes `Hyp`, a plane $(N,M)$, a unit $t$, and an index $m$. It assumes $\delta\le D$ for $1\le i,j\le m+1$, the cost $p_3\le\pi$ at third side $2^mt$ and at the old fourth sides, and the cost $p_4\le\pi'$ at fourth side $2^mt$ and at third sides $1\le i\le m+3$, together with $\pi+D\le\frac19$ and $\pi'+4\big(D+\frac3{10}(\pi+D)^2\big)\le\frac19$. It concludes
$$
\delta\le 16D+\frac{24}{5}(\pi+D)^2+\frac65\Big(\pi'+4\Big(D+\frac3{10}(\pi+D)^2\Big)\Big)^2
$$
for $1\le i,j\le m+3$. It does not mention $\rho$. The right-hand side is the quantity $E$ in the proof of Theorem 2.

`all_widths` assumes `Hyp` and $n(k+1)=2n(k)$. It assumes $p_1\le\frac1{200}$ for $1\le i,j\le 2k+6$, $p_3\le R_k^2$ at third side $2^{2k+5}t$ and fourth sides $1\le j\le 2k+6$, and $p_4\le R_k^2$ at fourth side $2^{2k+5}t$ and third sides $1\le i\le 2k+8$. It concludes $\rho\le R_k$ for $1\le i,j\le 2k+6$. In the notation of YM-R118, $w_k=2^{2k+5}t$ and $I_k=\{2^jt:1\le j\le 2k+6\}$, so the plane-cost range is $I_k$, the third-cost range is (C2), the fourth-cost range is $I_{k+1}$, which is (C3), and the conclusion is $\rho\le R_k$ on $I_k$. That is the statement in Section 9.3. The successor case of the proof calls `grid_step` at $m=2k+5$, then `Hyp.rho_le`, then `R_succ`. Section 9.5 reads the tactics inside `grid_step` and recomputes the two ceilings. Section 9.7 expands the successor comparison.

The paragraph after Theorem 2, as rewritten at `6255aa9b`, still describes `Hyp` as (A), (T), (T$^v$), the two relations between $\rho$ and $\delta$, and display (2). Finding 6 applies to that sentence as well. The author's note says that no reviewer has read the two new declarations. This subsection is a reading of the statements. Section 9.5 reads the proof of `grid_step`. The file was not built.

### 9.5. The proof of `grid_step`, and the call from `all_widths`

`grow3` and `grow4` are `transverse_growth` in the third and fourth sides. The proof of `transverse_growth` was read with them. It uses $g\le f$ at the starting length to get the vortex cost at most $Q$, then the sharp estimate, then the same potential $\Phi$ as the prose proof of Lemma 1. The hypothesis $g\le f$ is quantified at every length. The induction uses it only at the start. That is the sign of finding 1, present in the formal hypothesis and absent from the displayed lemma.

In `grid_step`, write $w=2^mt$. The old widths are $1\le i\le m+1$. The two new widths are $m+2$ and $m+3$.

The third-side step calls `grow3` at third side $w$ and at an old fourth side, with $Q=\pi+D$ and with the doubling index $g\in\{1,2\}$. The input $\delta(2w,\cdot)\le D$ is the hypothesis $hD$ at index $m+1$, rewritten by $2\cdot 2^mt=2^{m+1}t$. The input cost is $p_3\le\pi$. The lemma returns the factor $2^g$. The proof replaces it by $4$, using $2^g\le4$. For $g=1$ the factor $2$ would do, and $4$ is the factor of the second doubling. The resulting bound is $4\big(D+\frac3{10}(\pi+D)^2\big)$ at each new third side and each old fourth side.

The bound at fourth side $2w$, for every third side of the new grid, is the same number. An old third side takes it from $hD$, which is at most $D$, and $D\ge0$ because $hD$ at $(1,1)$ and `Hyp.le` give a nonnegative difference. A new third side takes it from the third-side step at fourth index $m+1$. This is the input a later call in the fourth direction needs at the doubled box.

The fourth-side step calls `grow4` at fourth side $w$ and at every third side of the new grid, with $Q=\pi'+4\big(D+\frac3{10}(\pi+D)^2\big)$. The cost input is $p_4\le\pi'$. The same replacement of $2^g$ by $4$ produces
$$
16D+\frac{24}{5}(\pi+D)^2+\frac65\Big(\pi'+4\Big(D+\frac3{10}(\pi+D)^2\Big)\Big)^2,
$$
which is the quantity $E$ in the proof of Theorem 2.

The final case split is the three pair types. Two old indices invoke $hD$ and use $D\le E$. One new third side and one old fourth side invoke the third-side step. A new fourth side, with the third side old or new, invokes the fourth-side step. No pair in $1\le i,j\le m+3$ is left out. The sign at each application of `grow3` or `grow4` is `Hyp.le`, at every length, not a bound inherited from $hD$.

`grid_step` does not call `Hyp.plane`. The bound $\delta\le D$ on the old square is a hypothesis. In `all_widths` that hypothesis is proved before the call: `Hyp.plane` and the inductive bound on $\rho$, then `Hyp.le_rho`, give $\delta\le\frac{20502}{10000}(R_k^2)^2$ for $1\le i,j\le 2k+6$. The call uses $m=2k+5$. The old range is then $I_k$, and the conclusion range $m+3=2k+8$ is $I_{k+1}$. The successor case uses `Hyp.rho_le`, `closing`, and `R_succ`. Section 9.7 records that the factor $\frac12$ in those two statements is applied once. The base $k=0$ is `Hyp.base` on all of $I_0$, from the cost hypothesis $p_1\le\frac1{200}$ on that whole square. Widths below $w_k$ are not supplied by `wide_induction`. They enter through that cost hypothesis and through `Hyp.base` or the inductive hypothesis.

The two ceilings inside `closing` are $(40001/40000)^2\le10001/10000$ and $(1001/1000)^2\le1003/1000$. Cross-multiplication gives
$$
40001^2\cdot10000=16000800010000<16001600000000=10001\cdot40000^2
$$
and
$$
1001^2\cdot1000=1002001000<1003000000=1003\cdot1000^2.
$$
Both differences are positive: $799990000$ and $999000$. These are the comparisons `norm_num` is asked to make. They were not left unexpanded.

The steps whose names are `linarith` were not expanded into sums in the reading above. Section 9.6 expands the steps inside `grid_step` and inside `step`. Section 9.7 expands the successor step of `all_widths`. The file was not built. No step of this reading distinguishes $SU(2)$ from $U(1)$.

### 9.6. One `linarith` step, expanded

The final `linarith` in the branch of `grid_step` where the fourth index is new compares the bound returned by `step4` with the quantity $E$. For $g=2$ the factor $2^g$ equals $4$, so `step4` returns
$$
4\Big(4\Big(D+\frac3{10}(\pi+D)^2\Big)+\frac3{10}Q'^2\Big),
$$
with $Q'=\pi'+4\big(D+\frac3{10}(\pi+D)^2\big)$. The goal is
$$
E=16D+\frac{24}5(\pi+D)^2+\frac65 Q'^2.
$$
Write $Q_2=(\pi+D)^2$ and $Q'_2=Q'^2$. The two sides are equal. Clearing a denominator of $10$,
$$
4\big(4(10D+3Q_2)+3Q'_2\big)=160D+48Q_2+12Q'_2
$$
and $10E$ is the same integer polynomial, because $4\cdot4\cdot10=160$, $4\cdot4\cdot3=48$, $4\cdot3=12$, $10\cdot\frac{24}5=48$, and $10\cdot\frac65=12$. The same identity was evaluated at the eight nonnegative triples $(D,Q_2,Q'_2)$ in `linarith_tail.txt`, including $(0,0,0)$ and $(90000,1,1)$. Both sides matched at each triple.

The old-pair branch has $\delta\le D$ and needs $\delta\le E$. The difference is
$$
E-D=15D+\frac{24}5 Q_2+\frac65 Q'_2,
$$
and $5(E-D)=75D+24Q_2+6Q'_2$. Each term is nonnegative once $D\ge0$, which is the line `hD0` in the proof, and the two squares are nonnegative. The branch with one new third side returns at most $4\big(D+\frac3{10}Q_2\big)=4D+\frac65 Q_2$. Its difference from $E$ is $12D+\frac{18}5 Q_2+\frac65 Q'_2$, and five times that difference is $60D+18Q_2+6Q'_2\ge0$. These are the three comparisons that close the case split.

The call inside `grow4` uses `step`. Its first `linarith` is the potential. Let $c$ be the vortex cost at the current length and $c'$ the cost at the double. The untwisted cost is dropped because it is nonnegative, and
$$
f(2m)-g(2m)+\frac{15}{29}c'\le 2\big(f(m)-g(m)\big)+c+\frac{15}{29}c'.
$$
The gate $c\le\frac{29}{4050}$ implies $c\le\frac19$, because $29\cdot9=261\le4050$, and then $c'\le c/15$. The coefficient $\frac{15}{29}\cdot\frac1{15}=\frac1{29}$, so the right side is at most
$$
2(f-g)+c+\frac{c}{29}=2(f-g)+\frac{30}{29}c=2\Big(f-g+\frac{15}{29}c\Big)\le2X,
$$
because $2\cdot15=30=29+1$. The second `linarith` is $c'\le\frac{29}{50}c^2\le c/15\le c$. The product comparison $\frac{29}{50}\cdot\frac{29}{4050}\le\frac1{15}$ is $841\cdot15=12615\le202500$. These are the comparisons the tactic is asked to make inside `step`.

For $g=1$ the factor $2^g$ is $2$, and the replacement by $4$ is slack. For $g=2$ the factor is $4$ and the comparison with $E$ is an equality. The proof is tight on a pair of two new widths. The file was not built. No step of this expansion distinguishes $SU(2)$ from $U(1)$.

### 9.7. The successor comparison in `all_widths`

The last tactic of the successor case of `all_widths`, at `6255aa9b`, follows the call to `grid_step` at $m=2k+5$, the call to `Hyp.rho_le` at the successor box, the rewrite by `R_succ`, and the ring identity $(R_k^2)^2=R_k^4$. The indices are those of Section 9.5. The goal's upper bound $2(k+1)+6$ equals $m+3$, so the call and the goal quantify over the same pairs in $I_{k+1}$. After the rewrite the goal is $\rho\le 27\,R_k^4$ at the plane $(n_{k+1},2n_{k+1})$.

The same call to `closing` that supplies the gates $Q\le\frac19$ and $Q'\le\frac19$ is instantiated at $x=R_k^2$, $D=\frac{20502}{10000}x^2$, $Q=x+D$, and $Q'=x+4\big(D+\frac3{10}Q^2\big)$. The call to `grid_step` sets $\pi=x$ and $\pi'=x$, so its $Q$ and $Q'$ are these two quantities. The bound it returns is
$$
E=16D+\frac{24}{5}Q^2+\frac65 Q'^2,
$$
the numerator of the third conjunct of `closing`. That conjunct, recorded in Section 9.1, is $E/2\le 27x^2$. `Hyp.rho_le` is $\rho\le\delta/2$, and `grid_step` is $\delta\le E$, so $\rho\le E/2$. The factor $\frac12$ is applied once. The left side of the third conjunct is already $E/2$, and $\rho$ is at most that same quantity. There is no second division. Division here is division in $\mathbb R$. The ring identity gives $27x^2=27\,R_k^4$, and `R_succ` gives $R_{k+1}=27\,R_k^4$. The tactic closes $\rho\le R_{k+1}$ from these three facts. It is the conclusion of `closing` already recorded in Section 9.5, composed with $\rho\le\delta/2$ and with $(R_k^2)^2=R_k^4$. It introduces no new numerical inequality. The ceilings inside `closing` stay the integer comparisons of Section 9.5.

The last tactic of `wide_induction` uses the same three facts, with `two_step` in place of `grid_step`. `two_step` returns the same expression $E$. The rewrite by `R_succ` stands before `Hyp.rho_le` there, and after it in `all_widths`. The order does not change the facts. `wide_induction` still concludes $\rho\le R_k$ only at the widths $w_k$ and $2w_k$.

The file was not built. No step of this identification is true for $SU(2)$ and false for compact $U(1)$.

## 10. The three-dimensional $\mathbb Z_2$ theory

The programs `ledger/evidence/YM-R116/z2_transfer.rs` and `ledger/evidence/YM-R116/z2_tables.rs` were read and not edited. Both enumerate closed surfaces as the kernel, over $\mathrm{GF}(2)$, of the link coboundary on plaquettes, and both split that kernel by the parity of the overlap with the stack of $01$-plaquettes at spatial position $(0,0)$. The new program uses that enumeration. It does not call those files.

A plaquette weight $\cosh\beta+\sinh\beta\,\sigma$ factors as $(\cosh\beta)\,(1+t\sigma)$ with $t=\tanh\beta$. The sum over link configurations is $2^{3V}(\cosh\beta)^{3V}$ times $\sum_k N_k t^k$, where $N_k$ is the number of closed surfaces of area $k$. The vortex changes the sign of $t$ on the stack, so a closed surface contributes with a minus when it meets the stack in an odd number of plaquettes. The signed sum is the even polynomial minus the odd polynomial, with the same prefactor. The prefactor is the same for $Z$ and for $Z^v$, and on a doubling of one side the volumes contribute $2\cdot 3V-3\cdot(2V)=0$. The same cancellation occurs in $\kappa=2\log Z(1,2,\ell)-\log Z(2,2,\ell)$, because $2V(1,2,\ell)=V(2,2,\ell)$. Every $\delta$, cost, and $\kappa$ below is computed from the two polynomials. The ratio $r$ of the odd polynomial to the even polynomial gives $\delta=\log(1+r)-\log(1-r)$ and $\rho=r$. The program evaluates the logarithms in the form $\ln(1+r)-\ln(1+(-r))$.

### 10.1. The enumeration against the configuration sum

On every shape in the run, the kernel dimension equals the volume plus $2$, the Gray code meets $2^{\mathrm{dim}}$ surfaces, and the empty surface is the unique even surface of area zero. The dimension identity is the one `z2_tables.rs` states for its own shapes. It also holds here on the tori with a side of length $1$.

On $2\times2\times1$ and $2\times2\times2$, at the integer weights $(A,B)=(2,1)$ and $(5,4)$, the sum over link configurations equals $2^{3V}$ times the even polynomial plus or minus the odd polynomial, for the plain weight and for the vortex. That is eight comparisons, all equal as integers. The weights are the ones `z2_tables.rs` uses for the same comparison.

### 10.2. Six archived values

The column $\delta(2\ell)$ of `ledger/evidence/YM-R118/transverse_z2.txt` is $\delta$ at third side $2\ell$. YM-R118, in the evidence paragraph for that file, says that values of $\delta$ below about $10^{-7}$ are good to four or five digits only, and that on $3\times3\times2$ at $\beta=0.10$ the archived $3.889161\times10^{-9}$ is $8.7\times10^{-6}$ too large in relative terms. The five values below are all larger than $10^{-7}$. The sixth is the value that sentence names. None of these six rows is used again as a Lemma 1 test or as a plane-step test.

| Box | $\beta$ | Archived | Recomputed | (recomputed $-$ archived)$/$archived |
|---|---|---|---|---|
| $2\times2\times2$ | $0.10$ | $3.953468\times10^{-4}$ | $3.953468\times10^{-4}$ | $+1.172938\times10^{-7}$ |
| $2\times2\times4$ | $0.10$ | $7.903576\times10^{-4}$ | $7.903576\times10^{-4}$ | $-2.567778\times10^{-8}$ |
| $2\times2\times4$ | $0.20$ | $1.235783\times10^{-2}$ | $1.235783\times10^{-2}$ | $+1.721494\times10^{-8}$ |
| $2\times3\times4$ | $0.20$ | $4.864322\times10^{-4}$ | $4.864322\times10^{-4}$ | $-3.250148\times10^{-8}$ |
| $2\times3\times4$ | $0.30$ | $5.598289\times10^{-3}$ | $5.598289\times10^{-3}$ | $-5.361652\times10^{-8}$ |
| $3\times3\times2$ | $0.10$ | $3.889161\times10^{-9}$ | $3.889127\times10^{-9}$ | $-8.706540\times10^{-6}$ |

The first five agree to the seven printed digits. The tolerance in the program is $6\times10^{-7}$, which is one unit in the seventh digit. The sixth agrees through five digits. The archived value is the larger one, by the relative amount $8.706540\times10^{-6}$ measured against the archived value. That is the note's $8.7\times10^{-6}$. The coefficients are nonnegative integers, so the separate even and odd evaluations do not cancel. The loss of digits in the archived file is the subtraction of two logarithms of traces, which is the mechanism that paragraph describes.

### 10.3. Lemma 1 on other rows

The index in the transcript is the index of `transverse_z2.rs`. For that index $i\ge1$, the inequality is $\delta(2^{i+1}\ell)\le 2^i\big(\delta(2\ell)+\frac3{10}Q^2\big)$, with $Q=p(\ell)+\delta(2\ell)$. This is the lemma at its own index $i+1$. The case $i=1$ of the lemma is $0\le\frac3{10}Q^2$ and is not tested. A row is a test of the implication only when $Q\le\frac19$. The slices $2\times2$, $2\times3$, $2\times4$, and $3\times3$ at $\beta\in\{0.10,0.20,0.30,0.40,0.50,0.60\}$ are the rows of part A of the archived file, and none of those pairs is used here.

Six rows meet $Q\le\frac19$. No ratio exceeds $1$.

| Slice | $\beta$ | Base $\ell$ | $Q$ | Steps | Largest ratio |
|---|---|---|---|---|---|
| $2\times2$ | $0.05$ | $1$ | $2.013906\times10^{-2}$ | $1$ | $0.169985$ |
| $2\times2$ | $0.08$ | $1$ | $5.208504\times10^{-2}$ | $1$ | $0.166455$ |
| $2\times2$ | $0.09$ | $1$ | $6.619952\times10^{-2}$ | $1$ | $0.165010$ |
| $2\times3$ | $0.08$ | $1$ | $4.114609\times10^{-2}$ | $1$ | $0.002036$ |
| $1\times2$ | $0.02$ | $1$ | $8.079947\times10^{-2}$ | $2$ | $0.449590$ |
| $1\times3$ | $0.08$ | $2$ | $4.276200\times10^{-2}$ | $1$ | $0.884379$ |

The four rows with both plane sides at least $2$ are one doubling each. The next length, $8$, has kernel dimension $4\cdot8+2=34$ on $2\times2$ and $6\cdot8+2=50$ on $2\times3$, and the enumeration stops at dimension $26$. The two-step row is $1\times2$ at $\beta=0.02$: the ratios at the transcript indices $i=1$ and $i=2$ are $4.495904\times10^{-1}$ and $4.495899\times10^{-1}$. A side of length $1$ repeats a link in some plaquettes. The same repetition is what `transverse_z2.rs` uses on a $1\times2$ slice. The largest ratio, $0.884379$, is on $1\times3$, which also has a side of length $1$.

On the rows with $Q>\frac19$ the inequality was not required. The printed ratios on those rows are still below $1$, including $0.924921$ at $Q=0.176901$ on $1\times2$, $\beta=0.12$, base $2$, and $0.413431$ at $Q=1.258137$ on $1\times2$, $\beta=0.28$, base $1$. These rows are not a search for the threshold. The first violation in the abstract scan of Section 2, at $Q=0.1674$, is a different family, and it is not reproduced by these gauge rows.

Whenever the vortex cost $q(\ell)$ was at most $\frac19$, the doubled cost satisfied $q(2\ell)\le\frac{29}{50}q(\ell)^2$. That includes the row $1\times2$, $\beta=0.12$, base $2$, whose $Q$ is above $\frac19$. The signs $p\ge0$, $q\ge0$, and $\delta\ge0$ hold on every row to the tolerance $10^{-9}$. The residual of $\delta(2\ell)-2\delta(\ell)-(q-p)$ is at most about $5\times10^{-16}$. That combination is an identity of the four logarithms, so the residual checks the floating-point arithmetic and not the gauge theory.

### 10.4. The plane step on other couplings

Part B of the archived file tests (B) and (F) at $n=1$ on the slices $1\times2$, $2\times2$, and $2\times4$. Its source loop uses $\beta\in\{0.06,0.08,0.10,0.12,0.14\}$ and $\ell\in\{1,2,3,4\}$, and it prints a row only when $\kappa\le\frac1{19}$. The couplings below avoid that set. A row is a test of the implication only when $\kappa\le\frac1{19}$.

Three rows meet the hypothesis. On each, $\rho(1,2)\le\frac y2(1+y^2)$ with $y=e^\kappa-1$, and $\rho(2,4)\le\rho(1,2)^4\exp\big(\frac{68}{25}\kappa\big)$.

| $\beta$ | $\ell$ | $\kappa$ | $\rho(1,2)$ | Base bound | $\rho(2,4)$ over the step bound |
|---|---|---|---|---|---|
| $0.04$ | $2$ | $1.284712\times10^{-2}$ | $3.216887\times10^{-3}$ | $6.466082\times10^{-3}$ | $0.117702$ |
| $0.05$ | $2$ | $2.011414\times10^{-2}$ | $5.040983\times10^{-3}$ | $1.016309\times10^{-2}$ | $0.113811$ |
| $0.05$ | $3$ | $1.560014\times10^{-2}$ | $7.528377\times10^{-3}$ | $7.863171\times10^{-3}$ | $0.034740$ |

Four further rows have $\kappa>\frac1{19}$ and were not tests: $\ell=1$ at $\beta=0.03$, $0.05$, and $0.07$, with $\kappa=0.118187$, $0.194897$, and $0.269810$, and $\ell=2$ at $\beta=0.09$, with $\kappa=0.065940$. The largest tested ratio is $0.117702$. The archived ratios on the printed rows of that file lie between about $0.013$ and $0.109$. The new ratios are of the same size and stay below $1$.

### 10.5. What this test does not say

The model is the three-dimensional $\mathbb Z_2$ gauge theory. The steps checked here are Lemma 1 and the plane step. Both are statements about partition functions with a vortex, and this run gives them no input that fails for compact $U(1)$. The test does not bear on the seed, and it does not promote either step from a finite check to a theorem. The volumes are the ones whose kernel dimension is at most $26$. A failure at a longer side, or at a $Q$ between $\frac19$ and the abstract scan's $0.1674$ on a torus with all sides at least $2$, is not ruled out by these rows.

## 11. Verdict

**Accept with corrections.** Every statement below that assumes the seed is conditional on the seed. This verdict does not accept the seed, uniqueness across volumes, or a mass gap. YM-R118 was not edited. The corrections are repairs for a later revision of that note.

The conditional arguments that this review checked do close once their inputs are stated. Lemma 1 holds if $\delta(x)\ge0$, both costs are nonnegative, and (S$^v$) holds. The grid induction closes for two old widths, for one old width and one new width, and for two new widths, with $\delta$ at each doubled box taken from the previous step and with the sign (A) at the starting box. Theorem 3 (a) through (d) and the limsup in Corollary 4 close under Theorem 2, (C1), (W) at $m=0$, and (A). Proposition 5 closes in the three cases, with constants $2.01$, $2.02$, and $2.04$, once $\delta(w,2w)\ge0$ is named. The five ceilings of `short_seed_after_five` hold as integer comparisons. The recurrence, the factor $44$, and the estimate with $\frac58$ were not re-proved. On the new $\mathbb Z_2$ rows of Section 10, Lemma 1 holds for $Q\le\frac19$ and the plane step holds for $\kappa\le\frac1{19}$. No step of this chain is true for $SU(2)$ and false for compact $U(1)$.

### Findings about existing notes

The file is `notes/YM-R118-wide-tori-area-law.md`. Severity is the effect on the displayed statements.

1. **Substantive.** The displayed Lemma 1, and the Result sentence that the proof uses only the trace property, omit $\delta(x)\ge0$. The proof uses the sign in its first sentence. Without the sign the bound is false for traces: one positive eigenvalue, with multiplicity $1$ in $Z$ and multiplicity $2$ in $Z^v$, has $Q=-\log2\le\frac19$ and breaks the case $i=2$. For the Wilson theory the sign is input (A), and it has to be in hand at the box where the lemma is applied. Repair: put $\delta(x)\ge0$ into the displayed lemma and into that Result sentence, and say that for Wilson the sign is (A).

2. **Substantive.** In the proof of Proposition 5, the line that concludes $c(w)\le Q$ from identity (1) drops $-2\delta(w,2w)$. The inequality needs $\delta(w,2w)\ge0$. That sign is (A) at $(w,2w)$, and the printed line does not name it. The three cases and the constants were checked with the sign in place. Repair: name (A) at $(w,2w)$ in that line. The constant $2.04$ is not withdrawn.

3. **Substantive for the file at `9cc1650c`, and partly superseded at `6255aa9b`.** In the file this review read first, `wide_induction` concludes $\rho\le R_k$ only at the widths $w_k$ and $2w_k$, and `grid_step` and `all_widths` do not occur. The note at that commit says the whole-grid statements are not in the repository until they compile. Repair for that text: the statement to compile is Section 9, and it is not a renaming of `wide_induction`. The later commit `6255aa9b` on `ym/YM-R118-claude-wide-tori` adds both declarations and labels them kernel-checked. Section 9.4 compares the statements with Section 9, and Section 9.5 reads the proof of `grid_step`. `grid_step` bounds $\delta$ by the quantity $E$. `all_widths` concludes $\rho\le R_k$ on $I_k$. Sections 9.6 and 9.7 expand the `linarith` steps on paper. This review did not build the file, so the kernel-checked label is the author's and is not confirmed here. This does not withdraw the prose Theorem 2.

4. **Minor.** The sentence after Proposition 5 says that $\delta(a,a)/a^2$ converges, and it names remark (a) after Lemma 1 and the recurrence of step (ii) applied to $F$. Those two appeals are the right ingredients, and they are not written there as a sum. Section 8.5 writes the sum. The constant $2.04$ does not need that sum. The existence of the limit uses estimate (S) for the untwisted costs and $\delta(2w_k,2w_k)\ge0$, so that the plain cost $p_3(w_k,2w_k)$ starts at most at $Q$, in addition to Theorem 2, (C4), (S$^v$), nonnegativity, the exchange identity, symmetry, and $\delta\ge0$ at every transverse box. Under those hypotheses the four costs at $a_j=2^jw_k$ stay at most $Q<\frac1{19}$, the differences are absolutely summable, and the limit exists and is at most $0.51\,R_k/w_k^2$. Repair: insert that estimate and name (S) and $\delta(2w_k,2w_k)\ge0$. The alternating pattern with values $2\varepsilon$ and $3\varepsilon$, at $\varepsilon=\frac{17}{30000}$, stays under $0.51/300$ and forces a cost above $\frac19$ at $j=4$. It is not a counterexample inside (S). The trace $Z=2^{ab}+1$, $Z^v=2^{ab}$ converges, and it was not a source of the estimate.

5. **Minor.** The limsup of the finite-volume Wilson expectations in Corollary 4, for fixed $T$, follows from $9^{T/L}\to1$. It does not use compactness. The sentence about every limit point uses existence of limit points, which was not re-proved. Repair: keep the limsup, and mark the limit-point sentence as depending on compactness that this argument does not prove.

6. **Minor.** The parenthetical in Section 3 of YM-R118, that `Hyp` is (A), (T), (T$^v$), the two comparisons of $\rho$ with $\delta$, and display (2), is a gloss. The file contains inequalities. `Tr.sharp`, the signs of $p_3$ and $p_4$, and $F^v\le F$ are inputs, not derivations from the action. Repair: do not read the gloss as supplying those inputs.

7. **Already recorded in YM-R118.** On $3\times3\times2$ at $\beta=0.10$, the archived $\delta=3.889161\times10^{-9}$ exceeds the surface recomputation by the relative amount $8.706540\times10^{-6}$, measured against the archived value. The note says $8.7\times10^{-6}$. Five archived values, each at least $4.8\times10^{-4}$, agree to seven printed digits. No further repair.

No finding here withdraws Theorem 2, Theorem 3, Corollary 4, or Proposition 5 once the signs in items 1 and 2 are written and the inputs those theorems name are granted. The finite $\mathbb Z_2$ rows produced no counterexample inside $Q\le\frac19$ or inside $\kappa\le\frac1{19}$.

### The weakest step

The weakest step is the sign $\delta\ge0$ at the box where Lemma 1 is applied. The displayed lemma omits it, the line $c(w)\le Q$ omits it again, and the bound is false without it. Every later call to Lemma 1 still requires that sign. An upper bound from the previous step does not produce it. For the Wilson theory it is (A), which this review did not re-prove. The arithmetic after the sign is in hand was checked and closes. The trace-class sentence for $\mathsf T_{j,v}$ was also not re-proved, but the note leaves it conditional on the untwisted kernel, so it is an open input rather than a hidden hypothesis. The absorption $\frac{29}{50}\le\frac35$ in Proposition 5 is tight and was checked before the factor $1.5$ was used. The $\mathbb Z_2$ ratios inside the hypotheses stay below $1$, with largest Lemma 1 ratio $0.884379$ and largest plane-step ratio $0.117702$.

### Comparison with the Result

Result item 14, as first written, named four repairs and omitted two that this section states: the statement to compile for the whole grid, and the gloss on `Hyp`. It now names every repair in the seven findings. The sentences of YM-R118 that those findings cite were read again for this comparison.

Finding 1. Result item 1 of YM-R118 displays Lemma 1 under $Q\le\frac19$ and says that the proof uses only the trace property. The definition writes $\delta>0$, which is not a hypothesis of that display. The proof begins "By (1) at $y=x$ and $\delta(x)\ge0$" and rearranges (1) to $p_j^v(x)=Q-2\delta(x)$. Result items 1 and 4 of this note match that reading. The multiplicity pair of Section 1.1 meets the displayed hypotheses and breaks the case $i=2$.

Finding 2. In Section 5 of YM-R118, step (i) of the case with both sides above $2w$ says "By (1), $c(w)\le Q$". Identity (1) at $(w,2w)$ is $c(w)=Q-2\delta(w,2w)$, with $Q=p_3(w,2w)+\delta(2w,2w)$. The dropped term is nonpositive only if $\delta(w,2w)\ge0$. Result item 11 matches. Section 8.3 records the same identity.

Finding 3. At `9cc1650c`, the paragraph after the proof of Theorem 2 calls `wide_induction` the abstract form of the first version, at the pairs of widths $w_k$ and $2w_k$ only, and the Labels row says `grid_step` and `all_widths` are not in the repository until they compile. Result item 12 matches that commit. Section 9.4 records the later commit `6255aa9b`, where those names are declarations. The statement of `all_widths` is the conclusion of Section 9.3. The statement of `grid_step` is the bound on $\delta$, not the bound on $\rho$.

Finding 4. The sentence after the proof of Proposition 5 says that $\delta(n_k,2n_k,a,a)/a^2$ converges along dyadic $a$, to a limit of at most $0.51\,R_k/w_k^2$. Section 8.4 checks the arithmetic of the upper bound. Section 8.5 writes the telescoping sum that the two named appeals were pointing at. The constant $2.04$ does not use that sum. The limit uses (S) for the untwisted costs and $\delta(2w_k,2w_k)\ge0$, which the three-case list does not contain. Result item 11, as first written, omitted both, and it also omitted nonnegativity of the costs and the exchange identity from the three-case list in Section 8. Those four hypotheses are now in item 11. The repair is to insert the estimate and to name (S) and $\delta(2w_k,2w_k)\ge0$, not to replace the limit by a limsup.

Finding 5. Corollary 4, in the Result and again in Section 4 of YM-R118, states the limsup and then the bound in every limit point. The proof is Theorem 3 (c), (d), and $9^{T/L}\to1$. The limit-point clause says the points exist by compactness. Result item 10 matches. The limsup does not use that clause.

Finding 6. The same paragraph after Theorem 2 says that the hypotheses of `wide_induction` are `Hyp`, described as (A), (T), (T$^v$), the two relations between $\rho$ and $\delta$, and display (2). Section 9.2 lists the fields. They are inequalities. `Tr.sharp`, the signs of $p_3$ and $p_4$, and $F^v\le F$ are inputs. Result item 12 matches.

Finding 7. The precision paragraph in the evidence of YM-R118 says that on $3\times3\times2$ at $\beta=0.10$ the archived value is $8.7\cdot10^{-6}$ too large in relative terms, and that values of $\delta$ below about $10^{-7}$ are good to four or five digits. Result item 13 matches the recomputed relative excess $8.706540\times10^{-6}$. No new discrepancy is claimed.

No finding was withdrawn. The multiplicity pair still fails (A), so it does not withdraw Theorem 2, Theorem 3, Corollary 4, or Proposition 5 once the signs are written and the named inputs are granted. The multiplicity pair of Section 1.1 is a counterexample to finding 2 as well as to finding 1. Identity (1) gives $c(w)=Q-2\delta(w,2w)$. For that pair, $\delta=-\log2$ at every side and the vortex cost is $\log2$, so $c(w)=\log2>Q=-\log2$. The pair does not meet (A), so it does not withdraw Proposition 5. The weight $\frac1{100}$ of Section 2.2 breaks (S) inside a cost below $\frac19$, so it lies outside `Tr`. That is a counterexample to reading the gloss of finding 6 as a proof of `Tr.sharp`. Section 8.5 writes the sum for finding 4. The trace $Z=2^{ab}+1$, $Z^v=2^{ab}$ stays below $0.51/300$ from the square of side $4$ and converges. The alternating pattern forces a cost above $\frac19$ at $j=4$ and was not realized by a spectrum. No sequence of states without a limit point was built. Finding 5 stays a repair to the written text.

Result item 11 against Section 8.5. The three cases use the list at the start of Section 8: Theorem 2, (C4), Lemma 1 with $\delta\ge0$ at the box where it is applied, (S$^v$), nonnegativity of $p_j$ and of $p_j^v$, the exchange identity, and symmetry. Item 11, before this comparison, named only Theorem 2, (C4), the sign at the starting box, (S$^v$), and symmetry. Nonnegativity and the exchange identity are now in the item. The upper bound $0.51\,R_k/w_k^2$ is Section 8.4 and does not need the series. The sentence that the sequence converges is Section 8.5. That section adds (S) for the untwisted costs and $\delta(2w,2w)\ge0$, because $Q=p_3(w,2w)+\delta(2w,2w)$ bounds the plain cost only when the second term is nonnegative. The sign $\delta(w,2w)\ge0$ that restores $c(w)\le Q$ is a different box. Item 11 now separates the two signs. The constant $2.04$ is not withdrawn.

Result item 12 against Section 9.6. Section 9.6 says that the comparison of `step4` with $E$ is an equality when $g=2$, and that the replacement of $2^g$ by $4$ is slack when $g=1$. A new fourth side occurs in both branches: index $m+2$ calls `step4` at $g=1$, and index $m+3$ calls it at $g=2$. Item 12, before this comparison, said that the new-fourth-side comparison is an equality. That sentence dropped the slack at $g=1$. It now says the equality is the case $g=2$. The old-pair difference $E-D$ and the one-new-third difference stay the nonnegative polynomials of Section 9.6. The coefficient check in `linarith_tail.rs` is the cleared identity $4\big(4(10D+3Q_2)+3Q'_2\big)=10E$, which is the case $g=2$.

Result item 14 against Sections 8.5 and 9.6. Item 14 names the telescoping estimate as the reason the bound $0.51\,R_k/w_k^2$ is a limit. Section 8.4 already has the same number as an upper bound, without convergence. Item 14 now says so, and it names (S) and $\delta(2w_k,2w_k)\ge0$ as hypotheses of the limit. Item 14 also said that Section 9.6 expands the steps in `grid_step`. It did not say that the successor step of `all_widths` is a different tactic. Section 9.7 is that tactic. It uses the third conjunct of `closing`, $\rho\le\delta/2$, and $(R_k^2)^2=R_k^4$. The factor $\frac12$ appears in `closing` and in `Hyp.rho_le` as the same factor, once. Item 14 now says that. No finding is added, and none is withdrawn.

The queue acceptance is met by the verdict in this section, the findings, and the transcripts named in Evidence. The items in "Not done, not checked" stay unchecked. They are not open items of the queue.

## Evidence

Binaries are built in a scratch folder outside the repository.

- `ledger/evidence/YM-R118g/lemma1_attempt.rs`, output `ledger/evidence/YM-R118g/lemma1_attempt.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/lemma1_attempt.rs -o build/lemma1_attempt
nice -n 19 build/lemma1_attempt
```

The transcript ends with `ALL CHECKS PASSED`. It records $1957/720>2$, $3<2^9$, the two integers in the comparison of $(33/32)^{18}$ with $1957/720$, the identity $2049^2=2^{22}+2^{12}+1$, the comparison $800>3$, and the budget comparisons $841\cdot200<202500$ and $116\cdot10<399\cdot3$. The inequality $e<3$ is the series argument in Section 1.1, not a line of the program.

- `ledger/evidence/YM-R118g/cost_bounds.rs`, output `ledger/evidence/YM-R118g/cost_bounds.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/cost_bounds.rs -o build/cost_bounds
nice -n 19 build/cost_bounds
```

The transcript ends with `ALL CHECKS PASSED`. It checks $5\cdot49<256$, $200\cdot49<40\cdot256$, the exponent comparisons of Section 4 for $k\le40$, and the five width ratios.

- `ledger/evidence/YM-R118g/inputs_bfw.rs`, output `ledger/evidence/YM-R118g/inputs_bfw.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/inputs_bfw.rs -o build/inputs_bfw
nice -n 19 build/inputs_bfw
```

The transcript ends with `ALL CHECKS PASSED`. The strict upper bound for $\frac y2(1+y^2)$ truncates to $0.002506323400$. The strict upper bound for $e^{(68/25)/200}$ truncates to $1.013692900671$. The strict upper bound for $4(1+e^{1/19})e^{1/19}$ truncates to $8.660176734705$. The integer comparisons are the lines that begin `ok:`.

- `ledger/evidence/YM-R118g/induction_arith.rs`, output `ledger/evidence/YM-R118g/induction_arith.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/induction_arith.rs -o build/induction_arith
nice -n 19 build/induction_arith
```

The transcript ends with `ALL CHECKS PASSED`. It checks $201\cdot102=20502$, $82008\le90000$, $40001/40000=1.000025$, both comparisons with $\frac19$, $102\le300^4$, the coefficient $\frac{75206880006}{8000000000}$ of $H$, $32.8032\le32.81$, $\frac{24}5(1.000025)^2\le4.81$, $\frac65(1.001)^2\le1.21$, $38.83\le38.9$, $19.45\le19.5\le27$, $27\cdot3=81$, and $27<300^3$.

- `ledger/evidence/YM-R118g/theorem3_arith.rs`, output `ledger/evidence/YM-R118g/theorem3_arith.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/theorem3_arith.rs -o build/theorem3_arith
nice -n 19 build/theorem3_arith
```

The transcript ends with `ALL CHECKS PASSED`. The strict upper bound for $e^{32/7}$ truncates to $96.68212849$. The integer lines are $200<2\cdot199$, the coefficient identities of Section 7, the five ceilings of `short_seed_after_five`, and $32=2^5$.

- `ledger/evidence/YM-R118g/prop5_arith.rs`, output `ledger/evidence/YM-R118g/prop5_arith.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/prop5_arith.rs -o build/prop5_arith
nice -n 19 build/prop5_arith
```

The transcript ends with `ALL CHECKS PASSED`. It checks $180000/89999\le2.01$, $27<300^3$, $r^2+2.01\,r\le(151/75)r<2.02\,r<\frac1{19}$, the one-side room $\frac3{10}(2.02)^2\le\frac1{100}$ at $r=\frac1{300}$, the closure $\frac{29}{50}(1929/950)^2\le\frac{12}5$, the tail factor below $0.9$, $\frac{29}{50}\le\frac35$, $4.1/300\le0.014$, $2.01+0.021\le2.04$, and $2.04/4=0.51$.

- `ledger/evidence/YM-R118g/z2_lemma_plane.rs`, output `ledger/evidence/YM-R118g/z2_lemma_plane.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/z2_lemma_plane.rs -o build/z2_lemma_plane
nice -n 19 build/z2_lemma_plane
```

The transcript ends with `ALL CHECKS PASSED`. It records $152$ checks and $0$ failures. The lines used above are the six `COMPARE` rows, the six `LEMMA` rows marked `INSIDE`, the three `PLANE` rows that print a ratio, and the integer matches `brute plain` and `brute vortex`.

- `ledger/evidence/YM-R118g/lemma1_scan.rs`, output `ledger/evidence/YM-R118g/lemma1_scan.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/lemma1_scan.rs -o build/lemma1_scan
nice -n 19 build/lemma1_scan
```

The transcript ends with `ALL CHECKS PASSED`. The lines used above are the unordered pair, the seven rows of the two-point table, the counts $126839$ and $1808$ and $0$, the ratio $40.490280$, the window sample at $Q=0.111$, the first two-point violation at $Q=0.1674$, and the clean value $27.54938963$. The integer line $56360750500000>422493210629$ is the weight-$\frac1{100}$ comparison.

- `ledger/evidence/YM-R118g/linarith_tail.rs`, output `ledger/evidence/YM-R118g/linarith_tail.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/linarith_tail.rs -o build/linarith_tail
nice -n 19 build/linarith_tail
```

The transcript ends with `ALL CHECKS PASSED`. The coefficient lines are $10\cdot24=48\cdot5$, $4\cdot4\cdot10=160$, $4\cdot4\cdot3=48$, and $4\cdot3=12$, together with the eight evaluations of the cleared polynomial. The tail lines are $6\cdot2=3\cdot4$, $(3/2)\cdot(1/3)=1/2$, and $3(1+4+\cdots+4^7)=4^8-1$. The alternating lines first print `over_one_ninth=true` at $j=4$. The trace lines are the seven `TRACE` rows. The residual at $a=2$ is $2.018\times10^{-18}$, and the symmetry column is zero.

## Not done, not checked

- Estimate (S) for a genuine spectrum was not re-proved. `doubling_cost_sharp` was not rebuilt. The positive half of Section 1.2 and the check in Section 2 both assume it.
- The scan does not exhaust the trace class. Integer weights stop at $6$ and $3$, the two-point search is one curve, and only that curve is doubled sixteen times. A violation at the ninth doubling of some other spectrum, with $Q\le\frac19$, is not ruled out.
- Items 3 through 6 are Sections 3 through 6 of this note. The manuscript proposition cited as C23 was not opened. The decimal logarithms in (C2) and (C3) of YM-R118 were not recomputed; the power-of-two bound replaces them. The coefficient $\frac{17}{25}$ was not re-derived as a sum over later scales. The bound $1+u_0\le e^{\kappa^{(0)}}$ and the Schatten step were not re-derived. Item 7 is Section 7. The recurrence `wide_box_short_recurrence`, the factor $44$, and the terminal estimate with $\frac58$ were not re-proved, and compactness of the limit points was not re-proved. Item 8 is Section 8. Section 8.5 is the telescoping estimate for $\lim_j\delta(2^jw_k,2^jw_k)/(2^jw_k)^2$. It uses (S) and $\delta(2w_k,2w_k)\ge0$, which the constant $2.04$ does not. The alternating cost pattern was not realized by a spectrum. Item 9 is Section 9. `WideTori.lean` at `9cc1650c` was read and not built. Section 9.4 reads the statements added at `6255aa9b`. Section 9.5 reads the proof of `grid_step` and the successor case of `all_widths`. Section 9.6 expands the `linarith` steps in `grid_step` and in `step`. For $g=2$ the comparison with $E$ is an equality, and for $g=1$ it is slack. Section 9.7 expands the successor `linarith` in `all_widths`. It is the third conjunct of `closing`, with the factor $\frac12$ applied once. The two ceilings inside `closing` are the integer comparisons in Section 9.5. The file was not built. Item 10 is Section 10. The enumeration stops at kernel dimension $26$, so the second doubling was not run on a torus with all sides at least $2$. Rows with $Q>\frac19$ were not used as tests of the implication. Item 11 is Section 11. The verdict is accept with corrections. The comparison of Section 11 with the Result includes the comparison of items 11, 12, and 14 with Sections 8.5 and 9.6. Result item 14 names each repair. The multiplicity pair was applied to the line $c(w)\le Q$, and the weight $\frac1{100}$ was applied to the gloss on `Hyp`. The trace in Section 8.5 converges and does not satisfy the seed. No sequence of states without a limit point was built. Sections 3 and 4 of YM-R118 were read. The queue acceptance is met. The gaps in this list stay unchecked.
- The seed is not decided.

## Questions for a reviewer

- The repair in Section 2 is to put $\delta(x)\ge0$ into the displayed lemma and into the Result sentence that now says the proof uses only the trace property, and to write the reduction $\frac{15}{29}\cdot\frac{29}{50}=\frac{3}{10}$ at the end of the proof. Is that the right repair, or does some later step produce the sign without (A)?
- `transverse_growth` assumes $g\le f$ at every length and uses it only at the starting length. Should the formal hypothesis be weakened to the starting length before the grid induction is compiled?
- The scan's first failure at $Q=0.1674$ matches remark (c) to the printed digit and occurs at the third doubling, while the next cost is still below $\frac35 Q^2$. Is the review's $0.1674$ the same two-level family?
- The two-step $\mathbb Z_2$ row in Section 10 has a side of length $1$. Is a torus with all sides at least $2$, carried through two doublings inside $Q\le\frac19$, required before the finite test is counted, or is the one-step test on $2\times2$ and $2\times3$ enough?
- Section 8.5 obtains the limit once the four costs stay at most $\frac19$. The alternating pattern forces a cost above $\frac19$ and was not realized by eigenvalues. Can a symmetric pair of traces, with a cost above $\frac19$, keep $\delta(a,a)/a^2$ from converging?

## Self-review

The sign $\delta(x)\ge0$ was the condition most likely to have been dropped. The multiplicity pair meets every hypothesis that the displayed lemma states and breaks the bound, so the dropped sign is necessary. The same pair is outside $g\le f$, which is what the Lean statement and the sentence after the proof both require. The arithmetic of $\Phi_m$ was checked as integer identities, including the reduction to $\frac{3}{10}$ that the proof does not write. The numerical test was not the family used to invent the constant: the two-point curve, the integer grids, and the real-weight grids were built after the proof had been read, and the weight $\frac1{100}$ was chosen because a fractional coefficient is the failure mode that `Spectrum` excludes. No ordered sample with $Q\le\frac19$ broke the bound. The clean value $27.55$ was not promoted to a threshold. Theorem 2 is not claimed. The transfer representation was checked by writing the temporal plaquettes that meet $\Sigma_{12}$: there are none when time is direction $3$ or $4$, and there are some when time is direction $1$ or $2$. The character substitution $\varphi=\pi-\theta$ was checked on $\chi_0$ and $\chi_1$ before being written for every $n$. The representation was then tested against compact $U(1)$ and does not distinguish the groups. For the cost conditions, the replacement of $5$ by $8$ and of $9$ by $16$ was the step most likely to lose the inequality. The resulting exponent comparison still closes, the slack of each inductive step was expanded, and `cost_bounds.rs` checks the comparison for every $k\le40$. The phrase "19 binary orders" was not adopted as a proved margin. For the inputs, the step most likely to be wrong was the identification of $p_2^{(0)}(2n,2n)$ with the doubled vacuum cost $p_1^{(0)}(2n,2n)$. It uses the exchange symmetry stated as (S) in Section 3 of YM-R107b, which is a different statement from the sharp estimate. The one-step loss $\frac{1929}{950}\kappa$ was compared with $\frac{68}{25}\kappa$ before the exponential was used, and the value $3.57$ was not used to obtain $X<1$. For the induction, the step most likely to read a bound before it exists is the pair of two new widths. Its input is the pair $(a,2w)$, which step 6.2 has already bounded, and $2w$ is old. The sign at the starting box was checked separately and is (A). The decimal ceilings $32.81$, $4.81$, $1.21$, and $38.9$ were compared with the unrounded products, and the gap $19.5<27$ was not treated as small. For Theorem 3, the step most likely to be misread is part (d). The symmetry of the cube moves a loop from a plane parallel to $(1,2)$ into the other five coordinate planes; it does not supply a short-side seed in a new direction. The seed for every axis is (P), and it is used in the threshold $\frac1{45}$, whose Lean hypothesis quantifies over all four axes. The comparison $\log100/128\ge\frac1{28}$ was not taken from the printed decimal $0.03597\ldots$; it is $e^{32/7}<100$. The factor $1/3$ inside $R_k$ was dropped only in the direction that enlarges the Wilson bound. The factor $44$ was not re-derived. For Proposition 5, the step most likely to lose the inequality is the absorption of the square cost $s(a)$ by $\frac{29}{50}\le\frac35$. The gap is one part in fifty, and the comparison was made before the factor $1.5$ was used. The coarser bound $c_j\le Q(\frac{12}5 Q)^j$ uses $\frac{12}5 Q\le1$ to replace a square by a higher power; it is not the sharp consequence of the recurrence. The sign at $(w,2w)$ was checked separately and is (A). The existence of the limit of $\delta/a^2$ was not promoted from the sentence that names it. For the Lean file, the step most likely to be misread is the range of `wide_induction`. Its conclusion allows only the exponents $i,j\le1$, so the widths are $w_k$ and $2w_k$. The successor $w(k+1)=4w(k)$ sends that pair to the next pair of the same kind. It does not send a width below $w_k$ anywhere. The names `grid_step` and `all_widths` were searched for as declarations and were not found. No field of `Hyp` was treated as discharged by the gloss in Section 3 of YM-R118. For the $\mathbb Z_2$ test, the step most likely to be misread is the index. The transcript index $i$ is the index of `transverse_z2.rs`, so the inequality at that $i$ is the lemma at index $i+1$, and the trivial first index of the lemma was not counted as a test. The largest ratio $0.884379$ is on a torus with a side of length $1$. The rows with both plane sides at least $2$ have ratios at most $0.169985$, and each of those is one doubling. The doubling-identity residual was not counted as evidence about the gauge theory. The five large archived values were compared as seven-digit printouts. The small archived value was compared at the relative precision the note states, and the excess $8.706540\times10^{-6}$ was not rounded away before the comparison with $8.7\times10^{-6}$. No row of part A or part B of `transverse_z2.txt` was reused as a test. The seed was not inferred from the agreement. For the verdict, the step most likely to be softened was the omitted sign. The multiplicity pair meets every hypothesis the displayed lemma states and breaks the bound, so the correction stays substantive. The same pair does not meet (A), so it does not withdraw the conditional theorems. The $\mathbb Z_2$ rows were not used to paper over that gap: they lie inside $g\le f$ and inside $Q\le\frac19$, where the bound held, and they were not promoted to a proof. The existence of $\lim\delta/a^2$ was not added back as a theorem. Compactness was not added back as a proof of limit points. Result item 14, as first written, named four repairs. The comparison in Section 11 set that item against the seven findings, and it now names the statement to compile and the gloss on `Hyp` as well. No finding was softened, and no fresh counterexample was built for findings 2 through 6. After that comparison, the source tip was found to be `6255aa9b`, which is not on this branch. The sentence that `grid_step` and `all_widths` are absent was true of `9cc1650c` and false of that tip. Section 9.4 records the statements. Section 9.5 reads the proof of `grid_step`. The case split matches the three pair types, the factor $4$ covers both doublings, and `Hyp.plane` sits in `all_widths` rather than in `grid_step`. The `linarith` steps were not expanded, and the file was not built. The multiplicity pair was applied to the line $c(w)\le Q$, and the weight $\frac1{100}$ was applied to the gloss on `Hyp`. Neither meets the conditional hypotheses, so neither withdraws a theorem. No fresh trace was built for the existence of $\lim\delta/a^2$ or for compactness.

The step most likely to be wrong in Section 8.5 was the direction of the coarser recurrence. The formula $c^F_j\le r^2\big(\frac{12}5 r^2\big)^j$ is an upper bound, and its right-hand side can exceed $Q$. The numerator $6Q$ uses the induction that starts at $c^F_0\le Q$, which needs $\delta(2w,2w)\ge0$, and uses $\frac{12}5 Q\le1$ to replace one factor by $Q$. Expanding $(12/5)c_j^2$ without that replacement is a tighter bound and is not that formula. The sums $\sum_{j\ge1}4^{-j}=1/3$ and $6/4=3/2$ were checked as integers in `linarith_tail.rs`. The limit was not claimed outside the hypotheses of Proposition 5. The alternating pattern with values $2\varepsilon$ and $3\varepsilon$ forces a cost above $\frac19$ at $j=4$ and was not promoted to a spectrum. The trace $Z=2^{ab}+1$, $Z^v=2^{ab}$ was computed by $\log(1+2^{-ab})$, because subtracting the two large logarithms cancels. From side $8$ the absolute residual of the square identity is that cancellation, and the symmetry column is the residual that was required to vanish. The trace converges and does not satisfy the seed. It was not used to derive the Cauchy estimate. The step most likely to be wrong in Section 9.6 was reading the new-fourth-side comparison as slack. For $g=2$ the factor $2^g$ equals $4$, and the cleared polynomials $4(4(10D+3Q_2)+3Q'_2)$ and $160D+48Q_2+12Q'_2$ are identical. The old-pair and one-new-third differences are the nonnegative slacks. The sentence above, that the successor `linarith` was not expanded, records the state before Section 9.7. Compactness of Wilson-loop limit points was not proved. The file was not built. No step of Sections 8.5 or 9.6 is true for $SU(2)$ and false for compact $U(1)$.

The step most likely to be wrong in Section 9.7 was counting the factor $\frac12$ twice, once from `closing` and once from `Hyp.rho_le`. The third conjunct is already $E/2\le 27x^2$. `Hyp.rho_le` and `grid_step` give $\rho\le E/2$. The two occurrences are the same factor. A second division would replace $27\,R_k^4$ by half of that number and would not be the goal after `R_succ`. The substitution $\pi=x$, $\pi'=x$, $Q=x+D$, and $Q'=x+4\big(D+\frac3{10}Q^2\big)$ was read off the two calls, not inferred from the names. `two_step` returns the same $E$, so the last tactic of `wide_induction` is the same comparison on a smaller set of widths. The file was not built.

The comparison of Result items 11, 12, and 14 with Sections 8.5 and 9.6 was the step most likely to leave a dropped hypothesis in the Result. Item 11 had stated convergence under the three-case list. Section 8.5 uses (S) and $\delta(2w,2w)\ge0$ in addition, and Section 8 uses nonnegativity and the exchange identity, which item 11 had also omitted. Item 12 had called every new-fourth-side comparison an equality. Section 9.6 has that equality only at $g=2$. Both sentences were corrected in the Result before the verdict was left in place. No theorem was withdrawn, and no new numerical bound was introduced. The seed was not inferred from the identification.
