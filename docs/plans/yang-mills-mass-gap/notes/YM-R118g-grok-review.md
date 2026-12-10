# YM-R118g. Review of the wide-tori area law

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R118g.md](../tasks/YM-R118g.md). Status: an unreviewed draft. This note reviews [YM-R118](YM-R118-wide-tori-area-law.md) (second version). The present text records only the attempt on Lemma 1, written before the proof of that lemma was read. Everything that assumes the seed is conditional on the seed. The seed is open, and nothing here is a mass gap.

## Result

The statement below is the attempt. It is not a verdict on YM-R118.

Lemma 1, as copied from the Result of YM-R118, says: let $j\in\{3,4\}$ and let $x$ be a box with $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every integer $i\ge1$,
$$
\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}\,Q^2\Big).
$$
The same Result says that the proof uses only that $Z^v$, like $Z$, is the trace of the powers of a nonnegative operator in the transverse direction. The line that defines $\delta$ also writes $\delta>0$.

1. **Without a sign hypothesis, the bound is false for traces.** Take one positive eigenvalue, with multiplicity $1$ in $Z$ and multiplicity $2$ in $Z^v$. Then $Z(s)=1$, $Z^v(s)=2$, $p=0$, $p^v=\log2$, and $\delta(s)=-\log2$ at every side. Here $Q=-\log2$. Since $e<3<2^9$, one has $\frac19<\log2$, so $Q\le\frac19$. The case $i=2$ of the bound is equivalent to $5\le3\log2$, hence to $e^{5/3}\le2$. The partial sum $e>1957/720>2$ makes this false. Both functions are traces of nonnegative finite-rank operators. This pair has $\delta<0$, so it does not meet the global line $\delta>0$. It does show that nonnegativity, the trace property, and $Q\le\frac19$ do not imply the bound.
2. **With $\delta(s)\ge0$ at the starting side, the bound follows from the sharp doubling estimate.** Let $s$ be the transverse side of $x$, and assume $\delta(s)\ge0$, $Q\le\frac19$, both functions are traces of powers of nonnegative operators, and the estimate (S) of Section 1 of YM-R118 holds for the vortex trace: if $p^v(t)\le\frac19$ then $p^v(2t)\le\frac{29}{50}p^v(t)^2$. Then the displayed bound holds for every $i\ge1$. The constant $\frac3{10}$ is large enough for (S) because $\frac{29}{100}<\frac3{10}$ and the tail after the first doubling fits in the difference. The same constant would leave no room for that tail if $\frac{29}{50}$ were replaced by $\frac35$. Estimate (S) is assumed here; it is not re-proved in this attempt.
3. **The witnesses of YM-R116 do not refute the bound.** For $Z(s)=1+2\gamma^s$ and $Z^v(s)=1$, one has $p^v=0$ and $Q=2\log(1+2\gamma^s)$. At $\gamma=\frac12$ and $s=6$, $(33/32)^{18}\le1957/720<e$, so $Q\le\frac19$, and the bound holds at every $i\ge1$. The weights $(200,2)$ and $(200,0)$ on the eigenvalues $1$ and $100$ give $Q=\log800>1>\frac19$, so that pair is outside the hypothesis.

## Labels

| Statement | Label |
|---|---|
| The multiplicity pair $(1,2)$ violates the $i=2$ bound, by the reduction to $e^{5/3}\le2$ | **conjectured**: a paper proof; the integer comparisons in `lemma1_attempt.rs` are **reproduced** |
| The bound under $\delta(s)\ge0$ and estimate (S) | **conjectured**: a paper proof; the budget comparisons are **reproduced** |
| The witness $Z=1+2\gamma^s$, $Z^v=1$ at $\gamma=\frac12$, $s=6$ meets $Q\le\frac19$ and the bound | **conjectured**: a paper proof; the integer comparisons are **reproduced** |
| The weight pair $(200,2)$ against $(200,0)$ has $Q=\log800>\frac19$ | **conjectured**: a paper proof; $800>3$ is **reproduced** |
| Estimate (S) itself | not re-proved in this attempt |
| Theorems 2 and 3, Corollary 4, Proposition 5, and the induction on the grid | not yet reviewed |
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

## Evidence

Binaries are built in a scratch folder outside the repository.

- `ledger/evidence/YM-R118g/lemma1_attempt.rs`, output `ledger/evidence/YM-R118g/lemma1_attempt.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/lemma1_attempt.rs -o build/lemma1_attempt
nice -n 19 build/lemma1_attempt
```

The transcript ends with `ALL CHECKS PASSED`. It records $1957/720>2$, $3<2^9$, the two integers in the comparison of $(33/32)^{18}$ with $1957/720$, the identity $2049^2=2^{22}+2^{12}+1$, the comparison $800>3$, and the budget comparisons $841\cdot200<202500$ and $116\cdot10<399\cdot3$. The inequality $e<3$ is the series argument in Section 1.1, not a line of the program.

## Not done, not checked

- The proof of Lemma 1 in Section 2 of YM-R118 has not been read.
- Estimate (S) has not been re-proved. The positive half of the attempt is conditional on it.
- No search has yet been made through pairs with $Q$ on both sides of $\frac19$. The largest ratio of the two sides of the bound, and the largest $Q$ with no violation, are not yet reported.
- Items 3 through 11 of the packet have not been started. In particular the transfer representation, the cost conditions, the inputs (B), (F), and (W), the induction on the grid, Theorem 3, Corollary 4, Proposition 5, `WideTori.lean`, and the three-dimensional $\mathbb Z_2$ tests are unchecked.
- The seed is not decided.

## Questions for a reviewer

- The global line $\delta>0$ in the Result of YM-R118 is not repeated inside the sentence of Lemma 1. Should a reader treat it as a hypothesis of the lemma?
- The sentence that the proof uses only the trace property: does the written proof use $\delta>0$, or $Z^v\le Z$, at the starting side?
- Estimate (S) is used here as an assumption. Is the constant $\frac{29}{50}$ proved for every nonnegative trace-class operator, or only inside a smaller class?
