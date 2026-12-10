# YM-R120. Costs off the dyadic grid

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R120.md](../tasks/YM-R120.md). Status: an unreviewed draft. This note does not edit YM-R112, YM-R114, YM-R114b, YM-R119, or the review. A statement that assumes the seed says so in its first sentence. Nothing here proves the seed, and nothing here is a mass gap. No step is true for \(SU(2)\) and false for \(U(1)\).

## Result

Items 1–3 answer the first question of the packet: the cost of doubling one side, for boxes that need not lie on the dyadic grid. Item 4 is a counter-model to one reading of the undecided factor in item 3. Item 5 is a partial answer to the second question. Question 3 is not answered.

1. **Monotonicity fails under a small seed.** Let the class be the permutation-invariant ordinary traces on the positive integer 4-tuples. In that class \(p_1\) is neither nondecreasing nor nonincreasing in a transverse side, even after imposing \(\kappa(t)<1/80\). The gas at \(u=1/1280\) and \(t=1\) is strictly increasing and has \(\kappa(1)<1/80\). The trace \(Z=1+2^{-V}\) is strictly decreasing in a transverse side and satisfies \(0<\kappa(t)<1/128<1/80\) for every integer \(t\ge 1\). These models are not the Wilson theory.

2. **No factor smaller than \(\ell/L\) is uniform under that seed.** The same gas satisfies \(p_1(X_\ell)=(\ell/L)\,p_1(X)\) whenever one transverse side is changed from \(L\) to \(\ell\). Every coefficient strictly smaller than \(\ell/L\) fails on this model, and the model has \(\kappa(1)<1/80\). The four-power sum that breaks \(\ell/L\) without a seed does not meet \(\kappa(t)\le 1/80\): for \(K=2\) and every integer \(t\ge 1\), the cube cost is strictly greater than \(\log 2\), hence strictly greater than \(1/80\).

3. **One transverse side, conditional on the seed.** Assume (P), nonnegative doubling costs, (M), and (S), as in Section 1 of YM-R112, and assume \(\kappa(t)\le\kappa_0\le 1/80\). Put \(\theta=40\kappa_0\) and \(n=2^kt\). Let \(L=2^ct\) and \(M=2^dt\) with integers \(c\ge 1\) and \(d\ge 1\), and let \(\ell\) be an integer with \(L\le\ell\le 2L\). Assume \(Z\) is an ordinary trace in side 3 on the box \(X=(n,2n,L,M)\) and on \(D_1X\). Then
$$
p_1(n,2n,\ell,M)\le\frac{\ell}{L}\left(p_1(n,2n,L,M)+\frac12(2^{k+1}-1)^2\left(\frac{M}{t}-1\right)\kappa(t)\right),
$$
and, by Lemma 2 of YM-R112,
$$
p_1(n,2n,L,M)\le\max\left\{1,\frac{L}{n}-1\right\}\max\left\{1,\frac{M}{n}-1\right\}\frac{\theta^{2^k}}{40}.
$$
The one-side form of Lemma 1 and the statement of Lemma 2 are used as written in that note and are not re-derived. The factor \(1/2\) is the repaired bound in Section 5 of YM-R114b. For \(k\ge 1\) the extra term is larger than the dyadic cost by a factor that grows with \(2^k\) and with \(M/t\). The bound does not put the off-grid cost under \(1/19\).

The comparison \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) for boxes whose four sides are at least \(2t\) is not decided. Item 4 shows that a seed at one scale does not restore the factor on every smaller box. A bound with both transverse sides off the grid at once is not proved. A bound on a plane other than \((n,2n)\), and a bound on a box whose four sides are arbitrary integers at least \(2t\), are not proved. The thresholds \(1/45\) and \(1/19\) are not used in the seed hypothesis of item 3.

4. **A seed at one scale does not restore the factor on every box.** The partition function \(Z=2^V+\sum_{i=1}^4 3^{V/x_i}\) is a permutation-invariant ordinary trace. It satisfies \(\kappa(2)<1/80\), and
$$
p_1(1,2,2,3)>\frac32\,p_1(1,2,2,2).
$$
The box \((1,2,2,2)\) has a side shorter than the seed scale \(2\). The model is not the Wilson theory. No step distinguishes \(SU(2)\) from \(U(1)\).

5. **One side off the grid, at bounded aspect ratio, conditional on the seed.** Assume the seed at \(t\), in the form \(\kappa(t)\le\kappa_0\le 1/80\), and put \(\theta=40\kappa_0\le 1/2\). Assume that the transfer operator in the direction being varied is nonnegative and trace class, and that its kernel is pointwise positive, as used in Lemma 1 of YM-R119. Let \(L=2^qt\) with an integer \(q\ge 5\), so \(L\ge 32t\). Let \(a,b,c\) be dyadic multiples of \(t\) with \(32t\le a,b,c\le 2L\), and let \(\ell\) be an integer with \(L\le\ell\le 2L\). Put \(m=\min(a,b,c,L)\). Then for every local observable whose support has extent at most \(m/2\) in every direction,
$$
\big|\langle f\rangle_{(a,b,c,\ell)}-\omega(f)\big|
\le 24\,\|f\|\,\theta^{m/(2t)}+\frac{27}{8}\,\|f\|\,\theta^{L/(2t)},
$$
where \(\omega\) is the dyadic limit in Theorem 3 of YM-R119. Since \(L\ge m\) and \(\theta\le 1/2\), the same difference is at most \((219/8)\,\|f\|\,\theta^{m/(2t)}\). Along this class, the periodic states converge to the same \(\omega\) as \(m\to\infty\). Lemma 2 and Theorem 3 of YM-R119 are used as stated and are not re-derived. The estimate for a general period in the proof of Lemma 1 of YM-R119 is used as written and is not re-derived.

The same conclusion is not proved when two sides leave the dyadic grid, nor when one side exceeds \(2L\). The thresholds \(1/45\) and \(1/19\) are not the seed threshold.

## Labels

| Statement | Label |
|---|---|
| The gas at \(u=1/1280\) and \(Z=1+2^{-V}\) meet \(\kappa<1/80\) and have opposite monotonicity | **conjectured** for the trace identities, which are those of Section 5 of YM-R114b; the integer comparisons are **reproduced** by `seed_monotone.rs` |
| The gas saturates \(\ell/L\), and the \(K=2\) cube cost exceeds \(\log 2\) | **conjectured**: a paper proof in Section 2. The integers \(361>8\) and \(80>2\) are **reproduced** |
| The one-side bound in item 3 | **conjectured**: a paper proof in Section 3. Lemma 1 and Lemma 2 of YM-R112 are not re-derived |
| The comparisons \(p_3(2,2,2,2)\le\kappa(1)\) for \(K=2\) and for \(K=3\) | **reproduced** by `seed_monotone.rs`. These are the case \(k=0\), \(M=2t\) only |
| Item 4: \(\kappa(2)<1/80\) and the failure of the factor \(3/2\) | **conjectured**: a paper proof in Section 4. The integers are **reproduced** by `offgrid_period.rs` |
| Item 5, one side off the grid at bounded aspect ratio | **conjectured**: a paper proof in Section 5, conditional on the seed. Lemma 1, Lemma 2, and Theorem 3 of YM-R119 are not re-derived. The constants are **reproduced** by `offgrid_period.rs` |
| Convergence along every integer box; both sides off the grid; question 3 | not claimed |
| The seed for the Wilson theory | not claimed |

## 1. Both directions, with room to spare under \(1/80\)

An ordinary trace, in one side, is a finite sum \(\sum_i m_i\lambda_i^t\) with integers \(m_i\ge 1\) and \(\lambda_i\ge 0\). Section 5 of YM-R114b records two permutation-invariant examples.

**Increase.** For \(0<u<1\) and \(V=x_1x_2x_3x_4\),
$$
p_1(x)=x_2x_3x_4\,\pi(x_1),\qquad\pi(t)=\log\frac{(1+u^t)^2}{1+u^{2t}}.
$$
The same section records that this \(p_1\) comes from an ordinary trace and that \(\pi(t)>0\). Thus \(p_1\) is strictly increasing in each transverse side, and changing one transverse side from \(L\) to \(\ell\) multiplies \(p_1\) by \(\ell/L\).

The series for \(e^y\) exceeds \(1+y\) when \(y>0\), so \(y<e^y-1\). With \(q=u^t\),
$$
e^{\pi(t)}-1=\frac{2q}{1+q^2}<2q=2u^t,
$$
because the denominator is strictly greater than \(1\). Hence \(\pi(t)<2u^t\). At the seed box \((t,2t,2t,2t)\),
$$
\kappa(t)=(2t)^3\pi(t)=8t^3\pi(t)<16t^3 u^t.
$$
At \(t=1\) and \(u=1/1280\), the right-hand side is \(16/1280=1/80\), so \(\kappa(1)<1/80\). The transcript checks \(16\cdot 80=1280\). At the second value \(u=1/2048\), which was not used to choose the factor \(16\), the same bound is \(16/2048=1/128\). The transcript checks \(16\cdot 128=2048\) and \(80<128\), so this second gas also satisfies \(\kappa(1)<1/80\), and it is still strictly increasing.

**Decrease.** Section 5 of YM-R114b shows that \(Z=1+2^{-V}\) is an ordinary trace, that
$$
p_1=\log\frac{(1+2^{-V})^2}{1+2^{-2V}}
$$
is strictly decreasing in each transverse side, and that the cost stays positive. For the seed, put \(q=2^{-V}\). Then
$$
e^{p_1}-1=\frac{2q}{1+q^2}<2q,
$$
so \(0<p_1<2q\). On \((t,2t,2t,2t)\) one has \(V=8t^4\). For every integer \(t\ge 1\), \(V\ge 8\) and \(2q\le 2^{1-8}=1/128\). The transcript checks \(2^7=128\) and \(80<128\), so \(0<\kappa(t)<1/128<1/80\).

The two models use no fact that fails for \(U(1)\). They do not show that a Wilson partition function is monotone in either direction.

## 2. The factor \(\ell/L\), and the sum that does not meet the seed

Item 1 gives a model with \(\kappa(1)<1/80\) on which \(p_1(X_\ell)=(\ell/L)\,p_1(X)\). A uniform coefficient strictly smaller than \(\ell/L\) would fail on that model. The seed inequality does not restore a smaller factor.

Section 5 of YM-R114b shows that \(Z=\sum_{i=1}^4 K^{V/x_i}\), for an integer \(K\ge 2\), is an ordinary trace, and that no finite factor of the two lengths bounds the cost at transverse length \(3\) by the cost at transverse length \(2\). That family is not a counter-model under the seed. For \(K=2\) and the cube \((t,2t,2t,2t)\), the volume is \(8t^4\). The partition function is \(2^{8t^3}+3\cdot 2^{4t^3}\), and doubling the first side produces \(4\cdot 2^{8t^3}\). With \(w=2^{4t^3}\),
$$
e^{\kappa(t)}=\frac{(w+3)^2}{4}.
$$
For \(t\ge 1\), \(w\ge 16\), so \(e^{\kappa(t)}\ge 361/4\). The transcript checks \(19^2=361\) and \(361>8\), hence \(361/4>2\). The tail of the series for \(e\), from degree \(2\) on, is strictly less than \(\sum_{j\ge 1}2^{-j}=1\), because \(1/k!\le 2^{1-k}\) for \(k\ge 2\), with equality only at \(k=2\), and every later degree is present. Thus \(e<1+1+1=3<4\), so \(\log 2>1/2\). The transcript checks \(80>2\), hence \(1/2>1/80\). Therefore \(\kappa(t)>\log 2>1/80\). The four-power sum at \(K=2\) lies outside the seed hypothesis. Section 4 gives a different ordinary trace that meets \(\kappa(2)<1/80\) and still breaks \(\ell/L\), on a box shorter than that scale. The factor for boxes whose sides are all at least \(2t\) is not decided.

## 3. One integer between two dyadic lengths

Conditional on the seed, in the form \(\kappa(t)\le\kappa_0\le 1/80\). The hypotheses (P), nonnegative costs, (M), and (S) are those of Section 1 of YM-R112. The one-side form of Lemma 1, including the fourth-side sentence at line 64 of that note, and Lemma 2 at lines 79–80, are used as stated. They are not re-derived here.

Let \(n=2^kt\), \(L=2^ct\) with \(c\ge 1\), and \(M=2^dt\) with \(d\ge 1\). Write \(X=(n,2n,L,M)\) and \(D_1X=(2n,2n,L,M)\). The claim is
$$
p_3(D_1X)\le(2^{k+1}-1)^2\left(\frac{M}{t}-1\right)\kappa(t).
$$

By (M), applied \(c\) times on side 3, the cost at side \(L\) is at most the cost at side \(t\):
$$
p_3(2n,2n,L,M)\le p_3(2n,2n,t,M).
$$
Swap coordinates 1 and 3. By (P),
$$
p_3(2n,2n,t,M)=p_1(t,2n,2n,M).
$$
The one-side form, with base side \(t\) and with the third side grown from \(2t\) to \(2^{k+1}t\), has factor \(2^{k+1}-1\). The second side \(2n\) and the fourth side \(M\) are the arbitrary sides in that statement. Thus
$$
p_1(t,2n,2^{k+1}t,M)\le(2^{k+1}-1)\,p_1(t,2n,2t,M).
$$
Swap coordinates 2 and 3. Side 1 is fixed, so
$$
p_1(t,2n,2t,M)=p_1(t,2t,2n,M).
$$
Grow the third side from \(2t\) to \(2^{k+1}t\) again:
$$
p_1(t,2t,2n,M)\le(2^{k+1}-1)\,p_1(t,2t,2t,M).
$$
The fourth-side form grows \(M=2^dt\) from \(2t\). The factor is \(2^d-1=M/t-1\), and the right-hand box is the seed box. Therefore
$$
p_1(t,2t,2t,M)\le\left(\frac{M}{t}-1\right)\kappa(t).
$$
The three displayed factors multiply. This is the claim on \(p_3(D_1X)\).

Section 5 of YM-R114b, under the ordinary-trace hypothesis in the side that moves, gives
$$
p_1(n,2n,\ell,M)\le\frac{\ell}{L}\left(p_1(X)+\frac12 p_3(D_1X)\right)
$$
for \(L\le\ell\le 2L\). Substitute the bound on \(p_3(D_1X)\). Lemma 2 supplies the second display in the Result, because \(L\) and \(M\) are dyadic multiples of \(t\) and both are at least \(2t\).

The extra term carries \(\kappa(t)\), not \(\theta^{2^k}/40\). For \(k\ge 1\) it is the leading term. The product of that term with \(\ell/L\) is not shown to be at most \(1/19\).

The transcript checks the integer \((2^{2}-1)^2(2-1)=9\) and the integer \((2^{1}-1)^2(2-1)=1\). Those are counts of the factors, not costs. It also checks \(p_3(2,2,2,2)\le\kappa(1)\) for the four-power sums at \(K=2\) and at \(K=3\). That box is the case \(k=0\), \(n=t=1\), \(L=M=2\), in which every factor equals \(1\), so the inequality is \(p_3(D_1X)\le\kappa(t)\). Neither value of \(K\) was used to choose the factors. The case \(k\ge 1\) is not in the transcript.

## 4. A seed at one scale, and a shorter box

Let \(V=x_1x_2x_3x_4\) and
$$
Z(x)=2^V+\sum_{i=1}^4 3^{V/x_i}.
$$
In direction 1 the five terms are an ordinary trace: the eigenvalue \(2^{x_2x_3x_4}\) has multiplicity 1, the eigenvalue 1 has multiplicity \(3^{x_2x_3x_4}\), and for each \(j\in\{2,3,4\}\) the eigenvalue \(3^{V/(x_1x_j)}\) has multiplicity 1. Each multiplicity is an integer at least 1. The same list is available after any permutation of the sides, so the trace is permutation invariant. It is not a Wilson partition function.

On \((2,4,4,4)\) the volume is \(128\), and \(Z=2^{128}+3^{64}+3^{33}\). On \((4,4,4,4)\) the volume is \(256\), and \(Z=2^{256}+4\cdot 3^{64}\). The comparison \(3^5=243<256=2^8\) gives \(3^{60}<(2^8)^{12}=2^{96}\), hence \(3^{64}=81\cdot 3^{60}<81\cdot 2^{96}\). Since \(81<128=2^7\), one has \(3^{64}<2^{103}\). Likewise \(3^{33}=27\cdot(3^5)^6<27\cdot 2^{48}\), and \(27<32=2^5\), so \(3^{33}<2^{53}\). Therefore
$$
Z(2,4,4,4)<2^{128}+2^{103}+2^{53}<2^{128}+2^{104}.
$$
The square of the last integer is \(2^{256}+2^{233}+2^{208}\). Eighty times that square is strictly less than \(81\cdot 2^{256}\), because
$$
2^{256}-80\cdot 2^{233}-80\cdot 2^{208}=2^{208}\big(2^{48}-5\cdot 2^{29}-80\big)
$$
and \(2^{48}-5\cdot 2^{29}=2^{29}(2^{19}-5)>80\). The doubled partition function is strictly larger than \(2^{256}\), so
$$
80\,Z(2,4,4,4)^2<81\cdot 2^{256}<81\,Z(4,4,4,4).
$$
Hence \(e^{\kappa(2)}<81/80\). The series \(e^y>1+y\) for \(y>0\) gives \(\log(81/80)<1/80\), and therefore \(\kappa(2)<1/80\). The transcript checks \(3^5=243\), \(243<256\), \(81<128\), \(27<32\), and \(2^{29}(2^{19}-5)>80\).

At the pair \((1,2,2,2)\) and \((1,2,2,3)\),
\begin{align*}
Z(1,2,2,2)&=2^8+3^8+3\cdot 3^4=7060,\\
Z(2,2,2,2)&=2^{16}+4\cdot 3^8=91780,\\
Z(1,2,2,3)&=2^{12}+3^{12}+2\cdot 3^6+3^4=537076,\\
Z(2,2,2,3)&=2^{24}+3\cdot 3^{12}+3^8=18378100.
\end{align*}
The inequality \(p_1(1,2,2,3)\le(3/2)\,p_1(1,2,2,2)\) clears to
$$
Z(1,2,2,3)^4\cdot Z(2,2,2,2)^3\le Z(2,2,2,3)^2\cdot Z(1,2,2,2)^6.
$$
Both sides are integers below \(2^{128}\). The transcript evaluates them and finds the left side larger, so the factor \(3/2\) fails. The side of length \(1\) is shorter than the seed scale \(2\). The same trace was not shown to break the factor on a box whose four sides are at least \(4\).

## 5. One period off the grid

Conditional on the seed at \(t\). The transfer hypotheses are those of Lemma 1 of YM-R119: the operator in the direction being varied is nonnegative and trace class, and its kernel is pointwise positive. They are not re-derived.

The proof of that lemma states, for every period \(k\ge s+h\),
$$
\big|\langle f\rangle_k-\bar f\big|\le 2\|f\|\,\epsilon(h),
$$
with one and the same \(\bar f\), before it specializes to the periods \(\ell\) and \(2\ell\). Here \(\epsilon(h)\le p/(1-p)\), and the same proof records \(4p/(1-p)\le 5p\) whenever \(p\le 1/5\). Any two periods at least \(s+h\) therefore differ by at most \(5p\|f\|\). This reading is the sentence in that proof. It is not a new estimate.

Let \(a,b,c,L,\ell,m\) and the integer \(q\ge 5\) be those of item 5, and put \(h=L/2\), so \(h=2^{q-1}t\ge 16t\). Both \(L\) and \(\ell\) are at least \(2h\). The support has extent at most \(m/2\), and \(m\le L\), so the extent in the fourth direction is at most \(h\). The box \((a,b,c,h)\) is dyadic. Its fourth side is at least \(t\), and the other three sides lie between \(2t\) and \(4h\). Lemma 2 of YM-R119, used as stated, gives
$$
p_4(a,b,c,h)\le\frac{27}{40}\,\theta^{h/t}=\frac{27}{40}\,\theta^{L/(2t)}.
$$
For \(\theta\le 1/2\) and \(h/t\ge 16\) the right side is at most \((27/40)\,2^{-16}\). The transcript checks \(27\cdot 5<40\cdot 2^{16}\), so this is strictly less than \(1/5\), and the period comparison applies. The two expectations differ by at most
$$
5\cdot\frac{27}{40}\,\|f\|\,\theta^{L/(2t)}=\frac{27}{8}\,\|f\|\,\theta^{L/(2t)}.
$$
The transcript checks \(5\cdot 27=135\) and \(135\cdot 8=40\cdot 27\). Theorem 3 of YM-R119, applied to the dyadic box \((a,b,c,L)\) and used as stated, supplies the term \(24\|f\|\,\theta^{m/(2t)}\).

Since \(L\ge m\) and \(0<\theta\le 1/2\), one has \(\theta^{L/(2t)}\le\theta^{m/(2t)}\). The sum of the two terms is at most \((219/8)\,\|f\|\,\theta^{m/(2t)}\). The transcript checks \(24\cdot 8+27=219\). As \(m\to\infty\) through this class, the bound tends to \(0\).

The restriction \(a,b,c\le 2L\) is the hypothesis \(4h\) in Lemma 2. Item 3 does not remove it. At \(\kappa(t)=1/80\), \(k\ge 2\), and \(M=2t\), the extra term in item 3 is at least
$$
\frac12(2^{3}-1)^2\cdot\frac1{80}=\frac{49}{160}.
$$
The transcript checks \(2^3-1=7\), \(7^2=49\), \(2\cdot 80=160\), and \(49>32\), so \(49/160>1/5\). A bound larger than \(1/5\) does not open Lemma 1. The missing step for one off-grid side and an arbitrary aspect ratio is a substitute for Lemma 2 when a transverse side lies in an interval \([L,2L]\) and another side is longer than \(4h\).

Two sides off the grid make the half-period box fail to be dyadic, so Lemma 2 does not apply. Item 3 bounds only the plane \((n,2n)\), and its extra term need not lie under \(1/5\).

## Evidence

Both programs use the standard library only. Each was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. Each was run with `nice -n 19`, in one thread. The transcripts `ledger/evidence/YM-R120/seed_monotone.txt` and `ledger/evidence/YM-R120/offgrid_period.txt` end with `ALL CHECKS PASSED`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/seed_monotone.rs -o build/seed_monotone
nice -n 19 build/seed_monotone
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/offgrid_period.rs -o build/offgrid_period
nice -n 19 build/offgrid_period
```

## Not done, not checked

- Whether \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) holds for every ordinary trace with \(\kappa(t)\le 1/80\), on boxes whose four sides are at least \(2t\). Item 4 breaks the factor only on a box with a side shorter than the seed scale. The \(K=2\) sum that breaks the inequality has cube cost greater than \(1/80\).
- Both transverse sides off the grid at once. A plane whose sides are not \((n,2n)\). A box whose four sides are arbitrary integers at least \(2t\). The factor \((2^{k+1}-1)^2\) for \(k\ge 1\) was not evaluated on a trace.
- Convergence along every integer box whose smallest side tends to infinity. Item 5 stops when two sides leave the grid, and when one side exceeds \(2L\). The missing cost bound is named in Section 5.
- Planes other than \((n,2n)\), the combined statement in Section 6 of the review, and the input (W) on a rectangle \(L_1\times L_2\), which are question 3.
- Lemma 1 and Lemma 2 of YM-R112 were not re-derived. Lemma 1, Lemma 2, and Theorem 3 of YM-R119 were not re-derived. The contraction (S) was not rebuilt. The thresholds \(1/45\) and \(1/19\) are not the seed threshold in items 3 and 5. The seed stays open.

## Questions for a reviewer

The fourth-side step in Section 3 cites the sentence "likewise" at line 64 of YM-R112, not a second display of the factor. The count \(2^{k+1}-1\) should be checked against \(2^{a+1}t\) with \(a=k\). The factor \((2^{k+1}-1)^2(M/t-1)\) may be larger than the cost it bounds. The committed trace test in `seed_monotone.rs` sees only the case in which that factor equals \(1\).

In Section 5, the general period is the sentence of the proof of Lemma 1 of YM-R119 that precedes the specialization to \(\ell\) and \(2\ell\). The factor \(4h\) is what forces \(a,b,c\le 2L\). The trace of Section 4 meets the seed at scale \(2\) and breaks the factor on a shorter box; it was not shown to break the factor above that scale.

## Self-review

The gas was not used as a counter-model to the upper bound by \(\ell/L\). It saturates that factor, and the saturation is what excludes every smaller coefficient. The decrease model makes the cost smaller, so it does not break \(\ell/L\). The four-power sum was tested against the seed hypothesis before it was used as a seed counter-model. Its cube cost is greater than \(\log 2\), so it was not charged against item 2.

The cross-multiplication that would turn \(1/2>1/80\) into \(2\cdot 80>1\) is false: that product is \(160>1\), which is a different comparison. The transcript checks \(80>2\). The second gas parameter \(1/2048\) was not used to choose the factor \(16\). The values \(K=2\) and \(K=3\) were not used to choose the factors in Section 3. They were compared only at \((2,2,2,2)\), where the new factor equals \(1\).

The trace of Section 4 was not used to choose the factor \(3/2\): that factor is \(\ell/L\) on the pair that was tested. The seed comparison uses \(81/80\), which is stronger than \(e^{1/80}\) only because \(\log(1+y)<y\). The failure box has a side \(1<2\), so it was not charged against the factor on boxes of sides at least \(2t\). The gas and the decrease model were not used as counter-models to item 5: both have doubling costs that become small when the doubled side is the long one and the other sides are at most four times that side. Item 5 does not claim those models. No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.
