# YM-R120. Costs off the dyadic grid

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R120.md](../tasks/YM-R120.md). Status: an unreviewed draft. This note does not edit YM-R112, YM-R114, YM-R114b, YM-R119, or the review. A statement that assumes the seed says so in its first sentence. Nothing here proves the seed, and nothing here is a mass gap. No step is true for \(SU(2)\) and false for \(U(1)\).

## Result

The three items below answer the first question of the packet: the cost of doubling one side, for boxes that need not lie on the dyadic grid. Questions 2 and 3 are not answered.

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

The comparison \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) under the seed is not decided. A bound with both transverse sides off the grid at once is not proved. A bound on a plane other than \((n,2n)\), and a bound on a box whose four sides are arbitrary integers at least \(2t\), are not proved. The thresholds \(1/45\) and \(1/19\) are not used in the seed hypothesis of item 3.

## Labels

| Statement | Label |
|---|---|
| The gas at \(u=1/1280\) and \(Z=1+2^{-V}\) meet \(\kappa<1/80\) and have opposite monotonicity | **conjectured** for the trace identities, which are those of Section 5 of YM-R114b; the integer comparisons are **reproduced** by `seed_monotone.rs` |
| The gas saturates \(\ell/L\), and the \(K=2\) cube cost exceeds \(\log 2\) | **conjectured**: a paper proof in Section 2. The integers \(361>8\) and \(80>2\) are **reproduced** |
| The one-side bound in item 3 | **conjectured**: a paper proof in Section 3. Lemma 1 and Lemma 2 of YM-R112 are not re-derived |
| The comparisons \(p_3(2,2,2,2)\le\kappa(1)\) for \(K=2\) and for \(K=3\) | **reproduced** by `seed_monotone.rs`. These are the case \(k=0\), \(M=2t\) only |
| The seed for the Wilson theory; questions 2 and 3 | not claimed |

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
For \(t\ge 1\), \(w\ge 16\), so \(e^{\kappa(t)}\ge 361/4\). The transcript checks \(19^2=361\) and \(361>8\), hence \(361/4>2\). The tail of the series for \(e\), from degree \(2\) on, is strictly less than \(\sum_{j\ge 1}2^{-j}=1\), because \(1/k!\le 2^{1-k}\) for \(k\ge 2\), with equality only at \(k=2\), and every later degree is present. Thus \(e<1+1+1=3<4\), so \(\log 2>1/2\). The transcript checks \(80>2\), hence \(1/2>1/80\). Therefore \(\kappa(t)>\log 2>1/80\). The four-power sum at \(K=2\) lies outside the seed hypothesis. The same exclusion is not claimed for every ordinary trace that breaks \(\ell/L\).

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

## Evidence

The program uses the standard library only. It was compiled with `rustc -O` into `build/`, and the binary was built in a scratch folder outside the repository. It was run with `nice -n 19`, in one thread. The transcript `ledger/evidence/YM-R120/seed_monotone.txt` ends with `ALL CHECKS PASSED`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/seed_monotone.rs -o build/seed_monotone
nice -n 19 build/seed_monotone
```

## Not done, not checked

- Whether \(p_1(X_\ell)\le(\ell/L)\,p_1(X)\) holds for every ordinary trace with \(\kappa(t)\le 1/80\). The \(K=2\) sum that breaks the inequality has cube cost greater than \(1/80\), so it does not decide the question.
- Both transverse sides off the grid at once. A plane whose sides are not \((n,2n)\). A box whose four sides are arbitrary integers at least \(2t\). The factor \((2^{k+1}-1)^2\) for \(k\ge 1\) was not evaluated on a trace.
- The limit of the periodic states along boxes that are not dyadic, which is question 2. Planes other than \((n,2n)\), the combined statement in Section 6 of the review, and the input (W) on a rectangle \(L_1\times L_2\), which are question 3.
- Lemma 1 and Lemma 2 of YM-R112 were not re-derived. The contraction (S) was not rebuilt. The thresholds \(1/45\) and \(1/19\) are not the seed threshold in item 3. The seed stays open.

## Questions for a reviewer

The fourth-side step cites the sentence "likewise" at line 64 of YM-R112, not a second display of the factor. The count \(2^{k+1}-1\) should be checked against \(2^{a+1}t\) with \(a=k\). The factor \((2^{k+1}-1)^2(M/t-1)\) may be larger than the cost it bounds. The committed trace test sees only the case in which that factor equals \(1\).

## Self-review

The gas was not used as a counter-model to the upper bound by \(\ell/L\). It saturates that factor, and the saturation is what excludes every smaller coefficient. The decrease model makes the cost smaller, so it does not break \(\ell/L\). The four-power sum was tested against the seed hypothesis before it was used as a seed counter-model. Its cube cost is greater than \(\log 2\), so it was not charged against item 2.

The cross-multiplication that would turn \(1/2>1/80\) into \(2\cdot 80>1\) is false: that product is \(160>1\), which is a different comparison. The transcript checks \(80>2\). The second gas parameter \(1/2048\) was not used to choose the factor \(16\). The values \(K=2\) and \(K=3\) were not used to choose the factors in Section 3. They were compared only at \((2,2,2,2)\), where the new factor equals \(1\). No step distinguishes \(SU(2)\) from \(U(1)\). The seed is not discharged.
