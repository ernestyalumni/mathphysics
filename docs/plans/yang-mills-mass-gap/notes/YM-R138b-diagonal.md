# YM-R138b | A diagonal comparison beyond the local entropy threshold

## Result

Let \(Z\) be positive and permutation-symmetric on positive integer four-tuples, with common positive semidefinite trace approximants on each axis as specified below.
Put \(K_m=2\log Z(m,2m,2m,2m)-\log Z(2m,2m,2m,2m)\).
If \(m\ge16384\) is an integer and \(0\le K_m\le61/1000\), then
\[
 \exists k\in\mathbb N,\qquad m\le k\le9m/2,\qquad K_k\le591/10000.          \tag{1}
\]
In particular \(K_{23m}<1/17\) and \(K_{4096m}<1/45\) at fixed multiples independent of the intermediate choices.
The allowance \(61/1000\) exceeds the local threshold \(K_*<0.0595\) of YM-R138.
The trade-off is a larger initial side, 16384 here versus 2048 in YM-R138. The physical bound on Wilson partitions remains open.

## Labels

**conjectured** under the program's standard for new paper proofs. Statement (1) uses the finite estimates in `notes/YM-R138-sharp-entropy.md` §§2–5. The two fixed multiples also use §6. No sharpness assumption is needed. The mathematical referee report and author responses are summarized in `notes/YM-R138br-review-record.md`. No Lean certificate for this comparison is claimed.

## Evidence

### 1. Why compare two paths

Write \(g=\log Z\) and \(G_j=g(2j,2j,2j,2j)\). For each fixed triple of transverse lengths, assume one sequence of positive semidefinite matrices, independent of time length, whose power traces converge to \(Z\) at every positive integer length. The dimension can vary with the resolution. This is the hypothesis for the finite bounds of YM-R138. The abstract argument below uses only this hypothesis and symmetry. For context, the Wilson realization and the meaning of the four lengths appear in `ledger/evidence/YM-R134L/Matrix.lean:39–50` and `ledger/evidence/YM-R134L/Realization.lean:20–81`.

In \(K_k=2g(k,2k,2k,2k)-G_k\), the two terms need opposite bounds. For the first, grow the short direction immediately from \(m\) to \(k\) on the initial transverse box. For the second, reach \(G_k\) by advancing the full cube through every intermediate even side. This uses the compatibility of the same partition functions on many different rectangles. The first derivative at the starting box gives no improvement. Section 5 identifies the gain from finite changes.

Use the functions of YM-R138, equations (2), (4)–(8),
\[
 \phi(w)=2\log(1+w)-\log(1+w^2),\quad L(w)=-\log w,\quad
 H_2(w)=\log(1+w^2)+\frac{2w^2L(w)}{1+w^2},\quad
 b(w)=\frac{\phi(w)+H_2(w)}{w\phi'(w)} .
\]
Let \(w(K)\in[0,1/4]\) be the inverse of \(\phi\) on that interval.

### 2. The short jump at fixed collision

Suppose \(\sum_i p_i=1,\ p_i\ge0,\ \sum_i p_i^2=e^{-\phi(w)}\) with \(w\le1/4\). For \(1<t<2\),
\[
              \sum_i p_i^t\le \frac{1+w^t}{(1+w)^t}.                     \tag{2}
\]
Here is a direct proof. As in YM-R138, write the largest probability as \(1-s\), the remaining probabilities as \(s\mu_i\), and put \(d=w/(1+w)\). If \(s=0\) there is equality. Otherwise \(0<s\le d\le1/5\) and
\(2(d-s)(1-d-s)=s^2(1-\sum_i\mu_i^2)\) by the collision identity.

Set \(A_t(x)=(1-x)^t+x^t\). For \(s\le x\le d\), concavity of \(y^{t-1}\) gives
\[
 -A_t'(x)=t\big((1-x)^{t-1}-x^{t-1}\big)
 \le 2(t-1)s^{t-2}(1-2x).
\]
Integrating yields \(A_t(s)-A_t(d)\le(t-1)s^t(1-\sum_i\mu_i^2)\). The same concavity, now using the tangent at 1, gives \(1-\sum_i\mu_i^t\ge(t-1)(1-\sum_i\mu_i^2)\). Subtracting \(s^t(1-\sum_i\mu_i^t)\) from \(A_t(s)\) therefore leaves at most \(A_t(d)\). This proves (2).

Let \(f(x)=g(x,2m,2m,2m)\), \(t=k/m\in(1,2)\), \(w=w(K_m)\). Normalize the eigenvalues raised to the \(m\)-th power on a finite approximant to obtain \(p\). Taking logs in (2) and canceling the normalization yields, in the common moment limit,
\[
       2f(k)-tG_m\le B_t(w):=2\log(1+w^t)-t\log(1+w^2).                   \tag{3}
\]
The traces at \(m,k,2m\) converge together, are eventually positive, and the limiting cost will be strictly below \(\phi(1/4)\). Only integer endpoints are used. For any positive trace sequence the log trace divided by the length is nonincreasing, by monotonicity of power norms and passage to the positive limit. Apply that fact on each transverse axis after the short jump. It gives
\[
        2g(k,2k,2k,2k)\le t^4 G_m+t^3B_t(w).                             \tag{4}
\]

### 3. The diagonal path to the cube

Suppose first that throughout the path \(m\le j<k\), each of the four mixed costs
\[
 P_{j,i}=2g(j,Y_i)-g(2j,Y_i),\qquad
 Y_i=(\underbrace{2j+2,\ldots,2j+2}_{i},
      \underbrace{2j,\ldots,2j}_{3-i}),\qquad 0\le i\le3,
\]
is at most \(\phi(W)\) for a fixed \(W<1/4\). In particular \(P_{j,0}=K_j\). Write \(v=(j+1)/j\). In the \(i\)-th cube change, we enlarge a side \(2j\) to \(2j+2\), leaving the other sides at \(Y_i\). Its log dilation cost satisfies
\[
 v g(2j,Y_i)-g(2j+2,Y_i)\le(v-1)H_2(W).
\]
Indeed on a finite spectrum the derivative of the dilation cost divided by its argument \(z\) is \(H(q(z))/z^2\) in the notation of YM-R138 §3. The binary upper bound there gives \(H(q(z))\le H_2(w(P_{j,i}))\) for \(z\ge1\) on the finite spectrum using its own cost. After integration to \(v\), pass to the limit by continuity, then apply \(w(P_{j,i})\le W\). Each of the four changes therefore satisfies \(g_{\rm new}-H_2(W)\ge v(g_{\rm old}-H_2(W))\), with no sign condition on that difference. Thus
\[
     G_k\ge t^4G_m-(t^4-1)H_2(W),\qquad
     K_k\le t^3 B_t(w)+(t^4-1)H_2(W).                                    \tag{5}
\]
The second inequality uses (4). The extensive term cancels exactly.

### 4. Keeping every intermediate rectangle small

Use
\[
 a=3/100,\quad u=63/2000,\quad W=4/125,\quad A=351/100,\quad M=16384,
 \qquad r=6/5,\quad R=r+1/M.
\]
Take \(m\ge M,\ k=\lceil rm\rceil\), so \(r\le t\le R<2\). The checks below give
\[
 \phi(a)<591/10000,\quad \phi(u)>61/1000,\quad
 3b(W)(1+1/M)< A,\quad L(u)< A,
\]
\[
            (R-1)(A-L(u))+3b(W)/M <\log(W/u).                             \tag{6}
\]
The inequality \(L(u)<A\) is intentional. The short-axis recurrence can permit deterioration for a bounded number of steps.

Suppose \(K_m\le61/1000\). Write \(L_j=L(w(K_j))\) for positive costs. For a step starting at \(j\), the scalar comparison in YM-R138, equations (6)–(8), lets \(\log w\) increase by at most \(3b(W)/j\) across the three transverse changes, up to a first hit of \(W\). Indeed each change lasts \(1/j\) in the dilation parameter, and \(\partial_v\log w(T_v(P))\le b(W)\) while below \(W\). Here \(T_v(\phi(x))=2v\log(1+x)-\log(1+x^{2v})\). On completing these three changes the short step multiplies the lower bound on \(L\) by \(1+1/j\). Hence each completed step gives
\[
 L_{j+1}\ge (1+1/j)(L_j-3b(W)/j),\qquad
 L_{j+1}-A\ge (1+1/j)(L_j-A).
\]
Until a first hit, multiplication gives \(L_j\ge L(u)-(j/m-1)(A-L(u))\). Even within the next three changes the lower bound is therefore at least
\[
           L(u)-(R-1)(A-L(u))-3b(W)/M>L(W)
\]
by (6). This excludes the first hit and verifies the hypothesis of (5) through all \(k-m\) steps. If any input cost vanishes, the scalar transverse and short maps keep all ensuing costs zero. This handles that case without a logarithm of zero.

### 5. Uniform drop and iteration

Assume \(591/10000<K_m\le61/1000\), so \(a<w<u\). On \(1<t<2\) the function \(B_t(w)\) is positive and decreases with \(t\), since \(B_2=0\) and its \(t\)-derivative is negative. Thus (5) gives
\[
 K_m-K_k\ge\phi(w)-R^3B_r(w)-(R^4-1)H_2(W).                               \tag{7}
\]
The difference \(\phi(w)-R^3 B_r(w)\) decreases on \([a,u]\). In fact
\[
 \phi'(w)\le\frac{2(1-a)}{1+a},\qquad
 B_r'(w)=2r\left(\frac{w^{1/5}}{1+w^{6/5}}-\frac w{1+w^2}\right)
 \ge 2r\left(\frac{495/1000}{1+16/1000}-u\right),
\]
and \(r^3\) times this last lower bound exceeds the stated upper bound for \(\phi'\). We used \((495/1000)^5<a\) and the concave tangent at \(1/32\), which gives \(u^{6/5}\le u(1+(32u-1)/5)/2<16/1000\). The final check uses the same tangent inside \(B_r(u)\) and gives
\[
 \phi(u)-R^3 B_r(u)-(R^4-1)H_2(W)>1/4000 .
\]
Thus every jump made while above \(591/10000\) removes at least \(1/4000\). After eight such drops the cost would be at most \(61/1000-8/4000=59/1000\). Stop at the first qualifying length. The result lies between \(m\) and \(R^8m<9m/2\), proving (1).

#### Where the improvement enters

Write \(U(t)=t^3 B_t(w)+(t^4-1)H_2(W)\) for the upper bound in (5), keeping \(w,W\) fixed. Then \(U(1)=\phi(w)\), and direct differentiation gives
\[
 \begin{split}
 U'(1)&=3\phi(w)-\frac{2w L(w)}{1+w}-\log(1+w^2)+4H_2(W)\\
 &= w\phi'(w)\big(3b(w)-L(w)\big)+4\big(H_2(W)-H_2(w)\big).
 \end{split}
\]
The formal choice \(W=w\) recovers the local bound in YM-R138 (12) exactly. The actual uniform choice \(W>w\) increases this derivative. For \(K_m\ge K_*\) in the jump window, \(U'(1)\ge0\). Inequality (7) and its certified drop consequently give
\[
 \int_1^t(t-s)U''(s)\,ds=U(t)-U(1)-(t-1)U'(1)<-1/4000.
\]
This identifies the gain as a finite curvature effect. It concerns the explicit scalar upper bound. No derivative of a physical partition across real rectangles is invoked.

### 6. Fixed physical lengths and the order of quantifiers

From (1) and YM-R138, equation (1), take \(C=169/10\), \(q=99879/100000\). For every integer \(n\ge9m/2\),
\[
                      C K_n\le q^{n/k}\le q^{2n/(9m)}.                    \tag{8}
\]
In particular let \(h=1-q=121/100000\). Because \(q^{-1}>1+h\),
\[
 q^{-5}>1+5h>170/169,\qquad
 q^{-910}>1+910h+\tbinom{910}2 h^2>27/10>450/169.
\]
These are hand comparisons separate from the 11 interval checks. The first uses \(605\cdot169>100000\). The second uses \(\binom{910}2=413595\) and \(413595\cdot14641=6055444395\), giving a lower polynomial value of \(2.7066444395\). Also \(27\cdot169=4563>4500\). As \(46/9>5\) and \(8192/9>910\), equation (8) implies \(K_{23m}<1/17\) and \(K_{4096m}<1/45\). Multiplication by 4096 preserves the dyadic period condition once the exponent is large enough. Multiplication by 23 does not preserve that form.

In particular suppose on a returning ordered Wilson family a fixed integer \(L>0\) gives \(K_{LJ}\le61/1000\) with nonnegative coupling, where the mesh denominator \(J\) tends to infinity. The bound may hold frequently on the actual order. On those same good regulators once \(LJ\ge16384\), the preceding implications hold at the fixed lengths \(23L\) and \(4096L\), using exactly that regulator's coupling. For the nested version in `ledger/evidence/YM-O10/SeedForms.lean:19–35`, frequency in the returned volume indices followed by eventual validity in the mesh is preserved. Permutation gives the other directions. If periods are eventually \(2\cdot2^j L\) with \(j\to\infty\), then eventually they also have that form with \(4096L\) and exponent \(j-12\). A scale depending on the individual cutoff is never substituted for a fixed physical length. All of this remains conditional on the new initial premise and the corresponding ordered construction.

### 7. Rational record

`tasks/YM-R138b.md` records the design before evaluation. From the plan directory one reserved CPU ran

```sh
nice -n 19 python3 -I -B ledger/evidence/YM-R138b/diagonal.py
```

The output is `ledger/evidence/YM-R138b/diagonal.txt`. Both the direct series and the convex integral bounds passed all 11 comparisons. Their derivation is in `notes/YM-R138-sharp-entropy.md` §8. The script checks the digest of that packet's logarithm code before using its two rational enclosures. The downward bound on the slack **above** \(1/4000\) in (7) is \(78835/10^9\) by each method. Both share the formulas. The complete expression-to-interval map and the distinction between the referee's hand estimates and arithmetic verification are in `notes/YM-R138br-review-record.md`.

## Not done / not checked

**GAP:** No estimate yet supplies \(K_{LJ}\le61/1000\) on the physical trajectory. Neither the jump size nor the allowance has been optimized. The appendix to YM-R138 fixes a cost at one prescribed side of each abstract array. Its finite jump cost tends to the smaller value computed explicitly in `notes/YM-R138br-review-record.md`. No numerical simulation, continuum identification or mass-gap claim is made here.

## Resume here

Review (2) and the choice of axes in (4)–(5) independently. To push the comparison further, bound the four cube losses by the actual intermediate costs and integrate that bound over the path. The uniform upper value \(H_2(W)\) deliberately discards this information.
