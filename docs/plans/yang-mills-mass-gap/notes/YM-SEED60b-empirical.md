# YM-SEED60b. Empirical strip moments and the original point residual

## Result

Use the ordinary \(4s,8s,8s,8s\) Wilson law with \(M=\lfloor\beta^{1/12}\rfloor,\ L=M^2,\ s\ge L,\ T=\min(s,\lfloor\beta^{1/4}\rfloor)\). Let \(V_i(f)=F_i(f)-Z_{v_f,i}\) be the SEED57e point residual for a face f **based at the root**, with the original cutoff of radius \(\lfloor2^{-20}L\rfloor\). For every \(p\ge2\) and sufficiently large \(\beta\),
\[
 \boxed{\displaystyle
       \|V_i(f)\|_p\le C\,B(p),\qquad
       B(p)=T^{-1/2}+\beta^{-1/6}p^{1/3}+\beta^{-1/3}p^{5/6}.}       \tag{1}
\]
In particular the bound stays \(C/\sqrt T\) through \(p\le\sqrt T\). At a sufficiently large fixed multiple of that size, the exceptional probability is at most \(C\exp(-c\sqrt T)\). The same gain applies to the actual common conditional square in SEED59b. The signed response remainder is still controlled in second norm only.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED41e, SEED51, SEED55, SEED57b, SEED59–60. Author-side readers checked the shell and radius estimates and contributed the order statistic proof. The PI supplied the bounded-density corollary. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED51-prediction SEED55-centered SEED57b-pairs SEED59-endpoint SEED59b-height-grid SEED60-rotation
do
    git show c5f6111e8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Empirical fourth powers on a tree

Consider N distinct positive transverse edges on a common starting plane and the rectangles of width one over these edges through m crossings along one axis. Let \(d_e\) be each rectangle's chord, and \(X_e=(\beta/m)d_e^2\). For **every** subset I of the edges,
\[
                  E\exp(c\sum_{e\in I} X_e)\le C^{|I|}.            \tag{2}
\]
Indeed apply SEED60 (8) with A summing the ambient electric differences at each edge of I. Its row Gram is \(mI_{4|I|}\), and at most \(2|I|\) sites are marked. Take the exponential parameter equal to \(c\beta/m\) for a fixed small c. This uses the same law for every subset, regardless of shared endpoints.

Write \(X_{(r)}\) for the r-th largest value. For every real \(q\ge1\),
\[
 \Pr(X_{(r)}>u)\le\binom Nr C^r e^{-cru},\qquad
       \|X_{(r)}\|_{2q}\le C'[\log(eN/r)+q/r].
\]
The second bound follows by integrating the exponential tail above \(C''\log(eN/r)\). Minkowski and the summability of \(1/r^2\) now give
\[
        \Big\|\sum_e d_e^4\Big\|_q\le C(m/\beta)^2(N+q^2),         \tag{3}
\]
using \(\sum_{r=1}^N\log^2(eN/r)\le C N\). The estimate holds also for fourth powers of geodesic lengths by the deterministic factor \((\pi/2)^4\). No independence of the strips has been assumed.

For an ordinary signed coordinate tree in a lifted cube of side at most \(C_0 t\) about its root, let \(D_j(t)\) sum the j-th powers of the framed-link geodesic lengths. We only need cubes with a consistent lift and each run no longer than its period. The following are upper bounds for such a cube or any subset of its links, with \(t\ge1\):
\[
 \begin{split}
 \|D_4(t)\|_q&\le C\beta^{-2} t^6(1+q^2/t),\\
 \|D_2(t)\|_q&\le C\beta^{-1} t^5(1+q/t).                         \tag{4}
 \end{split}
\]
Index the coordinate order by \(0,1,2,3\). Group the swaps of a positive link in direction \(\mu\) by each later run \(\nu>\mu\). The framed-link angle is bounded by the sum of at most three strip angles, regardless of the conjugating paths. At given \(\mu,\nu\) and signed run length, the \(\nu\) preceding coordinates specify the positive short edge. The later \(3-\nu\) coordinates are absent from that rectangle. Thus at most \(Ct^\nu\) distinct edges occur with multiplicity at most \(Ct^{3-\nu}\) each. For a negative run take the common lower starting plane and reverse the loop as needed. The lengths and signs give at most \(Ct\) groups. For fourth powers, summing (3) over them costs at most
\[
         Ct\,t^{3-\nu}(t/\beta)^2(t^\nu+q^2)
                         \le C'\beta^{-2} t^6(1+q^2/t)
\]
because \(\nu\ge1\). For squared lengths use the consequence
\(\|\sum_e X_e\|_q\le C(N+q)\) of (2) by a single tail integration, in place of (3). This proves (4).

### 2. The root annulus

Write \(\delta=\beta^{-1/2}\). For an auxiliary integer \(J_b\le J\le T\) let \(v^J,w^J,e^J\) be the point cochains of SEED58 §2 for the root face f, with cutoff radius \(\lfloor 2^{-20}J\rfloor\). Take the fixed \(J_b\) sufficiently large for all slots. In this section put \(V_i^J=F_i(f)-Z_{v^J,i}\). We claim
\[
 \|V_i^J\|_p\le C\left[J^{-1/2}
       +\frac{\sqrt{p+\log\beta}}{J^2}
       +\delta(J^{3/2}+pJ)\right].                                \tag{5}
\]
It suffices to use even integer p by rounding upward. Apply SEED59 (2) to \(e^J\) with \(\ell=16\lfloor 2^{-20}J\rfloor\), including all chords of the occupied slot in the penalty. Use the coordinate tree rooted at the original face base. There is no frame conversion. The first line of (4) gives
\[
 \|F_i(e^J)\|_p^2
 \le C[J^{-1}+(p+\log\beta)J^{-4}
                            +\beta^{-1}J^3(1+p^2/J)].
\]
Here \(F_i(e^J)\) is the indicated linear combination of scaled face components. This already has the needed bound after taking a square root.

For the remaining action and cube terms of the exact decomposition in SEED57b §1, take a dyadic shell of incidence bases at root distance \(1+|x|_\infty\asymp t\). Use a fixed enlargement for the faces and links read. Let \(A_t\) be the sum there of \(\beta|U_f-1|^2\) over distinct faces. Then
\[
                            \|A_t\|_p\le C(t^4+p).
\]
This follows by integrating the exponential tail of SEED41e (3) on the face set. It suffices equally to separate the six orientations and apply the parallel version in that note. The quantities \(D_2(Ct)\) in this paragraph use the original tree on the enlarged region.

The action prefix rotation error on a scaled face is bounded by a constant times the sum of the prefix-link deviations times the scaled face length. The shifted cube terms have the same form. The remaining three-factor product error is bounded by C times the sum of squared face deviations divided by \(\delta\), by telescoping with unitary prefixes. Use bounded incidence, the inverse-cube estimate on the coefficients of \(v^J,w^J\), and Cauchy–Schwarz over the incidences. The shell contribution is bounded in absolute value by
\[
                  Ct^{-3}\big[D_2(Ct)^{1/2} A_t^{1/2}
                                              +\delta A_t\big].
\]
Hölder with both sums at order p and (4) give the probability p-norm bound
\[
 C\delta\left[
 t^{3/2}(1+p/t)^{1/2}(1+p/t^4)^{1/2}+t+p/t^3\right].
\]
Expanding the two upper factors as \(1+\sqrt{\cdot}\) costs at most the terms \(t^{3/2},\sqrt p\, t,\sqrt p\,t^{-1/2},p/t\) before the last two summands. Thus summing the dyadic norms up to \(CJ\) costs at most \(C'\delta(J^{3/2}+pJ)\). This proves (5). The angular and energy estimates here are ordinary Wilson expectations of variables from the same field.

### 3. Return to the prescribed residual

For \(m_0=\min(J,L)\) we have
\[
           \|Z_{v^J-v^L,i}\|_p\le C\left[
                  \sqrt p/m_0^2+\delta p/\sqrt{m_0}\right].         \tag{6}
\]
Indeed let \(a=v^J-v^L\). It vanishes within a fixed fraction of \(m_0\). Its size and that of its first differences are bounded by the inverse third and fourth powers of distance respectively, including the two cutoff bands. For the parallel variation of SEED55 (6) integration by parts at even p gives
\[
 \begin{split}
 \|Z_{a,i}\|_p^2&\le (p-1)\|D_{a,i}^2 S\|_{p/2},\\
 \|D_{a,i}^2 S\|_{p/2}
  &\le C\left[\|d_1a\|_{\ell^2}^2+
      \delta^2 p\sum_f (1+|x_f|_\infty)
                       \left(\sum_{e\in f}|a(e)|\right)^2\right].
 \end{split}
\]
The parallel Hessian has no linear term in the imaginary link deviations at identity by SEED55 §3. The squared link deviations here use SEED60 (1) on each of the at most three coordinate rectangles, so the displayed weight is linear in radius. The two deterministic sums cost at most \(C m_0^{-4}\) and \(C m_0^{-1}\) respectively. This proves (6), also for real p by rounding.

We can now choose J in (5) before applying (6). Integer parts below change only constants. The original \(V_i(f)\) is \(V_i^L\).

* For \(2\le p\le\beta^{1/3}\) take \(J=\lfloor\min(T,(\beta/p^2)^{1/3})\rfloor\). Then \(J\gtrsim\beta^{1/9}\), \(p\le C J^3\) and \(\delta p J^{3/2}\le C\). Also \(\delta J^2\le1\). Thus (5) is at most \(C J^{-1/2}\). The \(\sqrt p/J^2\) part of (6) fits the same bound, and \(\sqrt p/L^2\le C\beta^{-1/6}\le C' T^{-1/2}\). The remaining term is bounded by \(C\delta p\le C'\beta^{-1/6}\). Finally \(J^{-1/2}\le C[T^{-1/2}+\beta^{-1/6}p^{1/3}]\).
* For \(p>\beta^{1/3}\) take \(J=\lfloor(\beta/p)^{1/6}\rfloor\) if \(J\ge J_b\). Here \(J\le L\) for large coupling, \(p\ge cJ^3\), and \(\sqrt p/J^2\) and \(\delta p J\) are comparable to \(\beta^{-1/3}p^{5/6}\). These control all the terms in (5),(6), using \(\log\beta\le C p\) and \(J\le T\).
* If this last radius falls below the fixed threshold then \(p\ge c'\beta\). The direct bound \(C\sqrt p\) from SEED59 (3) on the face and original score suffices.

Together these prove (1), with constants independent of the moment order.

### 4. The actual common response and rare events

For the same root and colors keep the full conditional square \(\mathcal U_n=\sum_{l=i,j}u_l^{\mathsf T}T_R u_l\) of SEED57e. Its deterministic matrix has norm at most \(CR^5\) by SEED57 (2), and \(u_l\) contains the six components from (1). For the exact exterior projection of SEED59b,
\[
                \|\mathcal C_d\mathcal U_n\|_p
                         \le C R^5 B(p)^2 .                         \tag{7}
\]
Use the ordinary \(2p\) estimates, \(B(2p)\le C B(p)\) and conditional Jensen, with a factor two for centering. No cutoff change was made under the posterior. For any event E of probability \(b>0\), take \(p_b=\max(4,2\log(1/b))\) in (7). Then
\[
     E[{\bf1}_E|\mathcal C_d\mathcal U_n|^2]
                \le C R^{10} b\,B(p_b)^4 .                         \tag{8}
\]
This follows from Hölder and \(b^{-2/p_b}\le e\). If \(p_b\le\sqrt T\), then \(B(p_b)\le C/\sqrt T\) since \(T^4\le\beta\). Consequently (8) pays \(C R^{10} b/T^2\) with no logarithmic loss in b through that range. In particular (1),(7) and Markov at order \(\sqrt T\) give
\[
 \Pr\{|V_i(f)|>C/\sqrt T\}
    +\Pr\{|\mathcal C_d\mathcal U_n|>C R^5/T\}
                                   \le C' e^{-c\sqrt T} .          \tag{9}
\]
For a deterministic list multiply this upper bound by the list length. This preserves an exponentially small exception for lists of size up to \(\exp(c\sqrt T/2)\). Neither independence nor a density upper bound at a fixed exterior value is assumed.

For a bounded change of law put \(Z=\mathcal C_d\mathcal U_n\) and let \(\Lambda\ge0\) be any density with \(E\Lambda=1\) and \(\log\|\Lambda\|_\infty\le A\sqrt T\), for fixed A. With \(q=\sqrt T/2\), for sufficiently large T,
\[
 \boxed{\displaystyle
 E[\Lambda |Z|^2]\le
        \|\Lambda\|_\infty^{1/q}\|Z\|_{2q}^2
                         \le C e^{2A} R^{10}/T^2 .}                \tag{10}
\]
Indeed \(\|\Lambda\|_{q/(q-1)}\le\|\Lambda\|_\infty^{1/q}\) by normalization, and (7) applies at \(2q=\sqrt T\). This is the **original** conditional prediction evaluated under a new density. It does not replace the conditional expectation by one computed under that density. No bound under a relative entropy constraint alone is asserted.

## Not done / not checked

**GAP:** For the complete height response in SEED59b (1), (7)–(9) treat the leading term only. There is no new rare-event gain here on the remainder of size \(O(R^4/(\beta T))\) in second norm. The coherent volume factor, remaining common modes, corner, operator errors and both trace tails of SEED59b (6) remain in force. These are finite estimates on the issued torus, with cutoff first at fixed outer index and then the same outer returns. No full physical selector or continuum mass gap follows.

## Resume here

For an exterior event keep the sign in the damped cosine equation. Test higher Hölder exponents on all sources under the same conditioning to determine how much of (9) passes to the actual bounded probe itself.
