# YM-SEED64. A closer exterior for the same three-color prediction

## Result

Take the ordinary \(4s,8s,8s,8s\) SU(2) Wilson field of SEED63. Set
\[
 \begin{split}
 M&=\lfloor\beta^{1/12}\rfloor,\quad L=M^2,\qquad
       \ell=\lfloor M^{5/4}\rfloor,\qquad s\ge L,\quad
       \boxed{\ell\le d\le s},\\
 T&=\min(s,\lfloor\beta^{1/4}\rfloor),\quad
 R_0\le R\le M^{1/4},\quad 2\le p\le C_0\sqrt T,\quad
 \delta=\beta^{-1/2},\\
 b&=\delta R^4,\qquad \tau=\delta^2 R^5/T,\qquad \sigma=\tau/R .
 \end{split}
\]
With sufficiently large coupling and fixed \(R_0,C_0\) as in SEED63, its conclusion (1) continues to hold with this smaller minimum d and the full T. In particular, for the vector V, its true law \(\lambda_3\) given the raw exterior \(\mathcal H_d\) and its marginal \(\mu_3\),
\[
 D_{\rm KL}(\lambda_3\Vert\mu_3)=\frac{3Z_d^2}{4c_R^2}
                                       + O_p(\tau\sigma),\qquad
 Z_d=\delta^2(E_d-E)\mathcal U_n^{L}.                               \tag{1}
\]
Here \(O_p\) denotes the exterior norm bound of SEED62c. The random variable inside the projection still uses the **original** root cutoff \(\lfloor2^{-20}L\rfloor\), including when its support crosses the closer exterior. The observation and therefore its projection do change with d. The scalar version in SEED62c has numerator \(Z_d^2\). The separated-list hypothesis now needs the closer exterior. It still requires joint measurability of the earlier probes and the tested reading there.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED51–63 as cited. The PI proposed varying the inner cutoff and tracking the absolute annular cost. Author-side readers checked the scale tests and supplied the conditional parallel Hessian improvement in §2. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED55-centered SEED57-signed SEED57b-pairs SEED60b-empirical SEED61-conditional-moments SEED61b-tilted-response SEED62-even-tests SEED62c-information SEED63-vector
do
    git show 40636bd95:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Ordinary comparison before imposing the past

Use \(H=n\cdot V=F_n(h)\) with the SEED51 cochain on time-zero spatial 12-faces and the same signed coordinate paths from the root. Retain the color basis \(i,j,n\). In the interior calculation use the radii
\[
 K=\lfloor2^{-16}\ell\rfloor,\quad
 D=\lfloor2^{-18}\ell\rfloor,\quad D'=\lfloor D/8\rfloor,\quad
 r=\lfloor2^{-20}\ell\rfloor .
\]
The two parallel variations of SEED61b use \(v_D,v'=v_{D'}\). The point variations use the cutoff r at every anchor. For a face f write \(v_f^\ell,v_f^L\) for its two point cochains in SEED61 (2). Denote the local residual of color i by
\[
        V_i^\ell(f)=F_i(f)-Z_{v_f^\ell,i}.
\]
Here the superscript distinguishes this field of face residuals from the coordinates of the vector probe. Use \(u_i^\ell\) for its six origin entries and \(\mathcal U_n^\ell\) for the SEED61b quadratic with the same infinite matrix \(T_R\).

For every face within \(4K\) one has, in ordinary probability norms,
\[
 \begin{split}
 \|V_i^\ell(f)-V_i^L(f)\|_p
      &\le C(\sqrt p/\ell^2+\delta p/\sqrt\ell)\le C'M^{-7/4},\\
 \|V_i^\ell(f)\|_p+\|V_i^L(f)\|_p&\le C/\sqrt T .                  \tag{2}
 \end{split}
\]
Indeed the difference is one parallel score in the original frame. The argument of SEED61 (5) applies from \(\ell\) to L. Outside a fixed fraction of \(\ell\) about f the root distance is at most a fixed multiple of the distance to f. The two deterministic costs of SEED60b (6) are \(O(\ell^{-4})\) and \(O(\ell^{-1})\), including the two cutoff regions. The larger residual obeys SEED61 (1) in its ordinary norm since \(4K\) lies in the original allowed range for large M. Use \(T\le8M^3\). This comparison is made without an exterior multiplier.

In particular, for **any** conditioning and the ensuing centered projection,
\[
  \|\delta^2\mathcal C_d(\mathcal U_n^\ell-\mathcal U_n^L)\|_p
        \le C\delta^2 R^5 M^{-7/4}/\sqrt T\le C'\sigma.              \tag{3}
\]
Use \(\|T_R\|\le CR^5\), Hölder at doubled orders and conditional Jensen. At the largest R and T the ratio \(R\sqrt T M^{-7/4}\) has order one. No derivative against the new exterior will use \(v_f^L\).

### 2. Smooth face sums in the smaller interior

Now fix the distance-d exterior. Use \(O_*(a)\) as in SEED61b for the mixed norms with every fixed inner order k and any fixed outer multiplier \(C_0\). The new point scores are supported on the interior for the faces above. The conditional score bound SEED61 (6), (2) and Jensen give the local mixed face and link estimates SEED61 (7)–(8). In applying them, allow the local face region to extend to \(4K\), with incidence and swap supports inside that region. Write
\[
            w_0=R^8/\ell^6,\qquad w_0/b\le C M^{-1/2}.
\]
The direct cutoff-cochain bound \(w_0\) alone no longer gives \(O(b^2)\).

For any edge cochain a supported inside \(3K\), the conditional parallel score obeys
\[
            Z_{a,i}=O_*\big(\|d_1a\|_{\ell^2}
                                  +\delta\ell\|a\|_{\ell^2}\big).   \tag{4}
\]
Here and below counting norms carry the superscript on \(\ell^q\). Indeed for fixed even k conditional integration against the \((k-1)\)-st score power gives
\[
            (E_d|Z_{a,i}|^k)^{2/k}
                        \le(k-1)(E_d|D_{a,i}^2S|^{k/2})^{2/k}.
\]
Use the SEED55 (6) parallel Hessian calculation. The identity contribution is \(\|d_1a\|_{\ell^2}^2\). Its correction costs at most a constant times
\[
            \sum_f\left(\sum_{e\in f}|a(e)|\right)^2
                               \sum_{e\in f}|U_e^g-1|^2 .
\]
The real trace with two parallel insertions kills each single imaginary deviation at identity. SEED61 (8) on the smaller interior gives the correction mixed norm at most \(C\delta^2\ell^2\|a\|_{\ell^2}^2\), proving (4).

For any face cochain z supported within \(2K\), sum the point decompositions with coefficients z, using (4) on \(a=\sum_f z(f)v_f^\ell\). The translated point kernels have counting first norm \(O(\ell)\) and their first differences \(O(\log(2\ell))\) by the inverse cube, inverse fourth power and cutoff derivative. Young's inequality, separately in the fixed orientations, gives
\[
 F_i(z)=O_*\left(
       \frac{\|z\|_{\ell^1}}{\sqrt T}
               +[\log(2\ell)+\delta\ell^2]\|z\|_{\ell^2}\right).     \tag{5}
\]
All point supports fit within \(3K\). The residuals in this estimate cost the first term by (2). The second costs the derivative of the combined cochain, so there is no factor for the number of individual scores.

There are two uses.

* For adjacent faces f,g of the same orientation based within K, SEED57b §1 gives first and second counting norms \(O(\ell^{-1}),O(\ell^{-3})\) of \(e_f^\ell-e_g^\ell\). Its support lies within \(2K\). Apply (5). In the remaining cube and action terms of SEED61 (2) the difference cochains have first norm \(O(\log(2\ell))\) against common incidence errors \(O_*(\delta\ell)\). Consequently
\[
             V_i^\ell(f)-(\mathsf S u_i^\ell)(f)
                      =O_*\left(\frac{r_f}{\ell\sqrt T}\right).    \tag{6}
\]
Indeed \(\sqrt T\log(2\ell)/\ell^2\) and \(\delta\ell^2\sqrt T\log(2\ell)\) are bounded. Telescope along the same coordinate patch. This replaces the loss \(O_*(r_f\ell^{-3/2})\), which would be too large here.

* The outer band cochain \(e_D=h-d_1v_D-d_2^*w_D\) of SEED61b has first and second norms at most \(Cw_0,Cw_0/\ell^2\) by the pointwise cutoff commutator bound in SEED51 (3). For \(\alpha=v_D-v'\), the two counting second norms of \(\alpha,d_1\alpha\) are at most \(Cw_0/\ell,Cw_0/\ell^2\) by SEED51 (2) and the cutoff derivative. Thus with \(W=F_n(e_D),\ W'=W+Z_{\alpha,n}\), (4)–(5) give
\[
       W,W'=O_*(w_0/\sqrt T),\qquad
              Z_{\alpha,n}=O_*(w_0/\ell^2+\delta w_0).             \tag{7}
\]
For comparison the SEED59 (2) pressure bound applied to \(e_D/w_0\) with the same root in a slot of side comparable to \(\ell\) gives \(O_*(w_0/\sqrt\ell)\) on W, since \(\sqrt{p+\log\beta}/\ell^2+\delta(\ell^{3/2}+p\ell)\le C/\sqrt\ell\). The stronger (7) pays the product \(WW'\) directly. Its ratio to \(\sigma\) is bounded by
\[
                        C\frac{w_0^2}{\delta^2 R^4}
                         = C\frac{R^{12}}{\delta^2\ell^{12}}\le C'.
\]
This is the second order-one ratio at the largest R.

### 3. Keep the signed estimate against the Gaussian test norm

Use the notation of SEED62 §§1–5 and SEED63 §§1–3 with the new variations. In particular \(Q=\delta F_i^{\mathsf T}B^\chi F_j\) is the actual signed quadratic with cutoff D, \(J=W+Q\), and \(H-Z_{v'}=W'+Q+\mathcal D\). Use \(O_f(a)\) in the sense of SEED63 §1, with test norm \(u_f\) under the corresponding one- or three-dimensional Gaussian. This means a bound by a common \(O_p(a)\) envelope times \(u_f\) plus a common \(O_p(ab^8)\) envelope. We check the scale-dependent steps of those arguments.

First (7) gives \(W,W'=O_*(b)\). The preliminary Stein calculation needs only \(J,H-Z_{v'}=O_*(b)\), \(A=J(H-Z_{v'})+\partial_{v'}J=O_*(b^2)\), and the unchanged higher Taylor coefficients. The annulus in W still misses the smaller variation and its frame rotates about n, so \(\partial_{v'}W=0\). The h incidences lie inside \(D'\), and all the quadratic and cubic faces, including swaps, lie within K. Thus the absolute coefficient and Taylor estimates SEED61b (4) hold without change. All test moment, event comparison and absorption arguments of SEED62–63 apply with the same b and p. In particular the mixed-moment constants used in SEED62c (5) and SEED63 (10) are unchanged in order.

For the partner, tangential and parallel derivatives in SEED61b (6), SEED62 (6)–(8) and SEED63 (5), use \(\ell\) for the support scale and the original T in (2). The only extended path errors \(C\delta\ell\) and \(C\delta\ell R\) still fit \(C/(RT)\) by \(\delta\ell R^2 T\le C\). The point test errors \(C\delta R^3\), the tangential cutoff error \(Cb/R\) and the odd and even tests still fit by \(\delta R^4 T\le C\). The preliminary \(O_f(b^2)\) estimate uses no sharper bound on W. The cubic tested on the odd factor and the two quadratics on their even factors cost as in SEED62 §4 and SEED63 §3, using \(\delta R^2T+bRT\le C\). The same argument covers \(J\mathcal D,J\Omega'\). The \(WW'\) term fits by (7).

**One perpendicular pair with a band multiplier.** We replace the interpolation used in SEED62c for \((W+W')Q\). Let X be W or \(W'\), and g either \(\mathscr S^2 f\) in the scalar argument, \(\mathscr S^2(x^2 f)\) or \(\mathscr S(x f)\) in the vector argument. Both g and its first derivative obey the \(4/3\) test bound with the required Gaussian norm and fixed polynomial envelope, by SEED62c §§1–2 and SEED63 §1. Thus a coefficient of mixed size a against either one costs \(O_f(a)\) under the two expectations, by SEED62c (7). No second derivative is needed.

For a point derivative in color i perpendicular to n, even with intersecting supports,
\[
            \partial_{f_0,i} W=O_*(\delta\ell w_0),\qquad
            \partial_{f_0,i} Z_{\alpha,n}=O_*(\delta w_0).           \tag{8}
\]
For the first use the direct face estimate of SEED61b (6) summed with \(e_D\). The constant derivative vanishes by color. In the second the fixed-generator mixed Hessian also has zero constant. Its error is bounded in mixed norms by
\(C\delta\ell\|v_{f_0}^\ell\|_{\ell^2}\|\alpha\|_{\ell^2}\le C'\delta w_0\)
by the proof of SEED61b (6). The rotation term uses \(\delta\) times the score on \(\alpha\) multiplied by the bounded point path sum, so costs at most \(C\delta w_0/\ell\) by SEED61 (6).

In each Q entry replace
\[
 F_i(a) F_j(z)=V_i^\ell(a)V_j^\ell(z)+
              Z_{v_a^\ell,i}F_j(z)+V_i^\ell(a) Z_{v_z^\ell,j}.
\]
Integrate the two displayed scores once, each against its partner, X and \(g(H)\). The leading partner derivative vanishes by perpendicularity, including on the residual. Its error is \(O_*(\delta\ell)\). The test derivative uses \(O_*(\delta R^3)\) on H. Thus by (2),(7),(8) and the absolute Q mass \(Cb\) the entire cost is
\[
 O_f\left(b\left[
 \frac{w_0}{T^{3/2}}+\delta\ell w_0+
                \frac{w_0}{\sqrt T}\delta(\ell+R^3)\right]\right)
                                                          =O_f(\sigma).
                                                                    \tag{9}
\]
Indeed the three ratios are \(w_0/(\delta\sqrt T),\ T\ell w_0,\ \sqrt T w_0(\ell+R^3)\), all bounded for \(M^2\le T\le8M^3\). This uses the actual correlated band factors and no separation assumption between their supports and the point scores.

### 4. Both contractions and the original square

The deterministic matrix estimates SEED57 (2),(4)–(5) apply with cutoff comparable to \(\ell\). In SEED61b §4 the point curl defects now have counting second norm \(O(\ell^{-2})\). With \(X=B^\chi V_l^\ell\) for either perpendicular color, the mixed bounds replacing SEED61b (10) are
\[
 \begin{split}
 X^{\mathsf T}G^{\rm pair}X-\|\Pi X\|_{\ell^2}^2
                                     &=O_*(R^8/(\ell^4 T)),\\
 \|\Pi X-\Pi B\mathsf S u_l^\ell\|_{\ell^2}
                   &=O_*(R^4/(\ell\sqrt T)+R^8/(\ell^5\sqrt T)),\\
 \|\Pi B\mathsf S u_l^\ell\|_{\ell^2}&=O_*(R^{5/2}/\sqrt T).
 \end{split}                                                       \tag{10}
\]
Here \(G^{\rm pair}\) is the two-point contraction in SEED62 §5. Use the absolute entry sum \(CR^4\) on the defect, the weighted row estimate \(CR^4\) against (6), and the omitted row estimate \(CR^8/\ell^5\) against (2). The last line is the original projected estimate. For the no-contraction case (6) and the signed cancellation on two constants give
\[
  \delta (V_i^\ell)^{\mathsf T} B^\chi V_j^\ell
                   =O_*\big(\delta[R^5/(\ell T)+R^8/(\ell^4 T)]\big).
\]
Use (6) on one factor and (2) on the other in each successive replacement. The two spatial sums used here have no dependence on the size of the exterior.

For completeness, the resulting separate errors divided by \(\sigma\) are bounded by constants times
\[
\begin{array}{c|l}
 \text{source}&\text{ratio}\\ \hline
 \text{integrating the two pairs}&\delta R^5 T\\
 \text{two contractions after preliminary centering}&b^2 T/R\\
 \text{neither contraction}&R^6/(\ell^2 T)+R^{12}/(\ell^8 T)\\
 \text{defect in (10)}&R^4/\ell^4\\
 \text{squared projection difference and cross term}
                     &R^4/\ell^2+R^{5/2}/\ell
\end{array}
\]
The last line absorbs the second term of the middle line of (10) since \(R^4/\ell^4\le C\). All the ratios are bounded, also at \(T\asymp M^3\). All coefficients before the integrations and all errors after them use the same \(O_f\) test rule as (9).

The one-contraction term is now the signed \(\mathcal U_n^\ell\) term. Damping that pair of residuals by SEED62 (9) costs at most
\[
 C\left[b/T+\delta\ell R/\sqrt T+\delta^2R^4/T\right]\le C'/(RT)
\]
in the test estimate before the matrix and \(\delta^2\). Thus SEED62c (6) and SEED63 (8) hold with the reduced residual. Replace the predictor by \(Z_d\) using (3). The Gaussian test of \(j_k\) costs at most \(C u_f\) by Cauchy–Schwarz for either dimension k, so (3) pays the change with the required test norm.

The comparison against the true marginal, the relative-square duality test and the KL estimate use the same event errors \(O_p(b^{32})\), \(b^8\le C\sigma\), \(Rb+R\tau\le C\) and log ratio \(C\beta R^3\) as in SEED62c and SEED63. All probe paths fit inside d. This proves (1), the corresponding relative-square estimates and the fixed-pair sign conclusions at the new distances. The only use of the larger point radius was the ordinary comparison (2)–(3).

### 5. Read the past under the original law

On a translated list of N centers on the same torus require that for each i the joint reading \((Y,V_{<i})\) be measurable in \(\mathcal H_{d_i}^{(i)}\) with \(\ell\le d_i\le s\). In particular, choose \(d_i=\ell\) and take all distances between distinct centers at least \(\ell+C_\psi R+10\) in periodic maximum norm, including the path margin of SEED62c. Let Y read only anchors outside all the corresponding interiors. The ordinary chain rule gives
\[
      I((V_i)_i;Y)+\sum_i I(V_i;V_{<i})\le C N\tau^2.               \tag{11}
\]
The right side prices exactly the original marginal law for each center. We have imposed no assumption about decay uniformly over values of the earlier vectors.

For \(R\asymp M^{1/4}\), a placement on a three-dimensional grid with spacing \(2\ell\), side count of order \(M^9\) and sufficient side \(s\asymp M^{41/4}\) with a fixed large multiplier gives \(N\asymp M^{27}\), \(T\asymp M^3\) and cost \(O(M^{-1/2})\). The previous sufficient spacing \(2L\) at the same count required side of order \(M^{11}\). This example compares sufficient placements and does not assume that the issued side follows a power of M.

## Not done / not checked

**GAP:** The proof uses the actual issued coupling and side where the conditions hold, cutoff first at fixed outer index and then the same outer returns. A complete face can contain far more than the paid list. Overlapping probes can reveal inner links and break the joint exterior hypothesis, so interlacing several separated lists does not give (11) on their union. The full physical interface, conditional corner, approximation costs and trace tails remain open. There is no continuum mass-gap implication here.

## Resume here

At smaller d the two order-one costs are the change of the original point score in (3) and the absolute \(WW'\) estimate. One may keep a new leading predictor instead of imposing (3), but then the correlation of the changed annular contribution with the common square has to be accounted for in the same exterior law.
