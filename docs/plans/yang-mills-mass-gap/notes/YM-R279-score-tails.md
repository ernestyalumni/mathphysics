# YM-R279 | Projected Wilson forces, a score square and tails

## Result

Take the ordinary four-dimensional periodic fundamental \(SU(2)\) Wilson field of YM-R266, time period \(m=2r\ge4\), spatial sides \(2m\), spatial site count \(V=(2m)^3\), parameter \(t>0\). Use probability Haar and the unit round metrics. Write \(X,Z\) for the spatial slices at zero and \(r\), and \(G^\pm\) for the two log step gradients in \(X\) before integrating the temporal links. Use fixed left multiplication coordinates. Put
\[
 g=\mathbb E[G^+\mid X,Z],\qquad b=\mathbb E[G^+\mid X],\qquad
 H_0=(g-b)/\sqrt t,\qquad q=\Gamma/(tV)=\mathbb E|H_0|^2/V .
\]
For each fixed positive integer \(p\) and all sufficiently large \(m,t\), with no relation between them, the following estimate improves the coupling power of YM-R272,
\[
 \boxed{\displaystyle
 q\le C_p\left(t^{-13p/[12(2p+1)]}+m^{-4p/(p+1)}\right).}          \tag{1}
\]
A shorter argument gives the coupling term \(t^{-p/(2p+1)}\). The respective limiting exponents are \(13/24\) and \(1/2\). The constants depend on \(p\). There is no endpoint claim.

For every deterministic \(u\in\mathbb R^{9V}\) and real \(\lambda\), at all the stated periods and couplings, we also have
\[
 \boxed{\displaystyle
 \mathbb E\exp(\lambda u\cdot H_0)\le e^{9\lambda^2|u|^2},\qquad
 \mathbb E(u\cdot H_0)^2\le(q/3)|u|^2 .}                            \tag{2}
\]
There is a conditional version of the first estimate when the weights depend on unvaried slice links only. We give bounds for general deterministic linear projections, for the bulk squared norm and for the gauge-dependent linear tests conditioned on their orbit. The subgaussian scale in (2) is absolute. Its replacement by \(O(q)\) in the exponent is not established.

## Labels

**conjectured**. Finite paper argument. The rate proof uses the first action estimate of YM-R161b (1), the cell comparison YM-R174 (1), the score convention in YM-R266, the moments of YM-R267 (2), the reflected mark identity YM-R269 (2), and the moment and deterministic estimates of YM-R272 Sections 1 and 3–6, including their use of YM-R267 (7). The tail bound (2) uses only the Wilson density, the reflected conditional means and the site gauge symmetry. No measurement, code validation, formal verification or physical gap claim.

## Evidence

### 1. A quadratic comparison with transported scores

Use the increasing-coordinate tree, time first, in an open box of side \(\ell\) sites in the torus as in YM-R272. Until specified otherwise, \(\ell\) is at least a large fixed constant and \(\ell\le\min(m/4,t^{1/4})\). Use its notation \(g_x\) for the path from the lower corner to the site \(x\), \(\widehat U_e=g_x U_e g_y^{-1}\) for \(e=(x,y)\), \(\widehat U_f=g_x U_f g_x^{-1}\) on a face based at \(x\), and \(F_f=\sqrt t\,\operatorname{Im}\widehat U_f\). All link and face matrices include three scalar colors. The following initial bounds hold for any fixed moment order \(s\ge1\),
\[
 \|\widehat U_f-1\|_{L^s}\le C_s/\sqrt t,\qquad
 \|\widehat U_e-1\|_{L^s}\le C_s\ell/\sqrt t .                       \tag{3}
\]
Indeed the first bound follows from YM-R267 (2) and the second by at most \(3\ell\) swaps as in YM-R272 Section 1.

Use \(d_B\) for the full open-box curl and \(d\) for its restriction to relative links, those not tangent to any boundary facet. Denote the orthogonal projection on the range of \(d\) by \(\Pi\) and put \(Q=I-\Pi\). Let \(D\) be the minimum-norm inverse on that range, extended by zero on its orthogonal complement. Thus \(dD=\Pi\), \(Dd\) is the orthogonal projection on \((\ker d)^\perp\), and \(\|D\|_{\rm op}\le C\ell\) by YM-R272 (3).

For a relative link \(e\) and basis color \(a\), use the left derivative \(\partial_{e,a}\) with imaginary generator \(g_x^{-1}a g_x\) at its tail \(x\). The path to \(x\) omits \(e\), so the vector field has zero Haar divergence. With action \(S=\sum_f(1-\operatorname{Re}U_f)\) on the full torus, define the column vector
\[
                W_{e,a}=\sqrt t\,\partial_{e,a}S=d^*F|_{e,a}+R_{e,a}.
\]
For the central spatial links of YM-R272 Section 4, rotate \(G^\pm/\sqrt t\) by \(\operatorname{Ad} g_x\) at each tail in the box, using the corresponding time slice as \(X\). Denote these vectors by \(Y^\pm\). A rotated component in direction \(a\) is the derivative in the original left generator \(g_x^{-1}a g_x\) divided by \(\sqrt t\). The rotation is evaluated at the given configuration before differentiating the weight. The Gaussian linear maps \(L^\pm\) are those of YM-R272 Section 5. Write \(J\) for restriction from relative links to these output links. The sum of the two log gradients is exactly the full log density derivative on these coordinates. Consequently
\[
          (Y^++Y^-)/2=-JW/2,\qquad (L^++L^-)/2=-Jd^*/2 .           \tag{4}
\]

We need the improved expectation identities
\[
\begin{split}
 \mathbb E[F W^*]&=d+E_F,&
 \mathbb E[W W^*]&=d^*d+E_W,&
 \mathbb E[Y^\pm W^*]&=L^\pm d+E_\pm,\\
 \|E_F\|_{\rm op}+\|E_W\|_{\rm op}+\|E_+\|_{\rm op}+
                 \|E_-\|_{\rm op}&\le C\ell^2/t.                    \tag{5}
\end{split}
\]
Here the star denotes the real transpose. To see these identities, for any output \(A\) use \(\mathbb E[A W_{e,a}]=t^{-1/2}\mathbb E\partial_{e,a} A\) componentwise. Each output before taking its scalar components is a sum of local imaginary quaternion face marks in a common frame. For \(W\) and \(Y^\pm\), rotate each face word so the varied spatial or relative link starts the word, or ends it inversely, at the specified tail. Indeed the derivative of a positive price \(1-\operatorname{Re}P\) when the varying occurrence starts the word is the corresponding component of \(\operatorname{Im}P\), and when it ends inversely it is the negative component. Keep the sign of the log weight and the magnetic halves in \(Y^\pm\). The rotated word in either case is a conjugation of a four-factor product by the single path to the output base. Thus \(t^{-1/2}A\) uses only these unscaled marks and fixed coefficients.

Differentiation of that conjugating path contributes either zero or a commutator with \(a\). In the latter case the path has the path to the varying tail as its prefix, and uses the link once forward. The unconditional expectation of this commutator is zero by simultaneous conjugation of the links, which makes the expected word real. This remains true when the varying link is also in the local face. The remaining derivative inserts a signed \(a\) into a product of hatted links, since the generator was expressed at the same tail. Each such expected product differs from its value with every hatted link set to one by \(O(\ell^2/t)\). In fact for any internal link and its inverse the expected deviation from one is real, with magnitude \(\mathbb E|\widehat U_e-1|^2/2\), by the same conjugation symmetry. All terms containing two or more deviations obey the bound by (3), Cauchy–Schwarz and the uniform bound two on each deviation. This argument uses expectations of matrices with fixed insertions and does not require independence. At the identity the direct derivatives are \(d,\ d^*d,\ L^\pm d\) respectively. The direct derivative entries have bounded row and column support by local incidence. This proves (5).

Here is the useful cancellation. Suppose \(A\) is a column vector of random outputs, \(B\) a deterministic linear map of bounded operator norm on face inputs, and \(\|\mathbb E[A W^*]-Bd\|_{\rm op}\le C\ell^2/t\). Then
\[
 \mathbb E[AA^*]=B\Pi B^*
       +\mathbb E[(A-BD^*W)(A-BD^*W)^*]+E_A,\qquad
                    \|E_A\|_{\rm op}\le C\ell^4/t .                \tag{6}
\]
Expand the square. Each mixed term uses \(dD=\Pi\), and the last uses \(D^*d^*dD=\Pi\). The errors are bounded by \(C\ell^2(\|D\|+\|D\|^2)/t\) by (5). In particular (6) holds with \(A=F,B=I\). The residual is kept as a positive square. Estimating \(\mathbb E[F R^*]\) directly before completing it would lose a power of the small parameter.

### 2. A shorter rate via the symmetric residual

Use the spatial multiplier \(K\) of YM-R272 Section 4, with fixed integer \(p\ge1\), input cutoff, central output sites \(O\) and radius \(1\le R_0\le\ell\). Here \(R_0\) denotes its filter length to distinguish it from the score error \(R\). This deterministic map acts separately in each time slice and identically on colors, with \(\|K\|_{\rm op}\le2\). Its value on \(F\) rotated back to an output tail is a function of the current spatial links alone by the shared temporal prefix. Put
\[
 \begin{split}
 A_s&=-JW/2-KF,& B_s&=-Jd^*/2-K,\\
 A_a&=(Y^+-Y^-)/2,& B_a&=(L^+-L^-)/2 .
 \end{split}
\]
The letters \(s,a\) designate symmetric and antisymmetric combinations of the two marks. By (4), (5) and boundedness of the deterministic maps, both pairs satisfy (6). Use the reflected identity YM-R269 (2) at each output in its physical frame before taking inner products in the common frame. The scaled residual product is exactly the difference of the two squared norms. Translation invariance and nonnegative predictor error give
\[
 \begin{split}
 |O|q
 &\le\mathbb E(\|A_s\|^2-\|A_a\|^2)\\
 &\le {\rm Tr}(B_s\Pi B_s^*-B_a\Pi B_a^*)
                +\mathbb E\|A_s-B_sD^*W\|^2+C\ell^4\,\ell^4/t .
                                                                    \tag{7}
 \end{split}
\]
Only the antisymmetric residual square was dropped. It is essential here to take the exact scores and rotated marks in (5), avoiding a separate first-order comparison of random force products.

From the Gaussian and harmonic estimates of YM-R272 Sections 3–6,
\[
 {\rm Tr}(B_s\Pi B_s^*-B_a\Pi B_a^*)\le
             C_p\ell^4\left(\ell^{-4}+R_0^{-4}+
                                      (R_0/\ell)^{4p}\right).       \tag{8}
\]
In detail \(B_s\pm B_a=L^\pm-K\), and analogously \(A_s\pm A_a=Y^\pm-KF\). For a symmetric covariance, expanding the trace of \((B_s+B_a)\Pi(B_s-B_a)^*\) gives the displayed difference since the mixed traces agree. Now \(\Pi=C_\infty-H\), where the infinite Gaussian curl compression gives the squared spatial predictor error and \(H\) has central diagonals bounded by \(C\ell^{-4}\). In the subtracted part only \({\rm Tr}(B_a H B_a^*)\) needs an upper bound and \(B_a\) is local. These uses are purely deterministic comparisons of covariance matrices.

For the actual symmetric residual set \(P=Dd\). The exact formula is
\[
 A_s-B_sD^*W=-J(I-P)R/2-KQF+K D^*R .                               \tag{9}
\]
This follows from \((I-P)d^*=0\) and \(D^*d^*=\Pi\). In (3) use fourth moments to obtain
\[
 F=d_B z+\rho,\quad z_e=\sqrt t\,\operatorname{Im}\widehat U_e,
 \qquad\mathbb E\|\rho\|^2\le C\ell^4\,\ell^4/t,\quad
       \mathbb E\|R\|^2\le C\ell^4\,\ell^2/t .                       \tag{10}
\]
The first estimate follows by expanding each product to first order. For the second, the score and the corresponding signed \(F_f\) are evaluations of the same face based at different vertices, with signs. The two marks differ by conjugation by a product of at most four hatted links. Their difference has length at most \(C|F_f|\sum_{e\subset f}|\widehat U_e-1|\). This also gives (10) by (3). Every estimate includes all scalar colors.

The exact box curl \(h=Qd_B z\) is harmonic in the interior. Its squared norm has expectation at most \(C\ell^4\) by (10) and \(\ell^4\le t\). Thus
\[
 \mathbb E\|KQF\|^2\le C_p\ell^4\left((R_0/\ell)^{4p}+\ell^4/t\right)
\]
by YM-R272 (9) and \(QF=h+Q\rho\). Using also \(\|D\|\le C\ell\) in (9), then (7) and (8), gives
\[
       q\le C_p\left(\ell^{-4}+R_0^{-4}+
                              (R_0/\ell)^{4p}+\ell^4/t\right).      \tag{11}
\]
Take \(R_0=\ell^{p/(p+1)}\), write \(\beta=4p/(p+1)\) and choose \(\ell=\lfloor\min(m/4,t^{1/(4+\beta)})\rfloor\). This proves the shorter rate \(C_p(t^{-p/(2p+1)}+m^{-\beta})\).

### 3. A smaller transported-link moment

We now restrict \(\ell\le\min(m/16,t^{1/5})\) and take the input thresholds sufficiently large. Put
\[
                b_\ell=t^{-1/12}+\ell^{-1}.
\]
For every link in the original box we claim
\[
       \mathbb E|\widehat U_e-1|^2\le C\ell^2 b_\ell/t,\qquad
       \mathbb E|\widehat U_e-1|^4\le C\ell^4 b_\ell/t^2 .          \tag{12}
\]
The factor \(b_\ell\) improves the estimate (3) in these two moments.

Take a second box of side \(4\ell\) centered to place the entire original box, with a fixed margin, in its central region. This side satisfies the size conditions of Section 1 eventually. Use its own tree and attach primes to all of its objects. Apply (6) to the whole \(F'\) with the initial bound (5). Let \(Z'=F'-(D')^*W'\). At any site \(x\) of the original box the total diagonal over the six faces based there and their colors satisfies
\[
 \sum_{\alpha\text{ at }x}\mathbb E|Z'_\alpha|^2
   \le C\left(\min(m,\lfloor t^{1/12}\rfloor)^{-1}
                       +\ell^{-4}+\ell^4/t\right)
   \le C b_\ell .                                                   \tag{13}
\]
Indeed the corresponding sum for \(F'\) is at most \(2t\,\mathbb ES/(mV)\le9+C/\min(m,\lfloor t^{1/12}\rfloor)\) by translation invariance and YM-R161b (1) with lower endpoint \(T=t\). The corresponding sum for \(\Pi'\) is at least \(9-C\ell^{-4}\) since the infinite projection has total diagonal nine per site and the removed \(H'\) has small central diagonals. Use \(\ell^5\le t\) for the last inequality in (13). Each individual term on the left is therefore bounded as well. On the other hand
\[
          \mathbb E[(D')^*W'(W')^*D']=\Pi'+O_{\rm op}(\ell^4/t).
\]
This uses (5) and the norm bound on \(D'\). For any deterministic real array \(v\) supported on faces based at sites of the original box, (13) and Cauchy–Schwarz give
\[
                   \mathbb E|v^*F'|^2
                      \le C\big(\|v\|_2^2+b_\ell\|v\|_1^2\big).     \tag{14}
\]

To recover an original hatted link use its closed path from the lower corner of the original box. The tree to the tail followed by the link can be sorted into the tree to the head with at most \(3\ell\) swaps of the appended step. The faces \(L_e\) encountered are distinct, since each time the step moves back across one earlier edge, at a new position or with a new orientation pair. For a tree link there are no swaps. Evaluate the entire closed word in the primed gauge. Its product \(H_e\) is a conjugate of \(\widehat U_e\) by the single primed transport to the original corner, so \(|H_e-1|=|\widehat U_e-1|\). At each swap the difference of the two path products takes the form
\[
                      P(\widehat U'_f{}^{\,\pm1}-1)Q_1
\]
up to a deterministic sign, where \(P,Q_1\) are products of \(O(\ell)\) internal primed links or inverses. For example two adjacent positive steps in different axes give the two routes \(A,B\) around a face and \(A-B=(AB^{-1}-1)B\). The remaining prefix, suffix and common return path only change \(P,Q_1\). By (3), \(\|P-1\|_{L^4}+\|Q_1-1\|_{L^4}\le C\ell^2/\sqrt t\). Replacing these factors by one and using only the imaginary part of the face has second norm error \(O(\ell^2/t)\) per swap, since \(1-\operatorname{Re}U_f=|U_f-1|^2/2\). Thus telescoping gives
\[
 \left\|\sqrt t(H_e-1)-\sum_{f\in L_e}\epsilon_f F'_f\right\|_{L^2}
                         \le C\ell^3/\sqrt t
\]
with deterministic signs. Apply (14) in each color. The resulting upper bound on \(t\mathbb E|\widehat U_e-1|^2\) is \(C(\ell+b_\ell\ell^2+\ell^6/t)\le C b_\ell\ell^2\). No replacement of the original frame by the primed one is made inside an unrotated scalar component.

For the fourth moment, write \(W_{\rm vol}=mV\) to distinguish the site count from the score vector. Apply YM-R161b (1) with lower endpoint \(T=t/2\) as in YM-R267 (2). Uniformly on this interval of couplings we have \(v\mathbb E_v S/W_{\rm vol}\le 5\) eventually. Thus
\[
 (Z(t/2)/Z(t))^{1/W_{\rm vol}}
       =\exp\left(\int_{t/2}^t\mathbb E_v S\,dv/W_{\rm vol}\right)\le 2^5.
\]
By YM-R174 (1), charging at most four cells per face gives for every deterministic face set \(L\)
\[
                \mathbb E\exp\left(\tfrac12 t\sum_{f\in L}c_f\right)
                        \le 2^{20|L|}.                              \tag{15}
\]
Markov's inequality bounds the probability that \(t\sum_{L_e}c_f>A\ell\) by \(e^{-c\ell}\) for an absolute sufficiently large \(A\). The path swap triangle inequality gives
\[
                 Y_e:=t|\widehat U_e-1|^2/\ell^2
                                \le (6/\ell)t\sum_{L_e}c_f .
\]
On the good event \(Y_e^2\le6 A Y_e\). On the complement use Cauchy–Schwarz and \(\mathbb E Y_e^4\le C\) from (3). This proves \(\mathbb E Y_e^2\le C(b_\ell+e^{-c\ell/2})\le C'b_\ell\), giving (12).

### 4. Estimating the projected score error without a logarithm

Use (12) in the expected local insertions of (5) **in the original box**. The same conjugation cancellation yields \(C\ell^2 b_\ell/t\) in place of \(C\ell^2/t\) in (5), and hence \(C\ell^4 b_\ell/t\) in place of \(C\ell^4/t\) in (6) and in the last term of (7) per output. The product expansion in (10) now gives
\[
                \mathbb E\|\rho\|^2\le C\ell^4\,\ell^4 b_\ell/t .   \tag{16}
\]
For \((I-P)R\) in (9) the original (10) is sufficient since \(\ell^2\le\ell^4 b_\ell\). We still need
\[
                   \mathbb E\|D^*R\|^2\le C\ell^4\,\ell^4 b_\ell/t. \tag{17}
\]
The estimate on each individual \(R_e\) involves a product of a hatted link deviation and a scaled face. Applying the norm bound on \(D\) after Hölder on these separate coordinates could lose part of the gain in (12). Instead consider the potential \(v=Dw\) for an arbitrary face input \(w\).

For any direction \(i\) and any transverse direction \(j\ne i\) we have
\[
                    \sum|\partial_j v_i|^2\le\|dv\|^2\le\|w\|^2 .   \tag{18}
\]
Here the sum is over all available differences after putting zero values on the tangential boundary. To check (18), put \(N=\ell-1\). In one coordinate let \(T\) be the forward difference from vertex positions \(1,\ldots,N-1\), extended by zeros at \(0,N\), to edge positions \(0,\ldots,N-1\). Write \(T_j\) for the corresponding operator on coordinate \(j\) in a product. The \(i\)-link array has edge positions in direction \(i\) and interior vertex positions otherwise. Gradients from interior vertex functions belong to \(\ker d\), so the minimum-norm potential satisfies \(\sum_i T_i^*v_i=0\). Expand
\[
 \sum_{i<j}\|T_i v_j-T_j v_i\|^2+\left\|\sum_i T_i^*v_i\right\|^2
     =\sum_i\|T_i^*v_i\|^2+\sum_{i\ne j}\|T_jv_i\|^2 .
\]
The two mixed terms cancel since the operators on distinct coordinates commute with each other's adjoints. The first sum on the left is \(\|dv\|^2\), with zero on the remaining boundary faces. This proves (18).

At each relative link \(e\) let \(B_e^2\) sum the squares of \(|F_f|\) on its incident faces, and \(A_e^2\) sum the squares of \(|\widehat U_a-1|\) over those faces' links. With fixed multiplicities, (10)'s local comparison gives \(|R_e|\le C A_e B_e\), summing the three colors in each norm. Fix a transverse direction \(j(i)\ne i\) for each \(i\). On every line of \(i\)-links along \(j(i)\) the number of incident faces is \(O(\ell)\) with bounded multiplicities. Since \(|F_f|^2\le2t c_f\), (15) and a union bound on \(O(\ell^3)\) lines show that except on an event of probability at most \(C e^{-c\ell}\), every such line obeys
\[
                              \sum_{\rm line}B_e^2\le C\ell.
\]
This simultaneous event is independent of the choice of test \(w\) in the sense that its definition does not involve \(w\). On each line the endpoint value of \(v_i\) is zero. Summing differences along the line gives \(\max_{\rm line}|v_i|^2\le\ell\sum_{\rm line}|\partial_{j(i)}v_i|^2\). Consequently, on that event of high probability,
\[
 \sum_e B_e^2|v_e|^2\le C\ell^2\|w\|^2,\qquad
    |\langle R,Dw\rangle|^2\le C\ell^2\|w\|^2\sum_e A_e^2 .
\]
The second assertion uses Cauchy–Schwarz. Take the supremum over unit \(w\), and use (12) with the bounded occurrence counts to obtain (17) on the good event after integration. On the exceptional event combine \(\|D\|\le C\ell\) with \((\mathbb E\|R\|^4)^{1/2}\le C\ell^4\,\ell^2/t\), which follows by the same local product bound and (3) through order eight. Cauchy–Schwarz pays the extra factor \(Ce^{-c\ell/2}\le C'b_\ell\), completing (17).

Substitute (16) and (17) in (9). The old bound on \(\mathbb E\|h\|^2\) is still sufficient for the harmonic part. Keeping (8) gives
\[
      q\le C_p\left(\ell^{-4}+R_0^{-4}+(R_0/\ell)^{4p}
                       +\ell^4 t^{-13/12}+\ell^3/t\right).          \tag{19}
\]
Use \(R_0=\ell^{p/(p+1)}\), \(\beta=4p/(p+1)\in[2,4)\) and
\[
      \alpha=\frac{13}{12(4+\beta)},\qquad
                 \ell=\left\lfloor\min(m/16,t^\alpha)\right\rfloor .
\]
Here \(\alpha\le13/72<1/5\) and \(\alpha(3+\beta)\le91/96<1\). Both error terms in (19) are bounded by \(\ell^{-\beta}\), and \(\alpha\beta=13p/[12(2p+1)]\). This proves (1).

### 5. Directional tails from slicing and translation

This part needs neither the box comparison nor the high-\(t\) limit. Write \(P_{\rm all}\) for the full field density against product probability Haar. In left coordinates on \(X\) let
\[
               L=\nabla_X\log P_{\rm all}=G^++G^- .
\]
Translate each spatial link of \(X\) by \(\exp(su_e)\) on the left, keeping all other links fixed. For each face the second derivative of its real trace in unit quaternion notation is bounded in absolute value by \((\sum_{e\in f\cap X}|u_e|)^2\). This follows by twice differentiating the unit factors, also for inverse links. Every spatial link lies in four spatial faces each containing four varied links, and two mixed faces each containing only one link of \(X\). Thus the second derivative of the log density is bounded below by \(-18t|u|^2\) along the entire path. Taylor's inequality, followed by Haar invariance of the translation, gives
\[
               \mathbb E e^{\lambda u\cdot L/\sqrt t}
                            \le e^{9\lambda^2|u|^2}.               \tag{20}
\]
Indeed the density at the translated field with \(s=\lambda/\sqrt t\) is at least its original value times \(\exp(\lambda u\cdot L/\sqrt t-9\lambda^2|u|^2)\), and the translated density integrates to one.

Time reflection fixing \(X,Z\) gives \(\mathbb E[G^-\mid X,Z]=g\) as in YM-R269 (2). Hence \(2g=\mathbb E[L\mid X,Z]\), \(2b=\mathbb E[L\mid X]\). Apply Cauchy–Schwarz to the exponential of the difference of these two conditional averages divided by \(2\sqrt t\). Jensen bounds each resulting expectation by (20), with opposite signs for the two factors. This proves the first part of (2). More generally, take a deterministic active subset of the links of \(X\), with \(u\) supported there and measurable in the remaining links \(X_{\rm rest}\). Both the translation and the argument just given work conditionally on \(X_{\rm rest}\), with the same realized \(|u|^2\), because the remaining links are observed in both conditional expectations. This does not allow arbitrary dependence of \(u\) on the active links.

For the second part of (2), collect the three outgoing spatial link vectors at site \(x\) into \(H_{0,x}\). Use the smooth covariant versions obtained by differentiating the positive marginal densities. Independent site gauges at the sites of \(X\) rotate the three color vectors at that site by one common rotation in \(SO(3)\). This follows by differentiating the gauge-invariant marginal densities in left coordinates, and Haar at the sites gives independent rotations. Their joint law therefore has zero cross covariance between different sites. At a site its second moment matrix has blocks scalar times the identity by rotation invariance, so it equals \(C_x\otimes I_3\) with \(C_x\succeq0\) and \(3\,{\rm Tr}\,C_x=\mathbb E|H_{0,x}|^2=q\) by translation invariance. Its operator norm is at most \(q/3\). Correlations between distinct orientations at the same site are allowed.

In particular for \(u\ne0,\ a>0\),
\[
  \Pr\{|u\cdot H_0|>a|u|\}
           \le \min\!\left(\frac{q}{3a^2},\,2e^{-a^2/36}\right).    \tag{21}
\]
The second bound holds conditionally for the weights just described. The first uses deterministic \(u\) and the ordinary law.

There is a different conditional form with a random scale. Let \(\mathcal I\) be the invariant sigma algebra for the independent site gauges on \(X\) acting on the slice pair. Given this sigma algebra, average over the compact group by independent Haar rotations, since this group average preserves all invariant tests and is itself invariant. With \(u_x\) collected as for \(H_{0,x}\), put
\[
       T_u=\sum_x |u_x|^2 |H_{0,x}|^2,\qquad
                         \mathbb E T_u=q|u|^2
\]
for deterministic \(u\). The summands of \(u\cdot H_0\) in this gauge average are independent, centered and bounded by \(|u_x||H_{0,x}|\). The exponential chord bound on a symmetric interval and \(\cosh v\le e^{v^2/2}\) give
\[
 \mathbb E[e^{\lambda u\cdot H_0}\mid\mathcal I]\le e^{\lambda^2 T_u/2},
 \qquad \Pr\{|u\cdot H_0|>\sqrt{2s T_u}\mid\mathcal I\}\le2e^{-s}
                       \quad(s>0).                                 \tag{22}
\]
If \(T_u=0\) the left tail is zero. This describes gauge-randomized directions, and by itself gives no concentration of a gauge-invariant norm around its mean.

### 6. Bulk and low-rank tails

Let \(A\ne0\) be any deterministic real matrix acting on these left coordinates. Define
\[
     Y=\frac{|A H_0|^2}{\|A\|_{\rm HS}^2},\qquad
     d_A=\frac{\|A\|_{\rm HS}^2}{\|A\|_{\rm op}^2}\ge1 .
\]
Applying (2) to the rows gives \(\mathbb E Y\le q/3\). Also for \(0<s<1/(36\|A\|_{\rm op}^2)\) the standard Gaussian integral with an independent standard vector \(N\) gives
\[
 \mathbb E e^{s|A H_0|^2}
      =\mathbb E e^{\sqrt{2s}\,N\cdot A H_0}
      \le\mathbb E e^{18s|A^*N|^2}
      =\det(I-36sAA^*)^{-1/2}.
\]
Taking \(s=1/(72\|A\|_{\rm op}^2)\), use \(-\tfrac12\log(1-v)\le v\) for \(0\le v\le1/2\). Consequently
\[
             \Pr(Y>y)\le\min\!\left(\frac{q}{3y},
                       e^{-d_A(y/72-1/2)}\right),\quad y>0 .         \tag{23}
\]
With \(0<\tau\le1,\ q/3\le\tau,\ L_0=\log(1/\tau)\), every integer \(j\ge1\) satisfies
\[
 \mathbb E Y^j\le \tau[288(1+L_0/d_A)]^{j-1}
                       +\tau j!(288/d_A)^j .                        \tag{24}
\]
In the tail integral for the moment split at \(B=288(1+L_0/d_A)\). Below it use \(\mathbb E\min(Y,B)^j\le B^{j-1}\mathbb E Y\). Above it the last expression in (23) is at most \(\tau e^{-d_A y/288}\). Extending that integral to zero gives the second term.

For a unit row this gives the fixed \(2j\)-th moment \(O_j(\tau(1+\log(1/\tau))^{j-1})\). For the full norm take \(A=I\), so \(d_A=9V\). Use the right side of (1) as \(\tau\) with a sufficiently large constant, at all sufficiently large inputs. Then \(L_0\le C_p+4\log m\) and
\[
 \mathbb E\left(\frac{|g-b|^2}{tV}\right)^j
               \le C_{j,p}\left(t^{-13p/[12(2p+1)]}
                                     +m^{-4p/(p+1)}\right).        \tag{25}
\]
The dimension factor in (23) controls the far tail of a bulk norm, without a hypothesis of independent links. The moments in (25) have a single small factor. No bound with its \(j\)-th power follows from this reasoning.

## Not done / not checked

GAP: At \(t\sim a_0\log M\), \(m=LM\) even, these power bounds in \(t\) still leave an inverse-logarithmic upper estimate. With trial gap of order \(t/M\), YM-R266 would need a sufficiently small total normalized cost of order \(1/(MV)\), including the separate predictor error. The exact projection in the definition of \(\Gamma\) already subtracts the interior noise. The directional estimate alone does not control a direction selected from the unknown pair or give a force estimate on physical scales. No seed, continuum construction, uniqueness or mass gap follows.

## Resume here

Examine the harmonic contribution to the transported-link estimate (13). Its current size uses the action error at the original coupling. A better local control of coherent flux, or a way to remove it before estimating (9), could change the power of the remainder. Retain simultaneous support and moment statements when passing from one link to a potential chosen after observing the field.
