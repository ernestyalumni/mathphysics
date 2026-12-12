# YM-R166 | Two fixed local models with identical cold tests and opposite physical-width costs

## Result

Assume the paper estimates of YM-R161b and YM-R162 for the ordinary fundamental \(SU(2)\) Wilson measure, including the interior score estimates (13)–(15) of YM-R161b and the auxiliary cube upper bound in section 6 below. The latter needs a small extension of the displayed range of YM-R162. Fix \(a>0\) before choosing the action. There are two explicit, bounded, coupling-independent local actions in four dimensions. Both contain the Wilson links, additional site labels and independent face variables. They have coordinate symmetry, entrywise positive and positive semidefinite one-step kernels in every direction, simple largest eigenvalue at every finite coupling and rank one at zero. Both have the following properties.

* On the very cold tori they reproduce the **same** Wilson expansion in YM-R162 (1), including \(\gamma_N\), after removing an identical constant per site from the two partitions. This constant cancels in the cover cost and has zero derivative. The full cost and signed slope in (2) agree to the stated accuracy.
* Both satisfy the two joint heat estimates of YM-R161b, including the projected estimate. Both have vanishing spatial cost density at physical tuning.

Yet for \(t/\log M\to a\) and every fixed positive width multiplier \(L\) with integer \(b=LM\), the actual costs satisfy
\[
     K_b^{(1)}(t)\longrightarrow 0,\qquad
     K_b^{(2)}(t)\longrightarrow \log2 .                             \tag{1}
\]
There is a corresponding difference in the first two finite-volume spectral levels in section 6. Hence the specified tests alone cannot decide the six-percent question. This example changes the field content. Its conclusion concerns what can be deduced using just those tests.

## Labels

**conjectured**. Paper construction conditional on the two Wilson estimates and specified steps of their derivations. One parallel Codex calculation provided the mixed-cell estimate and two-sign construction. We compare one and two signs with the same normalization and also recover the spectral alternatives. No measurement or kernel replay.

## Evidence

### 1. A fixed action with a choice of one or two signs

Take periods \(N_i\ge2\), \(W=\prod_i N_i\) sites. Retain independent probability Haar links, \(I_N(t)\) the original Wilson integral, and \(j(t)\) the one-group integral of YM-R162. A price is an action contribution before multiplication by \(t\). Give each site an independent label in \(\{0,1,\ldots,q\}\), \(q=1,2\), with probability \(p_0\in(0,1)\) at zero common to both models and \(p_s=(1-p_0)/q\) for each other value. Call each positive label a sign. Put an independent, identically distributed price \(x_p\ge0\) on each elementary face. Charge that face
\[
 c_p^*=
 \begin{cases}
  1-\operatorname{Re}U_p &\text{if all four labels are zero},\\
  x_p &\text{if all are equal and positive},\\
  J &\text{otherwise}.
 \end{cases}
\]
The real part is the scalar part of the unit quaternion. Write \(S^*=\sum_p c_p^*\), \(I_N^*=\mathbb E e^{-tS^*}\), with the expectation taken in the product reference measure. Each face is counted once. We choose \(J>\max(2,\sup x_p,4/a)\), common to both constructions. Define
\[
 \Lambda(k)=4\sum_i\sin^2(k_i/2),\qquad
 d_\infty=\int_{[-\pi,\pi]^4}\log\Lambda(k)\,\frac{dk}{(2\pi)^4},
 \qquad c_j=\lim_{t\to\infty}t^{3/2}j(t).
\]
The integral is finite at zero and \(c_j>0\) by the one-link formula of YM-R162 section 7.

Take \(p=48,\ \eta=4/p=1/12\). We specify where \(p\) enters the proof. With fixed \(B>0\), use a density on \((0,\delta)\) of the form
\[
    C_q x^{-1/4}(1+B x^\eta),\qquad
    C_q=\frac{(p_0 c_j^3 e^{-3d_\infty}/p_s)^{1/6}}{\Gamma(3/4)} .
\]
Choose a common \(0<\delta<1\) so that each partial mass is less than one and complete each probability by its missing mass at one. Nothing depends on the volume or on the instantaneous coupling. Let \(d(t)=\mathbb E e^{-tx}\), which depends on \(q\). Gamma integration with an exponentially small tail gives
\[
 \frac{p_s d(t)^6}{p_0 j(t)^3}
 = e^{-3d_\infty}\left(1+A t^{-\eta}+O(t^{-2\eta})\right),
 \qquad A=\frac{6B\Gamma(3/4+\eta)}{\Gamma(3/4)}>0 .                \tag{2}
\]
The \(O(1/t)\) one-link error is covered. Using the same integrals with \(x,x^2\) inserted shows \(t\mathbb E_t x=3/4+O(t^{-\eta})\) and \(t^2\operatorname{Var}_t x=3/4+O(t^{-\eta})\) in the tilted scalar law.

### 2. Transfer positivity and a cell bound in all four directions

Integrate the independent face prices first. Choose any time axis. Temporarily set the time links to one in a single step. For a spatial edge with bottom and top link variables \(U,V\), let \(F_i(X)\) say that both bottom endpoint labels equal \(i\), and use \(F_i(Y)\) at the top. For \(u=e^{-Jt}\) the crossing face kernel equals
\[
 u+F_0(X)F_0(Y)\big(e^{-t}e^{t\langle U,V\rangle}-u\big)
       +\sum_{i=1}^q F_i(X)F_i(Y)(d(t)-u).                           \tag{3}
\]
Here the inner product is in four real coordinates. The constant term \(e^{-t}-u\) in the parentheses is nonnegative. Every positive-degree term of the exponential series is a nonnegative multiple of a tensor power kernel. Also \(d(t)\ge u\). Hence (3) is positive semidefinite. Products over spatial edges preserve positivity by tensor products of features. Simultaneous site gauges on the two slices preserve the kernel. If \(T_0\) is this unprojected kernel and \(G\) averages over site gauges with probability Haar, each time link at a spatial site transports exactly the incident edges of the top configuration. Labels are invariant. Thus integrating time links gives \(T_0G\). Simultaneous invariance implies \(G T_0=T_0G\), so this equals \(G T_0 G\) and is positive semidefinite. The kernel remains strictly positive as an average of strictly positive entries. Finally conjugate by the square root of the internal slice weights on both sides and use the product slice law including the label probabilities.

This is an entrywise strictly positive continuous kernel on a compact space for every finite \(t\). Positive semidefiniteness gives trace class by the feature argument of YM-R165 section 4. Strict positivity makes the top eigenvector unique up to a scalar, by comparison with its absolute value and orthogonality. At \(t=0\) the kernel is one. Trace powers are the periodic integrals.

We also need an inequality on the **ordinary** Wilson measure. Select any subset of the elementary four-cells, indexed by their initial sites, say \(D\) of the \(W\) cells. For each selected cell charge one quarter of the Wilson price on each of its 24 two-faces. If \(I(D)\) is the resulting Haar integral, then
\[
                  I(D)\le I_N(t)^{|D|/W}.                           \tag{4}
\]
For the proof group the cells into slabs perpendicular to the first coordinate. Each slab defines a symmetric positive semidefinite operator \(A_j\) on one spatial slice. A selected cell contributes matching internal face weights at each end. The crossing face weights have arbitrary nonnegative Wilson couplings. The same power-series and projection proof applies, with the internal factors included symmetrically. Across the product of slabs, every selected incidence is counted once. The operators are Hilbert–Schmidt. For period \(n\ge2\), the trace Hölder inequality gives
\[
        I(D)=\operatorname{Tr}(A_1\cdots A_n)
          \le\prod_j(\operatorname{Tr} A_j^n)^{1/n}.
\]
Each factor inside the root repeats just that slab all the way around its direction. Apply the same inequality to each repeated pattern on the other three axes. Repeating one coordinate preserves all earlier repetitions. The final geometric mean is indexed uniformly by the \(W\) initial sites. A selected starting cell gives the entire torus since each face is incident on four cells, and an unselected cell gives one. This proves (4) also for odd periods. In particular for period two the integral is \(\int A_1(X,Y)A_2(Y,X)\,dX\,dY\) with the time links of the two slabs integrated independently. The two positive edges on the length-two circle are distinct variables. Cauchy–Schwarz gives \((\operatorname{Tr} A_1^2\operatorname{Tr} A_2^2)^{1/2}\), and the four cell incidences of each face are still distinct.

### 3. A uniform comparison with the homogeneous sectors

For a fixed labeling let \(P\) count faces with mixed labels. Write \(N_i^*\) for the number of four-cells whose sixteen site labels are all \(i\). A mixed cell contains a mixed face, since its graph of edges is connected. Every face occurs in four cells. Thus
\[
       W-\sum_i N_i^*\le 4P,\qquad
       R=\max\{p_0 I_N^{1/W},\ p_s d^6\}.
\]
For each homogeneous cell retain the probability of the label at its initial site. Keep the full mixed factor \(e^{-JtP}\). For homogeneous zero-cells keep the quarter-face contributions of (4). For homogeneous sign cells retain \(d^{1/4}\) for each contained face, or \(d^6\) per cell. Dropping the remaining factors increases the bound since all are at most one. Each labeling therefore weighs at most
\[
  e^{-JtP}(p_0 I_N^{1/W})^{N_0^*}(p_s d^6)^{\sum_{i>0} N_i^*}
             \le R^W z^P,\qquad z=C t^{18}e^{-Jt},                  \tag{5}
\]
for all sufficiently large \(t\). Indeed \(R\ge c t^{-9/2}\) and at most \(4P\) cells were lost.

The number of disagreeing edges on any chosen spanning tree is at most \(P\). Each disagreeing edge has six incident mixed faces, and each mixed face has only four edges. Fix the root label. On each tree edge either retain the parent label or choose among \(q\) other labels. As \(z<1\), summing (5) gives
\[
 0\le I_N^*-p_0^W I_N-q(p_s d^6)^W
       \le(q+1)R^W[(1+qz)^{W-1}-1].                                \tag{6}
\]
The lower bound retains exactly the constant labelings. Two consequences, uniform even when \(W z\) is large, are
\[
 0\le W^{-1}\log I_N^*-\log R\le \frac{\log(q+1)}W+qz,\qquad
 \frac{\mathbb E_t P}{W}\le \frac2{Jt}
          \left(\frac{\log(q+1)}W+C t^{18} e^{-Jt/2}\right).          \tag{7}
\]
For the second use Jensen on \(e^{JtP/2}\). Its tilted expectation is the ratio of the partition with \(J\) replaced by \(J/2\) to the original. Inequality (5) for that ratio requires no kernel positivity for the modified mixed price.

### 4. Bulk heat and the cut projection

Use the strip and two cuts of YM-R161b. Augment the cut data by **all** the site labels and, if desired, face marks within the cut slices. Let \(\mathcal C\) denote these data. Removing any part of the conditioning can only help the lower bound on the expectation of the conditional variance. For \(T\) large, set \(m=\min(b,\lfloor T^{1/12}\rfloor)\), \(F=W^{-1}\log I_N^*\). On the extended interval \(T/2\le t\le4T\),
\[
       \operatorname{osc}\{F(t)+(9/2)\log t\}=O(1/m).                \tag{8}
\]
For the ordinary branch this follows from YM-R161b (9) and (12) or by integrating its mean bound on a bounded number of adjacent intervals. For the sign branch it follows from (2) and \(\eta\ge1/12\). A pointwise maximum preserves a common oscillation bound. Use (7) to finish.

We give details for the lower bound
\[
   \frac{t^2}W\mathbb E_t\operatorname{Var}_t(S^*\mid\mathcal C)
           \ge \frac92-O(1/m).                                     \tag{9}
\]
Use YM-R161b section 5, with ordinary trees in disjoint boxes of side comparable to \(\ell=\min(\lfloor b/4\rfloor,\lfloor T^{1/12}\rfloor)\) and the two time cuts on their starting boundaries. Take \(b,T\) sufficiently large. Freeze crossing links, transports and all chords touching the boundary. A box is good when all its labels agree. A bad box contains an internal mixed face, so the expected fraction of sites in bad boxes is at most
\[
 C\ell^4\mathbb E_t P/W=O(T^{-2/3})=O(1/m)
\]
by (7). In a good sign box the internal prices off the boundary provide \(6|B|-O(\ell^3)\) independent tilted variables with scaled variance \(3/4+O(T^{-\eta})\). Retain these centered contributions. They involve no cut variable.

In a good zero-box use the interior score of YM-R161b (13)–(15) multiplied by its good-zero indicator \(I_B\). Inside that indicator, every face involving an unfrozen chord is an ordinary Wilson face internal to the box. The Haar integrations by parts act only on these chords. The indicator is frozen in all the differentiations. To check the only estimate involving the surrounding law, the actual face price in each orientation satisfies \(\mathbb E_t c_p^*\le C\log T/T\) by translation invariance, nonnegativity, \(t\mathbb E_t S^*\le-\log I_N^*\), and \(I_N^*\ge(p_s d^6)^W\). On \(I_B=1\), sorting an internal chord uses \(O(\ell)\) elementary squares each of this Wilson type. Write \(H\) for the interior derivative matrix and \(Q\) for its value at identity chords. By the same Cauchy bound and bounded face incidence,
\[
       \mathbb E_t[I_B\|H-Q\|_{\rm HS}^2]\le C\ell^6\log T/T .
\]
In particular no estimate on a rare conditional law divided by \(\Pr(I_B=1)\) is needed.

For clarity, with \(P_B=Q^{-1}\), \(D\) the gradient in the unfrozen directions and
\(R_B=tD^{\mathsf T}P_BD-\operatorname{tr}(P_BH)\), use \(I_B R_B/2\) in the square in YM-R161b section 5. The variance lower bound contributed by a box is at least
\[
        \tfrac12 d_I\mathbb E_t I_B
                 - C\ell^4\{\ell^{10}\log T/T+\ell^8/T\},
        \qquad d_I=9|B|+O(\ell^3).
\]
Indeed the trace cancellation in that section leaves a squared error bounded by \(\|P_B\|^2\) times the last Hilbert–Schmidt error, with \(\|P_B\|\le C\ell^4\). The fourth derivative bound in (15) is unchanged. The comparison scores are orthogonal to the frozen data and to each other. For a good sign box the score in the same square is the sum of its retained centered prices times \(t\), multiplied by the sign-box indicator. It has equal second moment and pairing with \(tS^*\) conditionally on the labels. Independence of the retained scalar variables and the chord scores given the labels gives all cross terms zero. Explicitly write \(Y_B\) for the retained centered scalar sum multiplied by \(t\) and the good sign indicator. The square used is
\[
   \mathbb E_t\left[
    t(S^*-\mathbb E_t[S^*\mid\mathcal C])
              -\tfrac12\sum_B I_B R_B-\sum_B Y_B\right]^2\ge0 .
\]
The scalar scores have coefficient one because their pairing equals their second moment. Expansion yields (9) since \(\ell^{10}\log T/T=O(1/\ell)\).

The price is fixed, so \(F''=\operatorname{Var}_t(S^*)/W\). By (9) the function in (8) has second derivative bounded below by \(-C/(mT^2)\). Add a quadratic to make it convex, take both secants of length \(T/4\), and subtract the quadratic. This gives
\[
            A_t=-tF'(t)=9/2+O(1/m),\qquad T\le t\le2T .
\]
By integration by parts,
\[
    \int_T^{2T}t^2F''(t)\,dt=[-t A_t]_T^{2T}+2\int_T^{2T} A_t\,dt
                         =\tfrac92T+O(T/m).
\]
The integrand is bounded below by \(9/2-C/m\) by (9), so its absolute error integrates to \(O(T/m)\). Subtract (9) from the full variance and use the law of total variance to obtain
\[
   \frac1T\int_T^{2T}
   \left(\left|\frac{t^2}W\operatorname{Var}_t S^*-\frac92\right|
     +\frac{t^2}W\operatorname{Var}_t(\mathbb E_t[S^*\mid\mathcal C])\right)dt
       \le C/m .                                                    \tag{10}
\]
This proves both claimed heat estimates. The argument uses the interior score estimates of YM-R161b and more than just the values of its two leading coefficients.

### 5. Agreement in the cold window

Here is an elementary estimate of the reduced determinant \(D_N\) of YM-R162, for \(b\le N_i\le 2b\),
\[
                \log D_N=W d_\infty+2\log b+O(1).                  \tag{11}
\]
Add \(b^{-2}\psi(bk)\) to \(\Lambda(k)\) before taking the log, with a nonnegative smooth bump supported on the unit ball and equal to one near zero. All nonzero grid samples are unchanged since the least nonzero frequency is at least \(\pi/b\). The sample at zero is now \(-2\log b\). Scaling the integral on that ball and using integrability of \(\log|k|\) changes the mean by \(O(b^{-4})\). Any fifth coordinate derivative of the regularized logarithm has \(L^1\) norm \(O(b)\), by scaling inside that ball and integrating \(C|k|^{-5}\) outside. In its Fourier series the grid mean differs from the integral by the sum of the coefficients at nonzero multiples \((N_i v_i)_i\). Integrating by parts in a largest coordinate bounds this by \(C b^{-4}\sum_{v\in\mathbb Z^4\setminus0}|v|^{-5}\). Multiplication by \(W\) proves (11).

For \(t\ge b^p\), \(Wt^{-\eta}=O(1)\). Compare with the normalized Wilson prefactor
\[
      P_N=\frac{W^{3/2} t^{3/2}}{2^{9/2}\sqrt{\pi}\,D_N^3}.
\]
By (11), \(P_N\asymp t^{3/2} e^{-3W d_\infty}\). By (2), the **sum** of sign terms in (6), divided by \(p_0^W j(t)^{3W} P_N\), is \(O(t^{-3/2})\). The mixed terms are exponentially small on this scale by (6), since the largest branch on that scale is \(O(\log t)\). The largest possible scaled insertion of the action is \(6JtW\). In particular the error in the inserted integral from all new terms after the same normalization is \(O(t^{-1/2+4/p})\), which is \(O(t^{-1/128})\) for \(p=48\) and also for \(p=15\). Replacing the denominator in the mean costs at most the same order. Therefore
\[
 \frac{I_N^*}{p_0^W j(t)^{3W}P_N}=\log t+\gamma_N+O(t^{-1/128}),
 \qquad
 t\mathbb E_t S^*=\frac{9(W-1)}2+3-\frac1{\log t+\gamma_N}
                                             +O(t^{-1/128}).        \tag{12}
\]
The \(\gamma_N\) are unchanged. The factors \(p_0^W\) matter for an absolute **raw** integral with probability reference. The constant \(p_0\) is independent of \(t\). In contrast \(j(t)\) depends on the coupling. Both powers cancel exactly between the strip squared and the double since their site counts match. Thus this pair also has the critical constant and signed slope, with the same aspect product as in YM-R162.

### 6. Which levels survive at physical width

**Auxiliary cube premise.** For the ordinary Wilson integral we require
\[
        I_{(h,h,h,h)}(t)/j(t)^{3h^4}\le C P_{(h,h,h,h)}\log t
\]
at the single side \(h=\lfloor t^{1/p}\log t\rfloor\). For \(p=48\) the table after YM-R162 (14) still applies. Substituting this width in every entry adds only powers of \(\log t\) to bounds tending to zero by strict powers. In the limiting entry \(1/4-11/48=1/48>1/128\). In particular this gives the displayed upper bound conditional on the estimates in that proof. Its stated conclusion at \(t\ge b^{48}\) by itself does not cover this slightly larger cube. At \(h=\lfloor t^{1/48}\rfloor\) alone the correction of order \((\log t)/h^4\) could exceed the comparison in (2).

Write \(n=LM\). Use spatial sides \(2n\) and times \(jn\) for \(j=1,2,3\), and \(t/\log M\to a>0\). By monotonicity of \((\sum_i \lambda_i^k)^{1/k}\) for a nonnegative spectrum, the pressure \(W^{-1}\log I_N\) cannot increase on lengthening any one side. Use each Wilson transfer successively from \(h\) to the larger desired lengths at fixed \(t\). The test cube, (11) and the cold expansion yield
\[
     \frac{\log I_N}{W}-3\log j(t)
       \le -3d_\infty+O(\log t/h^4)
       =-3d_\infty+o(t^{-\eta}).                                   \tag{13}
\]
This estimate uses the ordinary Wilson measure. By (2) the log pressure for a single sign is higher than that for the zero branch by at least \(c t^{-\eta}\) for large \(M\). The zero branch thus contributes at most \(e^{-cWt^{-\eta}}\) times a sign branch. The mixed bound (6) divided by a sign branch is \(O(W t^{18} e^{-Jt})\). Since \(Ja>4\), for each fixed \(0<\xi<Ja-4\) this is \(O(M^{-\xi})\). We obtain
\[
                  I_N^*=(p_s d^6)^W\{q+O(M^{-\xi})\}.              \tag{14}
\]
This proves (1) by the matching site counts. In particular (1) itself implies vanishing cost density along these sequences. More generally apply the proof of YM-R165 (1) starting at \(k=\lfloor t^{1/p}\rfloor\). In a single spatial move let \(f(u),g(u)\) be the log partitions with varying first side and second side \(k,2k\), respectively, and the same remaining sides. Positive trace moments give \(kf(2n)\le n f(2k)\) and \(k[g(2n)-g(2k)]\ge2(n-k)[g(2k)-g(k)]\) by trace norm monotonicity and log convexity. Symmetry gives \(f(2k)=g(k)\). Combining yields the multiplier \(2n/k-1\) for \(2f(2n)-g(2n)\) relative to \(2f(2k)-g(2k)\). Repeat on all three spatial sides, then use nonincrease of the cost in the time length by log convexity. All sides are at least \(k\ge2\). Equation (12) now gives \(K_n^*/(2n)^3\le C\log(t)/k^3\) for \(n\ge k\).

Let the transfer at these spatial sides have ordered positive levels \(\lambda_i\) and put
\[
             y_i=\left(\frac{\lambda_i}{(p_s d^6)^{(2n)^3}}\right)^n .
\]
Then (14) gives \(\sum_i y_i^j=q+O(M^{-\xi})\) for each \(j=1,2,3\). Thus \(\sum_i y_i(y_i-1)^2=O(M^{-\xi})\). The sum of levels with \(y_i<1/2\) in the first moment is \(O(M^{-\xi})\). The rest are individually \(1+O(M^{-\xi/2})\) and bounded in number by the first moment. There are therefore exactly \(q\) of them for large \(M\).

In the two-sign model \(M\log(\lambda_0/\lambda_1)=O(M^{-\xi/2})\to0\), indexing the top by zero. In the one-sign model the same quantity is bounded below by \((\xi\log M-O(1))/L\), with the usual infinity convention if only the top level is positive. This follows from the \(n\)-th power in \(y_i\) and \(n=LM\). These are finite-volume transfer energies multiplied by the mesh denominator. No continuum reconstruction is used.

### 7. Scope of the exponent

The same construction with \(\eta=4/15\) in the **price law** works conditionally on replacing the ordinary Wilson input by the proposed stronger YM-R167 estimate up to \(t^{1/15}\) and its logarithmically enlarged test cube. Sections 1–4 use \(\eta\ge1/12\) and \(2\eta<1\). Sections 5 and 6 use respectively \(Wt^{-\eta}=O(1)\) at the cold end and \(h^4 t^{-\eta}\gg\log t\) on the auxiliary cube. This variant changes the action once at the outset. The \(p=48\) result does not depend on that improvement.

## Not done / not checked

GAP: the construction has extra fields with an explicit sign sector. It permits an ordered phase. There is no assertion of a unique thermodynamic phase at every coupling, of absence of a transition, or of a continuum limit for either model. The same common per-site factor was removed for the **cold** normalization of both integrals. The Wilson inputs used in the comparison are paper estimates. This is a test of their sufficiency along with the generic properties stated at the start. It gives no counterexample to the Yang–Mills mass-gap problem or to a Wilson-specific comparison.

## Resume here

Identify an input that excludes nearly coincident leading levels at the native scale using the actual Wilson law. Tests of the shape of the cold expansion, projected heat or strict finite-volume positivity separately would also accept the two-sign example. The important discrepancy in (13) is of smaller order than the leading thermodynamic coefficient and has a decisive sign after multiplication by the full volume.
