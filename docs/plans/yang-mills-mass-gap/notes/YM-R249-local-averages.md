# YM-R249 | Local averages retain quadratic energy on almost all length scales

## Result

On either of the YM-R240 and YM-R245 exteriors the random quadratic energy controls the squared box averages of the **lengths** of the gradients of the optimizing ensemble, with an error vanishing even after multiplication by the entropy time. For any available \(p\ge7\) the boxes can have side \(m^{1/8}\) rounded up at even period \(m\). In particular one can retain quadratic energy for \(n^{7/8}\) low frequency directions up to constant factors, where \(n\) counts the retained links. More generally \(p=35/4\) in the inverse moment bound allows box side \(m^{4/39}\) rounded up and rank of order \(n^{35/39}\). Any choice of link frames can depend on the field.

The proof estimates the fraction of links with an exceptional coefficient **inside** each box. It does not require simultaneous small coefficients or a net over the space of directions. It permits a test on the soft part of the entropy together with the mixed energy of YM-R248 on the rest. The entropy test is open. A smooth ensemble on a product of circles shows a limitation of using the moment and slope bounds alone.

## Labels

**conjectured**. Paper estimates using the joint coefficient moments of YM-R241, the exterior derivative bound of YM-R246 and the entropy reduction of YM-R238. Frequencies below refer to a coordinate system for covectors. No Wilson field is assumed to have independent Fourier modes.

## Evidence

### 1. Moment input and a local bound

Use orthonormal coordinates at each exterior link. Take \(n\) links, with a law \(\rho\) and a positive quadratic coefficient \(W\) on covectors. The input from YM-R241 (6)–(7) is
\[
 W^{-1}\preceq\operatorname{diag}(B_e^{-1}),\qquad
 B_e^{-1}\le A_0+\sum_b n_{be}R_b,\qquad
 \sum_b n_{be}=6,\qquad \sum_e n_{be}\le108,                       \tag{1}
\]
where the \(n_{be}\) are deterministic nonnegative integers. The \(B_e\) are positive and \(R_b\) nonnegative. Here \(A_0=1+864\cdot436^2\) and for finite sets of **distinct** original blocks
\[
              \int\prod_{b\in H}R_b^p\,d\rho\le a^{p|H|},
       \qquad 1<p<14013/1600,\qquad a\le C_p e^{-c_p t}.
\]
The constants can depend on the fixed bound on \((\log t)/m\) of YM-R241, at \(t\ge100\). The same input applies in the retained coordinates of YM-R245. In fact the inverse of the quotient form is bounded above by the retained diagonal, and the coefficients are invariant so they keep their joint law. The incidence counts of a retained link are unchanged.

For a finite family of differentiable real functions \(F_i\) put
\[
 G_e=\Big(\sum_i|d_eF_i|^2\Big)^{1/2}\le S,\qquad
 \mathcal E_W=\int\sum_i\langle dF_i,WdF_i\rangle\,d\rho .
\]
Take any deterministic partition \(\mathcal Q\) of the link indices into sets of size at least \(s_0\). Define
\[
 \mathcal N_{\mathcal Q}=\int\sum_{Q\in\mathcal Q}
             \frac1{|Q|}\left(\sum_{e\in Q} G_e\right)^2\,d\rho .
\]
If \(6(\exp(1)-1)a\le1/2\), then for \(T>0\), \(u=(a/T)^p\),
\[
 \boxed{\displaystyle
 \mathcal N_{\mathcal Q}\le 2(A_0+1)\mathcal E_W+nS^2 h,\qquad
 h=e^{-s_0/(216T)}+2\cdot108^2(6u/s_0+36u^2).}                    \tag{2}
\]

To see this, fix \(Q\), write \(s=|Q|\), \(L_b=\sum_{e\in Q}n_{be}\), \(Z_b=\min(R_b,T)\). Thus \(L_b\le108\), \(\sum L_b=6s\). By the chord bound for the exponential on \([0,1]\),
\[
 \int\exp\Big(\frac{\sum_b L_b Z_b}{108T}\Big)d\rho
 \le\int\prod_b\left(1+\frac{(\exp(1)-1)L_b R_b}{108 T}\right)d\rho
 \le\exp\Big(\frac{6s(\exp(1)-1)a}{108T}\Big).
\]
Expand the multilinear product using \(\int\prod_{b\in H}R_b\le a^{|H|}\) by Hölder. With probability at most \(e^{-s/(216T)}\) the truncated sum exceeds \(s\). On that event charge at most \(s S^2\) for this box.

Otherwise mark links of \(Q\) incident to any block with \(R_b>T\). On unmarked links the sum of inverse coefficients is at most \((A_0+1)s\). By Cauchy–Schwarz their sum of \(G_e\), squared and divided by \(s\), is at most \((A_0+1)\sum_{e\in Q}B_e G_e^2\). The marked part costs at most \(S^2N_Q^2/s\) before adding the two parts, where \(N_Q\) is the number marked, defined on all fields. Now
\[
 N_Q\le108\sum_{b:L_b>0}\mathbf 1_{\{R_b>T\}},\qquad
 \mathbb E N_Q^2\le108^2(6s u+36 s^2u^2).
\]
There are at most \(6s\) summands and the joint probability of any two distinct exceedances is at most \(u^2\) by the product moment. Apply \((x+y)^2\le2x^2+2y^2\), sum the integrated estimates, and use \(W\succeq\operatorname{diag}(B_e)\). This proves (2), with no conditioning on rare field values.

### 2. Covectors and spatial frequencies

For almost every field value suppose the range of an orthogonal projection \(P\) satisfies
\[
            \sum_Q |Q|\max_{e\in Q}|v_e|^2
                        \le C_P \|v\|^2,\qquad v\in{\rm ran}\,P .     \tag{3}
\]
Then \(\int\sum_i|PdF_i|^2\,d\rho\le C_P\mathcal N_{\mathcal Q}\). Indeed pair with any unit vector \(v\) in the range, apply the maximum bound box by box then Cauchy–Schwarz over the boxes. For each \(i\) this gives
\[
 |PdF_i|^2\le C_P\sum_Q |Q|^{-1}
                          \left(\sum_{e\in Q}|d_eF_i|\right)^2 .
\]
Sum over \(i\) using the Euclidean triangle inequality in the label coordinates for each box. This works even for different measurable projections at different labels, provided they all satisfy (3) in the same partition with the same constant. Orthogonal changes of coordinates within each link preserve (3). For projections onto vectors constant in each box in any such frames \(C_P=1\).

On periods \((m,2m,2m,2m)\) with \(m\) even use the packing of YM-R240 and optionally the forest of YM-R245. The link types repeat in cells of sides \((2,2,2,4)\), by the parity matching, the center rule \(x_1\equiv\lfloor x_4/2\rfloor\bmod 2\), and the repeated tree construction. Use the starting site of a positive link for its cell. With \(V=8m^4\) there are \(23V/8\) links after eliminating the spins and centers, or \(31V/16\) after eliminating the forest as well. There are respectively 92 or 62 retained slots per cell. Each fixed slot is indexed by the four-dimensional cell torus of sides \((m/2,m,m,m/2)\). Partition each coordinate of this torus into intervals of lengths in \([R,2R]\), for any integer \(1\le R\le m/2\), by absorbing the remainder into a full interval. Use the rectangles for each slot separately, so \(s_0=R^4\).

For any fixed \(c>0\), all modes with cell wave numbers \(k\) satisfying
\[
                          |e^{\mathrm i k_j}-1|\le c/R
                             \quad(1\le j\le4)
\]
in every slot obey (3) on their span with \(C_P=16(1+4c^2)^4\). Wave numbers are \(2\pi\) times integers divided by the corresponding cell period. To prove the assertion, on an interval of length \(h_0\) the fundamental telescoping sum and Cauchy–Schwarz give at every point \(a\)
\[
      |w_a|^2\le(2/h_0)\sum|w|^2+2h_0\sum|\Delta w|^2 ,
\]
where \(\Delta\) is the forward difference along internal edges. This is an order bound on the positive quadratic form of evaluation at \(a\) by \(2(I+h_0^2\Delta^*\Delta)/h_0\). Tensor the four positive inequalities, since tensor product preserves order on positive factors. Sum over rectangles, bounding each internal mixed difference sum by the corresponding global sum. With \(\Delta_I\) the product of the forward differences in \(I\), including the identity for the empty set, this gives
\[
   \sum_Q |Q|\max_{e\in Q}|v_e|^2
           \le 16\sum_{I\subseteq\{1,2,3,4\}}(2R)^{2|I|}
                                      \|\Delta_I v\|^2 .           \tag{4}
\]
The evaluation bound is uniform over the point, so the maximum is allowed before summation. Parseval gives (3) as claimed, with the same proof for real modes and vector coordinates. When \(1\ll R\ll m\), counting the integer frequencies in each interval gives real dimension of order \(n/R^4\). The estimate also applies without a cutoff to a smoothed energy. For \(H=\prod_{j=1}^4(I+4R^2\Delta_j^*\Delta_j)\) the right side of (4) equals \(16\langle v,Hv\rangle\). Duality with this norm gives \(\int\sum_i\langle dF_i,H^{-1}dF_i\rangle\,d\rho\le16\mathcal N_{\mathcal Q}\).

### 3. The time scale of the entropy test

For the actual optimizing families of YM-R238 use \(F_i=\sqrt{\pi_i g_i}\) with \(g_i\) the conditional average of the full-field likelihood. As checked in YM-R246 Section 4 one can take \(S=C(t+t^2)/\alpha\) when \(\alpha\ge2800t\), also in the retained forest coordinates. Put \(\theta=\alpha^2/(32t)\). At every stride the error multiplier \(\theta n S^2\) is at most \(C' n(1+t)^3\). Use
\[
 R=\lceil m^\delta\rceil,\qquad
 \frac1{p+1}\le\delta<1,\qquad T=R^4/(\log n)^2 .
\]
At fixed \(L\), \(m=LM\) even, \(t\sim a_0\log M\) with \(a_0>0\), one has \(s_0\asymp n^\delta\), and \(a\) decreases at least as a positive power of \(n^{-1}\). The three terms in \(n(1+t)^3 h\) tend to zero. The first has the factor \(\exp[-(\log n)^2/216]\). The second and third are bounded up to logarithms by \(n^{1-(p+1)\delta}a^p\) and \(n^{1-2p\delta}a^{2p}\). This uses the decay of \(a\) at the endpoint. The slope condition holds on every sufficiently fine mesh including the last stride with \(\alpha=\lfloor m/(8\cdot 2^J)\rfloor/64,\ J=\lceil\log_2\log_2 m\rceil\). Thus the error is uniformly \(o(1)\) across this list. The power claims in the result follow from \(1/(1+35/4)=4/39\).

For example in YM-R248 (3) let the label have posterior probabilities \(F_i^2\) under the field law, let \(D\) be its information, and let \(D_s\) be its information in a coarse record of that field, conditionally independent of the label given the field. Use the hypotheses
\[
  D_s\le d_s+\frac{\theta}{2c_1}\int\sum_i |P dF_i|^2\,d\rho ,
       \qquad D-D_s\le d_h+\sum_e A_e \|G_e\|_{L^q(\rho)}^q,
       \qquad c_1=2(A_0+1) C_P,\quad q=\frac{2p}{p+1},
\]
where \(P\) meets (3), the coefficients are nonnegative and the estimates need hold only on this actual ensemble. Then (2) pays at most \(\theta\mathcal E_W/2+o(1)\) in the first bound. In the second use \(\|G_e\|_q^2\le K_e\int B_eG_e^2\) with \(K_e=\|B_e^{-1}\|_p\), and maximize \(A_e x^q-\theta x^2/(2K_e)\) for \(x\ge0\). This gives
\[
 D-\theta\mathcal E_W\le
   d_s+d_h+o(1)+\frac{2^p}{p+1}
              \left(\frac p{p+1}\right)^p
                         \theta^{-p}\sum_e A_e^{p+1}K_e^p .         \tag{5}
\]
By YM-R248 (5) for \(p>3\) the last term summed with the restart weights \(64^{-j}\) is \(O(L^{-2})\) when \(A_e\le C t^{-q/2}\min(M,m/2^j)^{(2p-4)/(p+1)}\) uniformly at stride \(j\). The shortest repeated stride has total weight at most a constant times \(64^{-J}\). Under the running and block hypotheses of YM-R238, a simultaneously vanishing weighted defect \(d_s+d_h\) in the fine mesh then large \(L\) order would suffice for the six-percent test. No information inequality on the full class of unrestricted exterior ensembles is required in this argument.

### 4. A limitation from smooth product ensembles

First assume only the moment bound at **one** specified \(p\), with no quantitative lower bound on the rate of exponential decay of \(a\) other than positivity. In this class \(1/(p+1)\) cannot be decreased uniformly. Here is an example for every \(0<\delta<1/(p+1)\). Use \(n=m^4\) independent unit circles of circumference one, with uniform coordinates \(x_e\), indexed by the torus of sides \((m,m,m,m)\), partitioned into boxes of sides in \([R,2R]\) with \(s_0=R^4\asymp n^\delta\), maximum size \(16s_0\). Let \(H_0=s_0\log n,\ a=n^{-\epsilon}\), \(u=(a/H_0)^p\) with \(0<\epsilon<(1-(p+1)\delta)/p\). Use one block per index, \(n_{be}=6\mathbf1_{\{b=e\}}\), \(R_e=H_0\mathbf1_{\{x_e\in(0,u)\}}\), \(W=\operatorname{diag}(B_e)\), \(B_e^{-1}=1+6R_e\). The joint moment input holds exactly, and \(t=\log n\) allows the stated decay of \(a\).

Take a fixed nonconstant smooth real function \(\psi\) supported in \((0,1)\) with \(|\psi'|\le1\), choose \(S= t/\alpha\), \(\alpha\asymp m\), and take the product of the binary channels with posterior weights
\[
        u_{e,\pm}=(1\pm S u\,\psi(x_e/u))/2 ,
\]
extended constantly outside \((0,u)\). For \(i\in\{+,-\}^n\) put \(F_i^2=\prod_e u_{e,i_e}\), \(\pi_i=\int F_i^2\), \(g_i=F_i^2/\pi_i\). For large \(n\) all priors and likelihoods are strictly positive and \(\sum_i\pi_i g_i=1\) pointwise. For the square roots \(F_i\) of their joint posterior probabilities, each coordinate log slope is \(O(S)\) and
\[
 G_e^2=\frac{S^2\psi'(x_e/u)^2}{4(1-S^2u^2\psi(x_e/u)^2)}
                       \quad(0<x_e<u),
 \qquad \int G_e^2\asymp S^2 u .
\]
Also \(\sum_i d_eF_i\,d_{e'}F_i=0\) for different coordinates by the product rule and normalization of the channels. Thus for the projection onto constants on each box
\[
   \int\sum_i|P dF_i|^2\gtrsim n S^2 u/s_0,\qquad
              \mathcal E_W\lesssim n S^2 u/H_0 .
\]
Their ratio diverges at least as \(\log n\). The same projected lower bound holds for any deterministic orthogonal projection of rank comparable to \(n/s_0\), including the Fourier examples. In fact the integrated matrix of derivatives summed over labels is a scalar multiple of the identity here. Even after subtraction of any fixed multiple of the weighted energy the projected energy times \(\theta=\alpha^2/(32t)\) diverges since \(n u/s_0\) does. The example concerns smooth test ensembles with the indicated slope order. The coefficient is measurable, and can also be smoothed using a plateau on the derivative support inside the same interval with no increase in moments. Now take the **whole range** \(1<p<\bar p=14013/1600\), allowing \(p\)-dependent constants and positive decay rates as in Section 1. Section 3 gives every \(\delta>1/(1+\bar p)\) below one by choosing a fixed \(p\) in this interval. For \(0<\delta\le1/(1+\bar p)\) repeat the example with
\[
          u=H_0^{-\bar p}\exp(\sqrt{\log n}) .
\]
For each fixed \(p<\bar p\) the \(p\)-th moment of \(R_e\) is \(H_0^{p-\bar p}\exp(\sqrt{\log n})\), at most \(C_p\exp(-\delta(\bar p-p)t/2)\) with \(t=\log n\). Independence gives all distinct-index bounds simultaneously. Yet
\[
             n u/s_0\asymp n^{1-(1+\bar p)\delta}
                    (\log n)^{-\bar p}\exp(\sqrt{\log n})
                          \longrightarrow\infty .
\]
This includes equality, which uses no moment at \(\bar p\). The convenient exponent \(4/39\) for the Wilson upper estimate lies strictly above \(1/(1+\bar p)\). The obstruction uses the abstract decay and slope inputs only. It says nothing about sharper quantitative moment bounds, additional structure of an optimizer or the actual Wilson coefficients.

## Not done / not checked

GAP: The separation and control of coarse and conditional label information in Section 3 are open on the Wilson exterior. Gradient projections do not construct a record or control its information by themselves. The comparison supplies no physical trace bound or continuum mass gap.

## Resume here

Test an explicit record with enough spatial regularity to satisfy (3) or (4). Keep the cost of differentiating the conditional law as well as the gradient of a recorded function. The projected estimate applies with arbitrary link frames when used directly on the ambient covectors.
