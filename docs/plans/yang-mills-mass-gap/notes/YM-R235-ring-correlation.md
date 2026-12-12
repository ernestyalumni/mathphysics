# YM-R235 | Transfer ratios from opposite-slice correlation on one ring

## Result

Let \(T\) be a real symmetric positive semidefinite transfer on a compact slice space with continuous strictly positive kernel against a reference probability of full support. Take one even period \(m=2d\ge2\). Write \(\lambda_0\) for the top eigenvalue, \(r_j=\lambda_j/\lambda_0\) for all positive eigenvalues including multiplicities and \(r_0=1\). Define
\[
 Z_m={\rm Tr}\,T^m,\qquad S_m=\sum_j r_j^m,\qquad
 K_m=2\log Z_m-\log Z_{2m},\qquad p_*=e^{-K_m}.
\]
Use the opposite-slice probability with density \(T^d(x,y)^2/Z_m\) against the product reference measure, where the square is pointwise. Denote its maximal correlation by \(\rho\), the supremum of the absolute pairing of centered real tests of the two slices, each of variance one. Put \(\rho=0\) if there are no such tests.

For each excited \(j\) we obtain
\[
 \boxed{\displaystyle
       r_j^{m/2}\le S_m\rho\le e^{K_m}\rho .}                         \tag{1}
\]
For \(p_*\ge1/2\), the cost gives an explicit coefficient for \(\rho\).
\[
 \boxed{\displaystyle
 r_j^{m/2}\le B(K_m)\rho,\qquad
 B(K_m)=\frac{1+\sqrt{2(1-p_*)}}{1+\sqrt{2p_*-1}} .}                 \tag{2}
\]
In particular \(B(K_m)<7/10\) for \(K_m\le\log(53/50)\). The leading coefficient \(1/2\) as \(K_m\to0\) is optimal. Optimality at a fixed positive cost remains open. Equation (1) uses this ring's correlation and a cost bound for the same transfer. No bound on eigenfunction sup norms uniform in lattice size enters.

For Wilson measure these estimates give a lower bound on each scaled lattice excitation of the positive spectrum in the projected gauge-invariant sector from a Poincaré estimate at this period and an upper bound on the strip cost. The coefficient on gauge-invariant functions of the entire field suffices. The uniform logarithmic improvement proposed in YM-R198 would force these excitation energies to diverge in fixed physical length units at bounded cost. The averaged test in YM-R199 requires no such maximal-correlation estimate.

## Labels

**conjectured**. Paper derivation prompted by the nontriviality objection in the readings of YM-R198. The finite comparison uses the spectral theorem for compact self-adjoint operators. The Wilson application uses the weighted heat calculation of YM-R198, recalled below. The examples are finite abstract transfers. No measurements or formal replay.

## Evidence

### 1. The squared kernel and its two types of terms

Write \(\sigma\) for the reference measure. The continuous kernel is Hilbert–Schmidt, so the positive powers used in \(Z_m,Z_{2m}\) are trace class. Strict kernel positivity gives a simple top eigenvalue with positive eigenfunction. Indeed taking the absolute value strictly increases the quadratic form on a sign-changing real function, and the operator maps any nonzero nonnegative function to a strictly positive one. Choose a real orthonormal eigenbasis \(\psi_i\) for the positive spectrum. The null space contributes zero. Put
\[
 q_i=\frac{r_i^m}{S_m},\qquad
 A=\frac{T^d}{\sqrt{Z_m}} .
\]
The eigenvalues of \(A\) are \(\sqrt{q_i}\) and possible zeros. Consequently \(\sum_i q_i=1\), \(p_*=\sum_i q_i^2\le q_0=1/S_m\) and \(K_m\ge0\). Each slice marginal has density
\[
 \xi(x)=\int A(x,y)^2\,d\sigma(y)=\sum_i q_i\psi_i(x)^2
\]
almost everywhere by the row norm identity. It is positive. Define \(u_i=\sqrt{q_i}\psi_i/\sqrt{\xi}\) and let \(\mathbb E_\xi\) denote marginal expectation. Then \(\sum_i u_i^2=1\) almost everywhere, \(|u_i|\le1\) and \(\mathbb E_\xi u_i u_j=q_i\mathbf1_{i=j}\).

For bounded centered \(f\), expand the two kernels in the opposite-slice pairing to obtain
\[
 \sum_{i,j}\frac{|\mathbb E_\xi f u_i u_j|^2}{\sqrt{q_iq_j}}
       =\mathbb E f(X)f(Y)\le\rho\|f\|_{L^2(\xi)}^2 .                \tag{3}
\]
In fact the summands before changing variables are
\(\sqrt{q_iq_j}\,|\int f\psi_i\psi_j\,d\sigma|^2\). Finite spectral truncations converge in Hilbert–Schmidt norm, hence their squared kernels converge in \(L^1\) by Cauchy–Schwarz. This proves (3) without assuming any uniform bounds for the individual \(\psi_i\).

For \(i\ne j\) take \(f=u_i u_j\), which is centered. Keep both ordered mixed terms in (3) and cancel one factor of \(\mathbb E_\xi u_i^2u_j^2\) if positive. In either case
\[
        \mathbb E_\xi u_i^2u_j^2\le\frac{\rho}{2}\sqrt{q_iq_j}.       \tag{4}
\]
This alone would permit the two squared coordinates to avoid one another. The diagonal terms exclude that possibility when both weights are substantial.

### 2. The diagonal Gram matrix

Put \(v_i=(u_i^2-q_i)/\sqrt{q_i}\). From the diagonal summands of (3),
\(\sum_i|\mathbb E_\xi f v_i|^2\le\rho\|f\|_2^2\) on bounded centered tests. By density this gives a bounded operator from the centered space to the sequence space. Its adjoint \(J\) sends the \(i\)-th unit vector to \(v_i\). The Gram operator \(G=J^*J\) satisfies \(0\le G\le\rho I\). In particular
\[
       \mathbb E_\xi u_i^2u_j^2
          =q_iq_j+\sqrt{q_iq_j}\,G_{ij}.
\]
Since \(\|G-\rho I/2\|\le\rho/2\), one has \(G_{ij}\ge-\rho/2\) for \(i\ne j\). Combining with (4) gives \(\sqrt{q_iq_j}\le\rho\). Set \(i=0\) and use \(\sqrt{q_0q_j}=r_j^{m/2}/S_m\) to prove (1).

For the sharper form, the unit vector \(a=(\sqrt{q_i})_i\) is in the kernel of \(J\), since \(\sum_i(u_i^2-q_i)=0\) in \(L^2(\xi)\) by bounded convergence. Let \(\Pi=I-a\otimes a\). Then \(0\le G\le\rho\Pi\) and \(G-\rho\Pi/2\) vanishes on \(a\) and has norm at most \(\rho/2\). Test it between the projections of the \(i\)-th and \(j\)-th unit vectors to obtain
\[
 G_{ij}\ge-\frac{\rho}{2}
       \left(\sqrt{q_iq_j}+\sqrt{(1-q_i)(1-q_j)}\right)
       \qquad (i\ne j).
\]
Using (4) once more,
\[
 2\sqrt{q_iq_j}\le\rho
     \left(1+\sqrt{q_iq_j}+\sqrt{(1-q_i)(1-q_j)}\right).             \tag{5}
\]

Suppose \(p_*\ge1/2\). Then \(q_0\ge p_*\) and \(p_*\le q_0^2+(1-q_0)^2\). Hence
\[
 q_0\ge(1+\sqrt{2p_*-1})/2,\qquad
 2\sqrt{q_0(1-q_0)}\le\sqrt{2(1-p_*)}.
\]
For \(i=0\) the sum of the last two terms in the parentheses in (5) increases as a function of \(q_j\) up to \(q_0\), by differentiation. Since \(q_j\le1-q_0\le q_0\), their sum is at most \(2\sqrt{q_0(1-q_0)}\). Dividing (5) by \(2q_0\) first gives \(r_j^{m/2}\le S_m\rho(1+2\sqrt{q_0(1-q_0)})/2\) whenever \(q_0\ge1/2\). The displayed estimates on \(q_0\) then give (2). At \(p_*\ge50/53\) the coefficient is at most
\((\sqrt{53}+\sqrt6)/(\sqrt{53}+\sqrt{47})<7/10\), using monotonicity of \(a\mapsto(a+b)/(a+c)\) for \(0<b<c\), and \(\sqrt{53}<7.3,\ \sqrt6<2.45,\ \sqrt{47}>6.8\).

### 3. The Wilson application and the order of the limits

For the periodic fundamental \(SU(2)\) Wilson law use spatial probability Haar, a spatial slice \(x\) of \(3V\) unit quaternions at \(V\) sites, face coupling \(t>0\) and the round metric of radius one. Let \(a(x)\) here denote the product of the spatial half-weights \(\exp[t({\rm Re}\,U_p-1)/2]\) with \({\rm Re}\,U_p=\operatorname{ReTr}(U_p)/2\). Then
\[
 D(x,y)=a(x)e^{t(x\cdot y-3V)}a(y),\qquad
 T(x,y)=\int D(x,h\cdot y)\,dh ,
\]
where \(h\) has independent site Haar values and \((h\cdot y)_{v,k}=h_v y_{v,k}h_{v+k}^{-1}\). The tensor series of \(e^{t x\cdot y}\) proves positivity of \(D\) as an operator. Simultaneous invariance makes it commute with projection onto site-invariant functions. Its product with that projection is \(T\), which therefore satisfies the hypotheses. The plaquette integral gives the two arcs \(T^d(x,y)\) and \(T^d(y,x)\) and partition function \(Z_m\). The joint law is independently gauge invariant on each endpoint. Averaging either slice test over its gauge action preserves the pairing and cannot increase its norm. Thus the same maximal correlation is obtained by restricting to invariant slice tests.

Suppose the Poincaré coefficient is at most \(C\) on this ring, meaning that variance is bounded by \(C\) times the expected sum of squared round gradients over all links. It suffices to impose this on gauge-invariant tests. Retain the size restrictions of YM-R198 for this use, with even \(m\ge8\) and even spatial periods at least four. With \(k=\operatorname{arcosh}(1+1/(3tC))\), the argument of YM-R198 (1) yields
\[
                 \rho^2\le\min(1,5e^{-km/2}).                       \tag{6}
\]
Here the time separation of the two spatial fields is exactly \(m/2\). We recall the argument to specify the hypothesis. On the full compact product with smooth positive Wilson density proportional to \(e^{-W}\), take the weighted adjoint of exterior differentiation and the scalar heat \(P_s=e^{-sd^*d}\). For a smooth centered invariant unit source \(F\) at time zero, \(a_s=dP_s F\) evolves by the negative Hodge Laplacian \(-\mathcal H\) on one-forms. Here \(d\) in the heat calculation denotes exterior differentiation. The identity \(d^2=0\) gives the intertwining. In the weighted Weitzenböck identity
\(\mathcal H=\nabla^*\nabla+{\rm Ric}+{\rm Hess}\,W\), the connection and Ricci terms preserve link summands. Give link \(i\) the number \(v_i=k\,{\rm dist}({\rm time}(i),0)\) on the circle, using midpoints for temporal links, and set \(Q_i=\sinh v_i\), \(h_s=Qa_s\).

The mixed Hessian block from one face has norm at most \(t\) by unit quaternion multiplication. In \(\tfrac12(\|h_s\|^2)'+\langle h_s,\mathcal H h_s\rangle\) the ordered mixed terms have coefficients \(-(Q_i-Q_j)^2/2\) by symmetrization. Use
\[
  (Q_i-Q_j)^2/2\le(\cosh(v_i-v_j)-1)\cosh v_i\cosh v_j .
\]
Spatial rows have two time-one and four half-time incidences, temporal rows twelve half-time incidences. Other contributions have the same time. Since \(\cosh(k/2)-1\le(\cosh k-1)/4\), the absolute form error is at most \(b(\|h_s\|^2+\|a_s\|^2)\), \(b=3t(\cosh k-1)=1/C\). With \(h_0=0\), \(\langle h,\mathcal H h\rangle\ge\|d^*h\|^2\) and \(2\int_0^S\|a_s\|^2ds\le1\), integration gives \(\int_0^S e^{-2bs}\|d^*h_s\|^2ds\le b/2\).

For a smooth centered unit test at the opposite time the multiplier on its gradient is exactly \(\sinh x\), \(x=km/2\). Integrate the heat derivative against that test and apply adjunction and Cauchy–Schwarz to the first \(S\) units of heat time. The remaining scalar pairing is bounded by \(e^{-S/C}\) by Poincaré. Indeed the gauge action preserves the law and metric, so scalar heat commutes with it. The heat trajectory of the invariant source stays invariant, and the scalar energy identity gives this decay on that subspace. The one-form estimate used the full nonnegative Hodge energy throughout. The total absolute pairing is at most \(e^{bS}/(2\sinh x)+e^{-S/C}\). Whenever \(2\sinh x\ge1\) one may choose \(S=(C/2)\log(2\sinh x)\), giving squared bound \(2/\sinh x=4e^{-x}/(1-e^{-2x})\). For smaller \(x\) this last bound is automatic from the unit bound. Thus \(\rho^2\le\min(1,2/\sinh x)\) always, which gives (6) since \(5e^{-x}\ge1\) up to \(\log 5\) and \(4/(1-e^{-2x})<5\) thereafter. Approximate in the respective slice coordinates and then average over the slice gauge action. This proves (6) by the equality of the two maximal correlations.

Let \(b_m=e^{K_m}\) in general, or \(b_m=B(K_m)\) in the range of (2). At \(m=LM\) every positive excited eigenvalue satisfies
\[
 \boxed{\displaystyle
   M(-\log r_j)\ge \frac{mk/2-\log(5 b_m^2)}{L}.}                    \tag{7}
\]
This follows by squaring (1) or (2) and applying (6). The estimate is uniform in the index. The ring size, spatial periods and coupling can all change together between applications. One may always use \(b_m=S_m\) if that quantity is known. For all \(mk>0\) the estimate just proved also permits replacing the factor five by \(4/(1-e^{-mk})\). The cost alone already gives \(r_j^m\le S_m-1\le e^{K_m}-1\). Equation (7) adds dependence on the decay of correlations, which can improve the rate even when the cost allowance remains fixed.

* If \(C\le D_0 M^2/t\) and \(K_m\le K_*\) at a fixed multiplier \(L\) along arbitrarily fine meshes, then along these meshes
\[
 \liminf_{M\to\infty} M\inf_{j\ge1}(-\log r_j)
       \ge\frac1{\sqrt{6D_0}}-\frac{\log5+2K_*}{L}.
\]
Here \(D_0>0\) is fixed. The bound follows from \(\operatorname{arcosh}(1+x)\sim\sqrt{2x}\) as \(x\downarrow0\). It is positive when that fixed multiplier is large enough compared with these constants. For \(K_*\le\log(53/50)\) one may replace \(\log5+2K_*\) by \(\log(49/20)\) using (2).
* If \(C\le m^2/(ct\log^2m)\) for a fixed \(c>0\) and \(K_m=O(1)\) at fixed \(L\), then \(M(-\log r_j)\ge(\sqrt{c/6}+o(1))\log m/L\) uniformly in \(j\). The same conclusion holds for \(K_m=o(\log m)\). Thus the full uniform criterion of YM-R198 with its required small exceptional charge would rule out a bounded scaled excitation on the same sequence. Here the full criterion means the Poincaré assumption on all tests at every good prefix, including the one before the first revealed link, in YM-R196 Section 3 and YM-R198 Section 2. The first conditioning is on no links at all. In particular there is no initial conditioning on \(X\). A measurable bad event in that empty prefix has probability zero or one. When the total charge is below \(2\log H_t\), the first prefix must be good, so under this criterion the full unconditioned coefficient is available. A version dropping the first tests, or only controlling selected regressions, need not have this property. An exceptional probability bound alone cannot imply a Poincaré inequality. There the exceptional charge is \(2\log H_t\) times the sum of the exceptional probabilities. At \(t\sim a_0\log M\), \(a_0>0\), this sum must tend to zero if the charge stays bounded. To see this, the one-link maximum \(H_t\) is at least the reciprocal of the Haar integral of \(e^{6t(y_1-1)}\) on the unit three-sphere. This integral tends to zero by dominated convergence.
* If the averaged condition in YM-R199 gives small \(K_m\), then (2) applies. Its heat assumption concerns only specified density tests. No estimate like (6) for all slice tests has been deduced from it. Small fixed cost is consistent with small positive correlation and finite scaled energies. The one-time relaxation criterion limited to the specific link densities also has different quantifiers from a full scalar Poincaré bound.

These implications refer to the actual transfer on the indicated spatial torus. They require no second limit of longer time periods at the same spatial size. The combined estimate uses both inputs on the same mesh.

### 4. Sharp leading coefficient and failure of a converse

Use two states with uniform reference measure. In the orthonormal basis of normalized point indicators, take \(T\) with eigenvalues \(1,r\) for \(0<r<1\) and eigenvectors
\[
       (\sqrt{1-\eta},\sqrt\eta),\qquad
       (-\sqrt\eta,\sqrt{1-\eta}),\qquad 0<\eta<1 .
\]
The transfer has strictly positive kernel. Write \(x=r^d\). The opposite probability table consists of the squared entries of the matrix of \(T^d\) divided by \(1+x^2\), because each kernel entry is twice its matrix entry. The second-state marginal mass and the off-diagonal joint mass in one order are
\[
 \pi_2=\frac{\eta+x^2(1-\eta)}{1+x^2},\qquad
 p_{12}=\frac{\eta(1-\eta)(1-x)^2}{1+x^2}.
\]
The centered space is one dimensional and the pairing is nonnegative by (3), so
\(\rho=1-p_{12}/(\pi_2(1-\pi_2))\). In both of the following choices \(p_*=(1+x^4)/(1+x^2)^2\to1\) as \(x\downarrow0\).

With \(\eta=1/2\), \(\rho=2x/(1+x^2)\), hence \(x/\rho\to1/2\). This proves the asserted optimal leading coefficient. With \(\eta=x^4\), \(\pi_2\sim x^2\) and \(p_{12}\sim x^4\), hence \(\rho\to1\). The spectra and costs can be identical in the two examples. Thus a small cost and small transfer ratio give no corresponding upper bound tending to zero for maximal correlation in this class.

### 5. Small correlation without a bound on the cost

Here both the transfer law and the size of its state space vary. The example works at each fixed even period and also for growing periods. For an integer \(N\ge2\), take \(1\le d\le N\), \(m=2d\), \(n=N^3\) and a slice of \(n\) signs \(x=(x_1,\ldots,x_n)\) and one extra sign \(b\), with uniform probability. For \(0<\epsilon<1\) and \(\delta>0\) use the kernel
\[
 T((x,b),(y,c))=
       \prod_{a=1}^{n}(1+\epsilon^{1/d} x_a y_a)+\delta(1+bc).
\]
It is strictly positive. The monomials in the signs are an orthonormal basis. The constant has eigenvalue \(1+\delta\), the extra sign has eigenvalue \(\delta\), and each nonconstant monomial of degree \(h\) in the \(x\)'s alone has eigenvalue \(\epsilon^{h/d}\). All remaining eigenvalues vanish. In particular \(T\) is positive semidefinite. Its \(d\)-th power has kernel \(Q+R\), where
\[
 Q=\prod_{a=1}^n(1+\epsilon x_a y_a),\qquad
 R=(1+\delta)^d-1+\delta^d bc\ge0 .
\]
The last inequality follows by the binomial theorem.

The pointwise square \(Q^2\) has constant row integral \(W=(1+\epsilon^2)^n\). Divided by \(W\), it is the product of the sign transitions with correlation \(2\epsilon/(1+\epsilon^2)\), and resamples the extra sign independently. Its centered operator norm equals \(2\epsilon/(1+\epsilon^2)\) by the monomial basis. The remaining nonnegative kernel \(2QR+R^2\) has constant row integral
\[
 B_0=(1+\delta)^{2d}-1+\delta^{2d}
\]
by integrating the signs. Dividing by \(B_0\) gives a symmetric Markov kernel, of norm at most one by Jensen. Thus \(Z_m=W+B_0\), each marginal is uniform and the centered operator norm of the opposite transition satisfies
\[
 \rho\le \frac{2\epsilon}{1+\epsilon^2}+\frac{B_0}{W},\qquad
 S_m\ge \frac{W}{(1+\delta)^{2d}} .                                  \tag{8}
\]

For example \(\epsilon=1/N\), \(\delta=N\) gives \(\log W\ge N/2\), while \(\log B_0=O(d\log N)\). Whenever \(d\log N=o(N)\), in particular \(d=\lfloor\sqrt N\rfloor\), the right side for \(\rho\) tends to zero and the extra sign has \(r_{\rm sign}^d=(1+1/N)^{-d}\to1\).

The number of signs can also grow cubically in the period. Take \(\epsilon=N^{-1/2}\), \(\delta=N^2\). Then \(\log W\ge N^2/2\), \(\log B_0=O(N\log N)\) and \(r_{\rm sign}^d=(1+N^{-2})^{-d}\to1\), all uniformly for \(1\le d\le N\). In particular at \(d=N\) there are \((m/2)^3+1\) signs. Both choices give \(\rho\to0\) and \(K_m\ge\log S_m\to\infty\). These examples rule out a uniform bound tending to zero for \(r_j^{m/2}\) as a function of \(\rho\) alone across this class. The transfers vary with \(N,d\) and include a sum of two kernels on the entire slice. They provide no fixed local Wilson comparison.

## Not done / not checked

GAP: no upper bound at physical running on the strip cost or on all opposite-slice correlations has been proved. The estimates give necessary consequences of simultaneous hypotheses at a finite period. No survival of a continuum excitation, construction of a continuum theory, uniqueness or physical mass gap is inferred.

## Resume here

Seek an independent physical estimate of one of the two inputs on the same boxes as a bound for the other. In a proposed comparison, check explicitly whether it controls the full normalized trace or only the largest excited ratio, and whether any exceptional-set allowance applies to the empty prefix.
