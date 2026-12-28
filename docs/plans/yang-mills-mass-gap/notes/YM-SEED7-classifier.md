# YM-SEED7. Two tests without marginal likelihoods and a raw exchange obstruction

## Result

For the first mask of SEED2 one can test SEED4's entire middle integral using only the signed outputs of two conditional transitions. Their starts come from two independent ordinary Wilson fields. The estimator needs neither a marginal likelihood nor a second field conditioned on a prescribed noisy observation. Its excess is an explicit nonnegative mixing error. An endpoint version works for all eight masks against a specified product trial.

There is also a force test using just the selected field for the force. Its fitted label probability is charged in the **force-square measure**, with no global log-accuracy requirement. The optimal bounded version costs at most \(6/5\) times the original middle budget plus the corresponding endpoint allowance.

A negative result constrains the first method. At \(\beta\ge1\), if the label can change only by choosing among raw partial exchanges of the two Wilson fields, a subexponential menu in the range of §6 fails. For a fixed heat cutoff the cost is exponential in a three-dimensional area. The proof allows the exchanged sets to have arbitrary geometry and the choice to depend on the state. It leaves interacting updates open.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for prior inputs. All statements are paper calculations. No run or estimate of the actual physical gap.

## Evidence and relations to earlier work

SEED2 at 854d2a281 gives the deterministic masks and product trials. SEED3 at 958f4cb86 gives forks for the four-entry tensor. SEED4 at 87a1416d0 with clarification 51ce10b78 supplies the heat identity. SEED5 at 075e8235a explains the common force and the failure of local fits. SEED6 at 20dbe2794 gives the 49-node test with exact likelihoods or a paid log error. The label construction below changes which variables are pinned in a fork. Three parallel same-family analyses contributed to the label and fitted-force arguments. This is author-side work.

R552ch supplies the normalized face comparison. GLUE5d uses static replica signs, R552cp proves a conditional spatial cut obstruction including independent gauges, and R552cq treats a conditional repair on one spatial slice. Here the two copies are full four-dimensional fields. The new raw obstruction uses an unconditional comparison and also counts columns on which the observed links are **not** exchanged.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 20dbe2794:"$N/YM-SEED2-slab.md" | sed -n '52,80p'
git show 20dbe2794:"$N/YM-SEED6-signed.md" | sed -n '30,64p'
git show 20dbe2794:"$N/YM-R552ch-wilson-seam.md" | sed -n '25,104p'
git show 20dbe2794:"$N/YM-R552cp-swap-overlap.md" | head -40
git show 20dbe2794:"$N/YM-R552cq-buffer-repair.md" | head -40
~~~

### 1. The conditional label law

Use probability Haar on the positive links of the ordinary periodic \(4s\times(8s)^3\) lattice, \(s\ge8\), with Wilson density proportional to
\(W(\omega)=\exp(-\beta\sum_f P_f)\), \(P_f=1-\operatorname{ReTr}U_f/2\).
Take \(\beta\ge1\). Let \(\partial_k\) consist of the positive links anchored on the boundary of \([-k,s-1+k]^4\). Work first with the empty near-pin mask, \(X=\partial_i,\ Y=\partial_j\),
\(0\le i\le\lfloor s/4\rfloor,\ \lceil3s/4\rceil\le j\le s\).

Draw **independent** ordinary fields \(\omega_+,\omega_-\), an independent fair \(J=\pm1\), and observe \(Z_u\) from \(X_J\) by product round \(\Delta/2\) heat for time u. Write \({\cal O}_u=(Y_+,Y_-,Z_u)\), retaining the order of the two outer readings. With \(p_\pm\) the respective conditional Z densities given those outer readings,
\[
 p=\Pr(J=+\mid{\cal O}_u)=\frac{p_+}{p_++p_-},\quad q=1-p,\quad
 b_u=2p-1,\qquad G_u=E b_u^2 .
\]
This p is a probability. SEED6 used p for the unconditional density of Z. Neither \(p_+\) nor \(p_-\) needs to be evaluated in the tests below.

Given \({\cal O}_u\) at \(u>0\), the remaining field variables and label have density proportional to
\[
        W(\omega_+) W(\omega_-)
              \prod_{e\in X} K_u(z_e^{-1} X_{J,e})                 \tag{1}
\]
against free Haar and counting measure on the label, with the two Y readings fixed. \(K_u\) is the unit-sphere group heat density. Both normalizers for the fixed outer readings occur in **both** label choices. At \(u=0\) simply fix \(X_J=z\), integrate the other copy's X against Haar, and omit the heat factors. Both sets of free coordinates then have the same dimension. The initial draw above already has this conditional law upon disintegration.

For example one can update links by their local Wilson conditionals including the indicated heat factor. For positive u the label itself has a conditional update using the two heat products at the current complete fields. A switch with a partial exchange of fields, priced by (1), is another option. At zero heat a label switch must realize the hard observation in its new copy. Section 6 shows a difficulty common to all of these **raw** switches. Stationarity is required for each transition used in a bound. Rapid mixing is not required for validity.

### 2. A bounded upper statistic for the signed integral

Let P be any conditional stationary transition for (1), possibly a composition of many steps. From the same stationary initial state run two conditionally independent copies of P. Denote the labels by \(J_1,J_2\). Let \(PJ\) denote the transition mean as a function of the start. Then
\[
 E J_1 J_2 = G_u+E\operatorname{Var}(PJ\mid{\cal O}_u).              \tag{2}
\]
Indeed the product averages to \((PJ)^2\) at the start and the conditional expectation of \(PJ\) given \({\cal O}_u\) is \(b_u\).

Use the SEED4 times with \(n_*=108s^3,\ \eta=10^{-6}\),
\[
 u_0=\eta/(18\beta n_*),\qquad
 U=\max\left(\tfrac{26}3\log2,\
           \tfrac{126\log2+\log(n_*/(\eta\beta^2))}{12}\right).
\]
From the **initial** observation at \(u_0\) add independent heat for \(U-u_0\), giving \({\cal O}_U\). This heat is independent of both runs given the initial observation. Let d be any fixed predictor in \([-1,1]\) using only \({\cal O}_U\) and the known parameters. Average with the same predetermined i,j distribution throughout. The middle cost B satisfies the exact identity
\[
 \begin{split}
 E[(J_1-d)(J_2-d)]
  &= B+E\operatorname{Var}(PJ\mid{\cal O}_{u_0})
                +E(b_U-d)^2,\\
 B&=E_{i,j}(G_{u_0}-G_U)
   =E_{i,j}\int_{u_0}^U E\|\nabla b_u\|^2\,du .
 \end{split}\tag{3}
\]
All conditional variances here include i,j among the fixed data. The first line follows by expanding and using \(E[b_{u_0}\mid{\cal O}_U]=b_U\). In particular \(d=0\) costs at most \(\eta\) in the last term. Negative samples are retained. This identity uses the net heat loss and requires no separate estimate of a large force norm. The bound can converge to B with accurate conditional refresh and d. At fixed regulator there exist convergent transitions, for instance independent Metropolis proposals on all free Haar links and the sign using (1). Compactness and strict positivity at positive u give finite density ratios. At zero heat use the two hard charts just described. This observation gives no useful cost guarantee.

For the SEED4 route the left side of (3) at most \(2\epsilon-\epsilon^2-2\eta\), \(\epsilon=1/150000\), suffices. More simply use (2) at **zero heat**. If \(E J_1J_2\le2\epsilon-\epsilon^2\), then SEED4 (2)–(3) give the first-mask optimal cost \(c_*\le\epsilon\) directly. The two tests have different conditioning. The zero-heat test needs no heat factors.

### 3. Against a specified trial for any of the eight masks

Use the actual near pins \(\sigma\) and distance-two shell \(\xi\) from SEED2 §2. Let C be the cell reading. Given these data its density P is the C marginal of the local Wilson law on C and hidden links in the radius-one neighborhood, omitting factors independent of the free variables as in SEED3 §1. Take a positive trial R for C depending only on \(\sigma\). Suppose an auxiliary realization with marginal R can be drawn correctly and has an evaluable joint density up to a constant at fixed \(\sigma\). Product Haar is a simple example, with no expectation of accuracy. One may also include proposal randomness as auxiliary variables if the joint law and reference measure are specified.

Use the true interior from the original field and an independent trial draw given \(\sigma\), independent of the entire original field conditional on \(\sigma\). Pick a fair sign and observe the corresponding C. Hold \(\sigma,\xi\) and that observed value fixed. The analog of (1) at zero heat uses the product of the unnormalized local Wilson density and trial joint density, assigning the observed C to the chosen copy and integrating the other C. Keep all auxiliary variables latent unless their conditioning is included in the stated trial comparison. For joint densities with auxiliary variables use fixed product reference measures for those variables and probability Haar for C. Conditional normalizers again cancel.

The posterior sign mean is \(b=(P-R)/(P+R)\) at the observation. Thus
\[
 1-F(P,R)=E[1-\sqrt{1-b^2}\mid\sigma,\xi]\le E[b^2\mid\sigma,\xi].
\]
Equation (2) gives an upper test with the SEED2 mean threshold \(\epsilon\) on averaging equally over the eight types. A sharper version uses \(2m\) independent runs from the same start. Define
\[
 g(x)=1-\sqrt{1-x^2}=\sum_{k\ge1} c_k x^{2k},\quad
 c_1=1/2,\quad c_{k+1}=c_k(2k-1)/(2k+2).
\]
The coefficients are positive and sum to one by the binomial expansion and monotone convergence. For any \(m\ge1\) the statistic
\[
        \sum_{k<m}c_k\prod_{a=1}^{2k}J_a+
        \left(1-\sum_{k<m}c_k\right)\prod_{a=1}^{2m}J_a              \tag{4}
\]
is in \([-1,1]\) and upper-bounds the mean loss **in expectation**. Given the start the products average to powers of \(PJ\). Replacing all higher powers by the \(2m\)-th power only increases the sum. Convexity of g then gives \(E[g(PJ)\mid{\cal O}]\ge g(b)\). The polynomial excess over \(g(PJ)\) is at most \(\sum_{k>m}c_k\). The transition excess can still be large. This construction avoids independent true shells conditional on shared pins. It requires an honest trial draw and a good trial. Using an auxiliary law that silently depends on \(\xi\) would invalidate the product test.

### 4. A separate force certificate with fitted probabilities

Return to §1, \(u\in[u_0,U]\), and write \(\langle\cdot\rangle\) for integration over u and expectation over the genuine experiment including i,j. Let \(a_\pm=\nabla_z\log p_\pm\) in the common observed coordinates, \(\Delta=a_+-a_-\). Then
\[
     \nabla b_u=2pq\Delta,\qquad B=\langle4p^2q^2\|\Delta\|^2\rangle .
\]
Choose a fixed report \(h=h({\cal O}_u)\in[3/8,5/8]\) and common vector \(c=c({\cal O}_u)\). These may depend on the known parameters, including u. Fits trained on independent data can be conditioned on. They may see the entire observation and may not see the label or latent start.

Here **hold J fixed**. On the selected field run two independent transitions from its actual start preserving the conditional law given \(Z_u,Y_J\). Only this field needs updating. Use the original X forces \(S_1,S_2\) from the two outputs, i.e. left derivatives of \(\log W\) at X. Their conditional expectations at fixed observation and label equal \(a_J\) by SEED4 (5). Set
\[
 \begin{split}
 f(x)&=\frac1{4x(1-x)},\qquad
 D_h(x)= f(h)+(x-h)f'(h)=\frac{1-x}{w_+}+\frac{x}{w_-},\\
 \frac1{w_+}&=\frac{2-3h}{4h(1-h)^2},\qquad
 \frac1{w_-}=\frac{3h-1}{4h^2(1-h)} .
 \end{split}
\]
The reciprocal weights are the two tangent endpoints. They are positive on the chosen interval, and \(75/112\le w_\pm\le45/16\) by monotonicity of the endpoints. Define \(m_h=pw_++qw_-\), \(c_h=(pw_+a_++qw_-a_-)/m_h\) and \(g_h(p)=pq/D_h(p)\). For the transition mean force F at the start one obtains
\[
 \begin{split}
 U_{h,c}&=\left\langle w_J\langle S_1-c,S_2-c\rangle_{\rm Eucl}\right\rangle\\
 &=\left\langle g_h(p)\|\Delta\|^2+
       m_h\|c-c_h\|^2+w_J\|F-a_J\|^2\right\rangle
 \ \ge B.
 \end{split}\tag{5}
\]
Conditional independence first produces the squared transition mean residual. Centering it at \(a_J\) and then completing the two-label square gives the equality. Convexity gives \(D_h(p)\le f(p)\), proving the inequality. The statistic needs only the selected branch, the two fitted functions and the force outputs. It requires no marginal likelihood evaluation. The unknown terms on the second line describe its price. In particular a poor local c can still cost the whole missing common response.

### 5. Where calibration matters

Let \(h_*=\operatorname{clip}_{[3/8,5/8]}p\) and \(g_*(p)=g_{h_*}(p)\). The derivative of \(D_h(p)\) in h is \((p-h)f''(h)\), so \(h_*\) maximizes the denominator. Throughout the interval \(f''(h)=(h^{-3}+(1-h)^{-3})/2<12\). Hence
\[
 0\le D_{h_*}(p)-D_h(p)
 \le 6\big[(p-h)^2-(p-h_*)^2\big],\qquad D_h(p)\ge16/45 .
\]
In particular the excess of the first term in (5) above its oracle value is at most
\[
 17\left\langle g_*(p)\|\Delta\|^2
                \big[(p-h)^2-(p-h_*)^2\big]\right\rangle .         \tag{6}
\]
Only errors weighted by the actual force difference enter this term. No uniform approximation of either marginal density is needed. The observable (5) is valid without evaluating (6).

For completeness the oracle value obeys
\[
 B\le\langle g_*(p)\|\Delta\|^2\rangle
                 \le \tfrac65 B+\tfrac15\eta .                     \tag{7}
\]
For a fixed outer pair the mixture density m and mp both follow heat. Choose \(\Phi(1/2)=\Phi'(1/2)=0\), \(\Phi''(p)=2g_*(p)/(p^2q^2)\). Integration by parts gives
\[
 -\partial_u\int m\Phi(p)=\int m g_*(p)\|\Delta\|^2
\]
because \(\nabla p=pq\Delta\). On the central interval \(\Phi=(2p-1)^2\). Below \(a=3/8\), \(D_a(p)=(112/75)q+(16/45)p\) and \(\Phi''=2/(pqD_a(p))\). The logarithm of \(pqD_a(p)\) is strictly concave with derivative zero at a by tangency. Thus curvature increases toward zero, and symmetrically toward one on the other side. The Taylor integral from \(1/2\) shows that \(\Phi(p)/(2p-1)^2\) increases outward from one. Its endpoint value is
\[
 \Phi(0)=\tfrac7{16}+2\int_0^{3/8}\frac{dp}{(1-p)D_a(p)}
        =\tfrac7{16}+\tfrac{45}8\log(8/7)<\tfrac65 .
\]
The last inequality follows by the cubic upper Taylor bound for \(\log(1+1/7)\). Apply the upper comparison at \(u_0\) and the lower comparison at U, using \(G_U\le\eta\). This proves (7) for exact conditional means and the optimal bounded report. A trained model would still need the error terms in (5)–(6).

### 6. Why raw exchanges cannot mix the label cheaply

This section concerns (2)–(3) with two independent full Wilson fields. An elementary sign-changing move toggles J and exchanges the two fields on a deterministic subset I of the positive links, preserving all other links. Call this involution \(T_I\). It leaves the observation coordinates fixed and I excludes Y. At zero heat I must contain X for an almost sure valid switch. At positive heat even the pure label update \(I=\varnothing\) is allowed. The probability of taking the move may depend arbitrarily on the state. We assume each elementary transition preserves (1), and that any label change in it is one of a specified finite menu of such maps. Other moves preserving the label are unrestricted subject to stationarity of the transition.

Let \(\Pi\) be the joint law of the two complete fields, J and the observation, before conditioning on the latter. For any one allowed I, the mass of transitions along \(T_I\) is at most
\[
  \int\min(d\Pi,d(T_I)_*\Pi)\le
           {\cal A}(\Pi,(T_I)_*\Pi),                               \tag{8}
\]
where \({\cal A}\) is affinity. Indeed the source submeasure of that move is bounded by \(\Pi\) and its image is bounded by \(\Pi\) by stationarity. Pull the second domination back by the involution. This argument needs no detailed balance. One may label coincident moves by a deterministic tie rule. The comparison is unconditional, with no assertion for each fixed observation.

Use the first axis as time and a second axis as a spatial direction. At time \(s-1+i\), take direction-two links over the spatial cube \([0,s-1]^3\), pairing consecutive sites in direction two starting at zero, dropping a final singleton. There are
\[
                        N=\lfloor s/2\rfloor s^2
\]
columns with disjoint vertex sets. Translate each pair in time up through \(s-1+j\). Its initial link lies in X and its final link lies in Y. The box fits the torus without any identification in these columns.

* If the initial link is exchanged, select the first temporal plaquette in that column whose lower spatial link is exchanged and upper spatial link is not. There is one because the final link is fixed. Call the number of such columns a.
* On each of the \(b=N-a\) remaining columns mark the initial link e and its observed discrepancy \(D_e=z_e^{-1}X_{J,e}\).

For the selected plaquettes take the holonomies of the **plus copy**. Under \((T_I)_*\Pi\) the selected holonomies and marked discrepancies are independent Haar. For a selected face, the two spatial links came from different copies, so somewhere around the face two adjacent links came from different copies. At their common vertex a site gauge in just one input copy acts on exactly one incident factor of this product. Averaging it makes the product Haar. For a marked link the observed z came from the old selected field but the new selected link comes from the other field. An independent gauge there likewise makes the discrepancy Haar. Use disjoint vertices for all these averages. More explicitly condition on the old sign, generate z from the old selected field and independent heat, and average the input fields by independent Haar gauges **before** applying the map, generating z from the gauged input. The marked noises involve none of the face vertices. All other observation values are integrated out. This proof would fail if the pasted links were first aligned using the two fields jointly.

Put \(J_0(t)=\int e^{-tP(U)}dU\), \(P(U)=1-\operatorname{ReTr}(U)/2\), and define
\[
       \rho(\beta)=\frac{J_0(\beta/2)}{\sqrt{J_0(\beta)}},
       \qquad H(u)=\int\sqrt{K_u(U)}\,dU .
\]
At positive heat take
\[
        R=\exp\left(\tfrac\beta2\sum_{\rm selected}P_f\right)
                                     \prod_{\rm marked}K_u(D_e)^{-1/2}.
\]
Under \(\Pi\) the heat discrepancies are independent of the fields and each other, with density \(K_u\). Simultaneously softening the a faces gives
\[
 E_\Pi R\le
  [J_0(\beta/2)/J_0(\beta)]^a H(u)^b,\qquad
 E_{(T_I)_*\Pi}R^{-1}=J_0(\beta/2)^a H(u)^b .
\]
The first comparison follows from R552ch (1) with normalized weights. In detail, on each temporal step the electric convolution is a product over the spatial links. On every selected crossing the multipliers \(I_{l+1}(\beta)/I_1(\beta)\) only decrease at \(\beta/2\) by SEED4 §3. The convolutions commute with gauge projection. The common magnetic half multipliers preserve the resulting positive operator order \(0\le T_k\le T\) on that step. For period n, Schatten Hölder bounds the trace of the inhomogeneous product by \(\prod_k(\operatorname{Tr}T_k^n)^{1/n}\le\operatorname{Tr}T^n\) by eigenvalue monotonicity. Thus the selected faces need not lie on one step. Restoring their individual normalization factors gives the displayed bound.

By Cauchy–Schwarz with R and its reciprocal,
\[
        {\cal A}(\Pi,(T_I)_*\Pi)\le
                    \rho(\beta)^a H(u)^b .                        \tag{9}
\]
At zero heat use just the face factors when \(b=0\). When \(b>0\) an exact match in a marked discrepancy has full probability on one side and zero on the other.

Strict Cauchy–Schwarz gives \(\rho(\beta)<1\) for \(\beta>0\), and log convexity of \(J_0\) makes \(\rho\) nonincreasing. For positive u, TV of the heat law from Haar is at least \(e^{-3u/2}/2\) by the normalized fundamental trace. Hence \(H(u)\le\sqrt{1-e^{-3u}/4}\le\exp(-e^{-3u}/8)\) by the TV-affinity bound. In particular with
\[
 c(u)=\min(-\log\rho(1),e^{-3u}/8)
\]
the bound (9) is at most \(e^{-Nc(u)}\) for \(\beta\ge1\), also at \(u=0\).

Let M count the sum of menu sizes over elementary transitions in **one** run, including repetitions. At stationarity a union bound gives
\[
             E J_1J_2\ge1-4 M e^{-Nc(u)} .                         \tag{10}
\]
If both labels remain unchanged they agree. A menu may be chosen adaptively from a fixed counted list, with the source and image domination of (8) at each step. A history-dependent protocol that loses stationarity at an intermediate step is not covered.

At zero heat or \(u_0\), \(\log(1+M)=o(s^3)\) forces (2) to approach one. Even the fitted statistic in (3) then stays at least \(1-\eta-o(1)\), since its terms involving d can improve on (2) by at most \(G_U\). Uniformly for \(0\le u\le U\), \(e^{-3U}\ge c_0 s^{-3/4}\) for an absolute \(c_0>0\) by the formula for U and \(\beta\ge1\). Thus \(\log(1+M)=o(s^{9/4})\) suffices for the same raw-label failure throughout that interval. This obstruction does not apply to (5), which never changes J. Nor does it cover a joint buffer redraw during a label change, a transition on integrated variables, or all possible state-dependent partitions without a bound on their menu.

## Not done / not checked

**GAP:** Success of these sufficient tests on the running family remains open. The area estimate is about a conditional transition, with no lower bound on B or on a physical mass. The seven masks with common pins have no raw exchange estimate here. The cost of drawing good auxiliary trials, fitting a nonlocal force center and certifying the indicated averages remains open.

Keep \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed physical L and \(s=LM\) for the integer-length SEED2 invocation, using the actual issued coupling at each cutoff and returned volume. Combine the costs for the eight masks at the same regulators before applying the SEED2 criterion. Eventual inner success at frequently returned outer indices suffices under its further native matching, reconstruction, parity and divergence premises. Neither a single finite witness nor a separate frequent set for each mask supplies this.

## Resume here

For (3) investigate a label move that **integrates or redraws** the crossing buffer. The displaced plaquettes of §6 give a direct check of whether the repair changes the argument. For (5) the outstanding issue is a cheap nonlocal center with a paid error under the stated observation law. A fit to only a small neighborhood needs an additional cancellation mechanism in view of SEED5.
