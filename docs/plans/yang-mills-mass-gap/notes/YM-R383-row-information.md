# YM-R383 | Two observations of one spatial slice and a controlled heat transition

## Result

Use ordinary periodic fundamental \(SU(2)\) Wilson rings of even time period \(h=2r\ge4\), spatial sides \(2m\), probability Haar and unit round link metrics at coupling \(t>0\). Fix the spatial geometry and coupling in every transfer comparison. Write \(T\) for the positive projected transfer,
\[
       A=T/\|T\|,\qquad z_h=\log{\rm Tr}\,A^h,\qquad
       b=z_{h-2k}-z_h,\qquad 1\le k<r,\qquad c_*=1440\sinh 2 .
\]
Here \(b\ge0\). On the ring of period \(h\), let \(\rho\) be the distribution of the spatial orbit at Euclidean time zero. Let \(P_s\) be the pair law of this orbit before and after **stationary heat on all links** for duration \(s>0\). Use
\[
 \begin{gathered}
   q_s=\frac{dP_s}{d(\rho\otimes\rho)},\qquad
   I_s=D(P_s\Vert\rho\otimes\rho),\qquad
   v=\frac{c_*ts}{k^2},\\
   J_{1+\delta}(s)=
        \frac1\delta\int\log\left(\int q_s(x,x')^{1+\delta}
                                     d\rho(x')\right)d\rho(x)
                                  \qquad(\delta>0).
 \end{gathered}
\]
The latter is the **average** Rényi divergence of the actual stochastic heat rows. Full spatial observations without taking orbits also work. These quantities are distinct from the corresponding divergences for two Euclidean slices of one field.

Assuming the Gibbs trial estimates in YM-R366, the proposed stochastic heat comparisons are
\[
 \boxed{\begin{aligned}
   z_h&\le J_{1+\delta}(s)+[10+(1+1/\delta)v]b,\\
   R\le z_h\le2R,\quad
   v&\le1/\max(1,R),\quad I_s<R/20
                           \quad\Longrightarrow\quad b>z_h/88 .
 \end{aligned}}                                                       \tag{1}
\]
The entropy \(I_s\) is ordinary mutual information. With \(v\le\delta/(1+\delta)\) and \(J_{1+\delta}(s)\le R/2\), the first line gives \(b\ge z_h/22\) on the same stage. Section 5 gives a third test using only a tail at one threshold on a large set of anchors. The estimates have a common proof with a trial transition whose two endpoint fields each have the original law.

As a consequence the dyadic stages of YM-R377 work with **89 steps at every stage** under either test (1). At large \(R\), the Shannon test shortens the permitted stochastic time by order \(R\), corresponding to a factor of order \(\sqrt R\) in Euclidean distance. A direct binary test without controlling the transition can instead keep the original heat time at the cost of order \(R\) steps. The order \(1+\delta\) test costs a factor of order \(1/\sqrt\delta\) in distance for small \(\delta\). These are sufficient scales. Section 7 checks a limitation of the probability comparisons on an abstract refresh chain.

## Labels

**conjectured**. Paper implication from the Gaussian cut estimates and moment in YM-R366. The adjustment of the trial to the field marginal is proved here. The list of periods is that of YM-R377, and the comparison with decay of stochastic memory uses YM-R328 only in its stated scope. No numerical test, implementation, formal verification or physical gap assertion.

## Evidence

### 1. A trial with the exact field marginal

Write \(\mu\) for the full field law and \(X,Y\) for the spatial observations at Euclidean times \(0,r\). For the proof first keep spatial representatives and write \(\rho\) for their marginal. Quotienting later is allowed. Let \(U\) denote the original full field and \(y\) an external spatial label, with base law \(P=\mu\otimes\rho\). Let \(\ell_i(U,y)\) be the density of \(Y\) relative to \(\rho\) given the two spatial fields at \(i,-i\), a single field \(X\) at \(i=0\). In particular
\[
        \ell_0(U,y)=\frac{({\rm Tr}\,A^h) A^r(X,y)^2}
                                      {A^h(X,X)A^h(y,y)} .
\]
By the ordinary ring factorization the affinity of two such label rows is
\[
        F_h(x,x')=\frac{A^h(x,x')}{\sqrt{A^h(x,x)A^h(x',x')}} .
\]
It is strictly positive, at most one and invariant at either anchor under independent site rotations. Its integral against \(\rho\otimes\rho\) is \(a_\infty\le e^{-z_h}\) since the operator relative to \(\rho\) is unitarily equivalent to \(A^h/{\rm Tr}\,A^h\).

We will use a positive smooth \(g(U,y)\) such that
\[
 \boxed{\quad
     \int g(U,y)\,d\rho(y)=1,\qquad
     D(gP\Vert\ell_0 P)\le10b,\qquad
     \mathcal E(\sqrt g):=\int |d_U\sqrt g|^2dP
                             \le c_*t b/k^2 .
        \quad}                                                       \tag{2}
\]
Here the energy differentiates all original links and leaves \(y\) fixed.

For precision, use \(F(U,y)\) of YM-R366 Section 2, the noise average of log output likelihoods at the \(k\) separating Gaussian cuts with tent weights. This \(F\) is different from the kernel \(F_h\). Replace the scalar normalization in that note by
\[
           Z(U)=\int e^{F(U,y)}d\rho(y),\qquad g=e^F/Z(U).
\]
The Gaussian-cut likelihoods on the label at each fixed output integrate to one. By Jensen \(Z(U)\le1\). All these likelihoods are between positive finite bounds at each fixed geometry, and the averaged functions are smooth in the original coordinates. The law \(gP\) minimizes \(D(R\Vert P)-\mathbb E_R F\) among \(R\) with field marginal \(\mu\), by subtracting the nonnegative divergence to \(gP\). Its minimum \(\Delta=-\mathbb E_\mu\log Z\) satisfies \(0\le\Delta\le2b\) by the same trial \(\ell_k P\), which has exactly this marginal. This uses (4)–(5) of YM-R366.

There is a detail in the comparison with the actual label row. Use the moment bound \(\int e^{4F/3}\ell_0^{-1/3}dP\le e^{2b/3}\) from YM-R366 (5) by Jensen. Express the integral under \(gP\) and apply Jensen to the log. Then
\[
       2b/3\ge \mathbb E_{gP}\left[\tfrac43F-\tfrac13\log\ell_0
                                            -\log g\right]
             =\tfrac13 D(gP\Vert\ell_0 P)-\tfrac43\Delta .
\]
This avoids moving the variable normalizer outside the integral.

Finally the estimates through (10) of YM-R366 bound the score of the same fixed \(F\) in any smooth positive input \(R\), with cost \(D(R\Vert P)-\mathbb E_R F\). The directional derivative bound there gives
\[
       \tfrac14\int |d_U F|^2 g\,dP
                       \le 720\sinh(2)\,\frac{t}{k^2}\Delta .
\]
Indeed the two comparison reference laws remain \(P,\ell_k P\). The conditional divergences in the cut argument and the costs of the two end cuts use no special normalization of the input. At fixed \(U\), \(d_U\log g\) subtracts the \(g\,d\rho\) mean from \(d_U F\). This can only decrease the squared norm averaged over \(y\), proving (2). In particular a density with only overall integral one would not on its own suffice for the next step.

### 2. A stationary trial transition

Let \(\mathsf H_s=e^{-s\mathcal L}\) denote ordinary full-field heat, with generator \(-\mathcal L\) and Dirichlet form \(\int |du|^2d\mu\). Start \((U,y)\) from \(gP\). Hold \(y\) fixed and evolve the field with infinitesimal generator
\[
                      -\mathcal L+\nabla_U\log g\cdot\nabla_U .
\]
At each \(y\) the reversible field density is proportional to \(g(\cdot,y)\) relative to \(\mu\), by integration by parts. At fixed geometry all coefficients are smooth on a compact product and \(g\) is bounded away from zero. Thus the joint law \(M\) of the starting field \(U\), final field \(V\) and common label \(y\) has the same marginals \(gP\) at both ends, and both fields separately have marginal \(\mu\). We need the endpoint entropy bound
\[
              D\big(M\,\Vert\,g(U,y)P(dU,dy)\mathsf H_s(U,dV)\big)
                             \le s\mathcal E(\sqrt g)\le v b .       \tag{3}
\]

Here is a direct proof of the factor in (3). Take a smooth real test \(f(U,V,y)\). At fixed initial \(U,y\), set
\[
       \psi_a(W)=\log\mathsf H_{s-a}\big(e^{f(U,\cdot,y)}\big)(W),
                              \qquad 0\le a\le s .
\]
Then \(\partial_a\psi_a=\mathcal L\psi_a-|d\psi_a|^2\). Under the trial evolution, the derivative of its mean adds the trial generator, leaving the mean of
\[
         -|d\psi_a|^2+d_U\log g(W,y)\cdot d\psi_a
                                  \le \tfrac14|d_U\log g(W,y)|^2.
\]
The derivative notation on \(g\) means the field variable, evaluated at \(W\). Integrate in \(a\) and then over the starting law. Stationarity bounds
\[
   \mathbb E_M f-
      \mathbb E_{gP}\log\mathsf H_s(e^{f(U,\cdot,y)})(U)
                                      \le s\mathcal E(\sqrt g).
\]
By Jensen the same upper bound holds with the log outside the second expectation. Taking the supremum gives (3). Indeed the entropy variational formula follows by subtracting the divergence to the exponentially tilted reference. Smooth tests suffice by uniform approximation of continuous tests and regularity of probabilities on the compact product, or by taking the smooth log density ratio at this positive time.

Let \(M_s\) denote the projection of \(M\) onto the two spatial observations. We now allow the orbit observations and write \(\rho\) for their law. Projecting (3) and using the unit label normalization at each starting field gives
\[
       D(M_s\Vert P_s)\le v b,\qquad
       (M_s)_1=(M_s)_2=\rho .                                      \tag{4}
\]
There is no \(10b\) term in (4).

For a second comparison, in the reference of (3) replace \(g(U,y)\) by
\[
                     G=\sqrt{\ell_0(U,y)\ell_0(V,y)} .
\]
Use \(D(P_1\Vert R)=\int\log(dP_1/dR)\,dP_1\) also for a finite positive reference \(R\). This equals the divergence to the normalized law minus \(\log R(1)\), so data processing remains valid. The change in divergence under \(M\) is \(D(gP\Vert\ell_0P)\), by the common endpoint laws. In the new reference the \(y\) integral is \(F_h(X(U),X(V))\). Therefore
\[
 \boxed{\qquad
 D(M_s\Vert P_s)+\mathbb E_{M_s}[-\log F_h]
        =D(M_s\Vert F_h P_s)\le (10+v)b .
                 \qquad}                                            \tag{5}
\]
Gauge invariance of \(F_h\) makes the same identity valid on the quotient. No conditional heat at a prescribed spatial field is being substituted for the ordinary endpoint experiment.

### 3. Rényi orders tending to one

Change the reference in (5) from \(F_h P_s\) to \(F_h(\rho\otimes\rho)\). Its mass is \(a_\infty\), so
\[
       z_h\le -\log a_\infty
              \le (10+v)b+\mathbb E_{M_s}\log q_s .
\]
The first marginal of \(M_s\) is exactly \(\rho\). At fixed first observation \(x\), use the entropy variational inequality for the test \(\delta\log q_s(x,\cdot)\) against the \(P_s\) conditional law, then integrate over \(x\). The conditional divergences sum to \(D(M_s\Vert P_s)\). This gives
\[
       \mathbb E_{M_s}\log q_s
               \le J_{1+\delta}(s)+\frac1\delta D(M_s\Vert P_s).
\]
Together with (4) this proves the first line of (1). Every moment here is finite at each fixed geometry and positive heat time, by the smooth positive heat kernel and projection. No uniform likelihood bound has been used.

Jensen gives \(J_{1+\delta}(s)\le D_{1+\delta}(P_s\Vert\rho\otimes\rho)\), the latter taking the log after both integrations. Thus the joint divergence also suffices. One can exploit both exact marginals by replacing \(J_{1+\delta}\) with the infimum over bounded real slice functions \(a,c\) of
\[
  \int (a+c)d\rho+
      \frac1\delta\log\int
               \exp\big(\delta[\log q_s(x,x')-a(x)-c(x')]\big)
                                                    dP_s(x,x').
\]
Apply the same variational inequality to the centered test. Choosing \(c=0\) and \(a\) equal to the row divergence recovers \(J_{1+\delta}\). Taking \(M_s=P_s\) in this particular variational inequality shows that the infimum is at least \(I_s\).

For comparison, direct Hölder applied to \(\int F_h q_s\,d\rho\,d\rho\) gives only
\[
      -\log\mathbb E_{P_s}F_h
         \ge \frac{\delta}{1+\delta}
                  [z_h-D_{1+\delta}(P_s\Vert\rho\otimes\rho)] ,
\]
because every positive power of \(F_h\) of order at least one integrates to at most \(e^{-z_h}\). When \(\delta\) is small this would cost order \(1/\delta\) steps for a fixed multiplicative reduction at \(v=1\). Using (1) instead allows a fixed number of steps at \(v=\delta/(1+\delta)\). There is no free passage to \(\delta=0\) in the latter estimate.

### 4. Shannon information and the cost of moving the field

For the first elementary comparison draw a Bernoulli output with success probability \(F_h(x,x')\) under either pair law. Data processing gives
\[
       I_s\ge {\rm kl}\big(\mathbb E_{P_s} F_h,a_\infty\big),
\]
where \({\rm kl}\) is binary relative entropy. We have \(\mathbb E_{P_s} F_h\ge e^{-(10+v)b}\) by normalizing the reference in (5). This is also YM-R366 (1).

Suppose \(R\le z_h\le2R\) and \(b\le z_h/88\). If \(v\le1\), the Bernoulli means satisfy \(a:=\mathbb E_{P_s}F_h\ge e^{-z_h/8}\) and \(a_\infty\le e^{-z_h}\). For \(z_h\le1\), using relative entropy at least the full squared Hellinger distance gives
\[
    I_s\ge(\sqrt{1-a_\infty}-\sqrt{1-a})^2
        \ge(\sqrt{z_h/2}-\sqrt{z_h/8})^2=z_h/8 .
\]
The distance inequality follows by Jensen for the log of the root likelihood ratio. For \(1\le z_h\le2\) we have \(a\ge3/4\). For \(2\le z_h\le4\) we have \(a\ge1/2\). In both cases
\(I_s\ge a z_h-\log 2>z_h/20\), using \(\log 2<0.7\).

For larger \(z_h\) the mean \(a\) alone can be too small. Use the event
\[
            E=\{F_h\ge e^{-z_h/2}\},\qquad
                (\rho\otimes\rho)(E)\le e^{-z_h/2}.
\]
By (5), \(M_s(E)\ge 1-2(10+v)b/z_h\ge3/4\) for \(v\le1\). To transfer this lower bound to \(P_s\), recall that two probabilities giving event masses \(p,q\) have divergence at least \(2(p-q)^2\). This follows by binary data processing and the second derivative \(1/[p(1-p)]\ge4\) at fixed \(q\). At \(v\le1/\max(1,R)\) we have \(v b\le1/44\). Hence by (4)
\[
                  P_s(E)\ge 3/4-1/\sqrt{88}>5/8 .
\]
For \(z_h\ge4\) binary data processing on \(E\) gives
\(I_s\ge (5/16) z_h-\log2>z_h/20\). This proves the Shannon implication of (1), including the small stages.

If only the original Bernoulli experiment is used, \(v=1\) and \(I_s<R/20\) still imply
\[
                        b>\min(1,z_h)/88 .
\]
Indeed for \(z_h\ge1\) the opposite premise gives \(a\ge e^{-1/8}\ge7/8\), and for smaller values use the first distance estimate above. A dyadic stage \([R,2R]\) can thus use \(\lceil 88\max(1,R)\rceil\) steps without the controlled transition. The controlled comparison improves the distance budget when many stages must be covered.

### 5. A truncated likelihood test and exceptional anchors

For \(R\ge11\), fix any good anchor set \(G_0\) with \(\rho(G_0)\ge7/8\). The following test also forces \(b>z_h/88\) when \(R\le z_h\le2R,\ v\le1\),
\[
       P_s\{(x,x')\in G_0^2,\ \log q_s(x,x')>R/4\}
                         <\tfrac18 e^{-vR/22}.                     \tag{6}
\]
To verify the direction, suppose \(b\le z_h/88\). The two exact marginals give \(M_s(E\cap G_0^2)\ge1/2\). For any event of trial probability \(p\ge1/2\) and actual probability \(q\), (4) gives
\[
           p\log(1/q)-\log2\le v b,\qquad
                    q\ge\tfrac14 e^{-2v b}\ge\tfrac14e^{-vR/22}.
\]
On \(E\) with \(\log q_s\le R/4\), actual mass is at most \(e^{-R/4}\) by the product estimate in Section 4. At \(R\ge 11,\ v\le1\) this is at most \(\tfrac18e^{-vR/22}\), since \((1/4-1/22)11>3\log 2\). This proves (6). For smaller stages use (1). No control on the size of a likelihood beyond the single tail threshold is required. In particular even an unbounded sequence of higher moments would not contradict this test.

### 6. Period allocations and earlier memory estimates

Use \(R_j=2^j/40\) through \(j=J\) with \(R_J\ge Z_*\ge1/40\) as in YM-R377, where \(Z_*\) bounds \(z_h\) for \(m/2\le h\le m\). Use positive weights of sum at most one and take \(d=89\),
\[
        k_j=\left\lfloor m w_j/(4d)\right\rfloor,\qquad
        h_{\rm start}=m-2d\sum_j k_j,\qquad
        s_j=v_j k_j^2/(c_* t).
\]
Require \(m w_j\ge8d\), an even final \(m\), and \(h_{\rm start}\ge2\). Start at that period and add \(2k_j\) exactly \(d\) times for each stage in descending \(j\). Test each new period, with only its own stationary pair law. Sufficient choices are

* \(v_j=1/\max(1,R_j)\) and \(I_{s_j}<R_j/20\).
* \(v_j=\delta_j/(1+\delta_j)\) and \(J_{1+\delta_j}(s_j)\le R_j/2\), with \(\delta_j>0\).
* \(v_j=1\) and (6) for \(R_j\ge11\), using one of the preceding tests at the smaller stages.

They can be combined at different stages. Whenever \(z_h\in[R_j,2R_j]\) they imply \(z_{h-2k_j}>(89/88)z_h\). Since \(z_h\) decreases with the period and \(89\log(89/88)> \log 2\), each stage beginning at or below \(2R_j\) ends below \(R_j\). At the last stage \(K_m=2z_m-z_{2m}<1/20\). For the elementary Shannon alternative use \(d_j=\lceil88\max(1,R_j)\rceil\) in place of \(d\) in both the counts and the allocations. The strict additive drop in Section 4 then suffices.

For \(m=LM\) with the bounded physical reference of YM-R377 Section 5, the top threshold is \(O(1+L^3)\). When \(v_j\) is fixed, the stochastic time is of order \(m^2 w_j^2/t\), with the finite constants and rounding above. For \(0\le\alpha\le1\) one can assign \(v_j\) of order \((1+R_j)^{-\alpha}\) using the Rényi test, with Shannon available at \(\alpha=1\). To see the range, when \(0<\alpha\le1\) choose weights equal to half of each of the following two schedules added together,
\[
      \frac{(j+1)^{-2}}{\sum_{i=0}^J(i+1)^{-2}},\qquad
      \frac{(1+R_j)^{\alpha/2}}{\sum_{i=0}^J(1+R_i)^{\alpha/2}} .
\]
The second denominator is at most \(C_\alpha(1+R_J)^{\alpha/2}\) by the geometric growth of the thresholds. Thus for each fixed eligible \(L\) and sufficiently fine meshes the test times are at least a constant times
\[
                     \frac{M^2}{t}L^{2-3\alpha}
\]
uniformly in the stages for large \(L\). At each fixed small stage they are of order \(L^2M^2/t\) by the first schedule. In particular orders \(1+\delta_j\) with \(\delta_j\) of order \((1+R_j)^{-2/3}\) can keep a common positive multiple of \(M^2/t\) even at the top stage. The pure Shannon choice only guarantees a multiple of \(M^2/(Lt)\) there. At \(\alpha=0\) one can use the first schedule alone, with minimum time of order \(m^2/[t(J+1)^4]\). The elementary Shannon choice with \(d_j\) of order \(R_j\) at large \(R_j\) would require reserving a factor \(R_j^2\) in time instead of \(R_j\). These estimates describe the selected times. There is no presumption of a Markov semigroup on the observed slice alone.

The hard band of YM-R377 tests a finite range of energies, even if higher energies have large multiplicity. The present tests use dependence of two observations and do not count any rank. In particular they need some quantitative smallness at **every** low stage. At \(R_0=1/40\) the Shannon threshold is \(1/800\) nats and the mean-row Rényi threshold is \(1/80\). An absolute constant of arbitrary size will not suffice there.

For the matching aspect ratio \(h=m\), the Shannon information on the spatial orbit is at most \(J_{\{0\}}(s)\) in YM-R328 (2) by projecting both observations. Indeed a final independent gauge averaging has no effect on orbit observations, and the initial layer of that bound contains the spatial links. Its conditional estimate at \(t s\ge l^2\) for an allowed integer scale \(l\) is \(C(2m)^3\log t/l^3\). At \(l\) of order \(t^{1/4}\) and \(t\asymp\log M\), even if those local inputs hold, this bound grows with the mesh at fixed \(L\). It does not give the absolute small-stage thresholds. Its statement for the matching aspect ratio also does not by itself apply to every other period of this list. There is no inference from that ordinary information estimate to the positive-order moment or exceptional-set tests above.

### 7. A limit of the endpoint comparisons

Here is a finite control for the use of (4)–(5) alone. It tests whether one can omit the shorter Shannon time while retaining a **fixed fractional** transfer drop. It does not use a Wilson field or assert the existence of its Gaussian-cut trial.

Let \(R\to\infty\). Choose \(h\) divisible by four, \(k=h/4\), and \(n=\lceil e^{3R/2}\rceil\). The period may grow with \(R\). On \(n\) states with uniform measure take
\[
            T=\Pi+\lambda(I-\Pi),\qquad
            \lambda=e^{-g/h},\qquad 1\ll g=o(R),
\]
where \(\Pi\) averages over the states. Here \(g\) denotes a scalar parameter. The stochastic transfer is strictly positive with positive spectrum. Directly
\[
          z_j=\log(1+(n-1)e^{-gj/h}),\qquad
          z_h\sim3R/2,\qquad b=z_{h-2k}-z_h\sim g/2=o(R).
\]
In particular \(R\le z_h\le2R\) eventually. Also \(b\ge kg/h\) for large \(R\), since on \([h-2k,h]\) the absolute derivative of the real extension is at least \(g/(2h)\).

On the whole stationary ring take a reversible stochastic evolution refreshing the entire configuration from its law at rate \(c_*tg/h^2\). The initial state persists without a refresh with probability
\(p=e^{-c_*tgs/h^2}=e^{-vg/16}\).
The observed pair has density
\[
                     q_s(x,x')=1-p+p n{\bf1}_{x=x'}
\]
relative to the uniform product. For the trial \(M_s\) take identical endpoints, each uniform. Its divergence to the actual pair law is at most \(-\log p=vg/16\le vb\) for large \(R\), since the pair law dominates \(p M_s\). The normalized opposite affinity equals one on its diagonal, so the very same bound applies to (5). Thus these two endpoint estimates both hold. On the other hand
\[
               I_s\le p\log n,\qquad
               J_{1+\delta}(s)
                    \le\frac1\delta\log(1+p(n^\delta-1)).
\]
The first inequality follows by revealing the independent retention flag. For the second use convexity of the power \(1+\delta\) on the mixture in each row. All row divergences here are identical.

Suppose \(0<v\le1\) and \(vR/(1+\delta R)\to\infty\), allowing \(\delta=0\) to test Shannon information alone. Choose
\[
                    g=\sqrt{R(1+\delta R)/v}.
\]
Then \(g\to\infty,\ g/R\to0\) and \(vg/(1+\delta R)\to\infty\). Thus \(I_s/R\to0\). For positive \(\delta\),
\[
         \frac{J_{1+\delta}(s)}R
             \le p\,e^{\delta\log n}\frac{\log n}R\longrightarrow0 ,
\]
using \(e^x-1\le x e^x\) and the dominance of \(vg\) over \(1+\delta R\). Consequently (4)–(5) alone do not permit an unbounded increase of \(v\) above the order \(1/R+\delta\) while still forcing a uniform positive lower bound on \(b/R\) from a small fixed fraction of \(R\) in the information test. This is the scale of the better of (1)'s two choices at small \(\delta\), since \(I_s\le J_{1+\delta}(s)\) by Jensen. The global refresh has jumps and is nonlocal. This control does not test an implication exploiting more of the Wilson geometry or the stationary trial dynamics. YM-R306 gives a different obstruction involving simultaneous label lifts and a metric graph heat.

## Not done / not checked

GAP: The Gaussian-cut energy and moment bounds are separate inputs. No useful estimate on the required stationary heat observations or their tails at physical widths has been proved here. A list with a reference also needs the stated bound on the smaller geometry. These are conditional comparisons for the finite transfer criterion, with no claim of a continuum construction or a physical mass gap.

## Resume here

Verify first the normalization in (2) at every original field and the difference between the two costs (4) and (5). Check the row-wise reference in Section 3, then test which of the proposed dependence bounds could be established on the selected periods. The shortest heat times and the absolute errors on the last stages are separate requirements.
