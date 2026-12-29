# YM-SEED71qvzu. A mixed observation window for the physical thermal test

## Result

Keep the spatial cube of side \(2m\) and the same Wilson coupling at every power of the transfer. Use \(T_{\mathcal G}\) on the full physical sector, or on the part even under a half translation as in SEED71qvzp. Set
\[
     \lambda=\|T_{\mathcal G}\|,\quad u_i=\lambda_i/\lambda,\quad
     M_h=\sum_i u_i^h=1+S_h^{\mathcal G},\quad p_i=u_i^m/M_m,\qquad
     \zeta=1-\sum_i p_i^2=1-e^{-K_m^{\mathcal G}} .
\]
The sums count multiplicity and \(u_1=1\). Take \(m\ge 2\). Use the two spatial cuts of the **same period-m ring** separated by \(\lfloor m/2\rfloor\). The projection, when used, is included in their positive joint density (1).

Observe each cut by the same nested experiment, independently on the two sides. Denote its two levels by 0 and 1, with 0 recoverable from 1. Write \(H_{ab}\) for the chi-square divergence of the observed joint law at levels a,b from the product of its marginals. Set
\[
                 H_{\rm win}=H_{11}-H_{10}-H_{01}+H_{00}.
\]
With \(e_0,e_1\) the discarded feature costs of (2) below,
\[
 \boxed{\displaystyle
   (\zeta-e_0-e_1)_+^2
       \le(\zeta^2+\zeta/2)\ H_{\rm win},\qquad H_{\rm win}\ge0 .} \tag{A}
\]
This tests correlations carried by **both** increments. It removes the parts already observable at the low level of either side. The inequality also gives an instantaneous signed covariance test under Gaussian observation.

**A high level using the trial.** One can observe just the output after k steps of the trial transition \(P_v\) of §3 starting at the cut. The observation cost satisfies
\[
  \boxed{\displaystyle e_1\le
   2\left[1-L^{-2k}\frac{M_{m+2k}}{M_m}\right]
      \le 4k\left(\log L+\frac{2}{m}\log\frac{M_{m/2}}{M_m}\right).}  \tag{B}
\]
There is no volume factor. The scale \(L=\sup(Tv/v)/\ell\) is that of SEED71qvzp, with \(0<\ell\le\lambda\). In particular the earlier shorter-time budget \(\log M_{m/2}=o(m^{1/4})\) of SEED71qvzt (11) and \(L^m=1+o(1)\) allow \(k=\lfloor m^{3/4}\rfloor\). The first bound only needs the normalized trace ratio at two nearby times. At the bottom of the experiment a constant observation gives zero cost.

Without a trial one can instead use a Gaussian channel at both levels with parameters \(0<a<b\). Section 4 gives
\[
            e_0\le CNa^4/\beta^2+CN^2a e^{-c/a},\qquad
            e_1\le288\beta N/b                                     \tag{C}
\]
for \(m\ge\max(4,\beta)\), \(\beta\ge1\) and \(0<a\le c_0\), where \(N=(2m)^3\).

**Threshold.** With \(e_0+e_1=o(1)\), sufficient tests on the same comparison family are
\[
 \begin{array}{ll}
  \limsup H_{\rm win}\le1/9 &\text{full physical sector},\\
  \limsup H_{\rm win}\le1/17&\text{sector even under the half translation}.
 \end{array}                                                       \tag{D}
\]
Indeed (A) gives \(\limsup\zeta\le1/16\) or \(1/32\), respectively. In the first case \(\limsup K_m\le\log(16/15)<.0648\). In the second, \(p_1\ge1-\zeta\) and \(2p_1(1-p_1)\le\zeta\) give \(\limsup S_m^{\mathcal G}<.0164\). Apply SEED71qvzn (2) and \(K_m\le 2\log(1+S_m)\) to get the full gate in SEED71qvzo. Neither bound in (D) is proved here on a physical family.

## Labels

**Conjectured** pending independent review. **Source-claims** for the transfer and the downstream implications. An author-side parallel calculation supplied the mixed rectangle estimate and the Gaussian endpoint analysis. Independent paper checks covered (A)–(D), including the normalization and the channel cost. A second reader supplied the trimming argument in §6. The trial observation in (B) uses normalized transfer eigenfunctions even when v is only a supersolution.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzp-pair-heat SEED71qvzo-mixed-transverse-entropy SEED71qvzn-diagonal-sectors SEED71qvzt-seven-spin SEED41e-odds R13-boundary-information R552y-marked-cuts R552v-seam-response
do
    git show f816fd897:"$N/YM-$f.md" | grep -n '^#'
done
~~~

R13 uses the mutual information of the entire pair of opposite cuts. R552y uses two Gaussian observations with a marked Gram, and R552v uses the coupling of two observations in a log partition function. Here the rectangle is taken on chi-square against **independent marginals** of the unmarked pair.

### 1. Exact finite observations

Write \(T=T_{\mathcal G}\) in the rest of the proof, extending by zero on the orthogonal complement. The kernel is positive even when projected since projection averages positive kernels. For \(h=\lfloor m/2\rfloor,\ Z=\operatorname{Tr}T^m,\ C=T^m\), set
\[
       \mu(x)=C(x,x)/Z,\qquad
       R(x,y)=\frac{T^h(x,y)T^{m-h}(y,x)}{Z\mu(x)\mu(y)} .         \tag{1}
\]
Here \(\mu\) is a density on raw spatial Haar, and R is the joint density relative to the two independent copies of that marginal. One may project on both arcs, with independent translation insertions at the seams. In the unprojected physical problem the original Wilson law gives (1) directly.

Use real Haar-orthonormal eigenfunctions \(\psi_i\) for the positive eigenvalues of T. Define a unit vector \(V\) and its unit-norm symmetric tensor by
\[
         V_i(x)=\sqrt{p_i}\,\psi_i(x)/\sqrt{\mu(x)},\qquad
         F_x=V(x)V(x)^T.
\]
Then \(E_\mu F_X=\operatorname{diag}(p)\). For nested observation sigma fields \(\mathcal O_0\subset\mathcal O_1\) of one copy (including its randomization), put
\[
      \Delta=E[\cdot\mid\mathcal O_1]-E[\cdot\mid\mathcal O_0],
\quad e_0=E\|E[F\mid\mathcal O_0]-EF\|_{\rm HS}^2,\quad
      e_1=E\|F-E[F\mid\mathcal O_1]\|_{\rm HS}^2 .                 \tag{2}
\]
By orthogonality \(E\|\Delta F\|_{\rm HS}^2=\zeta-e_0-e_1\). Under the independent reference, the two projections commute and every observed density ratio is the respective conditional expectation of R. In particular
\[
            H_{\rm win}=\|(\Delta\otimes\Delta)(R-1)\|_2^2 .
\]

For \(d_i=\Delta(V_i^2)\), \(o_{ij}=\Delta(V_i V_j)\), expansion of (1) shows that the operator with the last projected kernel is
\[
        D+O=\sum_i d_i\otimes d_i/p_i+
                 \sum_{i<j} w_{ij}o_{ij}\otimes o_{ij},
\quad
        w_{ij}=p_i^{h/m-1}p_j^{-h/m}+p_j^{h/m-1}p_i^{-h/m}
                        \ge2/\sqrt{p_ip_j} .
\]
These are positive operators, so \(H_{\rm win}\ge\|D\|_{\rm HS}^2+\|O\|_{\rm HS}^2\). There is no parity restriction on m. The positive expansions are trace class at fixed cutoff. Indeed on the diagonal before projection the sum is \(R(x,x)\), bounded by positivity of the continuous marginal on a compact space and the continuous positive transfer powers. Their positive spectral expansions hold on the diagonal by the continuous positive kernel theorem, or directly by factoring each power and using Parseval on its kernel rows.

### 2. The thermal weight

The Gram matrix \(C'_{ij}=\langle d_i,d_j\rangle/\sqrt{p_i p_j}\) annihilates the unit vector \(\sqrt p\), since \(\sum_i d_i=0\). Write E for projection onto its orthogonal complement. Then
\[
 \sum_i\|d_i\|^2
 =\operatorname{Tr}\big(E\operatorname{diag}(p) E C'\big)
 \le \|E\operatorname{diag}(p)E\|_{\rm HS}\,\|D\|_{\rm HS}.
\]
The compressed diagonal has trace \(\zeta\), hence Hilbert–Schmidt norm at most \(\zeta\). Its exact squared norm is \(\sum p_i^2-2\sum p_i^3+(\sum p_i^2)^2\). Also
\[
  2\sum_{i<j}\|o_{ij}\|^2\le
    \left(\sum_{i<j}4/w_{ij}^2\right)^{1/2}
    \left(\sum_{i<j}w_{ij}^2\|o_{ij}\|^4\right)^{1/2}
                        \le\sqrt{\zeta/2}\,\|O\|_{\rm HS}.
\]
Add and apply Cauchy to obtain (A). The two exact coefficients in this proof may also be used instead of their upper bounds.

**Sharpness in a finite positive example.** For \(m=2\) let \(p=1-q,\ 0<q\le1/100\), \(a=pq\) and \(v=4a^2/(1+4a)\). On three atoms let \(Y=0\) or \(Y=\pm\sqrt{q+v/q}\) with symmetric signs and total nonzero probability \(q/(q+v/q)\). Use its law as reference. Then \(V=(\sqrt{1-Y^2},Y)\) is unit, its uncentered second moment is \(\operatorname{diag}(p,q)\), and \(\operatorname{Var}(Y^2)=v\). Choose T with normalized eigenfunctions \(V_1/\sqrt p,V_2/\sqrt q\) and eigenvalues \(\sqrt p,\sqrt q\). The kernel is strictly positive because \(Y^2\le5q\) and \((1-5q)/\sqrt p>5\sqrt q\). Its \(m=2\) marginal is the reference. With level 0 empty and level 1 exact, D and O are orthogonal by symmetry and
\[
           H_{\rm win}=(v/a)^2+4(a-v)^2/a
                     =4a/(1+4a),\qquad \zeta=2a .
\]
Thus (A) is attained. This is a finite transfer example outside the Wilson family.

### 3. Coarsening through positive trial transitions

Take the trial v of SEED71qvzp with
\(d=Tv/v,\ d\le\lambda L,\ \pi_v=d v^2/\langle v,Tv\rangle\).
Here \(\pi_v\) also denotes its density. The reversible transition \(P_v f=T(vf)/(Tv)\) has nonnegative spectrum. For the orthonormal \(w_i=\psi_i/\sqrt{\pi_v}\), conjugation to Haar gives
\[
 \langle w_i,P_v w_i\rangle_{\pi_v}
       =\langle d^{-1/2}\psi_i,Td^{-1/2}\psi_i\rangle
       \ge\lambda_i\langle\psi_i,d^{-1/2}\psi_i\rangle^2
       \ge u_i/L.                                                 \tag{3}
\]
Only an upper bound on d was used, even if the trial is very uneven.

Let \(z_i=\sqrt{p_i}\,w_i\). Then \(\mu=\pi_v\|z\|^2\) and \(F=zz^T/\|z\|^2\). For any nonzero predicted vector \(\hat z\), write \(F_{\hat z}\) for the corresponding orthogonal rank-one projection. Pointwise,
\[
   \|z\|^2\|F-F_{\hat z}\|_{\rm HS}^2
      =2\|(I-F_{\hat z})z\|^2\le 2\|z-\hat z\|^2 .
\]
At \(\hat z=0\) choose any fixed unit direction. Consequently for any upper observation channel used on \(\mu\), the same channel used on \(\pi_v\) gives the bound
\[
             e_1\le 2\sum_i p_i
                 \big(1-\|E_{\pi_v}[w_i(X)\mid\mathcal O_1]\|^2\big). \tag{4}
\]
Indeed use the latter conditional mean of z as predictor, then integrate the pointwise inequality. The observed chi-square terms still use \(\mu\).

Apply (4) to the output after k transitions. The expectation in (4) is then \(P_v^k w_i\). Its squared norm is at least \((u_i/L)^{2k}\) by (3) and spectral Jensen. This proves the first part of (B). For the second part use \(1-e^{-t}\le t\) and
\[
                 \sum_i p_i(-\log u_i)
                    \le \frac{2}{m}\log E_p u_i^{-m/2}
                       =\frac{2}{m}\log(M_{m/2}/M_m).
\]
The argument includes the vacuum i equal to one. The feature predictor is used only for the inequality. Generating the upper observation itself needs v and the positive transition, and can in particular use the trial of SEED71qvzp §4. It does not ask for the original eigenvectors.

A related channel stops at a Gaussian midpoint after k transitions. For the final step use the aligned transition and the Gaussian factorization of SEED71qvzp (3). The conditional expectation of \(w_i\) given the preceding raw endpoint is \(P_v^k w_i\), an invariant function. The resulting norm squared in (4) is \(\langle w_i,P_v^{2k+1}w_i\rangle\) by that factorization, since the aligned and projected transitions agree on this sector. This proves the first bound of (B) with \(2k\) replaced by \(2k+1\).

### 4. Independent Gaussian observations

Take \(W_t=tX+B_t\) with \(B_t\) standard Brownian motion on the \(12N\) real link coordinates, independent of X. The channel up to t has sufficient statistic \(W_t\), because \(|X|^2=3N\) and its likelihood relative to independent Brownian motion is
\(\exp(W_t\cdot X-3Nt/2)\). Use independent motions on the two sides.

**Upper omission.** At time b normalize each link of \(W_b\) to a unit quaternion \(\widehat X_e\). This product transition is symmetric on Haar by rotation symmetry. Its conditional mean is \(\alpha X_e\), with
\(1-\alpha\le8/b\), by the chord bound of twice the noise norm for the normalized \(X_e+G_e/\sqrt b\). For even m, the conditional density of the middle slice given X in the ring is \(T^{m/2}(X,z)^2/C(X,X)\). For odd \(m=2h+1\), factor the opposite central step by the positive Gaussian midpoint, so the half kernel is \(T^h a J_{\mathcal G}^*\) with \(J_{\mathcal G}^*J_{\mathcal G}\) the projected electric convolution. Indeed integrating the product of two Gaussian half densities gives the full electric Gaussian with a constant normalization. Group projection on the raw side is averaging by isometries, preserves positivity and commutes with the magnetic half weight a. This gives the same square formula for the central Gaussian conditional, now relative to Lebesgue. The scalar normalization cancels.

Consequently the squared affinity of the two middle laws at \(x,x'\) is \(C(x,x')^2/(C(x,x)C(x',x'))=\langle F_x,F_{x'}\rangle\). Thus
\[
       e_1\le E\|F_X-F_{\widehat X}\|^2
        \le 2 E\,D_{\rm KL}(K_X\|K_{\widehat X}).
\]
Here \(K_x\) is the full remaining ring law evaluated at the **raw pin** x. Use \(1-\mathrm{Aff}^2\le D_{\rm KL}\) and data processing. The remaining field includes site gauges and the optional translation choices implementing seam projection, and on odd rings the midpoint augmentation of the opposite electric step away from X. Use the same latent Haar sewings at the two evaluated pins.

In the averaged log ratio, \(E[\log\mu(\widehat X)-\log\mu(X)]\le0\) by symmetry of the predicting kernel and monotonicity of log, integrating first against Haar. For \(m\ge4\), only the six temporal faces per site incident to X and three magnetic faces there contribute to the remaining difference. The full ring has magnetic price once per slice. The conditional expectation under the independent link noises multiplies each real face trace involving X by \(\alpha\) or \(\alpha^4\), respectively. Gauge and translation insertions preserve the same incidences. The price is at most
\(\beta N[6(1-\alpha)+3(1-\alpha^4)]\le144\beta N/b\). This proves the upper omission in (C).

**Low omission.** Let \({\cal C}\) be the site-gauge orbit of X. It determines F. By the Hilbert triangle inequality and Pinsker,
\(e_0\le2I({\cal C}; W_a)\).
For a fixed representative x define
\[
 {\cal Z}_x(H)=\int\exp\!\left[\sum_e H_e\cdot(gx)_e\right]\,dg,
             \qquad f_e^x(H)=\partial_{H_e}\log{\cal Z}_x(H) .
\]
Under the orbit conditional law g has product Haar before tilting. For every t the derivative of this information is at most
\[
                  \tfrac12\sum_e E|f_e^X(W_t)-f_e^1(W_t)|^2,      \tag{5}
\]
where 1 denotes the identity configuration.
 Indeed the derivative equals the same expression with \(f^1\) replaced by the posterior mean at the unconditional prior. Differentiate the expected log Gaussian likelihood ratio using the true observation drift X. For each prior the log density process relative to Brownian motion has differential \(b_t\cdot dW_t-|b_t|^2dt/2\) with \(b_t\) its posterior mean. This follows from differentiation of the exponential mixture. Conditional expectation gives the squared difference formula, then least squares gives (5).

Here is a local estimate for (5). We give details since using just the total Gaussian channel information would only give a bound of order Na. Work first at \(\max_e|H_e|\le\epsilon\) with a small absolute \(\epsilon\). In the Taylor expansion of \(f_e^x\), a term of degree k has connected edge support together with e, total size at most \(k+1\). There are at most \(C^{k+1}\) such coordinate monomials, each with coefficient bounded by \(C^{k+1}\), uniformly even when the link coordinates of x are complex and bounded by two.

To see the uniform convergence, expand each edge as one plus
\(\exp[H_e\cdot(gx)_e]-1\), continuing the quaternion products real-linearly in x to complex coordinates. A connected set of n chosen edges gives an integrated weight bounded by \((C\epsilon)^n\) on a fixed small complex polydisk. Disjoint components factor if they share no vertex. The number of connected sets of n edges containing a specified vertex is at most \(6^{2n}\) by a walk along doubled edges. The ratio of the partition function to that with a vertex removed differs from one by at most \(1/2\), by induction on vertex number. Indeed sum over connected components containing that vertex, using the ratio bound on the smaller graph to pay at most \(2^n\) for deleting the other vertices of a component. The resulting geometric series is small. For the log terms involving e we may subtract the log partition function without its tail vertex. The bounded log ratio now gives the coefficient estimate by Cauchy, with the derivative factor \(k+1\) absorbed. Disconnected supports vanish by restriction to their edges and factorization before taking the log. The monomial count follows by distributing \(k+1\) degrees in at most \(4(k+1)\) coordinates for each connected set.

Each such coefficient is invariant under site gauges of x alone. On a tree it is independent of x, so the difference from the identity starts at \(k=3\) by the spatial girth. For a connected support, gauge fix a spanning tree. At the identity in the other links, all first tangential derivatives vanish, since each derivative would be a common-conjugation invariant linear function on imaginary quaternions. The Hessian is bounded by \(C^{k+1}\) by the same complex bounds, using a smaller x polydisk about the real locus for derivatives. The remaining link chords after tree fixing are chords of simple fundamental loops of length at most \(k+1\).

When \(k+1<2m\), each loop lifts to a closed lattice word. Sort its axes by at most \((k+1)^2\) adjacent swaps and cancel. One swap changes the chord by at most one plaquette chord, also for reversed orientations. Every magnetic plaquette chord has \(L^4(\mu)\) norm at most \(C/\sqrt\beta\) by SEED41e (3), using the same transfer comparison along one of its axes. For the half-translation sector the diagonal of the projected \(T^m\) lies between half the original diagonal and the original diagonal by positivity, translation and Cauchy, so the marginal increases by at most factor two. The Taylor bound along shortest spherical paths, whose lengths are at most \(\pi/2\) times the chords, therefore shows each coefficient difference has \(L^2(\mu)\) norm at most \(C^{k+1}/\beta\), absorbing polynomial factors in k. For \(k+1\ge2m\) the uniform coefficient bound gives the same result enlarging C, since \(m\ge\beta\).

Use three powers of \(W_t\) in each Taylor monomial. Their product has conditional second moment at most \(Ct^3\) for \(t\le1\) given X. Bound the rest by \(\epsilon^{k-3}\) on the small observation event and sum the \(L^2\) bounds, taking \(\epsilon\) sufficiently small. On its complement, each link posterior mean has norm at most one and the exceptional probability is at most \(CN e^{-c/t}\) by Gaussian tails. Thus (5) is at most \(CNt^3/\beta^2+CN^2e^{-c/t}\). Integration proves (C). For example the lower parameter may satisfy \(a=o(\sqrt\beta\,N^{-1/4})\), the upper \(b/(\beta N)\to\infty\) when \(m\ge\beta\to\infty\).

### 5. A signed response on the retained interval

Use two independent observation processes with the independent prior \(\mu\otimes\mu\). For strengths t,u let \(b_t=E[X\mid W_t]\) and \(b'_u=E[Y\mid W'_u]\). Define the matrix
\[
       D_{t,u}=E\left[R(X,Y)(X-b_t)\otimes(Y-b'_u)\mid W_t,W'_u\right].
\]
Equivalently, multiply the posterior moment under the joint prior (1), centered at the **single-cut** means, by the observed joint density ratio. Then
\[
              H_{\rm win}=\int_a^b\int_a^b E\|D_{t,u}\|_{\rm HS}^2
                                                          \,dt\,du. \tag{6}
\]
For a scalar f of one cut, the differential of its conditional mean is its posterior covariance with X paired with \(dW_t-b_t\,dt\), by differentiating the posterior ratio. This increment has zero conditional drift and covariance \(I\,dt\). The isometry of the resulting martingale identifies the squared norm of the observation increment with the integral of the squared covariance. Tensor the two isometries and use \(R-1\) as input. The subtracted constant has zero mixed covariance. These calculations hold first for bounded finite tensor sums, then by \(L^2\) limits using the increment contractions.

In particular the instantaneous feature gain obeys
\[
 \left(\frac{d}{dt}E\|E[F_X\mid W_t]\|_{\rm HS}^2\right)^2
                \le(\zeta^2+\zeta/2)E\|D_{t,t}\|_{\rm HS}^2 .
\]
Use (A) on shrinking intervals, with continuity at positive t by the bounded inputs and continuous Gaussian posterior ratios at fixed cutoff.

One can use only equal-strength responses for an upper estimate as well. On the centered one-cut space let \(K=R-1\succeq0\), and let \(A_t f\) be the posterior covariance of X with f at strength t, viewed as a vector function of the observation. Then with \(B_t=K^{1/2}A_t^* A_t K^{1/2}\),
\[
    E\|D_{t,u}\|_{\rm HS}^2=\operatorname{Tr}(B_tB_u),\qquad
    H_{\rm win}^{1/2}\le\int_a^b
                         (E\|D_{t,t}\|_{\rm HS}^2)^{1/2}\,dt .
\]
Indeed the matrix kernel is that of \(A_t K A_u^*\). The Cauchy bound here is only sufficient.

### 6. Removing exceptional observations

One issue with chi-square is the cost of rare densities. Suppose each fiber of the lower observation z has a measurable good set G of upper observations of true conditional probability \(g(z)\). Use the same rule on each arm. Keep a good observation, and on a bad one replace it by an independent draw from the good conditional law at z. At \(g(z)=0\) retain just z. All randomization is independent between arms. The new upper cost obeys
\[
                e'_1\le e_1+2\Pr(\mathrm{bad}).
\]
Indeed the conditional mean given the old upper reading has values in the convex hull of rank-one projections, of squared diameter at most two. Use that mean evaluated at the replacement as predictor and use orthogonality. At zero good probability one can predict the lower mean.

Write D for \((\Delta\otimes\Delta)(R-1)\) on the old upper readings. Then
\[
       H'_{\rm win}\le
          E_{\rm independent}
                    [1_{G_1}1_{G_2}g(z_1)g(z_2)|D|^2].
\]
In fact the reversed channel at fixed z is \(g(z)\) times the point mass at the retained good observation plus \(1-g(z)\) times the original conditional bad law. Centering on both sides removes every term with at least one bad averaging factor. The remaining term is the double good-centered version of D times \(g(z_1)g(z_2)\). Conditional orthogonal projection decreases the squared norm, and the two normalized good laws divide out one power of each g.

For example take the lower level empty and the upper level raw. Suppose \(\mu(G)=1-p\), \(R\le1+\eta\) on \(G\times G\) with \(0\le\eta\le1\). There \((R-1)^2\le1-(1-\eta)R\). Since the probability of the good square under the joint law is at least \(1-2p\), \(H'_{\rm win}\le\eta+2p\), with upper omission at most \(2p\). An upper bound on this square suffices, without any pointwise control of the ratio on the discarded portion.

## Not done

**GAP.** The signed moment in (6) uses the true independent-marginal normalizations. The square on the matrix is taken after the two endpoint subtractions and posterior averaging. The one-step trial bound (3) controls the cost of discarding data. It gives no upper on the remaining mixed chi-square. A uniform bound in (D) at bounded physical size, the ordered native returns and the continuum attachment still have to be established.
