# YM-SEED29. Tangential Wilson costs from the endpoint force

## Result

In the one-step gradient test of SEED28, (6) below bounds the whole tangential price in terms of three ratios. They are the squared covariant curl of the endpoint force change on the base facet, the fraction of its energy off the core, and the curvature of a short strip weighted by the observation variance. The first two ratios use only the initial and final conditional means. For the third there is a dependence issue. The raw strip lies in the latent Wilson field, so one cannot in general weight an endpoint isometry by its curvature.

We prove that the entropy of the normalized variance accumulated along the observation is at most the entropy of the normalized endpoint square plus \(5/6\) nat. This pays the actual marked cost without assuming independence. There is also a tail test in (11) with no entropy requirement. For example, for fixed collar length and \(\log s=o(\beta)\) the marked cost is negligible relative to the force energy at all steps with energy at least \(\beta s^{-2}\). We do not assume this relation of scales for the issued family.

For a collar of eight steps, an endpoint squared curl fraction at most \(1/32\) leaves a positive margin in one explicit set of sufficient tests in §5. The mean square force change, its spatial curl and its concentration are distinct inputs. Only in the Gaussian comparison do we derive the \(h^{-2}\) relative squared curl asymptotic here.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson inputs in SEED4, SEED18, SEED18b and SEED28. The PI supplied the strip comparison and weighted product identity. Same-family collaborators contributed the entropy refinement, radial moment and Gaussian calculation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED18-ibp SEED18b-doubling SEED28-bochner
do
    git show a8c01ec97:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The observation law

Use the original \(4s,8s,8s,8s\) periodic SU(2) Wilson law of SEED28, at \(\beta>0\). Keep \(Y,\bar Y=(B_Y,C(Y)),R=R_h,\ S=R_{h+1}\), the earlier and later raw skins with \(2\le h<h+1<D\), and the same holes U. Use the Brownian coupling \(O_t=tU+B_t\) of the observations. Write
\(\mathcal E_t=(R,\bar Y,O_{[0,t]})\),
and let \(K_e\) be the e component of \(K_R=-\beta\nabla_R\mathcal A\) in the tail frame \(\dot U_e U_e^{-1}\). For each R link set
\[
 \begin{split}
 N_{e,t}&=E[K_e\mid\mathcal E_t]-E[K_e\mid\mathcal E_0],\qquad
 a_{e,t}=\operatorname{Cov}(K_e,U\mid\mathcal E_t),\\
 Q_{e,t}&=\int_0^t\|a_{e,v}\|_{\rm HS}^2\,dv,\qquad
 Q_e=Q_{e,T},\qquad X_e=|N_{e,T}|^2 .
 \end{split}
\]
T can be infinite. At \(T=\infty\) the first conditional mean in the endpoint difference is given R and all of Y. By SEED28 (3) and its proof, \(N_{e,t}\) is an innovation martingale with trace quadratic variation \(Q_{e,t}\). With the prediction \(F_h\), scale \(\sigma\), and brackets of that note, write
\[
 A=[|\nabla F_h|^2]=\tfrac12\sum_e E Q_e=\tfrac12\sum_e E X_e .
\]
The matrix of rows of \(\sigma\nabla_e F_h\) is \(a_{e,t}^{\top}\). More generally, for any bounded linear map L on R tangent arrays measurable at the initial history, the same isometry gives
\[
          [\,|L\nabla F_h|^2\,]=\tfrac12 E\,|L N_T|^2.              \tag{1}
\]
Apply L row by row on the left. Here \(N_T=(N_{e,T})_e\). If \(A=0\), the gradient test costs below vanish. Otherwise let
\(r=E_{F_h}^{\rm rem}/A\)
be the energy fraction on the remaining edges of SEED28 §4. By (1) this is the same fraction of the endpoint energy.

For a bounded raw scalar C with \(c_t=E[C\mid\mathcal E_t]\) and \(b_t=\operatorname{Cov}(C,U\mid\mathcal E_t)\), Itô's product rule gives
\[
 E[C X_e]=E[C Q_e]+2E\int_0^T N_{e,t}\cdot a_{e,t} b_t\,dt .         \tag{2}
\]
Indeed the first drift from the square is \(c_t\,dQ_{e,t}\), which averages to \(E[C\,dQ_{e,t}]\). For infinite T the mixed integral is integrable by boundedness of N at fixed lattice, Cauchy and both square isometries. The second term need not vanish for the outward strip.

### 2. A deterministic cost for a tapered layer

Use the core edges of SEED28 §3 on each facet and \(1\le k<h\). For one row write v for its tail-frame generator, zero it off the core to get \(v^c\), and take all base tangential squares p touching at least one core edge. In the chosen cyclic order let \(D_p(v^c)\) be the sum of the four oriented increments transported along the preceding factors to the starting corner, as in SEED28 (5). Use the same starting corner on translated squares. A reversed factor includes the adjoint through the inverse of its own link. Define
\[
 b_k=\sum_{a=0}^{k-1}(1-a/k)^2,\qquad
 t_k=\sum_{a=0}^{k-1}a^2(1-a/k)^2,\qquad
 \gamma=\frac{E\sum_p |D_p(N_T^c)|^2}{2A}.                         \tag{3}
\]
These linear maps at the base are initial-history measurable. The core restriction in (3) matters even if a mixed square is included.

For a chosen p and \(0\le a<k\) let \(p_a\) be its outward translate. Pull the four side links back to their respective base frames with the endpoint normal paths. Their holonomy is conjugated by the starting path. The normalized moved generators in those frames are exactly \(v^c\) at \(a>0\) after dividing by \(\alpha_a=1-a/k\). The same statement holds at zero for the core part. Let \(V_{e,b}\) be the vertical square over edge e between layers b and \(b+1\), also defined for noncore sides of p. With unit quaternion chord norm and \(c(W)=1-\operatorname{Re}W\),
\[
     |\widetilde U_{e,a}-U_{e,0}|
                  \le\sum_{b<a}\sqrt{2c(V_{e,b})}.
\]
This follows by telescoping the successive pulled links. Inversion preserves the norm of a difference. Each prefix adjoint changes a vector X by at most \(2|X|\) times the sum of these link discrepancies along the prefix. For the normalized covariant sum \(\widetilde D_{p,a}\) in the pulled frames this gives
\[
 |\widetilde D_{p,a}-D_p(v^c)|^2
 \le240\,a^2\sum_{e\in p}|v^c_e|^2 C_e .                           \tag{4}
\]
Here for each R edge e let \(C_e\) be the maximum of the face costs on all \(p_a\) and all vertical squares on all sides of p at heights \(0\le b<k\), for all selected base squares p containing e. Use zero for an empty set. There are at most \(30k\) such faces per edge, using at most six base incidences. At occurrence i the transport uses at most i links including a possible reversal, so the discrepancy in that term is at most \(2ia\sqrt{2C_e}|v^c_e|\). Apply Cauchy with \(\sum_{i=1}^4 i^2=30\) to get (4).

Use the actual weighted amount
\[
                    q=\frac{\sum_e E[C_e Q_e]}{2A}.                \tag{5}
\]
For the sum of all squared covariant terms of SEED28 (5), use the triangle inequality in the integrated square norm over rows, layers and faces. The base core term repeated with taper has squared norm \(A b_k\gamma\) by (1). The remaining base term has squared norm at most \(24 A r\) by four occurrences and at most six incidences. For the differences (4) there are at most four tangential squares per core edge, giving squared norm at most \(960 A t_k q\). Dot products and norms may be computed in the pulled frames by orthogonality. The commutator price is at most \(18 A b_k\sqrt{2q}\) by the six incidences, the factor three in SEED28 (5) and Cauchy in the probability with weights \(Q_e/(2A)\). At positive heights the remaining generators vanish. Consequently
\[
 \boxed{\displaystyle
  \frac{[\mathcal T_k(F_h)]}{A}\le
       \left(\sqrt{b_k\gamma}+\sqrt{24r}+\sqrt{960t_k q}\right)^2
                                     +18 b_k\sqrt{2q}.}             \tag{6}
\]
No assumption on the distribution of the force at large field values has entered.


### 3. Entropy from the endpoint

Independently choose an R edge uniformly at time zero. For this joint experiment denote the selected processes by \(N_t,Q_t,\ X_t=|N_t|^2\), their terminal values by \(N,Q,X\), and let
\[
       \mu=E X=E Q=2A/|R|,\qquad
       \mathcal L=E[(X/\mu)\log(X/\mu)] .
\]
Use \(0\log0=0\). The following estimate does not use the face action.
\[
             E[(Q/\mu)\log(Q/\mu)]\le\mathcal L+5/6.               \tag{7}
\]
In fact \(dX_t=dQ_t+dM_t\), with \(d\langle M\rangle_t\le4X_t\,dQ_t\). At a fixed lattice N is bounded. Applying the product rule to \(X_t Q_t\) up to bounded times stopped at bounded Q gives
\(E[X_t Q_t]=E\int_0^t X_v\,dQ_v+E Q_t^2/2\)
for the stopped variables. Thus \(E Q^2<\infty\) by Cauchy and passage to the limit. The same localization justifies the expectations below.

For \(\varepsilon>0\) use \(z_t=Q_t+\varepsilon\). The product \(X_t\log z_t\) gives
\[
 E[X\log(Q+\varepsilon)]
   =E[(Q+\varepsilon)\log(Q+\varepsilon)]-\varepsilon\log\varepsilon
                     -\mu+E\int_0^T X_t\,dQ_t/z_t .
\]
For the last integral apply Itô to \(f(x,z)=-z(1-x/z)_+^2/6\). At \(y=x/z<1\) the three derivatives \(f_z,f_x,f_{xx}\) are
\(-(1-y^2)/6,(1-y)/3,-1/(3z)\).
The drift is bounded **below** by
\((1-6y+y^2)dQ_t/6\), hence by \((1/6-y)dQ_t\). The latter bound holds also at \(y\ge1\), where one may use zero for the quadratic correction. The squared positive part has continuous first derivative and the quadratic variation on its zero level contributes zero by occupation density. Since \(f_T\le0,\ f_0=-\varepsilon/6\), the integral has expectation at least \((\mu-\varepsilon)/6\). Finally, relative entropy between the densities \(X/\mu\) and \((Q+\varepsilon)/(\mu+\varepsilon)\) gives
\[
 E[X\log(Q+\varepsilon)]\le E[X\log X]+\mu\log(1+\varepsilon/\mu).
\]
Letting \(\varepsilon\) decrease to zero proves (7).

### 4. Two bounds on the weighted strip

For any original face and \(0<t<1\) the SEED4 §3 softening argument gives
\[
 E e^{t\beta c_f}\le J((1-t)\beta)/J(\beta)\le(1-t)^{-3/2},
            \qquad J(b)=\int e^{-bc(U)}\,dU .
\]
Indeed the normalized electric multiplier \(I_{l+1}(b)/I_1(b)\) is increasing for each positive twice-spin l, by the consecutive-ratio variance argument there. Lowering b on the one face preserves operator order through the gauge projection and magnetic half weights. The other steps close with a positive power of the unchanged transfer. For the second inequality, \(b^{3/2}J(b)\) is increasing by the substitution \(u=b(1-\cos\theta)\) in the Haar integral. Its integrand up to a fixed factor is \(e^{-u}\sqrt u\sqrt{(2-u/b)_+}\). This works also below unit b.

Consequently \(E\exp(t\beta C_e)\le30k(1-t)^{-3/2}\), including under the uniform edge choice. Use (7) and the entropy inequality against this exponential to get
\[
        q\le\frac{\mathcal L+5/6+\log(30k)+(3/2)\log(1/(1-t))}
                      {t\beta}.                                  \tag{8}
\]
Here the density is the **accumulated** \(Q/\mu\) on the joint experiment, so that (2) needs no approximation.

There is a bound on \(\mathcal L\) from the force scale alone. The raw score has
\(|K_e|^2\le 2\beta^2\cdot6\sum_{f\ni e}c_f\)
since each derivative has length \(|\operatorname{Im}U_f|\). By convexity first over six faces, then for each of the two conditional means and their difference,
\[
 E e^{t X/(8\cdot36\beta)}\le(1-t)^{-3/2}.
\]
For example use \(|x-y|^2\le2(|x|^2+|y|^2)\) and average the two exponentials. Using Jensen under \(X/\mu\) and the entropy inequality at \(t=1/2\),
\[
       \mu e^{\mathcal L}\le E X^2/\mu
                    \le16\cdot36\beta\,(\mathcal L+(3/2)\log2).      \tag{9}
\]
It follows that \(\mathcal L\le C+2\log_+(\beta/\mu)\) with an absolute C. In particular at \(A\ge\beta s^{-2}\) we have \(\mathcal L=O(\log s)\), using \(|R|=O(s^3)\). For fixed k this proves \(q=o(1)\) when \(\log s=o(\beta)\). A bound of order \(\log s\) in (8) does not suffice to prove vanishing at \(\beta\asymp\log s\).

For a weaker sufficient tail condition, stop at \(Q_t=M\mu/2\) on the paths hitting that level. Isometry after stopping gives
\[
 \begin{split}
 E[Q\,1_{Q>M\mu}]&\le2E(Q-M\mu/2)_+ \\
          &\le2E[X\,1_{Q\ge M\mu/2}] \\
          &\le2E[X\,1_{X>L\mu}]+4L\mu/M .
 \end{split}                                                       \tag{10}
\]
The middle line drops the nonnegative stopped square on the hit event. This also works for infinite T by continuity and convergence. Using \(0\le C_e\le2\), split at \(Q=M\mu\) and then at \(C_e=z\). For any positive \(z,L,M\),
\[
   q\le z+2M\Pr(C_e>z)+4 E[X\,1_{X>L\mu}]/\mu+8L/M.                \tag{11}
\]
Thus at growing \(\beta\) and fixed k it suffices for the terminal square to satisfy
\(E[X\,1_{X>e^{\delta\beta}\mu}]/\mu=o(1)\)
for each fixed \(\delta>0\). Take \(M=e^{z\beta/4}, L=e^{z\beta/8}\), use the face moment at \(t=1/2\), then let z decrease. This tests the original terminal tilt even if its entropy is large.

### 5. The one-step threshold

Denote the right side of (6) by B. With \(H_{F_h}=[|\nabla^2 F_h|^2]\), a valid lower bound from SEED28 (8) on \(W_h-W_{h+1}\) is
\[
  J_h=\frac A\beta
       \left(1-1/k-24r-B-\frac{H_{F_h}+2A}{\beta A}\right)_+.       \tag{12}
\]
Use zero at \(A=0\). At \(k=8\) one has \(b_k=51/16\). Suppose for all \(H\le h\le D-2\) we have \(A/\beta\ge4W_h/h\). On just those steps with \(A\ge\beta s^{-2}\), suppose uniformly
\[
       \gamma\le1/32,\qquad r+q+H_{F_h}/(\beta A)=o(1).
                                                                    \tag{13}
\]
Then at growing \(\beta,H\), (12) pays at least
\((397/128-o(1))W_h/h\)
on those steps, since \(4(7/8-51/512)=397/128>3\). On the other steps \(W_h/h\le s^{-2}/4\), so summing even without a gain costs \(O(1/s)\). This proves the sufficient budget SEED28 (12) under these hypotheses. More generally it is enough to have
\[
 \sum_{h=H}^{D-2}((h+1)/s)^3
       \big((1-(h/(h+1))^3)W_h-J_h\big)_+=o(1).
\]
Use the same initial term and observation tail as in SEED28 (11), with the stated restrictions there on H, b, s, \(\beta\) and T. The gradient trial works with the full one-step quadratic cost. Any separate use of the Poisson estimate via SEED27 retains its incoming \(V/W_h\).

### 6. The angular cost in the open Gaussian tile

Use SEED28 §6 with fixed b, \(T=\infty\), no nonlinear label and tile side \(R_*=H^{10}\). Work in scaled coordinates with the embedded transverse representative of the force. Use \(\Pi,\omega,f_*,S_h,J,Q,U_h^0\) from there. In this section Q is the hole precision. For one color the endpoint force change has covariance
\[
      U_h^0 J(Q+J^* S_h J)^{-1} J^* U_h^0 .
\]
Indeed the integrated covariance is the integral of \(D_t^*D_t\) there, and integrating the squared resolvent gives the displayed inverse. Equivalently the force change is \(U_h^0 J\) applied to the hole innovation after the earlier plane and initial walls. Let \(d_1\) be the ordinary oriented tangent curl. With no core truncation the ratio of its mean square to the total mean square is
\[
        \gamma_{\rm G}=\frac{5\pi^2}{7h^2}
                    [1+O_b(1/h+\sqrt{h/R_*})].                     \tag{14}
\]
For the proof write \(r(k)^2=\sum_i4\sin^2(k_i/2)\) in the open sine and cosine basis. Then \(d_1^*d_1=r(k)^2\Pi\) by the gradient and curl symbols on the reflected grid. Each of the two traces changes by relative \(O_b(1/h)\) on replacing the inverse by \(Q^{-1}\), since \(Q\succeq c_b I\) and \(\|S_h\|\le C/h\). They are now the SEED18b §§2–3 traces with multipliers
\[
        r(k)^{2j}\left(\frac{\sinh\omega}{\sinh(h\omega)}\right)^2,
                       \qquad j=0,1 .
\]
The zero mode is omitted. Their sizes and first derivatives away from zero are bounded by \(C h^{-2-2j}e^{-c h|k|}\) and \(C h^{-1-2j}e^{-c h|k|}\), by differentiating the smooth ratio near zero and using exponential decay elsewhere. Thus SEED18b (7) costs relative \(O_b(1/h)\) and the reflected frequency count following (8) there costs relative \(O_b(\sqrt{h/R_*})\). The common factor is the same static trace times transverse multiplicity and tile volume. Replacing the sum by the integral costs relative \(O(h/R_*)\) by the derivative bound and the omitted cell. Replacing the dispersion by \(|k|\) costs relative \(O(h^{-2})\) by its cubic error and the exponential bounds. The two leading integrals in \(d^3k/(2\pi)^3\) are
\[
              \pi^2/(60 h^5),\qquad \pi^4/(84 h^7).
\]
These follow by expanding \(1/\sinh^2 x=4\sum_{n\ge1} n e^{-2nx}\) at powers four and six. Their ratio proves (14).

Zeroing the generators in a rectangular rim of fixed width m changes (14) by at most relative \(O_b((m+h^2)/R_*)\). In fact the covariance is bounded above by \(C_b(U_h^0)^2\). Normalized open component modes have amplitudes at most \(C R_*^{-3/2}\), and their curls at most \(C r(k)R_*^{-3/2}\), by taking the forward differences. The mean square per edge is at most \(C_b h^{-5}\), and per intact face at most \(C_b h^{-7}\). At most \(O(mR_*^2)\) faces are removed and \(O(R_*^2)\) faces cross the cut, with the latter charged at the edge bound. Divide by the total curl square \(\asymp_b R_*^3 h^{-7}\). The fraction of removed energy is \(O_b(m/R_*)\). Likewise the Gaussian entropy \(\mathcal L\) is bounded by a b-dependent constant, since the average edge square is \(\asymp_b h^{-5}\) and the fourth moment per edge is \(O_b(h^{-10})\). These comparisons include no noncommuting parallel transports.

## Not done / not checked

**GAP:** At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), take the cutoff at fixed issued outer index and then the same prescribed outer returns. Neither (13) nor the force lower bound has been shown in this regime. Even the microscopic Wilson information comparison of SEED18b does not directly estimate the derivative of the posterior. The middle term of SEED16 (15), all other terms and masks, and the continuum mass gap remain open.

## Resume here

Compare the endpoint change to its translates on the same skin in the true joint law. A viable method must control the neighboring cross terms of (3) with their adjoints. The width and label must agree on both sides. For (11), a sufficient input is that a vanishing fraction of the total endpoint square comes from edge values above each exponentially growing multiple of its joint mean.
