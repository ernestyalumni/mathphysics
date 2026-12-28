# YM-SEED23. Coincidence of the two Wilson collar responses

## Result

The two reveal orders can share a large random signal. At fixed prefixes (3) below separates transmission through the middle from the product of the conditional means. Equation (11) bounds the **sum** of the common-prefix products by information about a single randomly marked reveal on each side. It does not require the two prefix filtrations to commute. The mark sees the opposite list through its true conditional distribution.

A coarser sufficient estimate (18) uses just two whole-collar likelihoods. It involves third moments of a function growing logarithmically at large likelihood and bounded at zero. There is no additional factor counting pairs of links. The signed projection loss and the excess of the force weight enter (22) separately. On the ordinary Wilson family we obtain a bound uniform in the coupling per unit surface area for the two likelihood costs, with decay in a growing microscopic comparison window even when the collars have fixed physical width. The resulting bound on their **totals** is still too large.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED11 and SEED19–22 and the normalized face comparison of R552ch. The starting conditional identity is from the PI review of SEED22. Same-family collaborators contributed the conditional moment argument, the marked entropy version and checks on the single-link alternatives. Paper only. Logs are natural.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R552ch-wilson-seam SEED6-signed SEED11-propagated SEED13-attenuation \
         SEED19-field SEED20b-swaps SEED22-information
do
    git show c922c4ade:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The two parts of the coincidence

Use SEED22 §§1,5 at the same cutoff. On the ordinary periodic SU(2) Wilson field of sides \(4s,8s,8s,8s\), keep the full skins
\[
                     R,\ J,\ T_1,\ T_2,\ S
\]
inward in that order. R is the earlier pin at h, J at \(h+w\), S at \(l=h+w+d\). The two intermediate separators can coincide. S is raw even at the last step, where the prescribed projection follows. In the actual law P the five readings form a Markov chain, by plaquette separation. All expectations in §§1–5 include R unless conditioned otherwise. Denote the raw lists by \(J=(u_1,\ldots,u_m)\) and \(S=(z_1,\ldots,z_n)\), in any fixed orders. At the crossing \((j,e)\) use
\[
 \mathcal A_j=(R,u_{<j}),\quad\mathcal B_e=(R,z_{<e}),\quad
 C_0=(R,u_{<j},z_{<e}),\qquad P_{je} f=E[f\mid C_0].
\]
Here \(P_{je}\) denotes a projection, replacing the information notation of SEED22. With normalized Haar reference the outgoing laws are
\[
 q_1=P(u_j\in\cdot\mid\mathcal A_j,T_1),\qquad
 q_2=P(z_e\in\cdot\mid\mathcal B_e,T_2).
\]
These are also the outgoing laws given **both** prefixes and both separators. This last equality uses all the pins of the separating skins. In particular \(q_1\) is the same function for every e and \(q_2\) for every j.

Use the unit feature of SEED22 (5),
\[
 \Psi(q)(x,x',t)=\sqrt2\,q(x)\exp[-tq(x)/q(x')],\qquad
 g_i=1-\langle\Psi_i,\Psi'_i\rangle
      =\tfrac12\|\Psi_i-\Psi'_i\|^2,\quad \Psi_i=\Psi(q_i),             \tag{1}
\]
with two Haar variables and \(t\ge0\) integrated against Lebesgue measure. A prime denotes a second independent copy **given the true \(C_0\)**. Write \(E_0\) for this experiment, including the draw of \(C_0\) from P. For each entry let
\[
 \mu_i=P_{je}\Psi_i,\quad F_i=\Psi_i-\mu_i,\quad
 a_i=\|F_i\|^2,\quad m_i=P_{je}a_i,\quad
 \mathscr K=P_{je}(F_1\otimes F_2).
\]
Expanding (1) over the two copies gives
\[
 \begin{split}
 D_{je}&=E_0[g_1g_2],\\
 E_0[g_1g_2\mid C_0]&=m_1m_2+
   \tfrac12\operatorname{Cov}(a_1,a_2\mid C_0)+\|\mathscr K\|_{\rm HS}^2 .
                                                                    \tag{2}
 \end{split}
\]
Indeed a single centered factor on one replica averages to zero. Pairing both cross terms contracts two copies of the same tensor. In particular the prefix covariance is \(\operatorname{Cov}(m_1,m_2)\) in the average of the first term.

For an actual middle skin T between the two separators, including either end, set
\[
 f_i=E[F_i\mid C_0,T],\quad
 b_i=E[a_i-m_i\mid C_0,T]=-2\langle \mu_i,f_i\rangle,\quad
 \rho_i=P_{je}\|f_i\|^2,\qquad \tau_i=P_{je} b_i^2 .
\]
The scalar equality uses \(\|\Psi_i\|=1\). Conditional independence across T gives
\[
 \begin{split}
 \mathscr K&=P_{je}(f_1\otimes f_2),\quad
 \operatorname{Cov}(a_1,a_2\mid C_0)=P_{je}(b_1 b_2),\\
 D_{je}&\le E\left[m_1m_2+\tfrac12\sqrt{\tau_1\tau_2}
                                    +\rho_1\rho_2\right].            \tag{3}
 \end{split}
\]
This uses the actual conditional mean transfers of the features. Alternatively if \(\kappa=\kappa(C_0)\) bounds the conditional centered scalar correlation between \(T_1,T_2\), the covariance costs at most \(\kappa\sqrt{\operatorname{Var}_{je}(a_1)\operatorname{Var}_{je}(a_2)}\), and the tensor square at most \(\kappa^2m_1m_2\) by expansion in orthonormal bases. The variances here condition on \(C_0\). No uniform \(\kappa<1\) is assumed.

### 2. Replacing the array of common prefixes

Take any centers \(v_{1j},v_{2e}\) measurable on the respective own prefixes \(\mathcal A_j,\mathcal B_e\), of norm at most one. On **one** field set
\[
 x_j=\|\Psi_1-v_{1j}\|^2,\qquad y_e=\|\Psi_2-v_{2e}\|^2,\qquad
 B_1=\sum_j x_j,\quad B_2=\sum_e y_e .
\]
In this note \(B_i\) without a comma are scalar charges. With
\[
                Q=\sum_{j,e} E[(P_{je}x_j)(P_{je}y_e)]
\]
there are two useful bounds,
\[
 \sum_{j,e} E[m_1m_2]\le Q,\qquad
 \sum_{j,e} D_{je}\le 2E[B_1B_2]+2Q.                               \tag{4}
\]
Indeed \(m_1=P_{je}x_j-\|\mu_1-v_{1j}\|^2\) and likewise for \(m_2\). Also \(g_1\le x_j+x'_j,\ g_2\le y_e+y'_e\). The two same-copy products give \(2E[B_1B_2]\) because each single copy restores P. The two different-copy products give \(2Q\). Formula (3) can retain much more cancellation than the second estimate in (4). The same-copy term can use
\[
 E[B_1B_2]=E[E[B_1\mid R,T_1]E[B_2\mid R,T_2]]
\]
by separation.

For fixed j define
\[
 Z_j=\sum_e P_{je}(y_e/B_2),\qquad
 \widetilde Z_e=\sum_j P_{je}(x_j/B_1),                             \tag{5}
\]
with zero on any zero denominator. Conditional Cauchy applied to
\(x_j=\sqrt{B_1x_j}\sqrt{x_j/B_1}\) and to \(y_e\), then Cauchy in the sum and expectation with the factors crossed, gives
\[
 Q^2\le
 \left(E\sum_j B_1x_j Z_j\right)
 \left(E\sum_e B_2y_e\widetilde Z_e\right).                         \tag{6}
\]
For example the first factor comes from
\(E[P_{je}(B_1x_j)P_{je}(y_e/B_2)]\).

There is a conditional bound with no list length,
\[
          E[\exp(t Z_j)\mid\mathcal A_j]\le(1-t)^{-1},
                    \qquad 0\le t<1,                               \tag{7}
\]
and the reverse counterpart given \(\mathcal B_e\). To see this expand the kth power and bound by \(k!\) times the sum over weakly increasing indices. In expectation the last projected factor can be replaced by \(y_e/B_2\) since all earlier factors for this fixed j are measurable at that index. Sum over the last index to get at most one, and repeat. This gives the moment bound \(k!\) even when indices coincide. The argument uses conditional means in **one** increasing filtration at a time.

### 3. How much information the mark reveals

Let \(N_i=E B_i^2\). When \(N_i=0\) put \(U_i=d_i^\circ=0\) below, in which case all products in (4) vanish. For a side of positive mass, for example side 1, give the field and a mark M the probability law
\[
        dP_1(M=j)= B_1 x_j\,dP/N_1 .
\]
Use \(B_2 y_e/N_2\) for \(P_2(M=e)\). Define the following averaged conditional relative entropies, using the ordinary law as the reference,
\[
 \begin{split}
 d_1^\circ&=E_{P_1} D_{\rm KL}\big(P_1(S\mid M,\mathcal A_M)
                                      \,\|\, P(S\mid\mathcal A_M)\big),\\
 d_{1j}&=D_{\rm KL}\big(P(S\mid R,T_1)\,\|\,P(S\mid\mathcal A_j)\big),\\
 d_1^\circ&=E_{P_1} d_{1M}-
                          I_{P_1}(S;T_1\mid M,\mathcal A_M).        \tag{8}
 \end{split}
\]
The notation \(\mathcal A_M\) retains the actual prefix at the marked index. For the last equality the tilt uses only \(R,J,T_1,M\). Consequently conditional on \(R,T_1,J,M\) the law of S remains \(P(S\mid R,T_1)\). Averaging out the later J links does not change that law. The chain rule for the two possible orders of conditioning proves the subtraction. Define \(d_2^\circ,d_{2e}\) by interchanging sides, keeping R fixed. The mark of (8) is for estimating Q, distinct from the force weight below.

Let \(\phi(d)\ge1\) solve \(\phi-1-\log\phi=d\). Then
\[
 \phi(d)=\inf_{0<t<1}\frac{d-\log(1-t)}t
                  \le 1+\sqrt{2d}+d .                              \tag{9}
\]
The optimum for \(d>0\) is \(1-1/\phi\). For the upper bound use \(-\log(1-t)\le t+t^2/(2(1-t))\) and \(t=\sqrt{2d}/(1+\sqrt{2d})\). At zero take the limit. Since \(Z_j\) sees only \(\mathcal A_j,S\), the entropy inequality for (7) gives
\[
 E_{P_1} Z_M\le \phi(d_1^\circ),\qquad
 N_1\phi(d_1^\circ)\le
 N_1+\sqrt{2N_1 E[B_1^2 d_1^*]}+E[B_1^2 d_1^*],
 \quad d_1^*=\max_j d_{1j}.                                        \tag{10}
\]
For the first inequality use Jensen for the log after changing the conditional S law at each mark, then average with one common t. The second follows from (8) and (9). Write \(U_i=N_i\phi(d_i^\circ)\). In particular
\[
 \boxed{\displaystyle
 Q\le\sqrt{U_1U_2},\qquad
 \sum_{j,e} D_{je}\le 2 E[B_1B_2]+2\sqrt{U_1U_2}.}                  \tag{11}
\]
This pays the prefix dependence in the actual probability experiment. It uses neither an arbitrary tilt of the two output links nor independent copies of the two prefixes.

### 4. A sufficient bound from the two complete collars

For side 1 use the pair \((T_1,J)\) given R, for side 2 use \((T_2,S)\) given R. For each pair write \(P^0\) for the product of these two conditional marginals with the **original** R marginal. Use \(\ell=dP/dP^0\) on this triple and write
\[
 F(x)=x\log x-x+1,\quad h_0(x)=F(x)/(1+x),\qquad
       c_i^3=E^0\big[(1+\ell)h_0(\ell)^3\big].                     \tag{12}
\]
Take continuous values at zero. For either choice \(E^0 F(\ell)=I_i\) is the conditional information of the two readings given R. These costs refer only to the ordinary field. They are finite at each fixed Wilson cutoff by compactness and positivity. They use no inverse moment of \(\ell\) under \(P^0\).

Take \(v_{1j}=\Psi(P(u_j\mid\mathcal A_j))\) and use the corresponding center for \(z_e\). By SEED22 (8)–(9), for any two positive densities \(q,p\),
\[
 \|\Psi(q)-\Psi(p)\|^2=2\Gamma(q,p)\le4d_2(q,p)
                              \le\tfrac94 D_{\rm KL}(q\|p),
 \quad d_2(q,p)=\tfrac12\int (q-p)^2/(q+p).                         \tag{13}
\]
The last inequality uses \((r-1)^2/(r+1)\le(9/8)F(r)\). Thus \(E B_i\le(9/4)I_i\) by the chain rule. We will use the following stronger estimates in ordinary probability norms,
\[
       \|B_i\|_3\le(9/4)\,30 c_i,\qquad
       \|d_i^*\|_3\le 7\sqrt{c_{3-i}}+19c_{3-i}.                    \tag{14}
\]

**Likelihood estimates.** For either likelihood \(\ell\), abbreviate \(c=c_i\). Allow a common extension of the two laws by a conditional probability kernel, leaving the likelihood unchanged. For a finite increasing filtration \(\mathcal H_k\) of the extended field put \(L_k=E^0[\ell\mid\mathcal H_k]\). With \(P^m=(P+P^0)/2\),
\[
 h_0(L_k)\le E^m[h_0(\ell)\mid\mathcal H_k],\qquad
       \|\max_k h_0(L_k)\|_{3,P}\le\tfrac32 c .                     \tag{15}
\]
Indeed the conditional right side is \(E^0[F(\ell)\mid\mathcal H_k]/(1+L_k)\). Jensen gives the first bound. The second uses the \(L^3\) maximal inequality, \(P\le2P^m\) and \(E^m h_0(\ell)^3=c^3/2\). The maximal inequality here follows by stopping a nonnegative martingale at the first crossing of x, bounding x times its crossing probability by the terminal expectation on that event, and integrating against \(3x\,dx\) before Hölder.

Let \(M^-=\max_k(-\log L_k)_+\). For \(x\ge\log 2\), stop when \(L_k\le e^{-x}\). If this happens then \(F(L_k)^3/(1+L_k)^2\ge F(1/2)^3/(3/2)^2>1/700\), using \(\log 2<7/10\). Conditional Jensen twice as in (15) bounds this function of \(L_k\) by the conditional \(P^0\) mean of the same function of \(\ell\). Summing on the disjoint stopping events, then changing law at the stop, proves
\[
       P(M^-\ge x)\le700c^3 e^{-x},\qquad
       E_P[(M^-)^k 1_{\{M^-\ge\log2\}}]\le700c^3 k!
                     \quad (k=0,1,2,3).                            \tag{16}
\]
For the moment bound the same exponential majorant bounds the tail of the restricted variable below \(\log 2\) by monotonicity, with k zero read as the event probability.

**Own list.** On side 1 use \(\mathcal H_{j-1}=(R,T_1,u_{<j})\) with terminal list J, so \(L_{j-1}\) is the likelihood to that point. The conditional mean of all remaining one-step relative entropies in (13) is
\[
 Y_j=E_P[\log\ell\mid\mathcal H_{j-1}]-\log L_{j-1}
   =\frac{E^0[F(\ell)\mid\mathcal H_{j-1}]-F(L_{j-1})}{L_{j-1}} .
\]
At \(L_{j-1}\ge1/2\), \(Y_j\le3 E^m[h_0(\ell)\mid\mathcal H_{j-1}]\). Otherwise \((\log x)_+\le 1+2h_0(x)\), by \(\log x=F(x)/x+(x-1)/x\) at \(x\ge1\), gives
\(Y_j\le2 E_P[h_0(\ell)\mid\mathcal H_{j-1}]+1+M^-\).
Apply the maximal inequality to both martingales and (16) to the exceptional term. Thus
\[
 \|\max_j Y_j\|_{3,P}\le
       \big(3\cdot\tfrac32+2\cdot\tfrac32+(16\cdot700)^{1/3}\big)c
       \le30 c.
\]
Here \(16=1+3+3\cdot2+6\) from the cube of \(1+M^-\). Put \(D_j=\sum_{k\le j} x_k,\ D_0=0\) temporarily. Both \(x_j,D_j\) are known before \(u_j\) in this filtration. Therefore
\[
 E B_1^3
    =E\sum_j (D_j^2-D_{j-1}^2)\sum_{k\ge j}x_k
    \le\tfrac94 E\sum_j (D_j^2-D_{j-1}^2)Y_j
    \le\tfrac94 E[B_1^2\max_j Y_j].
\]
Hölder proves the first part of (14). The other order uses \(R,T_2,z_{<e}\).

**Opposite list.** For \(d_{1j}\) start with the side 2 likelihood. Extend both laws by drawing \(T_1,J\) given \(R,T_2\) according to P. Under the product extension S is independent of \(T_1,J\) conditional on R. Under the true extension the joint field on these readings is restored. Write \(\ell_*=dP(S\mid R,T_1)/dP(S\mid R)\) and \(L_j=dP(S\mid\mathcal A_j)/dP(S\mid R)\), evaluated at the same S. These are projections of the extended likelihood onto \(R,T_1,S\) and \(R,S,u_{<j}\), respectively, under the product law. Hence
\[
 d_1^*\le E_P[(\log\ell_*)_++M^-\mid R,T_1,J],\qquad
                        M^-=\max_j(-\log L_j)_+ .                   \tag{17}
\]
The conditional law of S on the right is \(P(S\mid R,T_1)\) for all j.

For \(x\ge1\), \(F(x)\ge(x-1)^2/(2x)\) by integrating the second derivative, so \(\log x\le 2h_0(x)+2\sqrt{h_0(x)}\). For \(1/2\le x\le1\), \(F(x)\ge(1-x)^2/2\) and \(-\log x\le4\sqrt{h_0(x)}\). Conditional Jensen as in (15) gives \(\|h_0(\ell_*)\|_{3,P}\le c_2\). Applying (15)–(16) in (17) gives
\[
 \|d_1^*\|_3
 \le 2c_2+2\sqrt{c_2}+4\sqrt{3c_2/2}+(6\cdot700)^{1/3} c_2
 \le 7\sqrt{c_2}+19c_2 .
\]
Reversing the roles uses the extension from \(T_1,J\) by \(T_2,S\). This proves (14).

With \(b(c)= (9/4)\,30c,\ p(c)= 7\sqrt c+19c,\ v(c)=1+\sqrt{2p(c)}+p(c)\), use \(E[B_i^2d_i^*]\le\|B_i\|_3^2\|d_i^*\|_3\) in (10). Equations (4),(11) yield the sufficient estimate
\[
 \boxed{\displaystyle
 \sum_{j,e} D_{je}\le
  2 b(c_1)b(c_2)\left(1+\sqrt{v(c_1)v(c_2)}\right).}                \tag{18}
\]
There is no common-prefix input left in (18). For instance, a uniformly small bound \(c_i\le\epsilon\) gives a charge of order \(\epsilon^2\) as \(\epsilon\to0\). The constants are conservative. The direct (11) allows a smaller price on the marked histories.

### 5. A signed estimate using a single middle skin

There is a second use of the projections in (3). For each \(C_0\) project the **densities** instead of their unit features, obtaining \(X_i=E[q_i\mid C_0,T]\) and \(p_i=P_{je}q_i\). Use \(x,y\) for the two fresh endpoint variables in this section. Then \(p=P_{je}(X_1 X_2)\) is their joint density and \(p_0=p_1p_2\). Define
\[
 G=p+3p_0,\qquad
 \omega=\frac{X_1-p_1}{X_1+p_1}\frac{X_2-p_2}{X_2+p_2}.
\]
For each \(x,y,C_0\) multiply the conditional T law by
\((X_1+p_1)(X_2+p_2)/G\), of conditional mean one. Denote variance under this law by \(\operatorname{Var}_*\). Then
\[
 \begin{split}
 E_0[\theta_{\rm ord}^2\mid C_0]
 &\le4d_2(p,p_0)=2\int\frac{(p-p_0)^2}{p+p_0}\\
 &\le 6\int\frac{(p-p_0)^2}{G}\\
 &=24 P_{je}\big[d_2(X_1,p_1)d_2(X_2,p_2)\big]
                         -6\int G\operatorname{Var}_*(\omega).
                                                                    \tag{19}
 \end{split}
\]
Here and below the integrals without arguments in this section are over product Haar. The first line is SEED22 (8) and the first line of (9) with ordinary independent inputs and output law given the input. In particular \(E_{p_1}d_2(p(\cdot\mid x),p_2)=d_2(p,p_0)\). The second line uses \(G\le3(p+p_0)\). In the last line the tilted mean is \((p-p_0)/G\) by the signed identity \(p-p_0=P_{je}[(X_1-p_1)(X_2-p_2)]\). Its tilted second moment after multiplication by G and integration factors into the two indicated one-link charges with coefficient four.

This gives a test of the actual centered transfers through T with bounded individual distances. The variance subtraction is internal to (19). The left side already includes the subtraction of \(L_{je}\) after averaging. Subtracting it again would be incorrect. When the two separators are conditionally independent given the prefixes, \(p=p_0\) and the entire charge \(D_{je}\) equals \(L_{je}\). For example a shared revealed flag can switch both local channels from constant to informative while the two separators remain independent given the flag. The coincidence before the signed projection then records the shared flag.

**A limit on first-moment tests.** Consider instead a fixed prefix and two binary separators each of mean \(\delta\), with probability of both one equal to \(\delta^2+\kappa\delta(1-\delta)\). Use the bits themselves as endpoint readings. The centered correlation norm is \(\kappa\) for \(0<\kappa<1\). Write \(a,b,b,c\) for the four joint masses in order \(00,01,10,11\). For two independent copies, both endpoint pairs differ with probability \(2(ac+b^2)\) and the exchange contrast there has magnitude \((ac-b^2)/(ac+b^2)\). Tied pairs give zero. Thus
\[
 D=2(ac+b^2),\qquad D-L=2(ac-b^2)^2/(ac+b^2).
\]
For \(\kappa=\sqrt{\delta}\) and \(\delta\downarrow0\), both are asymptotic to \(2\delta\kappa\). Each \(m_i=2\delta(1-\delta)\). The tensor square in (2) is at most \(\kappa^2 m_1m_2\), while the scalar covariance supplies the leading order. The product of the two single-side informations is only \(O(\delta^2\log^2\delta)\). Here the feature formulas at zero masses mean limits from positive channels. One can add independent flips tending to zero sufficiently fast at each \(\delta\) by continuity of the finite exchange experiments. This control rules out a general replacement by the product of the two means or informations even with a vanishing middle norm and the signed projection. It makes no assertion about which probability laws occur in Wilson.

### 6. Ordinary Wilson bound on the likelihood input

Take \(\beta\ge1\), with R to J and each outer list to its own separator at least two layers apart. For either side let N count its chords in the fresh-square order of SEED6 §6 and let \(\ell\) be its whole-list likelihood in (12). There is an absolute \(C_*\) such that
\[
 \begin{split}
 P(\log\ell>C_* N+3u)&\le2e^{-u}\qquad(u\ge0),\\
             c_i^3&\le C\big(1+N^2 I_i\big)\quad(N\ge1).           \tag{20}
 \end{split}
\]
All tail probabilities here include the true pin R and the separator. In particular this supplies a coupling-independent bound per chord. The order used to prove (20) does not restrict the orders in (1)–(19), since the whole-list likelihood is invariant under reordering.

For the first assertion each step attaching a new vertex has Haar law even conditional on the separator and R, by vertex gauge rotation fixing the earlier links and both pinned readings. On each chord the fresh plaquette w is a Haar isometry of the new link. The conditional density is at most \(\Lambda=16\sqrt{\mathrm e}(6\beta)^{3/2}\) by the single-link cap of SEED13 §1. Let \(p_{\rm own}\) be the entire endpoint density given R alone. Use an auxiliary probability density Q on the list with Haar attachments and independent conditional chord factors \(e^{-\beta c(w)}/J(\beta)\), where \(c(w)=1-\operatorname{ReTr}(w)/2\), \(J(t)=\int e^{-tc(w)}\,dw\). This sequential product integrates to one. Hence
\[
 \log\ell\le N\log(\Lambda J(\beta))+\beta\sum_{\rm chords}c(w)
                            +\log(Q/p_{\rm own}),\qquad
                 E_P[Q/p_{\rm own}]=1 .
\]
The last expectation averages out the separator. The fresh faces are distinct since each new one uses a previously unrevealed edge. Simultaneously soften those faces to half coupling. The normalized central coefficients can only decrease by the Bessel ratio comparison of SEED4 §3. Apply R552ch (1) on the unconditioned periodic torus, restoring the normalizations, to get
\[
 E_P\exp\big(\tfrac12\beta\sum_{\rm chords}c(w)\big)
                   \le (J(\beta/2)/J(\beta))^N .
\]
This uses the arbitrary-face comparison since the faces can point in different directions. Both \(\Lambda J(\beta)\) and \(J(\beta/2)/J(\beta)\) are bounded by absolute constants by SEED13 §2. Take \(C_*\) at least the sum of the log of the first upper bound and twice the log of the second. The union bound yields (20), without any independence between the two exceptional events.

For the moment assertion integrate \(F(\ell)h_0(\ell)^2\) against \(P^0\). On \(\ell\le1\) use \(h_0\le1\), and on \(1<\ell\le\exp[(C_*+3)N]\) use \(h_0\le\log\ell\). The contribution is at most \(C N^2 I_i\). Above this threshold the integral is bounded by the true expectation of \((\log\ell)^3\) restricted to the same tail. By the first line this is at most \(C(1+N^3)e^{-N}\), proving the second line.

For a physical-width comparison take \(w,d\) bounded below by fixed positive multiples of s with the separators near the two trisection points. Let H be any sufficiently large integer satisfying
\[
                   s\ge(10H^{10})^4,\qquad
                   \beta\ge(10H^{10})^{80}.
\]
Then, under the Wilson inputs to SEED11,
\[
                 I_i=O(s^3 H^{-3}),\qquad c_i=O(s^3/H).            \tag{21}
\]
Indeed \(I_1=I(J;T_1)-I(R;T_1)\) and \(I_2=I(S;T_2)-I(S;R)\). Bound each first information by the one between its inner skin and the complete skin H layers outward from that same inner skin, using separation. The raw estimate SEED11 (3),(5) with the translated geometry in SEED22 §7 applies. All inner sides are between s and \(3s\), and \(H\) is eventually shorter than either collar. The entropy comparison uses no terminal label or observation. Apply (20) with \(N=O(s^3)\). Thus the moment estimate improves with a growing microscopic H, even at much larger actual separation. Inserting (21) into (18) alone gives no useful contraction at physical width.

For comparison at fixed \(0<\beta<2/9\) the single-link argument of SEED22 §6 bounds the log density ratio oscillation between two separator pins by
\(\Delta_i=72\beta(9\beta/2)^{r_i-1}\) for minimum distance \(r_i\) on that side. Normalization and mixture give \(|\log\ell|\le n_i\Delta_i\) with \(n_i\) its list length. Since \(h_0(e^x)=O(x^2)\) at zero, \(c_i=O((n_i\Delta_i)^2)\) once \(n_i\Delta_i\le1\). This verifies small costs at proportional width in that fixed-coupling regime. SEED22 also gives the stronger direct pointwise check uniform over the force tilt.

### 7. Physical use with the force retained

Keep the same earlier field \(v_0\) of SEED19 (2), the noisy history \(\mathcal D=(t,B_Y,C,\sqrt t\,U+G)\), and \(\mathcal E=(\mathcal D,R)\). With the SEED22 bracket \([f]=\tfrac12\int_0^{T_{\rm obs}}E[\sigma^2 f]\,dt\), write
\[
 H_{\rm in}=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\quad
 V=[|H_{\rm in}|^2],\qquad Y_*=[|E[H_{\rm in}\mid\mathcal E,S]|^2].
\]
For the increment \(A=E[H_{\rm in}\mid\mathcal D,C_0,u_j]-E[H_{\rm in}\mid\mathcal D,C_0]\), the force weight W of SEED22 §5 integrates the actual \(|A(u_j)-A(u'_j)|^2\) in the history at fixed R and normalizes to mean one. Use their zero convention for an inactive entry. Let \(E_{je}(K)=E_0[(W-K)_+\theta_{\rm ord}^2]\) and \(L_{je}\) be the exact loss in SEED22 (11) from projecting the two assignment means onto the separately unordered endpoint pairs and their common prefix.

For the centers of (13), let \(\mathcal B\) be the minimum of the upper bounds (11),(18) and \(\sqrt{U_1U_2}+\sum_{j,e}E[\tfrac12\sqrt{\tau_1\tau_2}+\rho_1\rho_2]\) from (3)–(4). Write \(\mathcal J\) for the sum over entries of the prefix averages of the last line of (19). For \(K\ge1\),
\[
 \boxed{\displaystyle
 B_{h,l}\le Y_*\le V Z,\quad
 Z=\min\left\{1,\ K\min\left(\mathcal B-\sum_{j,e}L_{je},
                        \mathcal J\right)+\sum_{j,e}E_{je}(K)\right\}.}
                                                                    \tag{22}
\]
This follows from SEED22 (11)–(12) and the squared Frobenius bound of (16) there. One can keep the entrywise version of (3) or (19) for a matrix bound. At the terminal X, projection onto \((B_X,A(X))\) decreases the cost by the bracket of the squared discarded conditional mean. No averaging over the physical labels has changed the law of the weight.

## Not done / not checked

**GAP:** The signed transfer in (19), the force excess and the marked costs in (11) are uncontrolled at the required amplitudes for running coupling. The first obstacle to using (18) alone is that (21) is a per-area gain, whereas (18) takes the full costs. One may impose \(VZ\le W_h/7\) as one sufficient way to apply SEED19. More generally the required weighted excess is
\[
         \sum_q(h_{q+1}/s)^3(V_q Z_q-W_{h_q}/7)_+=o(1)
\]
with the starting and observation hypotheses of SEED19 (19)–(20). Thus \(V_q/W_{h_q}\) remains a separate input. Use \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at fixed physical length on the same issued fits, cutoff first at fixed outer index and then the prescribed outer returns. The other terms of SEED16 (15), the remaining masks and the continuum mass gap are open.

## Resume here

Try a finite collection of signed modes for (19) at each common prefix. The output coordinates of a normalized positive one-link mixture have a uniform harmonic tail by analyticity in three quaternion circles. The needed error is on the squared exchange charge after summing the two lists. Any truncation should pay that error before using the physical threshold.
