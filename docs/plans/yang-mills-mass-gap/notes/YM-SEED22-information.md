# YM-SEED22. Signed information through two Wilson collars

## Result

At a true pair of reveal prefixes the exchange cost in SEED21 admits an entropy upper bound with explicit subtractions. The exact force weighting changes the input distribution. A positive kernel identity separates the effect of this change from the independent-pair cost. The weighted information and the squared exchange ratio are comparable at every finite Wilson coupling, with a coupling-dependent reverse bound.

For two full intervening skins, (13)–(16) below bound the signed jump matrix by conditional information on each side. The bound charges force concentration and coincidence of the two responses separately. The information sums have exact shielding subtractions and introduce no extra count of surface links. For example, at physical width a bound of order \(s^{-3}\) on each of the two sets of one-link informations suffices for the required power of s in each matrix entry if the additional factors stay bounded. The constants and incoming cost matter.

There are two limitations. A binary control rules out dispensing with force concentration on the basis of information alone. In the Wilson microscopic doubling of SEED18b the whole-surface information charge can diverge while the propagated squared prediction drops by a factor tending to sixteen. The signed physical bound remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED11, SEED18b and SEED19–21. The starting Jensen–Shannon identity is from the PI review of SEED21. Same-family collaborators contributed the harmonic kernel, collar and entropy estimates. Paper only. All logarithms are natural.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED11-propagated SEED18b-doubling SEED19-field \
         SEED20-jump SEED20b-swaps SEED21-staples
do
    git show 2e4cecd2d:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Fixing the law and the force

Use the periodic Wilson field, exact masks and observations of SEED19 §1. Inward from R at h, take J at \(h+w\) and the full raw endpoint S at \(l=h+w+d\). For a compressed terminal the full list is X, followed by projection to \((B_X,A(X))\) as in SEED20 §1. Keep \(\mathcal D=(t,B_Y,C,\sqrt t\,U+G)\), \(\mathcal E=(\mathcal D,R)\) and the same bracket \([f]=\tfrac12\int_0^T E[\sigma^2 f]\,dt\). The earlier Poisson field \(v_0\) stays fixed. As in SEED20b let
\[
 H=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\quad
 V=[|H|^2]=B_{h,h+w},\quad Y_*=[|E[H\mid\mathcal E,S]|^2].
\]
Thus \(B_{h,l}=Y_*\) at a full endpoint and \(B_{h,l}\le Y_*\) after compression, with difference the squared norm of the discarded conditional mean. This is the invariant projection of SEED19b.

Take any fixed orders on the raw lists \(u_1,\ldots,u_m\) of J and \(z_1,\ldots,z_n\) of S. At crossing \((j,e)\) abbreviate
\[
 \begin{split}
 u&=u_j,\quad z=z_e,\qquad
 C_0=(R,u_{<j},z_{<e}),\quad \mathcal C=(\mathcal D,C_0),\\
 A(u)&=E[H\mid\mathcal C,u]-E[H\mid\mathcal C],\\
 a&=E[|A(u)|^2\mid\mathcal C],\qquad a_{je}=[a].
 \end{split}
\]
The symbol A in the increment differs from the terminal label. Conditional on \(\mathcal C\), the pair law is \(\mu(du)q_u(dz)\), with all other free links integrated. This law depends only on \(C_0\) by separation at R. The increment retains the full history. Use independent conditional pairs \((u,z),(u',z')\) and the exchange contrast \(\theta\) of SEED21 (1). Define
\[
             r_{je}^2=\frac{[|A(u)-A(u')|^2\theta^2]}{2a_{je}} .      \tag{1}
\]
A zero denominator gives a zero entry everywhere below. The exchange comparison SEED20b (5),(10) gives
\(Y_*\le V\min(1,\|\mathsf R\|_{2\to2}^2)\) for \(\mathsf R=(r_{je})\). The information estimates concern this sufficient matrix.

### 2. One entry with the actual change of input distribution

Work at fixed \(\mathcal C\) with \(a>0\). The conditional force-weighted pair law and its common marginal are
\[
 \begin{split}
 d\gamma(u,u')&=\frac{|A(u)-A(u')|^2}{2a}\,d\mu(u)d\mu(u'),\\
 d\rho(u)&=\frac{|A(u)|^2}{a}\,d\mu(u),\qquad
                    \lambda=(\mu+\rho)/2.                          \tag{2}
 \end{split}
\]
Centering proves the marginal assertion. Given the two inputs put \(q=q_u,\ q'=q_{u'}\), \(p_\lambda=\int q_u\,d\lambda\), \(p=\int q_u\,d\mu\), and set
\[
  P=q\otimes q',\quad Q=q'\otimes q,\quad M=(P+Q)/2,\quad
  b=(q+q')/2,\quad \Gamma(q,q')=E_P\theta^2 .
\]
Here \(\theta=(P-Q)/(P+Q)\) in density notation. The square is invariant under transposition, so \(E_M\theta^2=\Gamma\). Write \(D\) for relative entropy, \(\mathrm{JS}\) for equal-weight Jensen–Shannon divergence and \(I_\lambda=E_\lambda D(q_u\|p_\lambda)\) for the one-link information with input \(\lambda\). Let
\[
          j_0(t)=\tfrac12\{(1+t)\log(1+t)+(1-t)\log(1-t)\}.
\]
Then \(\mathrm{JS}(P,Q)=E_M j_0(\theta)\) and
\[
      \mathrm{JS}(P,Q)+D(M\|b^{\otimes2})=2\,\mathrm{JS}(q,q').
\]
The last identity computes the mean of \(D(P\|b^{\otimes2})\) and \(D(Q\|b^{\otimes2})\) in two ways. Also \(E_\gamma\mathrm{JS}(q,q')=I_\lambda-E_\gamma D(b\|p_\lambda)\) by the common marginal. Consequently the exact signed charge is
\[
 \begin{split}
 {\cal G}&:=E_\gamma\Gamma(q,q')=4 I_\lambda-\mathcal L,\\
 \mathcal L&=4E_\gamma D(b\|p_\lambda)
       +2E_\gamma D(M\|b^{\otimes2})
       + E_\gamma E_M\{2j_0(\theta)-\theta^2\}\ \ge0,\qquad
 r_{je}^2=\frac{[a{\cal G}]}{a_{je}} .                              \tag{3}
 \end{split}
\]
The last integrand is nonnegative by \(j_0''(t)=1/(1-t^2)\). In particular it is at least \(\theta^4/6\) by integrating the lower bound \(1+t^2\) for the second derivative of \(j_0\). These terms are all on the ordinary two-output laws with the force-weighted inputs.

Writing \(I_\mu=E_\mu D(q_u\|p)\), isolate the concentration term by
\[
 I_\lambda= I_\mu+
       \frac{1}{2a}\operatorname{Cov}_\mu(|A(u)|^2,D(q_u\|p))
                              -D(p_\lambda\|p).                    \tag{4}
\]
Indeed \(E_\lambda D(q_u\|p)=I_\lambda+D(p_\lambda\|p)\). There is also a tilt of the prefix by a in (3). All divisions by a are confined to positive a. At infinite T the bracket need not have finite mass. The expressions multiplied by a are integrable by \(a_{je}<\infty\) and the fixed-cutoff density bounds below.

### 3. An exact positive feature and a reverse check

For a single link given all others the density is \(e^{h\cdot z}/Z(|h|)\) against normalized Haar, with \(|h|\le6\beta\) by the six staples. Here \(Z(k)=\int e^{kz_1}\,dz\). The derivative of \(\log Z\) lies in \([-1,1]\), so the minimum \(e^{-k}/Z(k)\) is nonincreasing and the maximum \(e^k/Z(k)\) is nondecreasing. Every mixture, including \(q_u,p_\lambda\), lies between \(e^{-6\beta}/Z(6\beta)\) and \(e^{6\beta}/Z(6\beta)\). For positive densities define the unit vector
\[
   \Psi(q)(z,z',t)=\sqrt2\,q(z)\exp[-t q(z)/q(z')],\qquad t\ge0
\]
in the space with product Haar on \(z,z'\) and Lebesgue measure on t, here just an integration variable. Direct integration gives
\[
 \langle\Psi(q),\Psi(q')\rangle
       =\iint \frac{2P Q}{P+Q}=1-\Gamma(q,q').                    \tag{5}
\]
For \(m_\nu=E_\nu\Psi(q_u)\), expand the weight in (2) to obtain
\[
 {\cal G}=E_{\lambda\otimes\lambda}\Gamma
      +\tfrac14\|m_\mu-m_\rho\|^2
      +\frac1a\|E_\mu[A(u)\otimes\Psi(q_u)]\|^2 .                   \tag{6}
\]
Indeed \(E_\gamma\langle\Psi,\Psi'\rangle\) is \(\langle m_\rho,m_\mu\rangle\) minus the last term. These positive corrections quantify the effect of using the actual pair distribution instead of independent copies of its force-biased marginal.

For any reference q' define
\[
       d_2(q,q')=\tfrac12\int\frac{(q-q')^2}{q+q'} .
\]
This is the squared conditional mean of a fair sign distinguishing q from q', averaged over its output. Keeping only the first coordinate of the experiment distinguishing P from Q gives \(\Gamma\ge d_2(q,q')\) by conditional Jensen. Thus (6) and convexity of \(d_2\) in its second argument give
\({\cal G}\ge E_\lambda d_2(q_u,p_\lambda)\). For \(x=q_u/p_\lambda\) one has \(\log x\le12\beta\). If \(x\le1\), then
\(x\log x-x+1\le(x-1)^2/(x+1)\)
using \(\log x\le2(x-1)/(x+1)\) there. For \(x\ge1\) use \(x\log x-x+1\le(x-1)\log x\) and \(2\log x/(x-1)\le2\). Hence
\[
       \frac{I_\lambda}{4+24\beta}\le {\cal G}\le4 I_\lambda,
             \qquad I_\lambda\ge I_\mu/2 .                          \tag{7}
\]
The latter follows from concavity in the input distribution, or from (2) by expressing both input informations relative to \(p_\lambda\). This comparison is for the sufficient exchange statistic. It gives no reverse estimate for the predicted fraction in the original physical test.

**Controls.** For fair \(u=\pm1,\ A(u)=u,\ q_u(z)=(1+\epsilon uz)/2\) on \(z=\pm1\), \(\lambda=\mu\) while \(\gamma\) always pairs opposite signs. Differing outputs have probability \((1+\epsilon^2)/2\) and give \(|\theta|=2|\epsilon|/(1+\epsilon^2)\). Thus \({\cal G}=2\epsilon^2/(1+\epsilon^2)\), whereas \(I_\lambda=j_0(\epsilon)\). The factor four is sharp near independence. Now let one input have probability \(\delta\) and take A to be its centered indicator. Use the same two fixed output laws with \(0<\epsilon<1\). Again \(\gamma\) pairs opposite inputs and the charge is unchanged. But \(I_\mu\) tends to zero, bounded by the binary input entropy. This rules out a uniform comparison using ordinary information alone even for bounded test functions. It is a probability control, without any assertion about the occurrence of these histories in Wilson.

### 4. An independent-pair inequality

For the two sides of a separator we will need the ordinary independent input pair, before the force weighting. Let X be any input with law \(\nu\), Y its output with conditional densities \(q_x\), \(p=\int q_x\,d\nu\). At fixed \(q,q'\) put \(b=(q+q')/2,\ x=(q-q')/(q+q')\) in this paragraph only. For two independent draws from b write x,y for these two scores and \(m_k=E_b x^k\). The density of M relative to \(b^{\otimes2}\) is \(1-xy\), and \(\theta=(x-y)/(1-xy)\). Therefore
\[
 \begin{split}
 1-\Gamma(q,q')
   &= E\frac{(1-x^2)(1-y^2)}{1-xy}
        =\sum_{k\ge0}(m_k-m_{k+2})^2,\\
 \Gamma(q,q')&\le 2d_2(q,q')-d_2(q,q')^2 .
 \end{split}                                                        \tag{8}
\]
For the compact positive Wilson densities the power series is absolutely integrable at fixed cutoff. More generally the absolute sum in the integrand is bounded by two for positive densities since \(1-|xy|\ge1-|x|\). The first term uses \(m_0=1,\ m_2=d_2\).

Since \(2rs/(r+s)=\int_0^\infty 2r e^{-tr}s e^{-ts}\,dt\) for \(r,s>0\), \(d_2(q,q')\) is one minus the inner product of two unit vectors \(\Phi(q)(z,t)=\sqrt2 q(z)e^{-tq(z)}\). Thus
\[
 \begin{split}
 E_{\nu\otimes\nu}d_2(q_X,q_{X'})
 &= 2E_\nu d_2(q_X,p)-\|E_\nu\Phi(q_X)-\Phi(p)\|^2,\\
 E_{\nu\otimes\nu}\Gamma(q_X,q_{X'})
 &\le \tfrac94 I(X;Y)
     -2\|E_\nu\Phi(q_X)-\Phi(p)\|^2
     -E_{\nu\otimes\nu}d_2(q_X,q_{X'})^2 .                           \tag{9}
 \end{split}
\]
For the second line use (8) and \((r-1)^2/(r+1)\le(9/8)(r\log r-r+1)\). To prove the scalar inequality put \(f(r)=9(r\log r-r+1)-8(r-1)^2/(r+1)\). For \(r\ge1\), \(f''=9/r-64/(r+1)^3\ge0\) and \(f(1)=f'(1)=0\). At any interior minimum below one substitute \(9\log r=8-32/(r+1)^2\), giving \(f(r)=(1-r)(3r-1)^2/(1+r)^2\). Also \(f(0)=1\) by continuity.

### 5. Two signed collars on the actual annulus

Take two complete separating skins \(T_1,T_2\) between J and S in that order. They may coincide. In the notation of SEED20b, \(R,J,T_1,T_2,S\) are ordered inward, with each distinct consecutive pair at least one anchor layer apart. For \(d\ge2\) one can take a common middle skin. At physical distance growing in lattice units one can take two separate skins near the two trisection points. Use this same choice for all entries of the crossing.

Here \(\mathbb E_0\) denotes an ordinary **probability** experiment. Sample \(C_0\) from the original Wilson law, then two independent copies of the remaining inward variables conditional on \(C_0\). Denote the two pairs of separator values by \((T_1,T'_1),(T_2,T'_2)\). The full separating skins give the conditional chain
\[
                 u\ \longrightarrow\ T_1\ \longrightarrow\ T_2
                          \longrightarrow\ z\quad\text{given }C_0 .
\]
In particular the posterior u channel given both separators depends only on \(T_1\), and the z channel only on \(T_2\). To see this, before any prefix pins the joint density factors at the full separators. The earlier J readings multiply or restrict only the first side, the earlier S readings only the last. The intermediate factor is untouched. With a single separator this is just conditional independence of the sides.

In this pair experiment condition on \(C_0\) and the two separately unordered pairs \({\cal U}=(\{u,u'\},\{z,z'\})\). As in SEED21 let \(\epsilon,\eta\) indicate which of the ordered values in each pair belongs to the first copy. On additionally giving the **labeled** separator values in both copies, these signs are conditionally independent. Their conditional means \(\alpha,\zeta\) are the signed exchange contrasts for the respective two u laws given \(T_1,T'_1\), and the two z laws given \(T_2,T'_2\). Thus, in canonical order,
\[
 \theta_{\rm ord}=E_0[\alpha\zeta\mid C_0,{\cal U}],\qquad
 g_1=E_0[\alpha^2\mid C_0,T_1,T'_1],\quad
 g_2=E_0[\zeta^2\mid C_0,T_2,T'_2].                                \tag{10}
\]
For each fixed pair of pins, \(g_i\) is exactly the \(\Gamma\) of their two outgoing laws, since squaring removes the sorting sign. The exposed matrices here are conditional averages through whole collars. We never average the absolute product of hidden staple differences.

To put the earlier force back define
\[
 W=\frac{1}{2a_{je}}\cdot\frac12\int_0^T
     E\!\left[\sigma^2|A(u)-A(u')|^2\mid R\right]_{\rm hist}\,dt .
\]
Inside this formula keep the displayed raw prefixes and both input values fixed as arguments of A. Average **only** \(\mathcal D\) in its true noisy experiment given R at that t. This is legitimate because, given R, the full inward variables are independent of the Y-side observations. In particular \(\mathbb E_0 W=1\) for \(a_{je}>0\), also at infinite T by Tonelli and finiteness of \(a_{je}\). W is measurable in \((C_0,{\cal U})\), and \(r_{je}^2=\mathbb E_0 W\theta_{\rm ord}^2\). For \(a_{je}=0\) put \(W=E_{je}(K)=0\), keeping all unweighted quantities in (11)–(15) defined by the same probability experiment on every raw pair. Set
\[
 \begin{split}
 D_{je}&=\mathbb E_0[g_1g_2]=\mathbb E_0[\alpha^2\zeta^2],\\
 L_{je}&=\mathbb E_0\operatorname{Var}(\alpha\zeta\mid C_0,{\cal U}),\\
 \mathbb E_0\theta_{\rm ord}^2&=D_{je}-L_{je}.
 \end{split}                                                        \tag{11}
\]
The first line uses conditional independence of u and z given the separators in each copy. The two factors \(g_1,g_2\) need **not** be independent. For any chosen \(K\ge1\), clipping W gives
\[
 \begin{split}
 r_{je}^2
   &\le K(D_{je}-L_{je})+E_{je}(K),\\
 E_{je}(K)&=\mathbb E_0[(W-K)_+\theta_{\rm ord}^2]
                      \le\mathbb E_0[(W-K)_+] .                     \tag{12}
 \end{split}
\]
This retains the loss from integrating the signed product before squaring. If one uses the weaker tail on the right, a large tail alone can spoil the test. Alternatively Cauchy in \(\mathbb E_0(W-1)\theta_{\rm ord}^2\) gives the upper bound \(D_{je}-L_{je}+\sqrt{\operatorname{Var}_0 W\,\operatorname{Var}_0(\theta_{\rm ord}^2)}\) when finite and \(a_{je}>0\). The weight W itself requires no far separator input.

Write \(P_{je}=I(u_j;T_1\mid C_0)\), \(Q_{je}=I(z_e;T_2\mid C_0)\), using mutual information averaged over \(C_0\). By (9), conditional on \(C_0\) with input the separator and output the fresh link, \(G_1:=\mathbb E_0 g_1\le(9/4)P_{je}\) and \(G_2:=\mathbb E_0 g_2\le(9/4)Q_{je}\). One may subtract the last two terms of (9) after averaging the prefix. Define the nonnegative factor \(\Lambda_{je}=D_{je}/(G_1G_2)\), taken to be zero if either mean is zero, in which case \(D_{je}=0\). We obtain
\[
 r_{je}^2\ \le\
      K\left(\tfrac{81}{16}\Lambda_{je}P_{je}Q_{je}-L_{je}\right)
                          +E_{je}(K).                              \tag{13}
\]
In particular \(\Lambda_{je}\) does not contain the Poisson field. By Cauchy it is bounded by the product of the two ratios \((\mathbb E_0 g_i^2)^{1/2}/G_i\) when both are defined. Equivalently use \(D_{je}=G_1G_2+\operatorname{Cov}_0(g_1,g_2)\) in (12). The covariance can reflect both the common prefix and the intervening slab. Setting it to zero without a proof would change the criterion.

### 6. Exact information sums and a physical-width criterion

Use the common, unweighted probability law of the raw field for the following informations. Put
\[
     I_{je}=I(u_j;z_e\mid R,u_{<j},z_{<e}),\quad
     p_j=I(u_j;T_1\mid R,u_{<j}),\qquad
     q_e=I(z_e;T_2\mid R,z_{<e}).
\]
By complete separation at \(T_1,T_2\) and the chain rule,
\[
 \begin{split}
 P_{je}&=p_j-\sum_{f<e} I_{jf},\qquad
 Q_{je}=q_e-\sum_{i<j} I_{ie},\\
 \sum_{j,e} I_{je}&=I(J;S\mid R),\\
 \sum_j p_j&=I(J;T_1\mid R),\qquad
 \sum_e q_e=I(S;T_2\mid R).                                        \tag{14}
 \end{split}
\]
For instance \(I(u_j;T_1,z_{<e}\mid R,u_{<j})=p_j\) since after \(T_1\) the output prefix gives no extra information on the input. Expanding in the opposite order gives the first subtraction. The other follows by reversal with \(T_2\). These identities concern actual raw lists, with no path law assigned to the matrix entries. One can use \(I(S;T_2\mid R)=I(S;T_2)-I(S;R)\) and \(I(J;T_1\mid R)=I(J;T_1)-I(R;T_1)\) as well.

For instance with \(\Lambda\ge\max_{je}\Lambda_{je}\), put
\[
 \begin{split}
 {\cal T}&=\sum_{j,e}
     \left(p_j-\sum_{f<e}I_{jf}\right)
     \left(q_e-\sum_{i<j}I_{ie}\right)
          \le I(J;T_1\mid R)I(S;T_2\mid R),\\
 Z_{\rm col}&=K\left(\tfrac{81}{16}\Lambda{\cal T}
                                -\sum_{j,e} L_{je}\right)
                           +\sum_{j,e}E_{je}(K),\\
 Z_{\rm one}&= K\tfrac94 I(J;S\mid R)+\sum_{j,e} E_{je}(K).
 \end{split}                                                        \tag{15}
\]
The one-step bound uses (9) with independent inputs u directly at each prefix and clipping as in (12). One may retain the two negative terms in (9), or use (3) entrywise and avoid clipping entirely. Thus with \(Z=\min(1,Z_{\rm col},Z_{\rm one})\)
\[
                   B_{h,l}\le Y_*\le V\|\mathsf R\|^2,\qquad
                   Y_*\le V Z .                                    \tag{16}
\]
Indeed sum the squared estimates to bound the squared Frobenius norm, which controls the squared operator norm. For less loss retain the nonnegative matrix of square roots of the individual upper bounds in (13) and take its operator norm, using entrywise domination on absolute values. This allows the actual \(\Lambda_{je}\) and the distribution of the force costs over the lists to matter.

For one explicit scale comparison let \(w,d\) both be fixed positive fractions of s, with \(T_1,T_2\) near the trisection points. Suppose \(p_j\le c_1/s^3,\ q_e\le c_2/s^3\). If \(m,n\le C s^3\), then the leading charge in \(Z_{\rm col}\) is at most \((81/16)K\Lambda C^2 c_1c_2\). The force excess \(\sum E_{je}(K)\) is a separate cost. This power counting is conditional. Even at fixed \(K,\Lambda\), the amplitude must be compared to \(W_h/(7V)\) for a successful individual step with \(V>0\).

A check on the ordinary Wilson law at fixed \(0<\beta<2/9\) uses \(r_1,r_2\) anchor distances from the links to their respective separators. Comparing two separator pins while holding the prefix fixed gives the oscillation of the log single-link density ratio at most \(72\beta(9\beta/2)^{r_i-1}\). This is the single-link chord argument of SEED8 §3 and SEED9 (12). Hold the observed link on its chord. A partner is at least \(r_i-1\) from the changed pins. Its mean chord mismatch in an optimal sum coupling is at most \(2(9\beta/2)^{r_i-1}\) by R136 (2) and first hits. The 18 terms cost \(\beta\) each and the chord length is at most two. Common earlier pins only delete paths. Thus the two signed means in (10) have absolute values at most \(\tanh(36\beta(9\beta/2)^{r_i-1})\) respectively. Their product bounds \(|\theta|\) by (10), uniformly under any force weighting. This verifies attenuation at proportional widths in that regime. It does not control the growing-coupling estimate.

### 7. Two obstructions to simpler estimates

**Coincidence of rare marks.** Take a shared binary separator \(T_1=T_2\) that equals one with probability \(\delta\), and both endpoint links as independent binary readings of that bit given it. First use noiseless readings, assigning the order of coincident values by an independent fair coin on each side. For independent separator copies both \(g_i\) equal the indicator of unequal bits. Then \(D_{je}=2\delta(1-\delta)\), \(L_{je}=0\), and \(\Lambda_{je}=1/(2\delta(1-\delta))\). Both one-side informations equal the binary entropy of \(\delta\). Their product is \(o(\delta)\), although the unweighted exchange square is of order \(\delta\). The test uses no force tilt. One may add independent flips of sufficiently small positive probability at each fixed \(\delta\) by continuity of the finite experiments, giving strictly positive conditional channels with the same obstruction. Thus even exact conditional independence given a separator does not justify multiplying two averaged informations with a uniform constant in general.

**Wilson surface charge.** The direct quantity in \(Z_{\rm one}\) can be too large even at a tested doubling. With \(S=\partial_{j-l}\) put \(m_S=s+2(j-l)\), and use the raw endpoint. By complete separation
\[
              I(J;S\mid R)=I(S;J)-I(S;R).                            \tag{17}
\]
Take \(H_0\) divisible by four, \(s\ge(10H_0^{10})^4,\ \beta\ge(10H_0^{10})^{80}\), \(h=H_0/2,\ l=H_0,\ w=d=H_0/4\). Then, under the SEED11 Wilson inputs,
\[
        I(J;S\mid R)=\frac{7\pi^2}{240}\,m_S^3 d^{-3}
                                         (1+O(H_0^{-2})).          \tag{18}
\]
For precision, this uses the **raw information** part of SEED11 §§2–5 with inner skin S. In that note the heat application uses an earlier index at most \(s/4\). Here the inner index can be larger. To verify the geometry for the entropy calculation, center its tangent patches on the facets of S, of side \(m_S\in[s,3s]\), translating outwards by \(d\) or \(d+w\). Use the same six-site margins, tile side \(R_0=H_0^{10}\), prism depth \(H_0^2\). Counting the facets in (7) there changes only the leading count to \(8m_S^3\). Uncovered anchors and omitted chords are \(O(s^3/R_0+R_0s^2)\) since the rim lengths are at most \(3s\) and the product grid rounds by at most one tile on each side. The tangent prisms and their enlargements fit in the \(4s\) shortest period since \(3s+O(R_0)<4s\) eventually. The translated patches are inside the enlarged facets on both signs. The negative-facet pins remain the normal edges into the adjacent layer, disjoint from the patch and pendant for distance at least two. Thus the forest argument, single-face errors, unconditional translated-box estimates and determinants in SEED11 (8)–(20) are unchanged. No heat endpoint choice or Y conditioning is used in this comparison. It gives
\[
  I(S;\partial_{j-l+r})=4m_S^3\{G(r)+O(H_0^{-5})\},\qquad
           G(r)=\pi^2/(120r^3)+O(r^{-5})
\]
at \(r=d,2d\). Subtraction proves (18). As a separate check entirely inside the original inner-index range, take \(l=D,\ h=D-2d\) with the same d and the full terminal X before compression. Formula (17) then gives (18) directly from SEED11 (3),(5).

For the microscopic doubling, the uncorrected one-step charge in (15) diverges for any \(K\ge1\). At fixed grid b and infinite observation time SEED18b gives \(W_l/W_h\to1/16\) and \(W_{h+w}/W_h\to16/81\). SEED19 (6) implies \(\liminf V/W_h\ge16/65>1/7\). Consequently clipping the uncorrected one-step estimate at one would fail this particular sufficient test, even though the information \(W_h\) does fall by the required factor. This does not exclude the matrix or the subtracted criteria. These widths are microscopic on the lattice sequence. At fixed physical separation (18) has no such implication.

## Not done / not checked

**GAP:** For the same doublings, the starting and observation hypotheses of SEED19 (19)–(20) still require an estimate such as
\[
            \sum_{q<K_{\rm end}}(h_{q+1}/s)^3
                         (V_q Z_q-W_{h_q}/7)_+=o(1).                \tag{19}
\]
Here \(K_{\rm end}\) indexes the last doubled skin and is distinct from the clipping height K. This leaves the incoming \(V_q/W_{h_q}\) separate. The force concentration, separator coincidence and signed response sizes are unproved in the required running range. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) use the issued fit at the same cutoffs with their prescribed outer returns. The other terms of SEED16 (15) and the other masks remain separate. No continuum mass gap follows.

## Resume here

An estimate that avoids \(\max\Lambda_{je}\) could charge the common variation of \(g_1,g_2\) through the actual middle slab, leaving their means and the force concentration visible. In the microscopic regime compare the matrix of local informations to (18) before using a total-information bound.
