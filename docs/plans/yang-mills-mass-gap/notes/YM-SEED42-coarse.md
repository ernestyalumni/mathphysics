# YM-SEED42. Two endpoint readings from fixed Wilson reference skins

## Result

At the original physical separation use only two endpoint observations. For each end the observation is a list of binned responses to the **same reference configurations** on a middle skin. The reference list is drawn independently of the field under test. Neither its realized middle skin nor any assignment of intermediate pairs is given to the observer.

The squared sign prediction lost by this reduction has an absolute bound. Under the pointwise inputs of SEED10, along any \(s,\beta\to\infty\) one may take a number n of responses per end with
\[
                   \log n=o(s^3),\qquad E(G-G_T)=o(1).             \tag{1}
\]
The claim applies to the actual Wilson law. The logarithm here is of the **number of functions**, not of the number of possible lists of their values. The list and the integrations defining it can be very expensive.

A second test in §6 gives a single signed middle integral at the same resolution. It bounds G in both directions up to an absolute error tending to zero. It integrates before squaring. No smallness of that remaining integral has been proved.

## Labels

**Conjectured** pending independent review. **Source-claims** for the two applications of SEED10 and the ordinary orbit and prediction identities in SEED12 and SEED41. The PI supplied the endpoint Hellinger split. Author-side readers checked the information geometry and the sampling and projection steps. One supplied the sharper comparison (15). The finite-mixture approximation is a direct form of channel resolvability. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED10-decrement SEED11-propagated SEED12-infrared SEED26-capacity SEED41-annuli SEED41e-odds
do
    git show 97fec65c8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Fixing a true middle law

Use the unselected ordinary periodic SU(2) Wilson field of SEED41 on sides \(4s,8s,8s,8s\) at coupling \(\beta\). Put
\[
  m=\lfloor s/4\rfloor,\quad X=S_0,\quad Z=S_m,\quad Y=S_s,\qquad
  R=\left\lfloor\min\{s^{1/3},\beta^{1/80},m/4\}\right\rfloor .
\]
The raw skin \(S_j\) consists of all positive links with tails on the one-anchor boundary of \([-j,s-1+j]^4\). Use sufficiently large s and \(\beta\) so R is sufficiently large. The group orbits can be taken throughout by SEED41 §1. Indeed the three vertex sets are disjoint, and propagation from an invariant test gives an invariant function at the preceding skin. The exposure of Z below is in the definition of a probability kernel only.

Write \(\mu,\pi,\nu\) for the respective marginal laws of \(X,Z,Y\), \(P=P_{XY}\) and \(Q=\mu\otimes\nu\). Define
\[
 a_z(x)=\frac{dP_{X\mid z}}{d\mu}(x),\qquad
 b_z(y)=\frac{dP_{Y\mid z}}{d\nu}(y),\qquad
 u_z(x,y)=a_z(x)b_z(y),\qquad r=\frac{dP}{dQ}=E_\pi u_Z .          \tag{2}
\]
The last equality is exact conditional independence by separation. All ratios are positive at the fixed cutoff. Each profile integrates to one in its own endpoint variable. Write
\[
 B_s= I(X;Z)+I(Y;Z),\qquad
 I(Z;X,Y)=B_s-I(X;Y)\le B_s\le C s^3/R .                           \tag{3}
\]
The identity follows by integrating \(\log(a_z b_z/r)\) under the actual triple law. For the inequality use SEED10 (1) first with initial skin 0 and width m and then with initial skin m and width \(s-m\), both times with outer index s. Both initial indices are allowed, and \(4R\le m\le s-m\). This is an ordinary-law information input. The pinned statement of SEED26 would require further scale conditions and is unnecessary here. SEED11 lists two precisions to the earlier SEED10 proof.

The reference configurations \(z_1,\ldots,z_n\) in the rest of this note are independent samples of \(\pi\), independent also of the prediction experiment. Denote their list by D and its average by \(E_D\) when integrating over lists. For fixed D,
\[
              \widehat r_D=\frac1n\sum_{j=1}^n u_{z_j}
\]
is a probability density relative to Q. Its two margins need not be the original ones. Averaging over D restores r. In particular D itself contains no information about the true selector. We never disclose the actual intermediate field of either copy.

### 2. Absolute error of the positive mixture

Use \(h^2(p,q)=\int(\sqrt{dp}-\sqrt{dq})^2\). For \(\Lambda>1\) set
\[
       d_\Lambda=\log\Lambda-1+1/\Lambda,\qquad
       \mathcal E_n=\Lambda/n+2B_s/d_\Lambda .
\]
Then
\[
             E_D h^2(P,\widehat r_D Q)\le\mathcal E_n.              \tag{4}
\]
Here is a proof including the likelihood used in the tail. At fixed x,y put \(W_z=u_z/r\), of mean one under \(\pi\). With independent copies \(W_j\) let \(\bar W=n^{-1}\sum_j W_j\). Symmetry and Jensen on the other \(n-1\) draws give
\[
 E_D\sqrt{\bar W}=E_D\frac{W_1}{\sqrt{\bar W}}
       \ \ge\ E_\pi W_Z\sqrt{\frac n{n-1+W_Z}} .
\]
Multiply by \(r\,dQ\) and integrate. The averaged squared Hellinger error is bounded by
\[
 E_{P_{XZY}}\,2\left(1-\sqrt{\frac n{n-1+W_Z}}\right)
                \le E_{P_{XZY}}\min(2,W_Z/n).
\]
For the inequality use the tangent to \((1+t)^{-1/2}\) at zero. The density of this triple relative to \(P\otimes\pi\), with slots ordered accordingly, is W. For any probability density w, integration of \(w\log w-w+1\) bounds its own law's probability of \(w>\Lambda\) by its relative entropy divided by \(d_\Lambda\), since \(\log w-1+1/w\) increases above one. This proves (4) by (3). Rare terms are paid in the true law, without an upper bound on a global likelihood square.

### 3. A concrete two-ended reading

Take \(0<\delta<1\). Record 0 outside \([\delta,\sqrt\Lambda]\). Within this interval record the lower endpoint of the geometric bin with ratio \(1+\delta\) starting at \(\delta\), namely
\[
 q(v)=\delta(1+\delta)^{\lfloor\log(v/\delta)/\log(1+\delta)\rfloor}.
\]
The local readings and their pair are
\[
 T_X=\big(q(\sqrt{a_{z_j}(X)})\big)_{j=1}^n,\quad
 T_Y=\big(q(\sqrt{b_{z_j}(Y)})\big)_{j=1}^n,\qquad T=(T_X,T_Y).
                                                                    \tag{5}
\]
Each entry has at most \(2+\lfloor\log(\sqrt\Lambda/\delta)/\log(1+\delta)\rfloor\) values. Use this same D for the two alternatives at Y. In this section conditional expectations and variances of densities are under Q at fixed D. Put
\[
 V_D=E_Q\operatorname{Var}_Q(\sqrt r\mid T),\qquad
 \boxed{E_D V_D\le
   \left(\sqrt{\mathcal E_n}+\sqrt{4\delta^2+B_s/d_\Lambda}\right)^2
       =:\mathcal V_n .}                                          \tag{6}
\]
Indeed let \(v_j=\sqrt{a_{z_j}},\,w_j=\sqrt{b_{z_j}}\), with second norm one. Denote their projected means given \(T_X,T_Y\) by \(v_j^0,w_j^0\), and their squared projection errors by \(\alpha_j,\gamma_j\). Since Q is a product the conditional projection of \(v_j w_j\) is \(v_j^0 w_j^0\), of squared norm \((1-\alpha_j)(1-\gamma_j)\). Approximate
\(\sqrt{\widehat r_D}=\|(v_j w_j)_j\|_{\ell^2}/\sqrt n\)
by the same expression using the projected products. The squared error is at most \(n^{-1}\sum_j(\alpha_j+\gamma_j-\alpha_j\gamma_j)\) by the reverse triangle inequality.

For \(\alpha_j\), the recorded value itself has squared error at most
\(2\delta^2+\int a_{z_j}1_{\{a_{z_j}>\Lambda\}}\,d\mu\).
Small v costs at most \(\delta^2\), and relative rounding on the retained interval costs at most \(\delta^2\int v^2\). For the right reading use the corresponding bound with b. The two mean tail costs together are at most \(B_s/d_\Lambda\) by the entropy argument in §2 applied to the two marginal pairs. The triangle inequality on the joint product of D and Q, followed by optimality of the conditional projection of \(\sqrt r\), proves (6).

### 4. Both terms under the original law

For fixed D, \(r_T=E_Q[r\mid T]\) is the true cell likelihood. Put \(h_T=h(P_T,Q_T)\) and \(h=h(P,Q)\). The coarse term is given by the cell probabilities \(p_{ab}=P(T_X=a,T_Y=b)\) and \(p_a,p_b\) their margins,
\[
 \begin{split}
 h_T^2&=\sum_{a,b}(\sqrt{p_{ab}}-\sqrt{p_a p_b})^2,\\
 p_{ab}&=\int P(T_X=a\mid z)P(T_Y=b\mid z)\,d\pi(z),\\
 h^2-h_T^2&=\sum_{a,b}\sqrt{p_{ab}p_a p_b}\,
                    h^2(P(\cdot\mid a,b),Q(\cdot\mid a,b)).
 \end{split}                                                      \tag{7}
\]
Zero-weight terms are omitted. The integral for \(p_{ab}\) uses the continuous original law even after drawing D. The split follows by factoring each conditional affinity. With \(v=E_Q[\sqrt r\mid T],\ w=\sqrt{r_T}\), one has \(0\le v\le w\) and \(E_Q(w^2-v^2)=V_D\). Consequently
\[
 0\le h^2-h_T^2=2 E_Q(w-v)
   \le\min\{2\sqrt{V_D},\ \theta h_T^2+(2+1/\theta)V_D\},
                       \qquad \theta>0 .                         \tag{8}
\]
The first bound follows from \((w-v)^2\le w^2-v^2\). For the other use \(h^2=V_D+\|v-1\|_2^2\le V_D+(h_T+\sqrt{V_D})^2\). Thus \(h^2\le(1+\theta)E_D h_T^2+(2+1/\theta)\mathcal V_n\). For \(m(x)=\int\sqrt r\,d\nu\le1\), the binary function F of SEED41 (3) lies between one half and one times \((\sqrt a-\sqrt b)^2\). Hence \(E_\mu(1-m^2)\le G\le 2E_\mu(1-m^2)\), so \(h^2/2\le G\le2h^2\).

For the sign directly, put \(G_T=G(T_X;T_Y)\) under the original pair, at fixed D. Its coarse cost uses exactly the same cell table,
\[
 G_T=\sum_{a,b,c} p_a p_b p_c
         F\left(\frac{p_{ab}}{p_a p_b},\frac{p_{ac}}{p_a p_c}\right).
\]
There is a residual estimate without any factor multiplying the coarse signal:
\[
                  0\le G-E_D G_T\le4\mathcal V_n .                 \tag{9}
\]
To see this, at \(x,y,y'\) put \(u=(\sqrt{r(x,y)},\sqrt{r(x,y')})\) and approximate it by \(u_0=(v(x,y),v(x,y'))\). For a nonnegative vector of two entries define \(s(u)=(u_1^2-u_2^2)/|u|^2\), zero at zero. For the two polar angles \(\alpha,\alpha_0\),
\[
 |s(u)-s(u_0)|\le 2|\sin(\alpha-\alpha_0)|,\qquad
 |u||\sin(\alpha-\alpha_0)|\le |u-u_0| .
\]
The resulting squared estimate weighted by \(|u|^2/2\) also holds at zero by inspection. This weight is the true mixture density relative to \(\mu\otimes\nu\otimes\nu\). The actual sign is predicted by \(s(u)\), and \(s(u_0)\) is a trial depending just on the three recorded lists. Projection minimizes the squared loss, giving \(G-G_T\le4V_D\). No inverse cell mass enters that comparison.

### 5. Resolution and the first-mask threshold

For instance, take
\[
           \Lambda=\exp(s^3/\sqrt R),\qquad
           n=\lceil R\Lambda\rceil,\qquad \delta=R^{-1/2}.
\]
Then \(\mathcal V_n=O(R^{-1/2})\) by (3), proving (1), without an assumed relative rate between s and \(\beta\). A deterministic list of the same size exists by averaging. The bound also applies to a public randomized reading using the same independent D in both branches, with the cells compared **conditionally** on D. Treating two independent D values as two candidates would change the experiment.

At finite parameters, given an upper bound on \(B_s\), one can instead take \(0<\eta<1\), \(B_s/d_\Lambda\le\eta,\ n\ge\Lambda/\eta,\ \delta=\sqrt\eta/2\). Then \(\mathcal V_n\le(\sqrt3+\sqrt2)^2\eta<10\eta\). With \(\eta=10^{-8}\), either
\[
         E_D G_T\le12\cdot10^{-6}\quad\text{or}\quad
         E_D h_T^2\le3\cdot10^{-6}                                \tag{10}
\]
suffices. For the second use (8) with \(\theta=1\). Both imply \(G<2\epsilon-\epsilon^2\), \(\epsilon=1/150000\), the SEED4 (2)–(3) test. These are tests of the **retained** entries. Neither is deduced from (3).

### 6. One signed test without the cell table

There is also a scalar test built from (2) that avoids a separate large table and makes the cancellation in the true middle integral explicit. At fixed independent \(x,y,y'\) from \(\mu,\nu,\nu\), write
\[
 A_z=u_z(x,y),\quad B_z=u_z(x,y'),\quad S_z=A_z+B_z,\quad
 D_z=A_z-B_z,\qquad L(t)=E_\pi e^{-t S_z}.
\]
Here \(D_z\) denotes the contrast, while the unindexed D is the reference list. For \(n\ge2\) define
\[
  \mathcal C_n=\frac{n-1}{2} E_0\int_0^\infty
             (E_\pi D_z e^{-t S_z})^2 L(t)^{n-2}\,dt .             \tag{11}
\]
The notation \(E_0\) integrates the three independent ends. Both responses at z always use **the same** middle configuration. Then
\[
 \boxed{\mathcal C_n-4\mathcal E_n\le G
              \le \mathcal C_n+\Lambda/n+B_s/d_\Lambda .}         \tag{12}
\]
In particular for the first schedule of §5 the absolute error is \(O(R^{-1/2})\). The square in (11) is after the signed integration over z. It is not the conditional mean of a square under a revealed assignment.

For a proof, denote by \(\widehat G_D\) the integral of F against the independent ends with arguments \(\widehat r_D(x,y),\widehat r_D(x,y')\). This uses the **original** unmatched marginal \(\nu\). The densities of the two matched branches are replaced by their respective trial densities. They each have mass one, with no requirement of unchanged one-end marginals. Convexity gives \(E_D\widehat G_D\ge G\). More precisely the excess is the mean square of the difference of the two posterior predictions under the trial mixture averaged over D. Indeed averaging the trial branch densities recovers the original branches, so the trial sign mean projects to the original one upon forgetting D. The same polar-angle estimate as in §4 with the trial and original roles exchanged gives
\[
            0\le E_D\widehat G_D-G\le4\mathcal E_n .               \tag{13}
\]
This is an auxiliary averaging identity. It does not expose a list drawn conditionally from the actual trajectory in (5).

Now expand
\[
 E_D\widehat G_D=\frac1{2n} E_0 E_D
        \frac{(\sum_j D_{z_j})^2}{\sum_j S_{z_j}}
       =\mathcal C_n+\frac12 E_0 E_D
                         \frac{D_{z_1}^2}{\sum_j S_{z_j}} .         \tag{14}
\]
For the off-diagonal terms insert the Laplace integral of the reciprocal and use independence. Absolute integrability follows from \(|D_z|\le S_z\). This also proves their summed nonnegativity.

Set \(m_0=E_\pi S_z=r(x,y)+r(x,y')\). Where \(S_{z_1}\le\Lambda m_0\), use \(D_{z_1}^2\le\Lambda m_0 S_{z_1}\). Its contribution to the last term in (14) is at most \(\Lambda/n\), since the mean share is \(1/n\) and \(E_0m_0=2\). Else bound the quotient by \(S_{z_1}\). Relative to the probability of the independent z times the end law with density \(m_0/2\), the law of the selected z and ends with density \(S_z/2\) against \(\pi\otimes\mu\otimes\nu\otimes\nu\) has ratio \(S_z/m_0\). Its relative entropy is at most \(I(Z;X,Y)\) by convexity of relative entropy in the pair of measures, mixing the two choices of matched candidate on both sides. The tail estimate in §2 now bounds the rest of the diagonal by \(B_s/d_\Lambda\). Equations (13)–(14) prove (12). In the finite allocation above, \(\mathcal C_n\le12\cdot10^{-6}\) is also sufficient.

### 7. Removing some of the error allowance

In fact the full diagonal price \(\Delta=\Lambda/n+B_s/d_\Lambda\) suffices up to a factor of three on the lower side,
\[
                  \mathcal C_n-3\Delta\le G\le\mathcal C_n+\Delta. \tag{15}
\]
At fixed ends put \(T_*=\sum_j S_{z_j},\ a=D_{z_1}/S_{z_1},\
b=\sum_{j>1}D_{z_j}/\sum_{j>1}S_{z_j},\
\theta=E_\pi D_z/E_\pi S_z\). The off-diagonal contribution in (14) is
\(\tfrac12 E_0 E_D[S_{z_1}ab(1-S_{z_1}/T_*)]\).
Independence of the other references gives
\(E_D[S_{z_1}ab]=\theta E_D[S_{z_1}b]\).
Also \(E_D[S_{z_1}\sum_j D_{z_j}/T_*]=E_D D_{z_1}\) by exchangeability. Subtracting the original cost therefore gives
\[
 \mathcal C_n-G=\tfrac12 E_0E_D\frac{S_{z_1}^2}{T_*}
                  \big[\theta(b-a)-ab\big].
\]
The bracket lies in \([-1,3]\), since \(1-ab\ge|a-b|\) for \(a,b\in[-1,1]\). The bound on the last term of (14) was proved with \(S_{z_1}^2\) in place of \(D_{z_1}^2\), giving (15).

## Not done / not checked

**GAP:** The true retained costs (10) and (11) lack a smallness bound. This is a reduction at \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) for fixed physical length, cutoff first at the issued outer index, then along the same outer returns. The vanishing errors require the stated \(s,\beta\to\infty\) in that order of use. The mode functions themselves require full annular integrations. No feasible contraction cost, estimate for earlier nonempty masks or continuum gap follows from (1).

## Resume here

Keep the original end laws in (11). Seek attenuation of the signed tilted integral at the scale \(t S_z\) relevant to the power \(L^{n-2}\). Separate a uniformly priced tail of t from a concrete test for the low responses. A small error in (12) alone does not control \(\mathcal C_n\).
