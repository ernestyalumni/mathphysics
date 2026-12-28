# YM-SEED67c. A quantitative test for simultaneous thresholds

## Result

Keep SEED67b's list X of Wilson probes, observations \(B_i=1_{\{|X_i|^2/k_i\ge1\}}\), target Y and **all-other-probes** exterior condition. Use
\[
 \begin{split}
 &M=\lfloor\beta^{1/12}\rfloor,\qquad s\ge M^2,\qquad
 T=\min(s,\lfloor\beta^{1/4}\rfloor),\qquad R_0\le R_i\le M^{1/4},\\
 &\sigma_i=R_i^4/(\beta T),\qquad \tau_i=R_i\sigma_i,\qquad
 H=\sum_i\tau_i^2\le H_0,\qquad S=\sum_i\sigma_i^2,\\
 &\left\lceil M^{71/64}(\log M)^{1/16}\right\rceil\le d_i\le s,\qquad
       \sigma(Y,X_{-i})\subset\mathcal H_{d_i}^{(i)} .
 \end{split}                                                       \tag{1}
\]
Write G for the expected squared posterior sign in SEED4. At sufficiently large coupling, for each integer \(d\ge0\) there are constants \(C<\infty,\ A>1\) **independent of d**, list size, Y and the regulator, such that
\[
 \boxed{\displaystyle
    G(B;Y)\le G(X;Y)\le
      C\left[\frac{H}{d+1}+A^d\big(\sqrt{G(B;Y)}+\sqrt S\big)\right].} \tag{2}
\]
Here d is a polynomial degree, distinct from the distances \(d_i\). Constants may depend on \(H_0\) and the fixed probe family. If \(0<e_0=G(B;Y)+S<1\), choosing \(d=\lfloor\log(1/e_0)/(4\log A)\rfloor\) gives
\[
          G(X;Y)\le C'\left[\frac{H}{1+\log(1/e_0)}+e_0^{1/4}\right]. \tag{3}
\]
This modulus is analytic. No numerical values for the Wilson constants have been certified. The logarithmic increase in the minimum spacing over SEED67b is used to obtain a polynomially small exceptional probability.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED62c–66 and the probe geometry in SEED67b. The PI proposed the stopped product likelihood, higher positive moments, and inversion on fixed degrees. We use negative moments too and project a bounded transform of the original density. The proof is independent of the ultraproduct implication in SEED67. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED62c-information SEED63-vector SEED66-parallel SEED66b-energy SEED66e-label-bins SEED67b-simultaneous
do
    git show a2a81917d:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Input and a comparison density

Use the same unselected law on sides \(4s,8s,8s,8s\). Let \(\nu\) be the marginal law of Y, \(\mu=\bigotimes_i\mu_i\) the product of ordinary one-probe marginals, and \(F_y=dP_{X\mid y}/d\mu\). The product reference is common to all alternatives y. For the all-other or ordered-past reading with Y write l for the conditional density of coordinate i against \(\mu_i\). Here and below outer expectations of conditional quantities use the **true** history law unless a different measure is displayed.

With \(b_i=R_i^4/\sqrt\beta\), the following are the needed consequences of the earlier notes.
* For the ordered past with Y,
\[
 \|D_{\rm KL}(l\mu_i\Vert\mu_i)\|_{p}\le C\tau_i^2,
                \qquad p=\lceil\log M\rceil .                     \tag{4}
\]
Indeed choose \(\ell\) at the lower threshold in (1). In SEED66 the three moment gates \(\sqrt T,\ell^4/T,\ell^{16}/(\beta T R_i^{11})\) are at least \(c\log M\). In the last one the exponent cancels since \(16(71/64)=12+3+11/4\). Use SEED66 (1) with a fixed multiplier allowing \(2p\), and convexity of KL under further conditional averaging. All constants in (4) are uniform in this growing order. No other estimate below needs growing moments.
* For either reading the set \(E_i=\{l\notin[1/8,8]\}\) has \((1+l)\mu_i\) mass \(O_p(b_i^{32})\) in each **fixed** outer norm, by SEED66b (5) and absorption. On the all-other reading write
\[
   u_i=(U_i-EU_i)/\sqrt{\operatorname{Var}(U_i)},\quad
   U_i=|X_i|^2/k_i,\quad l=1+a_i u_i+e_i,
   \quad W_i^2=\int e_i^2/(1+l)\,d\mu_i .
\]
Then \(a_i=O_p(\tau_i), W_i=O_p(\sigma_i)\) in those fixed norms, and \(\int u_i^4d\mu_i\le C\) by SEED67b §1. We can use \(\tau_i^4\le C\sigma_i^2\).
* For a nonempty list, \(\sigma_i\ge c M^{-15}\), \(b_i\le M^{-5}\), and \(N\le C M^{30}\) by bounded H. For an empty list (2) is immediate.

For each history in the ordered chain clip l to \([1/8,8]\) and divide by its \(\mu_i\) integral to obtain q. Use versions defined on all histories, setting missing transitions to the marginal. Then
\[
  1/64\le q\le64,\quad \|q-l\|_{L^1(\mu_i)}
         \le C\int_{E_i}(1+l)d\mu_i,\qquad
  V_i=\int(q-1)^2d\mu_i\le C D_{\rm KL}(l\mu_i\Vert\mu_i).           \tag{5}
\]
For the last inequality center the clipped function and use the lower bound on its integral. Its squared distance from one is bounded pointwise by \(C(l\log l-l+1)\) by continuity of the ratio, including the limits at 0, 1 and infinity.

Follow the q transitions until just **before** the first step for which adding \(V_i\) would take their sum above a fixed budget K. Use the ordinary \(\mu_i\) on that and every subsequent step. Denote this product of sequential conditional densities by \(F_y^*\). By (4)–(5) and Minkowski, \(\|\sum V_i\|_p\le C H_0\) on the true ordered path. Choose \(K\ge e^{140}(1+C H_0)\) using this constant. The true probability of crossing K is at most \(M^{-140}\). Couple to the actual path until the first disagreement or the first stop. The probability of an active disagreement is at most the sum of the true expectations of the TV costs in (5), using a conditional maximal coupling on agreeing prefixes. A stop on an agreeing path is charged just once by the true crossing probability. Thus
\[
       \int |F_y-F_y^*|\,d\mu\,d\nu\le
             C(M^{-140}+N M^{-160})\le C M^{-130}=:\zeta .          \tag{6}
\]
The comparison path has, for each fixed real j, the bound
\[
                \int (F_y^*)^j\,d\mu\le \exp(C_j K).               \tag{7}
\]
Indeed the active step integral \(\int q^j d\mu_i\le1+C_j V_i\) by Taylor on \([1/64,64]\), including negative j. The product of step powers times \(\exp(-C_j\sum_{\rm active} V_i)\) is a nonnegative supermartingale under the product reference given y. The budget is pathwise. This proves (7) without conditioning the original field on a good event.

### 2. Coordinate estimates on a bounded transform of the real law

Set \(K_1=M^{60}\) and \(J(x)=K_1 x/(K_1+x)\) for \(x\ge0\). We use \(D_y=J(F_y)\) without renormalizing. Since J is 1-Lipschitz, bounded by \(K_1\), and \(x-J(x)\le x^2/K_1\), (6)–(7) imply
\[
        E_{\nu\mu}|D_y-F_y|\le C M^{-60},\qquad
        E_{\nu\mu}D_y^2\le C .                                    \tag{8}
\]
For the second inequality use \(J(F_y^*)^2\le(F_y^*)^2\) and the \(2K_1\) Lipschitz constant for the squared transform.

Fix i. Write \(\mu_{-i}\) for the product on the other sites, \(m=\nu\otimes\mu_{-i}\), \(c=\int F_y d\mu_i\), and \(c^*=\int F_y^* d\mu_i\). Thus \(F_y=c l\) and the true all-other history law is \(c\,dm\). By Jensen, \(c^*\) has bounded third and inverse first moments under m, and \(\int|c-c^*|dm\le\zeta\). In particular
\[
  \int c\,\min(c,K_1)^2\,dm\le C,\qquad
                 m\{c<c^*/2\}\le C\sqrt\zeta .                    \tag{9}
\]
For the first bound split at \(c=2c^*\). Below that point use the third moment, above it use \(2K_1^2\zeta\). For the second, the integral of \(c^*\) on the indicated set is at most \(2\zeta\), then use Cauchy with \(1/c^*\).

Let \(P_i\) be product integration at i and \(L_i\) the product projection onto \(1,u_i\) in coordinate i. We claim
\[
 E_\nu\|(1-P_i)D_y\|_{2,\mu}^2\le C\tau_i^2,\qquad
 E_\nu\|(1-L_i)D_y\|_{2,\mu}^2\le C\sigma_i^2.                      \tag{10}
\]
Use the trial functions \(J(c)\) and \(J(c)+cJ'(c)a_i u_i\), respectively. The useful exact difference is
\[
         J(cl)-J(c)=J(c)\frac{K_1}{K_1+cl}(l-1),\qquad
                   cJ'(c)=J(c)\frac{K_1}{K_1+c}.
\]
On the good slab \(1/8\le l\le8\), the error of the linear trial is at most
\[
                   C J(c)(|e_i|+|a_i u_i|^2).
\]
Indeed the coefficient change is bounded by \(C\min(1,|l-1|)\), so split at \(|a_i u_i|=1\). For the constant trial use \(J(c)|l-1|\). After squaring and integrating on the slab the bounds are \(C J(c)^2(W_i^2+a_i^4)\) and \(C J(c)^2(W_i^2+a_i^2)\), respectively. Since \(J(c)^2\le c\min(c,K_1)\), integration over m uses (9) and Cauchy in the true history law. The fixed fourth moments of \(W_i\) and eighth moments of \(a_i\) suffice.

Off the slab, \(J(cl)^2\le K_1 c l,\ J(c)^2\le K_1 c\). Both squared trial errors after integration in \(\mu_i\) cost at most
\[
 C K_1 c\left[\int_{E_i}(1+l)d\mu_i+
                                    a_i^2\mu_i(E_i)^{1/2}\right]
\]
using the fourth moment of \(u_i\). The integral over m is at most \(C K_1(b_i^{32}+\tau_i^2 b_i^{16})\le C\sigma_i^2\). Indeed \(K_1 b_i^{32}\le M^{-100}\), and \(K_1 R_i^2 b_i^{16}\le M^{60+1/2-80}\). This proves (10).

### 3. The true posterior sign also has bounded coordinate energy

For independent y and \(y'\) under \(\nu\), use
\[
 Z=\frac{F_y-F_{y'}}{F_y+F_{y'}} ,
\]
with the usual zero convention. In this and the next section unmarked norms and integrals use \(\mu\otimes\nu\otimes\nu\), keeping the same X argument for both densities. We have
\[
                        \sum_i\|(1-P_i)Z\|_2^2\le C H .             \tag{11}
\]
To see this, try the function \((c-c')/(c+c')\) of all coordinates except i and the two alternatives. The pointwise error is at most
\(C(|\sqrt l-1|+|\sqrt{l'}-1|)\).
If either square root is outside \([1/2,2]\), boundedness suffices. Inside, the derivatives of \((c t^2-c' s^2)/(c t^2+c' s^2)\) are uniformly bounded in the two square roots \(t,s\) independently of the positive weights.

It remains to control \(h_i^2=\int(\sqrt l-1)^2\,d\mu_i\) under **m**. This requires a change from the actual history law. By SEED67b (3), \(\|h_i^2\|_{L^2(c\,dm)}\le C\tau_i^2\). On \(c\ge c^*/2\) use
\[
   \int_{\{c\ge c^*/2\}} h_i^2 dm
       \le\|h_i^2\|_{L^2(c\,dm)}
                                 \left(2\int 1/c^*\,dm\right)^{1/2}.
\]
Elsewhere use \(h_i^2\le2\) and (9). The additional cost \(C\sqrt\zeta\le C M^{-65}\) per coordinate fits \(C\tau_i^2\). This proves (11). The negative moment was used for the comparison law only. The sign itself still uses both actual likelihoods.

### 4. Invert the low degrees only in the pairing

Let \(\Delta D=D_y-D_{y'}\). From (8) and \(|Z|\le1\),
\[
          2G(X;Y)=\langle\Delta D,Z\rangle+O(M^{-60}).              \tag{12}
\]
Decompose the product space in X by supports, splitting each coordinate into its constants and mean-zero functions. Projections on the other two variables are never taken here. The sum of the squared \((1-P_i)\) norms counts the squared support components with their support sizes as multiplicities. Thus the contribution to (12) from supports larger than d is at most \(C H/(d+1)\), by (10)–(11) and Cauchy on both tails.

Write \(L=\prod_i L_i\). It commutes with every support projection. By (10),
\(\|(1-L)\Delta D\|_2^2\le C S\),
since the commuting projections charge each omitted component at least once. Put
\[
         W=L Z_{\le d}
          =\sum_{|J|\le d} w_J(y,y')\prod_{i\in J}u_i .
\]
Here the coefficient square sum is at most one **for every pair** up to null sets. The remaining low-degree pairing is \(\langle\Delta D,W\rangle+O(\sqrt S)\).

Let \(b_i^0\) be the standardized bit under \(\mu_i\), and \(r_i=E_{\mu_i}u_i b_i^0\). By SEED66e §1, \(r_i\ge r_0>0\) and \(b_i^0\) is uniformly bounded. Use the bit test
\[
                 W_B=\sum_{|J|\le d} w_J(y,y')
                                      \prod_{i\in J}(b_i^0/r_i).
\]
Its L projection equals W, and its conditional second norm under the product reference is at most \(r_0^{-d}\). In particular
\[
        |\langle\Delta D,W-W_B\rangle|\le C r_0^{-d}\sqrt S .       \tag{13}
\]
There is no multiplication of the high-degree price by this inverse. For fixed \(y,y'\) the fourth norm of \(W_B\) is at most \(A^d\), with \(A>1\) independent of d. Indeed
\(E(a+b_i^0 b)^4\le (a^2+C_1 b^2)^2\)
for all constants a,b by expansion and bounded fourth moments. Iterating the second-norm triangle inequality gives fourth norm squared at most
\(\sum_{|J|\le d}C_1^{|J|}w_J^2\prod_{i\in J}r_i^{-2}\).
Take \(A\ge\max(2,\sqrt{C_1}/r_0,1/r_0)\).

Let \(D_{y,B}=E_\mu[D_y\mid B]\) and similarly \(F_{y,B}\). The latter is the actual bit likelihood against the product of the ordinary bit marginals. For \(x,t\ge0\) the function \((x-t)^2/(x+t)\), extended at zero, has partial derivatives bounded in magnitude by three off the origin and is Lipschitz with the same constant in the sum norm. By (8),
\[
 E\frac{(D_{y,B}-D_{y',B})^2}{D_{y,B}+D_{y',B}}
                        \le 2G(B;Y)+C M^{-60}.
\]
These transformed densities need no normalization. Since \(W_B\) is bit measurable, Cauchy with the displayed denominator gives
\[
 \begin{split}
 |\langle\Delta D,W_B\rangle|
 &\le (2G(B;Y)+C M^{-60})^{1/2}
                 \big(E[(D_{y,B}+D_{y',B})W_B^2]\big)^{1/2}\\
 &\le C A^d\big(\sqrt{G(B;Y)}+M^{-30}\big).
 \end{split}
\]
The last line uses the second norm in (8), Jensen and the fourth norm of the bit test. In particular it bounds the tested direction without requiring an inverse on all bit likelihoods. Since \(M^{-30}\le C\sqrt S\) for a nonempty list, (12)–(13) and the two support tails yield the upper bound of (2). The lower bound is posterior projection. This proves (3) as well.

### 5. A second list and the cost of a finite statistic

If Y is a second list meeting (1) with X as target, write C for its simultaneous bits. Let \(H_{\rm tot}, S_{\rm tot}\) sum the respective budgets on both lists. There is a single-degree bound
\[
 \boxed{\displaystyle G(X;Y)
       \le C_2\left[\frac{H_{\rm tot}}{d+1}
                  +A^d\big(\sqrt{G(B;C)}+\sqrt{S_{\rm tot}}\big)\right].} \tag{14}
\]
To verify it, for observations X,Y use the symmetric quantity
\[
 J_0(X;Y)=\frac12\int\frac{(dP_{X,Y}-dP_X dP_Y)^2}
                                     {dP_{X,Y}+dP_X dP_Y}.
\]
For any two probability laws half the triangular discrimination lies between one half and one times the squared distance of their square roots, since \((\sqrt p+\sqrt q)^2/(p+q)\in[1,2]\) on their union of supports. For the conditional square roots \(w_y=\sqrt{p_y}\) relative to a common reference on X and \(w=\sqrt{E p_y}\), we have
\[
 E\|w_y-w\|^2\le E\|w_y-w_{y'}\|^2
           =2E\|w_y-Ew_y\|^2\le2E\|w_y-w\|^2 .
\]
The first inequality uses \(w\ge Ew_y\) and all norms squared of the individual roots equal to one. Thus \(G(X;Y)\le4J_0(X;Y)\) and \(J_0(X;Y)\le2G(X;Y)\), also for the bits.

Apply the calculation of §§1–4 to the **union** of the two lists with no outside variable. Compare two densities on the single product of all individual probe marginals. The first is the joint density, the second the density of \(P_X\otimes P_Y\). For the first law each history is covered by (1) for its own side because the other entire side was allowed as target. For the second law each transition and each all-other conditional ignores the other side. These are the original conditional laws given the readings on the same side, also covered by (1). Hence each density separately admits (6)–(10) with the total budgets. In (11)–(12) simply take these two densities in place of \(F_y,F_{y'}\). The reference on the other sites is identical for them. The proof of (11) adds the two costs and uses no independence of the density functions. The rest of §4 applies verbatim with deterministic coefficients, giving (2) for \(J_0(X;Y)\) and \(J_0(B;C)\) in place of the two G values. This proves (14), absorbing absolute factors into \(C_2\). A certified \(\ell^1\) error \(\epsilon\) on a normalized joint bit table can first be charged as \(4\epsilon\) to \(G(B;C)\) by SEED66e (8).

## Not done / not checked

**GAP:** The joint simultaneous bit signal in (2) remains to be estimated. Its marginals do not determine it. This argument needs all other probes and the target jointly exterior, bounded H and the extra logarithmic spacing for (4). No uniform all-pin prediction or result for overlapping interfaces follows. Keep the issued cutoff first and the same outer returns. Neither a full physical-width test nor a continuum mass gap has been established.

## Resume here

Investigate whether low-degree bit statistics suffice directly, with their normalization and the ordinary product reference kept explicit. Check the cost of the Y-dependent coefficients before turning a dual test into a finite certificate.
