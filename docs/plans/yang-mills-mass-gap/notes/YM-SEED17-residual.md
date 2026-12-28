# YM-SEED17. A finite covariance test for the physical information lost at the second projection

## Result

Work at the **full separation** \(j-i\ge s/2\) of SEED16 (15). Let
\[
       \bar X=(B_X,A),\qquad \bar Y=(B_Y,C),\qquad
                     \mathcal M=I(\bar X;Y\mid\bar Y).
\]
The readings and masks are specified in §1. There is no microscopic-window hypothesis on the coupling or on s. The only extra random observations used below are independent real Gaussian readings of individual quaternion links or scalar bits, with the *original* Wilson prior. Both rounded labels are kept exactly in the target.

For any \(0<\eta\le1\), §§2–5 specify a finite array of nonnegative quantities F and a mesh of length h. Each F is the mean square of a scaled conditional cross covariance, with at most four real components on each side. Let \(\mathcal S_+\) and \(\mathcal S_-\) sum F over the same pairs of readings and over the upper-right and lower-left grid corners, respectively, with weight \(h^2\). Then
\[
 \boxed{\displaystyle
  \frac{\mathcal S_-}{2\mathrm e}-\eta\ \le\ \mathcal M\
             \le\ \frac{\mathrm e}2\mathcal S_+ +\eta .}             \tag{1}
\]
The factor \(\mathrm e\) can be brought arbitrarily close to one by refining the mesh. The numbers of levels per axis are \(O(\log^2((2+n+m+k)/\eta))\) for the displayed factor. Here n counts early X chords, m counts late Y chords, and k counts bits in A. The number of pairs is \((n+k)m\). There is no power of \(\beta\) in these counts. Evaluating each posterior expectation is still a many-link problem.

The test uses a mixed Gaussian information derivative and a Wilson entropy bound for the unobserved high-precision tail. A fresh-plaquette estimate makes a relative grid possible even with hard labels. Section 6 gives sufficient physical decay rates for the test, including an option with \(O(s^5)\) pairs. Section 7 verifies a strong-coupling control. The running-family covariance bound sufficient for this test remains open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4 (6), the geometry in SEED6 and SEED14, and the strong-coupling comparison of SEED8–9. The Gaussian channel differentiation identities are standard and derived here for the required conditional laws. Three parallel same-family readers contributed the Gaussian channel approach, cumulative endpoint controls and checks on the local conditioning. No measurement or proof assistant run.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show a5a88025a:"$N/YM-SEED16-double.md" | tail -26
git show a5a88025a:"$N/YM-SEED14-late.md" | sed -n '55,69p'
git show a5a88025a:"$N/YM-SEED9-two-ended.md" | sed -n '161,173p'
~~~

### 1. Two ordered sets of coordinates

Use the ordinary periodic \(4s,8s,8s,8s\) Wilson probability law with density proportional to \(\exp[-\beta\sum_f c(U_f)]\), \(c(w)=1-\operatorname{ReTr}w/2\), against product probability Haar, \(\beta\ge0\). Take \(X=\partial_i,\ i=\lfloor s/4\rfloor\) and \(Y=\partial_j,\ j=\lceil3s/4\rceil\), with \(\partial_a\) the positive links anchored on the one-anchor boundary of \([-a,s-1+a]^4\). Use sufficiently large integer s so the two skins have disjoint vertex sets. A and C are the actual finite clipped and rounded flux readings of SEED12 §5, on X and Y respectively. The proof also applies to any deterministic finite labels on their respective skins.

Use the original early lists \(B_X,B_Y\) of SEED14 §2, or any prefixes of fresh-square orders containing a full tree on their respective graphs. They may be chosen separately. Write \(T_X\) for the raw readings of the tree of fresh-vertex additions in that X order and \(\xi_1,\ldots,\xi_n\) for its other raw links in the order of their addition. Write \(\upsilon_1,\ldots,\upsilon_m\) for the remaining Y links, in their original order. Each listed link has an elementary face whose three other readings are available from the known tree or prefix and earlier entries on its own list. The signals are the raw unit quaternions, even though we shall use these faces to bound their uncertainty. Encode A injectively as k signs \(a_1,\ldots,a_k\) in a fixed order, using any fixed length binary code. Put
\[
                  D=(T_X,B_Y,C),\qquad \beta_0=\max(1,\beta).
\]
The disjoint vertex gauges on X give \(I(T_X;Y\mid B_Y,C)=0\). Indeed the unconditioned tree given all Y readings is product Haar by the free gauges away from one root. By the chain rule,
\[
                        \mathcal M=I(\xi,A;\upsilon\mid D).         \tag{2}
\]
The bits can depend on X links outside the early list. The Y label can depend on all late Y links.

### 2. Noisy histories and a single charge at each endpoint

For a vector S write \(Z_t(S)=\sqrt t S+G\) for an observation with independent standard normal noise of the appropriate dimension. Use independent noises on distinct readings, independent of the entire field. Fix a dimensionless number \(L\ge1\). Put a star on a raw link observation at precision \(\beta_0L\) and on a bit observation at precision L. Treat stars on lists as independent observations of their entries. Define
\[
 \mathcal J_L=I(\xi^*;\upsilon^*\mid D)
       +\sum_{i=1}^k I(a_i^*;\upsilon^*\mid D,\xi,a_{<i}).          \tag{3}
\]
The second term uses the exact early X chords and the exact preceding bits. We claim
\[
                   0\le\mathcal M-\mathcal J_L
                              \le 9(n+m+k)/L.                      \tag{4}
\]
In particular the hard Y label is never dropped from (3).

**A raw-link tail.** Let W be any list of r raw links, R all complementary links, and \(Z=Z_t(W)\) the simultaneous independent observations at \(t>0\). If H and U are functions of R and additional independent randomness, then
\[
                  I(U;W\mid H,Z)\le 9\beta r/t .                   \tag{5}
\]
Include the additional randomness with R. Conditional on R and Z, the law of W is unchanged by H and U. By entropy subtraction and the chain rule the left side is at most
\[
 \sum_{e\in W}
 \big[\mathfrak h(W_e\mid Z_e)-
               \mathfrak h(W_e\mid\text{all other links},Z_e)\big],
\]
where \(\mathfrak h\) is entropy against probability Haar. In the lower entropy one may condition further on the remaining W links, after which their noises drop out. Each unconditional link has the Haar law by a vertex gauge. With field \(v=\sqrt t\,Z_e\), the first entropy averages the spherical exponential-family entropy \(h(|v|)\) for density proportional to \(\exp(v\cdot w)\) on the unit three-sphere. The second averages \(h(|v+\beta B|)\), where B is the six-staple vector at e, \(|B|\le6\). These two averages use the same original field and noises.

For \(u>0\), \(h'(u)=-u\operatorname{Var}_u(w_1)\) in the tilt along the first axis. In fact
\[
                 u^2\operatorname{Var}_u(w_1)\le 3/2.
\]
To see this put \(x=u(1-w_1)\). Its density is proportional to
\(x^{1/2}(2u-x)^{1/2}\exp(-x)\) on \((0,2u)\).
The logarithmic derivative of the density times x, in the form \((x p(x))'/p(x)\), is
\(3/2-x-x/[2(2u-x)]\). Integrate once against one and once against \(x-E x\). The first identity gives \(E x\le3/2\), and the second gives
\(\operatorname{Var}x+\operatorname{Cov}(x,x/[2(2u-x)])=E x\).
The covariance is nonnegative by monotonicity. The endpoint terms vanish. Thus the entropy difference is bounded above by
\[
  h(|v|)-h(|v|+6\beta)
       \le\tfrac32\log(1+6\beta/|v|)\le9\beta/|v|.
\]
Conditional on the original link, \(v=tW_e+\sqrt t\,G\) and \(E |v|^{-1}\le1/t\). Indeed in four dimensions \((|v|^2+\epsilon)^{-1/2}\) is superharmonic by differentiation. Gaussian convolution decreases it by the heat equation, then let \(\epsilon\downarrow0\). This proves (5). In particular (5) does not require the unobserved links to be disjoint in plaquettes.

**Application to (2).** First replace the entire Y list by \(\upsilon^*\). The loss is
\(I(\xi,A;\upsilon\mid T_X,B_Y,C,\upsilon^*)\).
This is bounded above by the version without C because C is a deterministic function of \(B_Y,\upsilon\). Use (5) to pay \(9m/L\). It would be unsafe to remove C separately from successive single-link tails since C can involve later links.

Now expose the exact \(\xi\) before A. In the first term replace \(\xi\) by \(\xi^*\), paying
\(I(\xi;\upsilon^*\mid D,\xi^*)\le9n/L\)
by (5). This time C is a function of the complementary links and A is absent. In the second term expose the bits with exact predecessors, replacing each current bit alone by its noisy version. The loss per bit is bounded by its entropy given that observation, at most \(4/L\). The sign decision has error at most \(\exp(-L/2)\) and binary entropy at error probability z is at most \(2\sqrt z\) in nats. Use \(2e^{-L/4}\le4/L\). This proves (4) without any boundary regularity of a bin.

### 3. Mixed conditional covariances

Distribute the chain rule in (3) over both sides. There are two types of pairs \((U,V)\) and histories \(\mathcal H\), with \(1\le j\le m\) in both rows. The indices i range from 1 through n and k respectively.
\[
\begin{array}{c|c|l}
  U&V&\mathcal H\\ \hline
  \xi_i&\upsilon_j&(D,\xi^*_{<i},\upsilon^*_{<j})\\
  a_i&\upsilon_j&(D,\xi,a_{<i},\upsilon^*_{<j})
\end{array}
\]
Thus \(\mathcal J_L=\sum I(U^*;V^*\mid\mathcal H)\). Earlier starred coordinates stay at their terminal precision throughout. They are **noisy** predecessors even at points where the current observation has zero precision.

Give a raw signal scale \(\lambda=\beta_0\) and a bit scale \(\lambda=1\). For each pair use independent current observations, put
\[
 \begin{split}
 t&=\lambda_U(e^x-1),\qquad u=\lambda_V(e^y-1),\qquad
              0\le x,y\le a=\log(1+L),\\
 \mathcal P&=(\mathcal H,Z_t(U),Z_u(V)),\\
 K&=\operatorname{Cov}(U,V\mid\mathcal P),\\
 F(x,y)&=(\lambda_U+t)(\lambda_V+u)\,E\|K\|_{\rm HS}^2 .
 \end{split}
\]
All expectations are in the original joint law of links and independent noises. At given observation z, each Gaussian update on a unit signal W at precision t multiplies the conditional law by \(\exp(\sqrt t\,z\cdot W)\) up to a constant. The hard readings, in particular C, are conditioned exactly. The mixed derivative gives the exact identity
\[
          \mathcal J_L=\tfrac12\sum_{\rm pairs}
                               \int_0^a\int_0^a F(x,y)\,dx\,dy .    \tag{6}
\]
For instance to represent the unscaled integrand take four conditionally independent completions given **one common** \(\mathcal P\). Then
\[
 E\|K\|_{\rm HS}^2=
 \tfrac14 E\left[
    ((U_1-U_2)\cdot(U_3-U_4))((V_1-V_2)\cdot(V_3-V_4))\right].      \tag{7}
\]
Expand the conditional expectations on the two independent pairs. The right-hand sample can have either sign. The true \(\mathcal P\) marginal, including both current readings, is essential.

Here are the differentiation details for (6) and for the grid below. Conditional on \(\mathcal H\), the derivative in t of \(I(Z_t(U);Z_u(V)\mid\mathcal H)\) is half the drop in mean squared estimation error of U when \(Z_u(V)\) is added to \((\mathcal H,Z_t(U))\). Indeed the density p of a Gaussian mixture observation z has
\[
 \partial_t p=-\operatorname{div}_z(p E[U\mid z])/(2\sqrt t),
       \qquad \nabla_z\log p=-z+\sqrt t E[U\mid z]
\]
with the relevant side information understood. Differentiating its entropy by parts gives half the corresponding mean squared error. Subtract the two entropy derivatives.

For the second derivative use the equivalent observation process
\(R_u=u V+W_u\), where \(W_u\) is independent standard Brownian motion, with the other coordinates fixed as side information. At any positive time the scaled endpoint \(R_u/\sqrt u\) has the prescribed observation law and is sufficient for the path. For any bounded function g of the hidden field, its posterior mean \(\widehat g\) satisfies
\[
        d\widehat g=
        \operatorname{Cov}(g,V\mid\mathcal P)\,(dR_u-\widehat V\,du).
                                                                    \tag{8}
\]
This follows by applying the quotient rule of Itô calculus to posterior integrals with weights
\(\exp(V\cdot R_u-u|V|^2/2)\).
The bracketed increment is a martingale increment in the observed filtration since its conditional drift is zero, with quadratic variation \(I\,du\). Thus the derivative of \(E|\widehat U|^2\) in u is \(E\|K\|_{\rm HS}^2\). The mixed derivative of the information is half this quantity. The information is zero on either axis. Integrating and changing variables proves (6). The bounded signals give bounded posterior moments and continuous expectations at zero, and Gaussian tails justify the entropy calculation on compact positive intervals. This proof takes no derivatives of the labels.

### 4. A Wilson bound in the noisy histories

For either current signal write \(\Sigma_U=\operatorname{Cov}(U,U\mid\mathcal P)\) and
\[
          v_U=(\lambda_U+t)\operatorname{tr}\Sigma_U
\]
and use u for V. The following exponential moment is independent of the history length, L, the side lengths and the coupling:
\[
       E\exp(v_U/128),\quad E\exp(v_V/128)\ \le 2^{15}.             \tag{9}
\]
The estimate holds under the joint law, without a supremum over hard readings.

If \(t\ge\lambda_U\), use \(Z_t(U)/\sqrt t\) as an estimator. The conditional variance trace is bounded by its conditional squared risk, and Jensen gives the claimed bound from \(E\exp(|G|^2/64)\) in dimension at most four. A bit at smaller t has \(v_U\le2\). The remaining case is a raw link at \(t<\beta_0\). Complete the three other links in its fresh square to a unit quaternion estimate of U that would give the identity face. For any earlier noisy link use the normalized terminal observation, taking an arbitrary unit value on the null event of a zero reading. Known links use their exact values. The estimator is \(\mathcal P\)-measurable. Inversion and multiplication by fixed unit quaternions preserve chordal distance. Since normalizing \(w+z\) with \(|w|=1\) incurs distance at most \(2|z|\) from w, the squared error is bounded by
\[
               8c(U_f)+\frac{16}{\beta_0 L}\sum_{h=1}^{r'}|G_h|^2 ,
                    \qquad 0\le r'\le3 ,
\]
with \(U_f\) the actual fresh face. This follows by squaring the sum of the face error and at most three chord errors. For the V signal the earlier Y holes are at the required noisy precision in both rows of the table. For the X signal all tree readings are exact and earlier chords are noisy in the first row.

Apply conditional risk minimization and Jensen as above, now using \(\lambda_U+t\le2\beta_0\). The face factor costs at most \(E e^{\beta_0 c(U_f)/2}\le512\) by SEED4 (6), or \(e\) for \(\beta<1\). Each noise factor costs at most \(E e^{|G|^2/4}=4\). The noises and true face are independent in the original unconditioned experiment. This proves (9) also for V. Using a separate unconditional face law at a fixed pinned history would not justify the calculation.

### 5. A relative grid with an absolute allowance

The scalar F need not be monotone. We use a bound in one direction, which avoids differentiating a ratio of small likelihoods. Set
\[
      W=(\lambda_U+t)(\lambda_V+u)\|K\|_{\rm HS}^2
          \le v_U v_V,\qquad F=E W .
\]
By (8) in the U observation, the drift of K with respect to t is \(-\Sigma_U K\). Indeed the raw product mean is a martingale, and the product of the two means has drift \(\Sigma_U K\). The squared norm has a nonnegative quadratic variation contribution. After changing to x,
\[
               \partial_x F\ge F-2 E[v_U W],\qquad
               \partial_y F\ge F-2 E[v_V W].                       \tag{10}
\]
All the other precisions are held fixed. The inequality holds after integration on any subinterval, which suffices.

For \(0<\epsilon\le1\) take \(K_0=256\log(2^{44}/\epsilon)\). By (9), with \(v=\max(v_U,v_V)\),
\[
 E[v^3\mathbf1_{\{v>K_0\}}]\le
 6\cdot256^3 e^{-K_0/256}\,E e^{v/128}\le\epsilon .
\]
Consequently both partial derivatives in (10) are bounded below by \(-2K_0(F+\epsilon)\). In a square of side h the value of \(F+\epsilon\) anywhere is at most \(e^{4K_0 h}\) times its upper-right value and at least \(e^{-4K_0 h}\) times its lower-left value.

If \(N=(n+k)m=0\) the information is zero. Otherwise choose
\[
 \begin{split}
 L&=18(n+m+k)/\eta,\quad a=\log(1+L),\\
 \epsilon&=\frac{\eta}{\mathrm e N a^2},\quad
 J=\lceil4K_0a\rceil,\qquad h=a/J .                                \tag{11}
 \end{split}
\]
Use \(\mathcal S_+=h^2\sum_{\rm pairs}\sum_{i,j=1}^J F(ih,jh)\), and \(\mathcal S_-\) with both indices shifted down by one. Integration gives
\[
 \frac{\mathcal S_-}{2\mathrm e}-\tfrac12\epsilon N a^2
       \le\mathcal J_L
       \le\tfrac{\mathrm e}{2}\mathcal S_+
                                  +\tfrac{\mathrm e}2\epsilon N a^2 .
\]
Equation (4) costs at most \(\eta/2\), proving (1). Taking \(J\ge4K_0a/\delta\) for \(0<\delta\le1\) replaces \(\mathrm e\) by \(e^\delta\) in (1), with the original additive allowance. The constants are conservative. These are bounds on expectations, with no sampling error included.

### 6. What would suffice on the issued family

For a desired middle-term allocation \(\varepsilon_{\rm mid}>0\) take \(\eta<\min(1,\varepsilon_{\rm mid})\). A sufficient condition at the actual geometry is
\[
                 \mathcal S_+\le
                     2(\varepsilon_{\rm mid}-\eta)/\mathrm e.       \tag{12}
\]
Equivalently the mean over the N pairs and \(J^2\) right nodes need only be bounded by the right side divided by \(N a^2\). This is the mean of squared **posterior** covariances with the two scale factors, using the law in §3. It is not the square of an unconditional covariance. No pointwise bound on pins is required.

Here are two more specific comparisons. They are sufficient hypotheses to test, without postulating a correlation inequality for the Wilson field.

* For the SEED14 geometry \(b\le H,\ R=H^{10},\ S=H^9,\ s\ge(10R)^4\), without its coupling lower bound, the original X prefix has \(n=O(s^3/b)\), and \(m=O(s^3)\). Thus \(N=O(s^6/b)\) with the fixed alphabet. If at the right nodes the pair mean is at most
\[
         \frac{C_0}{s^6(1+x)^2(1+y)^2},                            \tag{13}
\]
then \(\mathcal S_+=O(1/b)\), since each one-dimensional right sum of \((1+x)^{-2}\) is at most one. The test can therefore succeed for the middle term along any such choice with b diverging. The large-precision decay in (13) is explicit. Without it, the estimate based just on the pair mean \(C_0/s^6\) costs \(O(a^2/b)\).
* At physical separation one can instead choose the following legal X prefix, independent of the growing microscopic window of SEED14. In the coarse surface order of that note take a unit interval at each end of every coordinate and a bounded number of remaining intervals of order s. For instance divide the remaining length into two as equally as possible. Expose all walls and stems, finish all cells in the unit end strips, and attach all the extra one-anchor links. Multiple incoming attachments use only surface links at these lower rims. Postpone every remaining interior list. There are a bounded number of wall rectangles with \(O(s^2)\) links apiece, and a bounded number of thin cells, each with \(O(s^2)\) links. Stems attach vertices as tree links. Multiply attached interior endpoints add \(O(s^2)\) chords. Hence \(n=O(s^2)\) and \(N=O(s^5)\) even if Y has \(O(s^3)\) holes. The new X choice still has exactly the local fresh-square property of §4, with no square of growing side length used there. For this choice a mean F at most \(C_0s^{-5-\gamma}\) over pairs and nodes for any \(\gamma>0\) makes \(\mathcal S_+=O(s^{-\gamma}\log^2(s/\eta))\). For example a root mean square of the scaled cross covariance of order \(s^{-3}\) would suffice.

Changing the X prefix changes the other terms in SEED16 (15). In particular the latter construction can leave many late X chords. A proof must use the **same** choices for all three terms. These counts do not charge a new full information budget at either surface.

One may take \(\eta\) fixed below the allocated error or send it to zero polynomially, for instance \(\eta=1/s\) in the preceding sufficient asymptotics. Take \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at fixed physical side, with the issued coupling, integer fit and prescribed order of returns. All noise precisions, prefixes and bounds refer to the same finite index. Joint success is needed, for example eventual cutoff success at frequently returned outer indices, including the other masks and the matching, parity, reconstruction and divergence requirements. No change of prior or torus is involved.

### 7. A check under arbitrary endpoint tilts at strong coupling

The finite grid itself gives small values in a regime where a uniform kernel comparison is available. Use \(0<\beta<2/9\), \(d=j-i\), \(\alpha=9\beta/2\) and
\[
           \Delta=72 |X|\beta\alpha^{d-1}.
\]
Here \(|X|\) counts all raw links of X. The common-prefix comparison in SEED8 §3 and SEED9 (12) gives
\[
 \left|\log\frac{p(X=x\mid Y=y)}{p(X=x\mid Y=y')}\right|
                   \le\Delta
\]
for the full endpoint kernels. Use the argument of SEED9 with Y as the conditioning skin. At each fixed X prefix a change of Y moves each neighboring staple link by at most \(2\alpha^{d-1}\) in expected chord distance under the coupled free laws. The one-link log-density ratio has Lipschitz constant at most \(36\beta\alpha^{d-1}\) and normalization on diameter two bounds its absolute value. Multiplication along the full X list gives the stated result. Only this check uses the uniform small-coupling comparison.

For every conditioning table entry in §3, including both current observations, all pins and likelihoods factor into one function or reading on X and one on Y. No extra interaction between the sides is inserted. Disintegrate first against probability Haar on the two separate skins, conditioning on any exact endpoint readings and tilting by the Gaussian likelihoods. For almost every history this gives product reference measures times the original positive two-skin weight, followed by joint normalization. In particular the X row at given Y is reweighted by an X-only factor and normalized. Its ratio between two Y values is at most \(e^{2\Delta}\), allowing the normalizers. This also holds for hard labels because the X reference conditional on those labels is common to the two rows.

Average the rows against the conditional Y marginal. The joint conditional density relative to the product of its two conditional marginals lies in \([e^{-2\Delta},e^{2\Delta}]\). Center each of U and V under its marginal and integrate their outer product against the density minus one. Cauchy gives
\[
 \|K\|_{\rm HS}\le(e^{2\Delta}-1)
             \sqrt{\operatorname{tr}\Sigma_U\operatorname{tr}\Sigma_V}.
\]
Thus at every node
\[
 F(x,y)\le(e^{2\Delta}-1)^2 E[v_U v_V]
      \le 2\cdot128^2\cdot2^{15}(e^{2\Delta}-1)^2,                   \tag{14}
\]
using (9) after averaging the true histories and the inequality \(z^2\le2 e^z\) for \(z\ge0\). This removes any multiplier depending on the terminal precision.
At fixed strong coupling \(\Delta=O(s^3\alpha^{d-1})\). With \(\eta=1/s\) all prefactors in (11) and the number of terms grow at most polynomially, so (1) gives a vanishing middle cost. At zero coupling the product structure gives zero directly. The argument uses the small-coupling comparison **before** endpoint reweighting and does not assume a mixing theorem for a field conditioned on a rounded bin.

### 8. A normalized annular input

There is also a sufficient condition on dimensionless posterior correlations, without a pointwise likelihood-ratio bound. Choose a pair and a right node uniformly and use the corresponding joint experiment of §3. Put
\[
 r^2=\frac{\|K\|_{\rm HS}^2}
               {\operatorname{tr}\Sigma_U\operatorname{tr}\Sigma_V},
       \qquad 0\le r^2\le1,\qquad \mu=E r^2 ,
\]
with ratio zero at zero denominator. For \(0<\mu\le1\),
\[
       \mathcal S_+\le
        N a^2\,128^2\mu\, [\log(2^{16}/\mu)+\sqrt2]^2 .             \tag{15}
\]
Indeed bias this joint law by \(r^2/\mu\). By (9) the probability under the biased law that \(\max(v_U,v_V)/128\) exceeds \(\log(2^{16}/\mu)+z\) is at most \(e^{-z}\) for \(z\ge0\). Integrating the positive-part squared tail and using the triangle inequality proves (15) because \(\mathcal S_+=N a^2 E[r^2 v_Uv_V]\). At zero mean the sum is zero. For the \(O(s^5)\) choice in §6 even \(\mu=O(s^{-5-\gamma})\) with fixed \(\gamma>0\) suffices for a vanishing cost when \(\eta=1/s\).

At a full separating skin H strictly between X and Y, define
\[
 u_H=\frac{E[U\mid\mathcal P,H]-E[U\mid\mathcal P]}
                           {\sqrt{\operatorname{tr}\Sigma_U}},
 \qquad
 v_H=\frac{E[V\mid\mathcal P,H]-E[V\mid\mathcal P]}
                           {\sqrt{\operatorname{tr}\Sigma_V}},
\]
again using zero for a zero denominator. The side-specific observations preserve conditional independence across H. Consequently \(r^2=\|E[u_H v_H^*\mid\mathcal P]\|_{\rm HS}^2\), and it is bounded by the product of the two conditional mean squared norms. This is one ordinary posterior pairing per node. Neither dropping the noisy histories nor multiplying two unconditional attenuation factors gives that pairing.

## Not done / not checked

**GAP:** Equations (1)–(11) leave a finite sum of scaled covariances under actual endpoint histories at any positive coupling. The required running-family estimate (12) has not been proved. In particular (14) does not extend to the weak bare-coupling regime by replacing \(\alpha\) by a conjectured effective value. The posterior may retain coherent information through many individually weak entries. Even a bound on this entire middle term leaves \(I(\bar X;\bar Y)-I(A;C)\), \(I(X;Y\mid\bar X)\), the coarse test and other masks. There is no continuum mass gap claim.

## Resume here

The two incident directions in §8 are bounded in conditional second norm by one. Test the losses of those particular directions on successive annuli while keeping the site pair, node and full endpoint history fixed. An estimate of their remaining overlap can be stronger than separate norm bounds. Equation (15) pays for rare large posterior variances after averaging.
