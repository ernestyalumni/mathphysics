# YM-SEED66d. A signed correction to the label prediction on a separated Wilson list

## Result

Let X be an ordered finite list of the scalar or vector probes in SEED66b. Require that \((Y,X_{<i})\) lie jointly in the i-th raw exterior, for each i. Use the actual joint law P and \(Q=P_X\otimes P_Y\). With \(r=dP/dQ\) put \(\Lambda=\log r\) and
\[
      H=\sum_i\tau_i^2\le1,\qquad S=\sum_i\sigma_i^2,\qquad D_*=H^2+S .
\]
The sign experiment of SEED4 draws two independent outer readings \(Y_0,Y_1\), chooses one fairly and samples X conditional on the chosen reading. Let G be the mean square of the posterior sign given X and both alternatives. I obtain
\[
 \boxed{\displaystyle
    G(X;Y)= I(X;Y)-\tfrac1{12} E_P\Lambda^3+O(D_*).}                \tag{1}
\]
Section 4 gives an expression for the signed correction using only the successive second-moment predictions and the observed squared magnitudes. Its absolute bound is \(C(H^{3/2}+S)\). The same expansion holds for the mean loss \(W=E(1-F^2)\), where F is the affinity between the two conditional laws, and for four times the optimal mean loss in affinity when no earlier pin is available. These are all for the **specified probe list**.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED66–66b. An author-side reader checked the stopped product-law comparison and the cubic coefficient. The PI supplied a separate log-coordinate check of that coefficient assuming two-sided fourth moments. The stopped proof below only needs the full fourth moment under P. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED66-parallel SEED66b-energy
do
    git show f896d3cf5:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The realized conditional log increments

As in SEED66b, \(M=\lfloor\beta^{1/12}\rfloor,\ s\ge M^2\), torus sides \(4s,8s,8s,8s\), \(T=\min(s,\lfloor\beta^{1/4}\rfloor)\), \(R_0\le R_i\le M^{1/4}\), \(\lfloor M^{71/64}\rfloor\le d_i\le s\), and
\[
           \sigma_i=R_i^4/(\beta T),\qquad
           \tau_i=R_i\sigma_i,\qquad b_i=R_i^4/\sqrt\beta .
\]
Assume sufficiently large coupling. Write
\[
 \mathcal F_i=\sigma(X_{<i}),\qquad
 \mathcal A_i=\sigma(Y,X_{<i})\subset\mathcal H_{d_i}^{(i)},\qquad
 E_{i-1}=E_P[\,\cdot\mid\mathcal A_i].
\]
Thus the first available reading is Y. For each probe let \(\mu_i\) be its ordinary law, \(k_i=1,3\) its dimension, \(U_i=|X_i|^2/k_i,\ v_i=\operatorname{Var}(U_i)\),
\(h_i=(U_i-EU_i)/v_i\). Define
\[
 \Delta_i=E_{i-1}U_i-E[U_i\mid\mathcal F_i],\qquad
               \xi_i=\log(l_1(X_i)/l_0(X_i)).
\]
Here \(l_1,l_0\) are conditional densities relative to \(\mu_i\) given \(\mathcal A_i,\mathcal F_i\), respectively. At a common history they are the next-probe densities under P and Q. Thus \(\Lambda_j=\sum_{i\le j}\xi_i\) is the actual prefix log likelihood, \(\Lambda_0=0\) and \(\Lambda_N=\Lambda\). In particular the X marginal in Q retains all of its internal dependence.

In every fixed outer \(L^p(P)\) norm, denoted by \(O_p\), we have
\[
 \begin{split}
 \Delta_i&=O_p(\tau_i),\\
 K_i=E_{i-1}\xi_i&=\Delta_i^2/(2v_i)+O_p(\sigma_i^2),\\
 E_{i-1}\xi_i^2&=\Delta_i^2/v_i+O_p(\sigma_i^2),\\
 E_{i-1}(|\xi_i|^3+|\xi_i|^4)&=O_p(\sigma_i^2),\\
 E_{i-1}|\xi_i-\Delta_i h_i|^2&=O_p(\sigma_i^2).                   \tag{2}
 \end{split}
\]
The first two lines are SEED66b §§1–3. To see the rest, with i suppressed take the common slab \(1/8\le l_0,l_1\le8\). Its complement has mass \(O_p(b_i^{32})\) under each likelihood and the ordinary law. Both log densities are bounded by \(C\beta R_i^3\), so even fourth powers on the complement cost \(O_p(\sigma_i^2)\). For the term containing h on the complement use conditional fourth moments and Cauchy as in SEED66b §3. With \(r_j=l_j-1\), on the slab
\[
 \left|l_1(\log(l_1/l_0))^2-(r_1-r_0)^2\right|
         +l_1\big(|\log(l_1/l_0)|^3+|\log(l_1/l_0)|^4\big)
                        \le C(|r_1|^3+|r_0|^3).
\]
The integrated cubics cost \(O_p(\sigma_i^2+\tau_i^3)=O_p(\sigma_i^2)\). The integrated difference square is \(\Delta_i^2/v_i+O_p(\sigma_i^2)\) by the exact orthogonality of SEED66b §3. Finally the squared error in replacing the log difference by \(r_1-r_0\) is bounded by the same cubics. Subtracting \(\Delta_i h_i\) from \(r_1-r_0\) leaves the two calibrated likelihood errors, each of integrated square \(O_p(\sigma_i^2)\) on the slab. None of (2) averages an unselected history under Q.

### 2. A stopped comparison with the product law

Put \(Z_j=\sum_{i\le j}(\xi_i-K_i)\). By (2) and orthogonality, \(\|Z_N\|_2\le C\sqrt H\), while \(\|\sum_i K_i\|_4\le CH\). Also
\[
               E_P\max_{j\le N}|\Lambda_j|^4\le C D_* .           \tag{3}
\]
Indeed expand \(Z_i^4-Z_{i-1}^4\) with increment z. The linear term has zero expectation and the other terms are bounded above by \(C(Z_{i-1}^2 z^2+z^4)\). Since \(\|E_{i-1}z^2\|_2\le C\tau_i^2\), \(\sum E z^4\le CS\), and \(\|Z_{i-1}\|_4\le\|Z_N\|_4\), summing gives
\[
               E Z_N^4\le C H(E Z_N^4)^{1/2}+C S .
\]
Apply Doob's fourth moment inequality and use \(K_i\ge0,\ H\le1\), proving (3).

Stop on the first prefix where \(|\Lambda_j|>1\) and let A denote the event of such an exit. Then
\[
 P(A)+Q(A)+E_P[1_A(|\Lambda|+|\Lambda|^3)]\le C D_* .              \tag{4}
\]
The P terms follow from (3). For a first exit on the slab in (2), the stopped prefix density of Q relative to P is at most \(8^2 e\), so the Q mass of all such exits is at most \(64e P(A)\). For a first exit outside the slab use the prefix just **before** the step. Its Q density relative to P is at most e on survival. The next conditional probability under Q uses \(l_0\mu_i\), whose mass outside the slab at that history has P expectation \(O(b_i^{32})\) by §1. Thus the remaining Q mass is at most \(C\sum b_i^{32}\le CS\). This uses only the common history up to the exit.

### 3. Keep the normalization of both alternatives

Take \(U=(r-1)1_{A^c}\) in this section only. In particular \(1+U\in[e^{-1},e]\). Equations (3)–(4) give
\[
 E_Q U^4\le C D_*,\qquad
 E_Q|E_Q[U\mid X]|\le P(A)+Q(A)\le C D_* .
\]
The first uses \(|r-1|\le e|\Lambda|\) and \(dQ/dP\le e\) on survival. The second uses the exact identity \(E_Q[r\mid X]=1\). For fixed X use two independent Y alternatives and primes for the second. The label square from SEED4 is
\[
 G=E_{X,Y,Y'}\frac{(r-r')^2}{2(r+r')},
\]
where this expectation takes all three marginal draws independently. Replacing \(r,r'\) by \(1+U,1+U'\) costs \(O(D_*)\). On an exit of the first alternative the original integrand is bounded by \((r+r')/2\), whose integral there is \((P(A)+Q(A))/2\) since the conditional mean of \(r'\) given X is 1. The same holds on an exit of the second alternative, and the replacement is bounded.

Expand the new integrand through degree three,
\[
 \tfrac14(U-U')^2-\tfrac18(U-U')^2(U+U')+O(U^4+(U')^4).
\]
The mixed monomials have an exponent one in at least one alternative. By conditional independence given X and boundedness, their expectations cost at most \(C E_Q|E_Q[U\mid X]|\). Consequently
\[
 \begin{split}
     G&=\tfrac12 E_Q U^2-\tfrac14 E_Q U^3+O(D_*),\\
     I(X;Y)&=\tfrac12 E_Q U^2-\tfrac16 E_Q U^3+O(D_*),\\
     E_P\Lambda^3&=E_Q U^3+O(D_*).
 \end{split}
\]
For the last two lines expand \(r\log r-r+1\) and \(r(\log r)^3\) on survival, using (4) on exits. This proves (1), without postulating that the unrestricted third moment of the density ratio is small.

For each pair the posterior sign mean is \(b=(r-r')/(r+r')\) with X drawn under the mixture. Its fourth moment averaged over pairs is \(O(D_*)\). On either exit use \(|b|\le1\) with the mixture masses just computed, and elsewhere use the fourth powers of U and \(U'\). For this paragraph denote the affinity at a pair by F and write \(E_m\) for expectation under its mixture. Then
\[
 F=E_m\sqrt{1-b^2},\qquad
          2(1-F)-E_m b^2=E_m(1-\sqrt{1-b^2})^2\le E_m b^4.
\]
Also \(0\le 1-F^2-E_m b^2=\operatorname{Var}_m(\sqrt{1-b^2})\le E_m b^4\). Since \((1-E F)^2\le E E_m b^4\), the SEED4 choice of optimal common prediction \(c_*=1-\sqrt{E F}\) gives
\[
                    4c_*=G+O(D_*),\qquad W=G+O(D_*).              \tag{5}
\]

### 4. A conditional formula for the cubic

Define the observed martingale
\[
 M_j^*=\sum_{i\le j}\Delta_i(h_i-E_{i-1}h_i).
\]
This uses the true selected reading Y under P. The signed term is
\[
 \boxed{\displaystyle
       G=\sum_{i=1}^N \frac{E_P\Delta_i^2}{2v_i}
              -\frac14\sum_{i=1}^N
                       \frac{E_P[M_{i-1}^*\Delta_i^2]}{v_i}
              +O(H^2+S).}                                        \tag{6}
\]
Indeed \(\sup_j\|\Lambda_j\|_2\le C\sqrt H\) and
\(\sup_j\|\Lambda_j-M_j^*\|_2\le C(H+\sqrt S)\)
by the drift and orthogonality of the centered errors in the last line of (2). Expand
\[
 E_P\Lambda^3=\sum_i E_P[
    3\Lambda_{i-1}^2 K_i+
    3\Lambda_{i-1}E_{i-1}\xi_i^2+E_{i-1}\xi_i^3 ].
\]
The first sum costs \(CH\sqrt{D_*}\) by (3), the third \(CS\) by (2). In the middle sum replace \(E_{i-1}\xi_i^2\) by \(\Delta_i^2/v_i\) at cost \(C\sqrt H S\), then replace \(\Lambda_{i-1}\) by \(M_{i-1}^*\) at cost \(CH(H+\sqrt S)\). All these errors fit \(C D_*\). Equation (6) follows from (1) and the sum of the mean increments in (2).

The correction in (6) has magnitude at most \(C H^{3/2}\), by Cauchy and \(\|\Delta_i\|_4\le C\tau_i\). It vanishes for a single probe. More generally one may subtract \(E[\Delta_i^2\mid Y]\) inside its pairing with \(M_{i-1}^*\), since \(E[M_{i-1}^*\mid Y]=0\). Conditional changes of the squared prediction along the actual past can therefore matter. For the grid with \(N\asymp M^{27}, R\asymp M^{1/4}, T\asymp M^3\), one has \(H\asymp M^{-1/2}, S\asymp M^{-1}\). Keeping the signed term gives a remainder \(O(M^{-1})\) in place of the absolute \(O(M^{-3/4})\) price for that term.

### 5. A calibration with bounded binary probes

To test whether small conditional log increments alone remove the cubic, take a comparison law Q of \(2n\) independent fair bits with values \(\pm1\), independent of Y equal to 2 or \(-1\) with probabilities \(1/3,2/3\). For each half of the bits let \(S_a\) be the sine of its sum divided by \(\sqrt n\), that is \(\sin(n^{-1/2}\sum_{j\ {\rm in\ half}\ a} X_j)\). Put
\[
     W_0=S_1+S_2+S_1 S_2,\qquad r=1+n^{-1/2}Y W_0 .
\]
For large n this is a positive joint density relative to Q preserving both marginals. A bit flip changes \(W_0\) by at most \(4/\sqrt n\), so each prefix log increment is \(O(n^{-1})\) by conditional averaging. Use the 0 or 1 indicator of the bit as the observed variable and as its squared magnitude. Its marginal variance is \(1/4\). Each two-point relative density is exactly affine in the centered statistic, and the conditional log expansions (2) follow by ordinary Taylor expansion with \(\tau_i=n^{-1},\ \sigma_i^2=n^{-3}\). Thus \(H^2+S=O(n^{-2})\).
Yet
\[
 E_P\Lambda^3=n^{-3/2}(E_Q Y^3)\,6(E_Q S_1^2)^2+O(n^{-2}),\qquad
 E_Q S_1^2=\frac{1-\cos(2/\sqrt n)^n}{2}\longrightarrow\frac{1-e^{-2}}2 .
\]
Here \(E_Q Y^3=2\), and the only nonzero cubic in \(W_0\) takes each summand once. Thus the correction has a definite negative sign in G minus I and order \(H^{3/2}\). This binary example tests the probabilistic comparison only. Sharpness for the Wilson field remains open.

## Not done / not checked

**GAP:** The signed history expectation in (6) has not been estimated beyond its Cauchy bound in the actual Wilson field. All estimates retain the given probe list, the joint exterior condition at each step and the actual marginal of the target. They do not bound a larger reading by its projection onto these probes. Keep the issued cutoff first and then the same outer returns. No full physical-width or continuum conclusion follows.

## Resume here

Look for cancellation of the conditional fluctuations of \(\Delta_i^2\) against past innovations in the ordinary field. If reducing to a finite table, price the residual information from both sides before applying (6) to the restricted signal.
