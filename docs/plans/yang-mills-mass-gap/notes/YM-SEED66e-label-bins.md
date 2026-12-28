# YM-SEED66e. Conditional one-bit experiments and the full list of probes

## Result

Use the ordinary SU(2) Wilson probes of SEED66b with the original ordered list X and target Y. Require only that \((X_{<i},Y)\) lie jointly in the i-th raw exterior. At each step, in the original law given the **exact past** \(X_{<i}\), choose two independent alternatives from the conditional law of Y. Select one fairly. Observe only
\[
                   B_i=1_{\{|X_i|^2/k_i\ \ge1\}} .
\]
Here \(X_i\) is drawn conditional on the past and the selected alternative. Write \(g_i\) for the expected squared posterior sign in this experiment, averaged over the past too. Let G denote the SEED4 squared prediction with the whole X and two independent Y alternatives in the original marginal. Set \(H=\sum_i\tau_i^2,\ S=\sum_i\sigma_i^2\). Then
\[
 \boxed{\displaystyle
      \sum_i g_i\le 2 I(X;Y)\le C\left(\sum_i g_i+S\right),
             \qquad G\le 2 I(X;Y).}                                \tag{1}
\]
For \(H\le1\) we also have
\[
            I(X;Y)\le C\left[G+(H^2+S)^{1/4}G^{3/4}\right].          \tag{2}
\]
In particular if \(H\le1\) and \(S\to0\), vanishing of the whole-list label square is equivalent to vanishing of the **sum** of these one-bit squares. For example \(H\) can remain of order one as \(R\) grows. This compares two experiments. Running one simultaneous experiment on the list of bits does not give the exact earlier readings.

Section 3 gives an incremental quantization estimate for a chosen past. Section 4 gives a different, finite-table alternative under a stronger exterior condition.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED66–66d. The PI supplied the projected calibration in §3 and the two-stage label comparison in §4, as well as the history estimate at the end of §2. We also center the finite-table derivatives using normalization. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED66b-energy SEED66c-bins SEED66d-sign
do
    git show 0a53792fc:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. How much a threshold detects

Use the torus and sufficiently large coupling of SEED66b, \(M=\lfloor\beta^{1/12}\rfloor\), \(s\ge M^2\), \(T=\min(s,\lfloor\beta^{1/4}\rfloor)\), \(R_0\le R_i\le M^{1/4}\), \(\lfloor M^{71/64}\rfloor\le d_i\le s\), \(\sigma_i=R_i^4/(\beta T)\), \(\tau_i=R_i\sigma_i\). In this section omit i. Put
\[
 \mathcal F=\sigma(X_{<i}),\quad \mathcal A=\sigma(X_{<i},Y),\quad
 U=|X_i|^2/k_i,\quad v=\operatorname{Var}(U),\quad
 h=(U-EU)/v,\quad \mathcal P=E[\,\cdot\mid\mathcal A]-E[\,\cdot\mid\mathcal F].
\]
Let \(\mu\) be the ordinary law of \(X_i\), \(B=1_{\{U\ge1\}}\),
\(a=\operatorname{Cov}(B,U)/v\). There is a uniform \(a_0>0\) such that \(a\ge a_0\). Indeed independent copies of U put uniformly positive probability on \(U<1/2,\ U'>2\) by the ordinary Gaussian event comparison of SEED66b (5), since the variance parameter ranges over a fixed compact subinterval of \((0,\infty)\). Use the nonnegative integrand \((B'-B)(U'-U)/2\) and the upper bound on v.

For either reading \(\mathcal L=\mathcal F,\mathcal A\), write the conditional density relative to \(\mu\) as
\(l_{\mathcal L}=1+A_{\mathcal L} h+e_{\mathcal L}\),
\(A_{\mathcal L}=E[U\mid\mathcal L]-EU\).
Then \(A_{\mathcal L}=O_p(\tau)\), where \(O_p\) is a bound in each fixed outer moment, and
\[
       \int e_{\mathcal L}^2/(1+l_{\mathcal L})\,d\mu=O_p(\sigma^2),
                    \qquad \int h e_{\mathcal L}\,d\mu=0 .           \tag{3}
\]
Bound \(\int B e_{\mathcal L}\,d\mu\) by relative Cauchy. Subtracting the two expectations gives
\[
               \|\mathcal P B-a\mathcal P U\|_2\le C\sigma .
\]
Thus SEED66b (1) with true variance implies
\[
           I(X_i;Y\mid X_{<i})\le C(\|\mathcal P B\|_2^2+\sigma^2).
\]
At fixed past, let \(p,p'\) be the two success probabilities of B for the independent alternatives. Its label square for that pair is exactly
\[
       \frac{(p-p')^2}{(p+p')(2-p-p')}\ \ge\ (p-p')^2 ,
\]
with zero assigned at \(p=p'\in\{0,1\}\). This follows by summing the contributions of the two possible observations. Averaging gives \(g_i\ge2\|\mathcal P B\|_2^2\).

Conversely for any joint observations \(Z,Y\), the squared fair-label prediction is at most \(2 I(Z;Y)\). Conditional Pinsker bounds the square by twice the information on the fair sign given both alternatives, since its prior is fair. That conditional information is at most the information between Z and the triple of sign and alternatives, which equals \(I(Z;Y)\) by selection. Apply this at each past to B, use conditional data processing, and sum by the information chain rule. This proves (1).

### 2. Why the converse can use a fourth moment on just one law

For \(P=P_{X,Y}, Q=P_X\otimes P_Y\), set \(r=dP/dQ\) and \(\Lambda=\log r\). By concavity of the square root in one argument, the affinity between the conditional X law and its ordinary marginal, averaged over Y, is at least the mean pair affinity. Since the loss of pair affinity is bounded by G after averaging, this gives
\[
          E_Q(\sqrt r-1)^2\le2G,\qquad
                   P(\Lambda>1)\le 2G/(1-e^{-1/2})^2 .
\]
For \(0<r\le e\), \(r\log r-r+1\le C(\sqrt r-1)^2\) by continuity after filling the removable singularity of the ratio. Above e use \(r\log r\). Hölder and SEED66d (3) give
\[
 I(X;Y)\le C G+\|\Lambda\|_{L^4(P)}P(\Lambda>1)^{3/4}
                           \le C G+C(H^2+S)^{1/4}G^{3/4}.
\]
This argument uses neither a polynomial fourth moment of the density nor a global bound on the conditional odds.

The PI's additional estimate on the signed term of SEED66d (6) uses
\[
 C_{\rm past}=\sum_i I(X_i;X_{<i}),\qquad
 C_{\rm past\mid Y}=\sum_i I(X_i;X_{<i}\mid Y).
\]
In that notation,
\[
 \left|\sum_i E[M_{i-1}^*\Delta_i^2]/v_i\right|
 \le C H\left(\sum_i\|\Delta_i-E[\Delta_i\mid Y]\|_2^2\right)^{1/2}
 \le C H\sqrt{C_{\rm past}+C_{\rm past\mid Y}+S}.                  \tag{4}
\]
Indeed each martingale increment of \(M^*\) has fourth norm \(O(\tau_i)\) by Hölder on \(\Delta_i\) and the centered h. The fourth-power recursion in SEED66d §2 now gives \(\sup_j\|M_j^*\|_4\le C\sqrt H\) since \(\sum_i\tau_i^4\le H^2\). Subtract \((E[\Delta_i\mid Y])^2\) from \(\Delta_i^2\) using \(E[M_{i-1}^*\mid Y]=0\). Factor the difference, apply Hölder with exponents \(4,4,2\), then Cauchy on the sum. For the second bound approximate \(\Delta_i\) by the Y-measurable \(E[U_i\mid Y]-EU_i\). The two errors are the prediction increments for the past given Y and for the past alone. Their summed squared norms are bounded by SEED66b (1), since both use subreadings of the same i-th exterior. This refinement requires control of the indicated history costs to improve the absolute \(CH^{3/2}\) bound.

### 3. Conditional quantization at an actual past

Let \(\mathcal F\subset\mathcal A\subset\mathcal H_d\) now be any two subreadings. Put \(D=\|\mathcal P U\|_2^2\) for their prediction difference. For the bins \(B=\lfloor mU/(1+U)\rfloor\) of SEED66c, including the binary test at \(m=2\), write
\[
 \widehat u=E_\mu[U\mid B],\quad \rho^2=E_\mu(U-\widehat u)^2,\quad
 \widehat v=v-\rho^2,\quad \widehat A_{\mathcal L}=E[\widehat u\mid\mathcal L]-EU .
\]
Then
\[
 \boxed{\begin{split}
 I(X_i;\mathcal A\mid\mathcal F)-I(B;\mathcal A\mid\mathcal F)
     &=\frac{\rho^2 D}{2v^2}
                +O(\sigma\sqrt D/m+\sigma^2),\\
 0\le I(X_i;\mathcal A\mid\mathcal F,B)
     &\le C(\sigma^2+D/m^2).
 \end{split}}                                                      \tag{5}
\]
At \(m=1\) this follows directly from SEED66b. For \(m\ge2\), the threshold \(U\ge1\) need not be a union of bins for odd m. Instead use \(\rho^2\le C/m^2\) for large m. For the remaining bounded m the separated first and last bin events in SEED66c §4 ensure \(\widehat v\ge c_0>0\) by their masses and the separation of the conditional means. At \(m=2\) the means are separated because \(U<1/2\) and \(U>2\) have masses bounded below.

Write \(\mathcal B\) for ordinary within-bin averaging in the test variable. The conditional bin laws lifted to \(\mu\) have densities \(l'_{\mathcal L}=\mathcal B l_{\mathcal L}\). The exact slope identity of SEED66c (5) gives
\[
 \widehat A_{\mathcal L}
       =(\widehat v/v) A_{\mathcal L}+O_p(\sigma/m).
\]
Set \(\widehat h=(\widehat u-EU)/\widehat v\). Then
\[
 l'_{\mathcal L}-1-\widehat A_{\mathcal L}\widehat h
  =\mathcal B e_{\mathcal L}
        +\big[(\widehat v/v)A_{\mathcal L}-\widehat A_{\mathcal L}\big]\widehat h .
\]
The relative square-root error against \(l'_{\mathcal L}+1\) remains \(O_p(\sigma)\) by conditional Cauchy on (3), and the left side integrates to zero against \(\widehat h\) exactly. The fixed moments of \(\widehat h\) under ordinary and realized bin laws are bounded in the required norms by Jensen. The slab and log bounds pass to the lifted densities by SEED66c §1, for both readings simultaneously by using the common ordinary measure and the two inequalities there. Thus the proof of SEED66b §§2–3 gives
\[
 I(B;\mathcal A\mid\mathcal F)
   =\frac{E|\widehat A_{\mathcal A}-\widehat A_{\mathcal F}|^2}{2\widehat v}
                +O(\sigma^2)
   =\frac{\widehat v D}{2v^2}+O(\sigma\sqrt D/m+\sigma^2).
\]
The lift preserves KL between bin laws since it uses the same within-bin kernel. Subtract from SEED66b, use the chain rule and Young's inequality, proving (5). This improvement on the incremental cost does not remove the extra cost of reconstructing dependence within bins.

For a whole list replace coordinates one at a time from last to first. With
\[
    \mathcal F_i'=\sigma(X_{<i},B_{>i}),\qquad
    \mathcal A_i'=\sigma(X_{<i},B_{>i},Y)\subset\mathcal H_{d_i}^{(i)}
\]
let \(D_i'\) be the resulting squared prediction difference for \(U_i\). The replacement at i reduces information with Y by \(I(X_i;Y\mid\mathcal F_i',B_i)\). These losses telescope exactly, giving
\[
       0\le I(X;Y)-I(B;Y)\le C\sum_i(\sigma_i^2+D_i'/m_i^2).        \tag{6}
\]
Each \(D_i'\le C\tau_i^2\), but their sum need not be identified with the original ordered energy. Future bins are part of the past for this comparison.

### 4. Both alternatives in a finite table

Use bins B of the list X and bins C of a second list Y. In the fair experiment denote the sign by J, the two outer readings by \(Y_0,Y_1\), their bins by \(C_0,C_1\), and the selected reading by \(Y_*\). Then
\[
   0\le G(X;Y)-G(B;C)
        \le 2[I(X;Y)-I(B;C)] .                                    \tag{7}
\]
Indeed for a projection of the observation the loss of squared posterior sign is the squared norm of the change of the prediction. By conditional Pinsker this is at most twice the corresponding loss of information on J. First keep both exact alternatives and replace X by B. We have
\[
 I(J;X\mid B,Y_0,Y_1)\le I(X;J,Y_0,Y_1\mid B)=I(X;Y\mid B),
\]
since conditional on \(Y_*\) and B the generation of X uses nothing else. Then keep B and replace both outer readings by their bins. The sign is independent of the outer pair given \(C_0,C_1\), so
\[
 \begin{split}
 I(J;Y_0,Y_1\mid B,C_0,C_1)
   &\le I(J,B;Y_0,Y_1\mid C_0,C_1)\\
   &= I(B;Y_0,Y_1\mid J,C_0,C_1)= I(B;Y\mid C).
 \end{split}
\]
The unselected alternative is independent of B after conditioning on the sign and both bins. The compressed sign experiment is exactly that from the joint table of B and C. This proves (7). To apply (6) on both sides, first use target Y for X and then target B for Y. Each application requires its corresponding primed exterior inclusion.

Finally, if a normalized probability table differs from the true joint bin table in \(\ell^1\) by at most \(\epsilon\), the squared label prediction computed from it differs from \(G(B;C)\) by at most
\[
                              4\epsilon .                           \tag{8}
\]
For each value of the observed triple let \(p,q\) be its two joint masses including the respective signs. The contribution to G is \((p-q)^2/(p+q)\), extended by zero at the origin. Its first partial derivatives belong to \([-3,1]\) where \(p+q>0\), since they are \(2z-z^2,-2z-z^2\) for \(z=(p-q)/(p+q)\). Add \(p+q\) to each contribution. This adds exactly one to the total under either normalized law and puts both derivatives in \([-2,2]\). Integration on line segments and continuity at zero give Lipschitz constant two in the \(\ell^1\) norm of the sign experiment. The law of each sign branch has mass one half times the joint table tensored with its outer marginal, with the selected coordinate in the corresponding position. The triangle inequality and marginal contraction bound the change of the full experiment by \(2\epsilon\). This proves (8) without dividing by any estimated bin masses.

## Not done / not checked

**GAP:** Computing the one-bit gains still requires the actual conditional law of Y and of the bit given the exact past. In the finite-table version, the approximation in (8) must itself be supplied. Reducing a prediction to fewer statistics leaves the orthogonal remainder in SEED66c (9). Neither the raw exterior assumption nor the retained list covers a full overlapping physical interface. Keep the issued cutoff first and the same outer returns. No full-selector or continuum result follows.

## Resume here

Seek a bound for the conditional bit probabilities under the true past. Alternatively, try to replace just the portions of the earlier readings needed in (6), paying for the change of the remaining history under the original measure.
