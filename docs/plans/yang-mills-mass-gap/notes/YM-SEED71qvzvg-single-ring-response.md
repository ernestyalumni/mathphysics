# YM-SEED71qvzvg. A signed prediction test at all distances on one terminal Wilson ring

## Result

Keep the time period H fixed as well as the spatial triple and coupling. Change only the separation a between a central slice and its two reflected partners. The spectral response \(\gamma_a\) of the conditional cut Gram note, denoted VF here, is now tested on one terminal law. For the R391 potential \(\widetilde U_j\) defined below, every \(2a<H\) gives
\[
             z_H\le\widetilde U_{2a}\le\gamma_a\widetilde U_a .         \tag{1}
\]
There is also an additive test with a measured subtraction. Compared with changing the period at every step this has a different Gaussian calibration. In the continuum spectral control with weight \(\omega^2d\omega\), the response is \(1/8+O((a/H)^3)\) on dyadic scales through \(H/4\). Thus it has a bounded cumulative correction relative to \(1/8\), even with a growing number of scales. The same constant larger than .3 used at a quarter period on every step would give a power loss.

**Conjectured** paper deduction. **Source-claims** are VF §§1–8, the R391 notation, and the local width bound of OH used only for the starting cost. The proof below keeps the real ring probabilities, including their closing arcs. The prediction test has not been bounded at the running physical coupling.

**Evidence.** See R296 (4)–(8), R391 §§1–3 and R331 §1 on the finite pressure identities. The conditional Gram note gives the fresh-link predictions, conditional spectrum and cutoff.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 36ceec503 "$N" | grep -E 'YM-(R(296|331|391)|SEED71qvz(vf|xoh))-'
~~~

### 1. Exact recurrence at fixed period

Use the same projected SU(2) Wilson transfer T as VF, \(U=T/\|T\|\), \(z_j=\log\operatorname{Tr}U^j\), \(N=(2m)^3\) spatial sites. The optional half-translation projection is permitted if kept throughout. Fix even H. Let \(X_j\) be the spatial slice at time j, \(X_H=X_0\), and write
\[
 Z=X_0,\quad O=X_{H/2},\quad Y=X_a,\quad Y'=X_{H-a},\qquad
 J_a=I_H(Z;Y),\quad R_a=I_H(Z;Y'\mid Y).
\]
Every expectation in this section uses this same H-ring. Use exactly the R391 potential, writing its index j separately from the transfer U,
\[
 \begin{split}
 L_j&=E_H\log U^j(X_0,X_j),\quad C_j=L_j-L_H,\quad
 g_i=L_i-L_{i+1},\quad g=g_{H-1},\\
 U_j&=z_H+C_j,\qquad
 \widetilde U_j=U_j+jg,\qquad
 \widetilde C_j=C_j-(H-j)g .
 \end{split}
\]
The differences \(g_i\) are decreasing and nonnegative by the Markov bridge computation of R296. In fact \(g_i-g=I_H(X_1;X_{i+1}\mid X_0)\), and g is the mean one-step KL against the Perron transition. As in VF §1,
\[
 J_a=z_H+C_a+C_{H-a},\qquad R_a=C_a-C_{H-a}-C_{2a}.
\]
Thus for any \(q\in[0,1]\),
\[
 \begin{split}
 U_{2a}&=U_a-R_a-C_{H-a}
        =qU_a+(1-q)J_a-R_a-(2-q)C_{H-a},\\
 \boxed{\quad\widetilde U_{2a}
      =q\widetilde U_a+(1-q)J_a-R_a-(2-q)\widetilde C_{H-a}.\quad}
 \end{split}                                                       \tag{2}
\]
In particular \(z_H\le U_j\le\widetilde U_j\) and \(\widetilde U_a\le J_a\). No conditional cost of changing the period occurs.

For clarity, the measured terms for (2) use a fixed reveal order of Z. At fresh raw link W and prefix F observe \(A_s=(F,sW+\sqrt{s}G)\), with an independent standard four-dimensional Gaussian G. In the actual conditional law put
\[
 b(Y)=E[W\mid A_s,Y]-E[W\mid A_s],\qquad
 c=E[W\mid A_s,Y,Y']-E[W\mid A_s].
\]
Use the direct sum over links and \(ds\) on the positive half-line, with the true law at each s. Let K be conditional prediction from Y' onto Y given \(A_s\). It is a self-adjoint positive contraction since Y and Y' are independent reflected copies given \(Z,O,A_s\). VF (3) gives \(\|b\|^2=2J_a,\ \|c\|^2=2(J_a+R_a)\). With \(d=(I+K)^{-1}b\),
\[
 \begin{split}
 (1-q)J_a-R_a &= J_a(\gamma_a-q)-\mathcal R_a ,\\
 \gamma_a&=\frac{\langle b,2K(I+K)^{-1}b\rangle}{\|b\|^2},
 \qquad \mathcal R_a=\tfrac12\|c-d(Y)-d(Y')\|^2 .
 \end{split}                                                       \tag{3}
\]
Use zero if the denominator vanishes. The proof is projection onto \(d(Y)+d(Y')\), using the same observation on both sides. Dropping the nonnegative terms at \(q=\gamma_a\) proves (1) and its counterpart for \(U_j\). One may replace \(\gamma_a\) by \(2\rho_a/(1+\rho_a)\) with \(\rho_a=\langle b,Kb\rangle/\|b\|^2\), or use the finite tests of VF. The label \(\gamma_a\) in (1) always refers to the full spectral response.

A convenient additional subtraction uses only one extra conditional experiment per scale. For any integer c dividing a, a bridge-density calculation as in R296 gives
\[
 \widetilde C_{H-a}\ \ge\
 C_{H-a}-(a/c)C_{H-c}
   =\sum_{i=0}^{a/c-1} I_H(X_c;X_{H-a+(i+1)c}\mid X_0).            \tag{4}
\]
Indeed the summand is \(L_{H-a+ic}-L_{H-a+(i+1)c}-C_{H-c}\), and \(C_{H-c}\ge cg\). The last summand is zero. Taking \(c=a/2\) for even a thus requires just \(I_H(X_{a/2};X_{H-a/2}\mid X_0)\). For a general partition into lengths \(c_i\) summing to a, the same calculation replaces \((a/c)C_{H-c}\) by \(\sum_i C_{H-c_i}\) and the index of the second slice by \(H-a+\sum_{l\le i}c_l\). Equality for the tilde term holds with unit pieces. Each conditional information can be tested by the same link prediction formula with one extra pin. A lower estimate suffices, so any retained part of its nonnegative noise integral is usable.

### 2. A growing schedule at the original spatial volume

Take \(H=2\lfloor m/2\rfloor\). Only the terminal conversion uses \(z_m\le z_H\). Suppose at some fixed polynomial \(b=\lfloor\beta^A\rfloor\), \(A>0\), we have the width input \(z_{2b}\le C_A N\log\beta/b^3\) and \(\log m\asymp\beta\). Start at \(a_0=b\). At any \(a\le H/5\),
\[
 J_a\le \frac{H-a}{H-3a}\,z_{2a}\le 2z_{2a}.                       \tag{5}
\]
In fact VF §1 gives \(z_{2a}-z_H=D_0+C_a-C_{H-a}\), hence \(J_a\le z_{2a}+2C_{H-a}\). Since \(C_{H-a}\le a C_a/(H-a)\) by the decreasing differences and \(C_a\le J_a\), (5) follows. This uses the smaller period only for the initial bound. The observed value of \(J_{a_0}\) itself suffices in place of (5).

Use \(a_i=2^i a_0\) through the largest l with \(2a_l\le H\). Thus \(H/4<a_l\le H/2\), and all tests have \(a_i\le H/4\). There are \(l=\log_2(m/b)+O(1)\) tests. If \(\gamma_{a_i}\le q_*<1\) throughout, (1) gives
\[
       z_m\le 2 C_A N(\log\beta)b^{-3}\,q_*^l .
\]
For example \(\rho_{a_i}\le1-\delta_i\), \(0\le\delta_i\le1\), permits the factor \(\exp[-\sum_i\delta_i/2]\) in place of \(q_*^l\). Even a mean erased fraction of order \(\beta^{-1+\epsilon}\), \(0<\epsilon<1\), gives a stretched exponential density gain. All projections must use the conditional law at their own actual distance.

For an absolute test choose a constant \(0<q<1/8\). Let \(G_i\) upper bound
\[
     J_{a_i}(\gamma_{a_i}-q)-\mathcal R_{a_i}
                       -(2-q)\widetilde C_{H-a_i}.
\]
By (2)–(5),
\[
          z_m\le o(1)+\sum_{i<l}q^{l-1-i}G_i .                       \tag{6}
\]
The initial term is \(O_A((8q)^l\log\beta)=o(1)\). For instance \(G_i\le c_*(a_{l-1}/a_i)^3\) gives \(\limsup z_m\le c_* /(1-8q)\). With \(q=1/10\), \(c_*=.006\) suffices for \(\limsup K_m\le .060\) in the full sector since \(K_m=2z_m-z_{2m}\). Signed sums are permitted. A uniform upper limit \(1/8\) on the \(\gamma\)'s alone would still leave an \(O_A(\log\beta)\) starting allowance.

### 3. Exact continuum spectral calibration

Use the scalar stationary Ornstein–Uhlenbeck transfer of VF §7 at frequency \(\omega>0\), with normalized eigenvalues \(e^{-j\omega}\) in order \(j\ge0\). For arbitrary \(1\le j<H\) its conditional divergence on this single ring is
\[
       C_j=\tfrac12\log\frac{1-e^{-2H\omega}}{1-e^{-2j\omega}} .
\]
Indeed at forward distance \(H-j\), put \(u=e^{-(H-j)\omega}\) and \(v=e^{-H\omega}\). The variance on the ring relative to the unit stationary variance is \((1+v)/(1-v)\), the regression coefficient is \((u+v/u)/(1+v)\), and the ratio of the conditional variance to the stationary transition variance \(1-u^2\) is \((1-v^2/u^2)/(1-v^2)\). In the conditional KL the variance ratio minus one cancels the normalized squared mean difference.

Integrate with density \(\omega^2d\omega\) on the positive half-line. Write
\[
 F_j=\int_0^\infty -\omega^2\log(1-e^{-j\omega})d\omega=F_1 j^{-3}.
\]
The integral is finite at both ends. With bars denoting the integrated quantities, \(\bar C_j=(F_j-F_H)/16\). Independent scalar reveals in the mode basis have zero projection residual for all a just as at equal quarters. Indeed the posterior pair is Gaussian and exchangeable with equal conditional variances, and its joint regression is proportional to the sum of its two centered observations. Integrating the direct-sum weights, the aggregate spectral coefficient in (3) is
\[
 \gamma_a=\frac{\bar J_a-\bar R_a}{\bar J_a}
         =\frac{13 F_H+F_{2a}+2 F_{H-a}}
                {14 F_H+F_a+F_{H-a}} .                             \tag{7}
\]
For \(a=H/4\) this exceeds .3. But at smaller a the correction to \(1/8\) is positive and at most \(16(a/H)^3\) for \(a\le H/4\), by \(F_{H-a}/F_H\le64/27\). Along the doubling schedule the errors have a bounded sum independent of l. In particular \(\prod_{i<l}\gamma_{a_i}\le 8^{-l}\exp(128/56)\), since \(\sum_{i<l}(a_i/H)^3\le1/56\). The potential obeys \(\bar U_j=(15F_H+F_j)/16\). At \(q=1/8\) the signed cost in the first line of (2) is exactly \(105F_H/128\), independent of a. The model retains a positive contribution proportional to \(H^{-3}\) per unit spatial volume, of order one after multiplication by a volume proportional to \(H^3\). These are frequency integrals in a specified control, not a Wilson spectrum or a finite-volume continuum claim.


**Why the averaging matters.** The coefficient formed by substituting a single averaged correlation into \(2\rho/(1+\rho)\) loses the critical exponent even here. Rescale frequency by \(v=2a\omega\), let \(H/a\to\infty\), and put \(x=e^{-v}\). In the limiting scalar regression \(c^2=x,\ r=x\) in the correlation notation of VF §7. The conditional spectrum seen by the prediction and the one-sided weight have values
\[
 k_s=\frac{x}{1+(1-x)s},\qquad
 B_s=\frac{x}{(1+s)(1+(1-x)s)} .
\]
Direct integration gives
\[
 \int_0^\infty B_s\,ds=-\log(1-x),\qquad
 \int_0^\infty k_s B_s\,ds=-\log(1-x)-x.
\]
Indeed put \(y=1/(1+s)\). Then \(B_s\,|ds|=x\,dy/(1-x+xy)\) and \(k_s=xy/(1-x+xy)\). The limits commute with the two integrations. At fixed v the squared correlation of Z with Y is strictly below one and stays separated from one as \(H/a\to\infty\), giving an integrable \((1+s)^{-2}\) majorant with v-dependent constant. For \(H/a\ge4\), \(c=(e^{-v/2}+e^{-(H/a-1)v/2})/(1+e^{-Hv/(2a)})\) is largest at \(H/a=4\). Thus the already integrated weights are bounded by \(-\log(1-c_{4}^2)\), integrable against \(v^2dv\).

Integrating the nonnegative series in x gives
\[
               \lim\rho_a=1-\frac{1}{\sum_{n\ge1} n^{-4}}>\frac1{15}.
\]
The first three terms of the sum exceed \(15/14\). Hence the scalar substitution gives a coefficient strictly above \(1/8\) through all but a bounded number of the scales, losing a power along a long schedule. The finite resolvent polynomial of VF §3 with k terms gives an additive overestimate of at most \(2\cdot4^{-k}\) in \(\gamma_a\). Taking \(k=\lceil\log_4(2+\log m)\rceil\) keeps the additional cumulative multiplicative loss bounded on this calibration by (7) and \(\gamma_a\ge1/8\).

### 4. Polynomial signal budget on the single ring

For the actual Wilson conditional prediction let \(\widehat\gamma_a\) be the response from the direct sum restricted to \(s\in[0,S]\), bounded above using the same k-term trial. Thus it is the coefficient from completing the square with that trial, including its penalty. Cap it at one. This cap remains an upper bound on the restricted optimal coefficient. Use zero when the retained one-sided norm vanishes. All finite tests here are expectations in the specified original laws, possibly with conditional redraws.

In VF (10) take \(P=20\log m\), \(S=(1+\beta)^4(1+\log m)\) times a sufficiently large absolute constant. With \(\log m\asymp\beta\) this gives
\[
 B-B_S\le C J_a/\log m + O(m^{-12}).
\]
Thus for \(\delta=C'/\log m\), enlarging the constant,
\[
 \widetilde U_{2a}\le
  \min(1,\widehat\gamma_a+\delta)\,\widetilde U_a+ O(m^{-12}).
\]
Indeed \(J_a\gamma_a\le J_a(\widehat\gamma_a+\delta)+O(m^{-12})\) by splitting the direct sum. Use (2)–(3), and use \(q=1\) when the minimum is attained there.

In particular an absolute sufficient condition on this one terminal law is
\[
 \limsup J_{a_0}\prod_{i<l}
       \min(1,\widehat\gamma_{a_i}+\delta) \ \le\ .030               \tag{8}
\]
in the full sector. The sum of absolute errors is \(O(m^{-12}\log m)\). One may use the upper bound \(J_{a_0}\le2z_{2b}\) of (5). At the exponent of the Gaussian control the two approximation costs introduce only a bounded factor in the product. For example put \(r_i=\max(\widehat\gamma_{a_i},1/16)\). Then
\[
 z_m\le C_A'(\log\beta)\exp\left(\sum_{i<l}\log(8r_i)\right)+o(1)
\]
by \(1+x\le e^x,\ l=O(\log m)\), and (5). This last estimate explicitly displays the logarithmic starting loss. Neither the integral precision nor a bound on the order of the resolvent polynomial is a bound on the cost of generating the conditional laws.

### 5. An optional moving-period payment

When changing period as in VF §6, set \(w_H=z_H+(H-qh)g_H\), with \(g_H\) the g of that ring and h its immediate predecessor in the schedule. For this paragraph C and its tilde are at H. Collecting g in VF (2) gives
\[
 w_H=qz_h+(1-q)J_a-R_a-qD_0
                 -2(1-q)\widetilde C_{H-a}-\widetilde C_h .
\]
Replacing \(z_h\) by \(w_h\) costs exactly \(q(w_h-z_h)\), with no assumption on how g changes with the period. At the shortest length one may take \(w_h=z_h\). The single-ring comparison in (2) avoids this price and the changed-law divergence altogether.

**GAP.** The required integrated Wilson response bound on the one terminal ring is open. The pressure estimate at any fixed polynomial width only initializes the iteration. Neither the Gaussian calibration nor a static link variance bound supplies the needed signed sum at macroscopic separation. The comparison does not exchange the volume and cutoff returns or prove a continuum gap.
