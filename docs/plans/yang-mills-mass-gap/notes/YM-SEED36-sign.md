# YM-SEED36. A bounded posterior removes the full-score premise

## Result

Take the ordinary SU(2) Wilson law at \(\beta\ge1\), and the binary experiment G of SEED12. For a skin \(Y=(B_Y,U)\) with m late links put \(Y_\circ=(B_Y,J_l,C(Y))\), \(\alpha=\beta(4\cdot 2^{-l})^2\le1\), \(l\ge1\). For a reading T of the complementary links,
\[
 0\le G(T;Y)-G(T;Y_\circ)
    \le C_0\{\alpha\sqrt m+\alpha^{3/2}m+m e^{-c_0/\alpha}\}.        \tag{1}
\]
The same bound holds for \(G(Y;T)-G(Y_\circ;T)\). The constants are absolute. In particular \(\alpha=o(m^{-2/3})\) suffices as \(m\to\infty\). The retained binary test still needs a bound.

We use the posterior sign of the experiment itself. Both candidate lists are charged when coarsening the second argument. The integrated square of the derivative of this bounded prediction grows at most as the square root of the number of differentiated links. Applying this at partial histories as well gives a second way to estimate the large blocks in SEED35b.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED12, SEED34, SEED35 and SEED35b. The PI independently supplied the Laplacian identity for the sign. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED12-infrared SEED34-score \
         SEED35-square SEED35b-affinity
do
    git show 24bcceb4a:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The observation law

Use the two disjoint skins of SEED12 on the \(4s,8s,8s,8s\) torus, or any fixed link list Y and any reading T of its complement. Use the dyadic bins of SEED32 before imposing the physical label C. Draw two independent Wilson fields indexed by \(+,-\) and an independent fair sign J.

* For \(G(T;Y)\) first record the value \(T_J\) and the two early lists \(B_{Y,+},B_{Y,-}\). Use the variable list \(W=(U_+,U_-)\) of length \(n=2m\).
* For \(G(Y;T)\) first record \(T_+,T_-\) and the selected early list \(B_{Y,J}\). Use \(W=U_J\) of length \(n=m\).

Call the initial recording D. The sign stays hidden. The positions in W are fixed even in the second case where their underlying copy depends on J. At each fixed J, D reads only links outside W. The unobserved copy data retain their actual conditional law. Given the two candidates and J, the first argument has its original law conditional on the selected candidate. This realizes SEED12 (3).

Write \(b=E[J\mid D,W]\). The full G equals \(E b^2\). Use \(\mathscr H_0=(D,J_l(W))\) and \(\mathscr H_j=(\mathscr H_0,W_1,\ldots,W_j)\) in any fixed order of completion. Set \(b_j=E[J\mid\mathscr H_j]\), so \(b_n=b\). Then
\[
          v=E|b-b_0|^2=\sum_{j=1}^n E|b_j-b_{j-1}|^2.              \tag{2}
\]
The required G difference equals v for coarsening without C. Adding C at the end on the list or both lists can only decrease the residual. For \(m=0\) there is no cost.

### 2. Derivatives of the sign at partial histories

Let L be any k positions already read fully in \(\mathscr H_j\), and write \(x=W_L\). The bins on x are redundant. Integrate on whole spheres by keeping the remaining data of this history fixed and summing over the redundant bins. Given those remaining data, write \(w_\pm(x)\,dx\) for the joint probabilities of x and sign against product probability Haar. Then \(M=w_++w_-\) is the normalized density and \(Mb_j=w_+-w_-\). The conditional sign priors are included in the two weights. At each sign the raw weight is the product of the two Wilson weights, with x placed on its designated links. The other data restrict only the remaining variables. The derivatives below act on x.

With \(\Delta\) the sum of round Laplacians, integration by parts gives
\[
 \int M|\nabla b_j|^2
   =-\int b_j\Delta(Mb_j)+\tfrac12\int b_j^2\Delta M
   \le\tfrac32\sum_\pm\int|\Delta w_\pm| .                         \tag{3}
\]
Move the Laplacians to \(b_j,b_j^2\) and use the product rule. For each sign, \(\Delta w_\pm/w_\pm\) is the conditional expectation of \(\Delta W_{\rm raw}/W_{\rm raw}\) with \(W_{\rm raw}\) the two-copy weight. Its raw square expectation is bounded by \(2196 k\beta^2\) by SEED35 §2. There are still six faces per link, dimension \(3k\) and the same raw bounds (4) there on the product of tori. Conditional Jensen and Cauchy in the joint law give
\[
          E|\nabla_L b_j|^2\le C_1\beta\sqrt k,\qquad
                             C_1=\tfrac32\sqrt{2196}.              \tag{4}
\]
The same holds for b. This estimate includes averaging the target data and histories.

For the scaled raw score \(X_L=\nabla_L\log W_{\rm raw}/\sqrt\beta\),
\[
       E\|\operatorname{Cov}(X_L\mid\mathscr H_j)\|_{\rm HS}^2
                                         \le10^4 k^{3/2}.           \tag{5}
\]
Use SEED35 (3) with \(\psi=\log M\). The hidden integral includes the sign with its prior before observing x. Its Hessian thus includes the covariance across signs. The gradient takes the raw score of the copy assigned to each position. Averaging within-sign covariances alone would lose a term.

### 3. Completion inside the cells

Write \(g_j=E[X_j\mid D,W]\) for the projected score of the jth position. Differentiating the integral for \(b_j\) over the remaining links gives
\[
 \nabla_j b_j=E[\nabla_j b\mid\mathscr H_j]+\sqrt\beta\,N_j,\qquad
             N_j=\operatorname{Cov}(b,g_j\mid\mathscr H_j).        \tag{6}
\]
Indeed the score at this position of the density of W given D is \(\sqrt\beta\,g_j\).

Given the sign and the other raw links, the jth link has only its own cell constraint at \(\mathscr H_{j-1}\). The tilt on the cell is the six-staple weight in the assigned copy. The conditional density relative to restricted Haar is a mixture of normalized tilts with the actual hidden posterior. If R is the log oscillation of the tilt, the density lies between the reciprocal and the value of \(E[e^R\mid\mathscr H_{j-1}]\). By the proof of SEED34 (7) the probability that this mean exceeds two is at most \(C e^{-c/\alpha}\). The unconditioned moment of \(R^2/(288\alpha)\) used there applies because at each fixed sign each position has the original Wilson distribution after averaging all observations. A uniform assertion over prescribed target values would need a separate argument.

Use the variance comparison in SEED35b §2, with K from SEED34 (5), on the other histories. The conditional variance on exceptional histories is at most one. Summing (6) by Jensen and using (4) with \(j=k=n\) gives
\[
       v\le16K\alpha\{C_1\sqrt n+\mathcal N\}
             +C n e^{-c/\alpha},\qquad \mathcal N=\sum_j E|N_j|^2. \tag{7}
\]

### 4. Two estimates per block

Use the balanced binary partition and padding of SEED35b §3, padding signs constantly and dummy scores by zero. At a split A with left half L, midpoint h and end r, set
\[
 V_A=E[g_L\mid\mathscr H_r]-E[g_L\mid\mathscr H_h],\qquad
 Q_A=E[(b_r-b_h)V_A\mid\mathscr H_h].
\]
For \(j\in L\) the right siblings over such splits partition all the later positions. As in SEED35b, telescope \(g_j-E[g_j\mid\mathscr H_j]\), multiply by b and project. In each summand b can be replaced by \(b_r\) and \(b_h\) subtracted by centering. Consequently \(N_j=\sum_{A:j\in L} E[(Q_A)_j\mid\mathscr H_j]\).

At a level with padded left size k the number of blocks is at most \(n/k\). Put \(w_A=E[(b_r-b_h)^2\mid\mathscr H_h]\). Then \(w_A\le1\), and \(\sum_A E w_A\le v\) on this level by (2). The conditional covariance of \(V_A\) is bounded above by that of \(X_L\) at \(\mathscr H_h\) by the tower property. Cauchy for the component in the direction of \(Q_A\) gives the square bound by this latter operator norm times \(w_A\). By a second Cauchy and (5),
\[
                 \sum_A E|Q_A|^2\le100\sqrt{n v}\,k^{1/4}.          \tag{8}
\]
For a second estimate, differentiate \(b_h=E[b_r\mid\mathscr H_h]\) in the left links. The log derivative of the conditional right law is \(\sqrt\beta V_A\). Therefore
\[
 \sqrt\beta Q_A=\nabla_L b_h-E[\nabla_L b_r\mid\mathscr H_h],
 \qquad \sum_A E|Q_A|^2\le4 C_1 n/\sqrt k .                       \tag{9}
\]
The second inequality uses (4) twice on the same left positions. Dummy positions are omitted.

By conditional Jensen on the disjoint left halves and Minkowski across dyadic levels,
\[
  \sqrt{\mathcal N}\le C\sum_{k\text{ dyadic}}
        \min\{(n v)^{1/4} k^{1/8},\ n^{1/2}k^{-1/4}\}
        \le C n^{1/3}v^{1/6}.                                    \tag{10}
\]
For \(v>0\) split at \(k=(n/v)^{2/3}\) and sum the two geometric series, extending the range if necessary. At zero use (8). In (7) absorb \(C\alpha n^{2/3} v^{1/3}\) by \(v/2+C'\alpha^{3/2}n\). This proves (1).

### 5. The retained gate

For the physical skins take \(X_\circ=(B_X,J_{l_X}^X,A(X))\), \(Y_\circ=(B_Y,J_{l_Y}^Y,C(Y))\). Apply the bound to the first argument with target Y, then to the second with target \(X_\circ\). Write \(E(m,\alpha)\) for the right side of (1). By SEED4 (2)–(3) and SEED12 §1, a sufficient first-mask condition is
\[
 G(X_\circ;Y_\circ)+E(m_X,\alpha_X)+E(m_Y,\alpha_Y)
             \le 2\epsilon-\epsilon^2,\qquad\epsilon=1/150000.      \tag{11}
\]
The exact v of each experiment may be used for the corresponding error. For \(m_X,m_Y=O(s^3)\) one can take the first levels with \(\alpha_X,\alpha_Y\le s^{-2}/\log(2+s)\) to send both errors to zero. The retained data may still have order \(s^3\) link readings and an exponential number of cells. The estimate concerns the binary test, without an upper estimate for the relative entropy loss.

## Not done / not checked

**GAP:** The retained G in (11) is open on the running family for \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\). The cutoff comes first at fixed issued outer index, then the same outer returns. No claim on other masks, the remaining construction or the continuum mass gap.

## Resume here

Compare the experiment with one generated from the recorded cells by positive randomized reconstruction. Cancellation of first-order drift in the reverse kernel would permit a quadratic single-link Hellinger norm cost. Given all links outside a set sharing no plaquette, one can sum its squared costs before restoring the original Wilson marginal.
