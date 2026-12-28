# YM-SEED71qu. A signed estimate within groups of the residual list

## Result

Use the two physical regimes and lists of SEED71qt. We choose the private steps and lists more specifically, preserving the conclusions there up to a factor two in the last \(s^{-5}\) term. The actual observation is
\[
        G=(C_L,Z,Y),\qquad Y=g_q R .
\]
It keeps the original raw rails and the allowed first transcript. Write I for the withheld labeled list entry, including its parity. Partition the \(2K\) entries into deterministic groups and put J equal to the group containing I. With
\[
       m=\lfloor L/20\rfloor,\qquad
       A=\beta m M n/h^2
\]
there are absolute constants \(c,c'>0\) such that, for all sufficiently large s, every group has size between \(\exp(cA)\) and \(4\exp(cA)\), and
\[
 \boxed{\begin{split}
   \Pi(G,I)-\Pi(G,J)&\le 4\exp(-c'A),\\
   E m_f^2&\le MF_n+2e^{-2M}+2s^{-5}
           +E(E[S\mid G,J]-E[S\mid G])^2+4\exp(-c'A).
 \end{split}}                                                       \tag{1}
\]
Here \(m_f=E[S\mid B,D_{\rm shell}]\) and \(\Pi(X)=E[E(S\mid X)^2]\). The first line bounds an actual conditional signed gain. A decoder using only the raw visible variables in G and the group recovers the individual entry with very high probability. Giving that entry as additional information can then do little for the sign.

At \(L\asymp\beta\log s\) in the short regime, \(n\asymp\log s,\ m\asymp h,\ A\asymp s^2\). This pays the last fixed positive fraction of the log list size. At \(L=\lfloor s/2\rfloor\), \(n=16,\ A\asymp\beta s\) again of the same order as the log list size. In both statements \(\beta\) is asymptotic to a positive multiple of \(\log s\). A small absolute constant in the group exponent can depend on the fixed numerical choice of the multiplier in n, which we take to be \(C_0=4/(1-\sin(19\pi/40))\).

## Labels

**Conjectured** pending independent review. **Source-claims** for the shell geometry, the site heat calculation, simultaneous face softening and the original mask estimate. An author-side reader supplied the independent tail rotation and subset expansion below. Another checked witness availability and the average over a uniform entry. The PI independently checked the twisted kernel and integrated selection. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R330-straight-shift SEED41e-odds SEED60-rotation SEED71d-blanket SEED71qm-blind-windows SEED71qs-axial-ramps SEED71qt-short-list
do
    git show 866346855:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Electric sources in a common frame

Use j as time with period \(N=8s\) and the temporal frames \(Y_t^0\) of SEED60 §1, including the original closing transport. For a positive transverse edge e from i to l define
\[
        W_{te}=Y^0_{t+1,e}(Y^0_{t,e})^{-1}.
\]
This is the j,e face based at \((t,i)\), conjugated by the time transport from \((0,i)\). For deterministic imaginary quaternion vectors \(v_{te}\) on \(0\le t<m\le N\), let U be the set of their active **tail** sites i. On the original Wilson law,
\[
 E\exp\!\left(\sum_{t,e}v_{te}\cdot\operatorname{Im}W_{te}\right)
 \le H_\theta^{|U|(m-1)/N}
       \exp\!\left(\frac{e^{8\theta(m-1)/N}}{2\beta}
                         \sum_{t,e}|v_{te}|^2\right),              \tag{2}
\]
where \(H_\theta\) is the supremum of the site heat density with generator \(\Delta/2\).

Indeed the second derivative of \(\operatorname{Re}(e^{-tu}W)\) for u imaginary, W unit, has magnitude at most \(|u|^2\). Thus
\[
      v\cdot\operatorname{Im} W
       \le\beta[\operatorname{Re}(e^{-v/\beta} W)-\operatorname{Re} W]
                          +|v|^2/(2\beta).
\]
The changed transfer kernel replaces each electric difference \(X_e-Y_e\) by \(X_e-O_e Y_e\) with \(O_e\) left multiplication by \(e^{-v_e/\beta}\), leaving both magnetic half factors unchanged. For the direct sum O of these real orthogonal maps the kernel is \(F^*B_O F\) with F as in R330 §2 and \((B_O f)(p)=f(O^{\mathsf T}p)\) on its isotropic Gaussian space. Its Fourier phase is \(p\cdot(OY-X)\). The unitary middle factor gives the sandwich \(K^{1/2}C_v K^{1/2}\), \(\|C_v\|\le1\), with K here denoting the ordinary step. Conjugation by a site field rotates each source by the adjoint at the edge tail because \(Y_e X_e^{-1}\) transforms there by conjugation.

Take the independent site walk of SEED60 §§2–3 with heat increments at U of duration \(\theta/N\) and Haar elsewhere. At step t use the source
\(e^{4\theta t/N}\operatorname{Ad}_{g_{t,i}}v_{te}\)
where \(g_0=1\). Its mean is \(v_{te}\) by the degree-two heat multiplier and its norm is deterministic. Jensen at fixed field allows this replacement in the exponential on the left of (2). Apply the preceding Taylor bound, then average the rotated kernels. As in SEED60, the m rotated steps are now separated by \(m-1\) copies of the positive increment average B, followed by \(K^{N-m}P\) with P the closing site projection. The sandwiches leave m contractions alternating with \(m-1\) factors \(KB\) and \(K^{N-m+1}P\). These powers use the two end square roots cyclically and \([K,B]=[K,P]=0\). Schatten Hölder at exponents \(N,N/(N-m+1)\) for the two types of factors and infinity on the contractions bounds the normalized trace by
\[
 \left(\frac{\operatorname{Tr}(K^N B^N)}{\operatorname{Tr}(K^N P)}
 \right)^{(m-1)/N}\le H_\theta^{|U|(m-1)/N}.
\]
The last inequality uses the pointwise nonnegative closing kernel integral and the duration-\(\theta\) product heat density at U, with Haar elsewhere. This proves (2).

In fact the factor counting marked sites can be removed, at an absolute constant cost in the exponent. Put \(A_i=\sum_{t,e:\mathrm{tail}(e)=i}v_{te}\cdot\operatorname{Im}W_{te}\) and \(a_i=\sum_{t,e:\mathrm{tail}(e)=i}|v_{te}|^2/\beta\) for active i. Independently Haar rotate the sites of the common frame, including the closing transport by conjugation. This preserves the law by gauge invariance. It transforms each \(A_i\) into \(A_i^{g_i}\) depending on its own site rotation only, since all the W's with tail i transform by that conjugation. At fixed field its Haar mean vanishes. Write \(f_i(t)=E_{g_i}\exp(t A_i^{g_i})\).
For \(\lambda_i=\max(1,a_i^{-1/2})\) the inequalities \(e^x-1-x\le2(\cosh x-1)\) and \(\cosh x-1\le\lambda_i^{-2}(\cosh(\lambda_i x)-1)\) imply
\[
 0\le f_i(1)-1\le\lambda_i^{-2}
                      [f_i(\lambda_i)+f_i(-\lambda_i)] .
\]
Expand \(\prod_i[1+(f_i(1)-1)]\) by subsets and apply (2) at \(\theta=1/8\) just to the selected subset with its scaled and signed sources. The independent Haar rotations disappear from that joint expectation by the same invariance. Consequently
\[
 \begin{split}
 E e^{\sum_i A_i}=E\prod_i f_i(1)
 &\le\prod_i[1+2H_{1/8}\min(1,a_i)
                         \exp((e/2)\max(1,a_i))]\\
 &\le \exp\!\left(C\beta^{-1}\sum_{t,e}|v_{te}|^2\right).
 \end{split}                                                       \tag{3}
\]
In the first bound e in the exponent is Euler's number. Taking logarithms separately at \(a_i\le1\) and \(a_i>1\) gives the last bound. This argument is for deterministic sources under the original unpinned law.

### 2. Visible test for two entries

Set \(h=\lfloor L/3\rfloor\) and \(m=\lfloor L/20\rfloor\). In each of the six \(3s\) by \(3s\) transverse facets pair disjoint nearest neighbors along a fixed tangent axis, oriented positively. This gives \(M_0\ge M/3\) disjoint pairs of rails. In each pair call the first rail i and the second l. At each \(1\le t<m\) the two transverse rungs at levels t and \(t+1\) joining these rails belong to R by SEED71d §2.

Use Z empty or the first transcript of SEED71qs. The count there gives at least \((2/5-o(1))m\) private steps on i at \(1\le t<m\), since \(m/r\to\infty\) in both regimes. Here r is the radius parameter of that transcript. The same count applies with L in place of m on every rail. Choose \(k=\lfloor m/16\rfloor\) such steps \(T_i\) on i. Require them in \(J_i\) and prohibit them in \(J_l\). Fill the private sets on each line to h, possible because \(k\le L/320\). The sets and the initial axes \(n_{i,0}\) are deterministic. Any further Z requires the same private availability and SEED71qs invariance.

At a test position let \(V_t\) be the raw rung and put
\[
 P_{it}=U_{i,t}V_{t+1}U_{l,t}^{-1}V_t^{-1},\qquad
 T_{it}=\operatorname{Re} P_{it}+\mathrm i\,
                             n_{i,t}\cdot\operatorname{Im}P_{it}.
\]
Here \(U_{i,t}\) is the raw rail link and \(n_{i,t}\) its transported axis from SEED71qs (3). Thus \(\operatorname{Im}T_{it}=n_{i,0}\cdot\operatorname{Im}W_{te}\) for the corresponding transverse edge in §1.

For each candidate \(q'\) recover putative rungs from \(g_{-q'}Y\), keeping the original rail links. If q is true, the putative rungs are \(g_{q-q'}R\). For \(d=q-q'\), \(\alpha_i=\pi d_i/h\), the putative plaquette equals
\[
              e^{-n_{i,t}\alpha_i}\,g_{i,t}P_{it}g_{i,t}^{-1},
\]
where g denotes the ramp for d. Indeed including **both** rail changes would just conjugate the face. The second rail has no change at this step and the first change is left multiplication by \(e^{n_{i,t}\alpha_i}\). The conjugating g commutes with the axis. Thus the candidate complex number is \(e^{-\mathrm i\alpha_i}T_{it}\). All candidate evaluations use G alone.

Score a candidate by the sum of real parts of its evaluated faces over all these positions. Let \(w_i=1-\cos\alpha_i\) and \(D=k\sum_i w_i\), summing over first rails. If the competitor scores at least as well as the truth, then
\[
   D\le\sum_{i,t\in T_i} w_i(1-\operatorname{Re}P_{it})
                   +\sum_{i,t\in T_i}\sin\alpha_i\operatorname{Im}T_{it},
                                                                    \tag{4}
\]
where both sums run over i and the k positions on that rail. At fixed true entry the underlying field still has the ordinary Wilson law. By (3) and \(\sin^2\alpha_i\le2w_i\), the second sum exceeds or equals \(D/2\) with probability at most \(\exp(-c_1\beta D)\), by optimizing a positive exponential parameter. For the first sum use SEED41e (3). In general for deterministic weights \(0\le b_f\le2\) on distinct faces, with \(c_f=1-\operatorname{Re}U_f\),
\[
 E\exp\!\left(\frac{\beta}{4}\sum_f b_fc_f\right)
       \le\prod_f[1+(2^{3/2}-1)b_f/2]\le\exp(C\sum_f b_f).
\]
Select independent faces with probabilities \(b_f/2\), apply Jensen at fixed field and then simultaneous softening. The tested faces are distinct. Thus for large \(\beta\) the first sum costs at most \(\exp(-c_2\beta D)\) at the same threshold. Taking \(d_i\) in \([-h,h]\) yields the comparison
\[
 P(\text{competitor ties or beats truth}\mid I=\text{true label})
       \le 2\exp\!\left(-c_3\beta k h^{-2}\sum_i d_i^2\right).        \tag{5}
\]
This probability is integrated over the pin values. Neither the softening nor (3) was applied at a fixed raw history.

### 3. Groups and joint selection

Use the K draws for each parity in SEED71qt §3, independently with replacement. For a pair of distinct labels first ignore trimming. The corresponding integer lifts have independent coordinates given their prescribed parities. Conditioning a binomial \((n,1/2)\) on either parity leaves its moments of orders below n unchanged, by differentiating \((1-z)^n\) at 1. Here \(n\ge16,\ n\le h\) eventually. Thus each integer difference has
\[
 E d_i^2=n/2,\qquad E d_i^4=(3n^2-n)/4.
\]
There is no wrap in its magnitude. Cauchy applied above \(d_i^2=n/4\) gives \(P(d_i^2\ge n/4)\ge1/12\). Independently over first rails this gives
\[
       P\left(\sum_i d_i^2<M_0 n/96\right)\le e^{-c_4 M}.
\]
Indeed the count below \(M_0/24\) successes has this bound by the binomial lower-tail inequality. Trimming the two entries costs at most a multiplicative four by their separate acceptance probabilities in SEED71qt. Therefore for each distinct pair of labels the probability in (5), averaged also over the lists, is bounded by
\[
                   4 e^{-c_4 M}+2 e^{-c_5 A}.
\]

In either physical regime, \(A\to\infty,\ A\le C M\), and \(\log K\ge 48\pi^2 A\) since \(m\le h\). Before sampling the entries divide the \(2K\) labels into groups of size \(\lceil e^{cA}\rceil\), merging any remainder into the last full group. Choose \(c>0\) small enough that multiplication of the last probability bound by \(4e^{cA}\) leaves at most \(e^{-c_6 A}\) for some \(c_6>0\) at large s. In the given group maximize the score, using a deterministic tie rule, to get \(\widehat I(G,J)\). Union bound within the group of a fixed true label and then average over the uniform label. The expected error probability over lists is at most \(e^{-c_6 A}\). This argument permits rare bad groups and repeated labels' shift values.

By SEED71qt §3 the sum of the integrated TV approximation costs of the two empirical parity laws to their trimmed means has expectation at most \(s^{-5}\). Add this sum divided by \(s^{-5}\) to the decoding error divided by \(e^{-c_6 A}\) and choose deterministic lists with the result at most 2. These lists give \(\Pi(G)\le MF_n+2e^{-2M}+2s^{-5}\), with the same expression bounding the mean absolute bias, and decoding error at most \(\exp(-c'A)\) after decreasing the constant.

### 4. The actual signed posterior

For clarity, at fixed \(H_0=(C_L,Z)\) write \(\rho\) for the true conditional law of R and \(f(r)=E[S\mid H_0,R=r]\). The candidate maps \(\gamma_i r=g_{q_i}r\) are fixed by the raw rail axes. Conditional on \(G=(H_0,Y)\) the weights and signed predictions are
\[
   p_i(Y)=\frac{d(\gamma_{i\#}\rho)}
                   {d\big(\sum_l\gamma_{l\#}\rho\big)}(Y),
     \qquad f_i(Y)=f(\gamma_i^{-1}Y).
\]
These formulas use the uniform prior on labeled entries. They allow singular conditional laws, and defaults can be taken in \([-1,1]\) on null components. For each group j let \(p_j^*=\sum_{i\in j}p_i\) and \(F_j=\sum_{i\in j}p_i f_i/p_j^*\) on positive mass. The group posterior \(F_J\) minimizes mean squared prediction error for \(f_I\) at \(G,J\). Thus
\[
    \Pi(G,I)-\Pi(G,J)=E(f_I-F_J)^2
          \le E(f_I-f_{\widehat I})^2\le4P(I\ne\widehat I).
\]
This gives (1) by SEED71qt (5). The unpriced part of that residual is exactly
\[
       \tfrac12 E\sum_{j,l} p_j^*p_l^*(F_j-F_l)^2 .              \tag{6}
\]
No off-rail hidden field is supplied for this estimate.

## Not done / not checked

**GAP:** Even though the within-group cost is exponentially small, the gain (6) from disclosing the group at G can still be of order one. No distribution of group predictions at fixed raw pins has been estimated here. There is no full-sign, mass-gap or numerical claim.

## Resume here

Compare the signed group predictions in (6). The relevant law is the common visible marginal with the displayed posterior weights. Even if many individual transformations are distinguishable, their mixtures at this larger size need not be.
