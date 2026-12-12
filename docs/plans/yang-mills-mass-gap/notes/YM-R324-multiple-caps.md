# YM-R324 | Several observations and conditional slab costs on one ring

## Result

Use the ordinary fundamental \(SU(2)\) Wilson probability \(\mu\) on an even time period \(m\), spatial periods \(2m\), spatial site count \(V=(2m)^3\), and coupling \(t\). Let \(X_j\) be the full spatial field at time \(j\). For \(S\subset\mathbb Z/m\mathbb Z\), let \(U_S\) contain **all** spatial links and outgoing time links based at times in \(S\). The whole field is \(U\). Use finite labels \(A\) with positive priors \(\pi_a\) and smooth positive site-gauge-invariant conditional likelihoods \(f_a\) relative to \(\mu\) as in YM-R300. Require both \(\int f_a\,d\mu=1\) and \(\sum_a\pi_a f_a=1\) pointwise. For a link list \(B\) write
\[
   E_B=\sum_a\pi_a\int |d_B\sqrt{f_a}|^2d\mu,\qquad
   \bar E=E_U,\qquad
   \Gamma_Y(\theta)=\sup_A\{I(A:Y)-\theta\bar E\}.
\]
The metric is unit round on every original link. Information is in nats.

Take an integer \(b\ge6\), \(m\ge4b\), and put \(d=\lfloor b/2\rfloor\). Let \(n_b(S)\) be the smallest number of cyclic intervals of \(b\) consecutive times covering a deterministic \(S\). Write \(S^+\) for the times within circular distance \(3b\) of \(S\). Under the two finite inputs of Section 1 we obtain
\[
 \boxed{\quad
   I(A:U_S)\le C n_b(S)\frac{V\log t}{b^3}
                       +C\frac{b^2}{t}E_{U_{S^+}} .
 \quad}                                                          \tag{1}
\]
The same bound applies to any further observation generated from \(U_S\) with fresh independent noise. In particular
\[
       \Gamma_U(\theta)\le C\,m V\log t/b^4,\qquad
                                    \theta\ge C_0 b^2/t.          \tag{2}
\]
We treat joint information, including labels informative only when several slices are read together. The proof pays the energy once for disjoint open slabs and once more on a shifted family. It requires a **localized conditional** input. A scalar bound on \(\Gamma_{X_0}\) alone would allow dependence of a label on several individually uninformative variables.

For the range of YM-R318 and YM-R314 with YM-R165, one may take \(b=\lfloor c(t/\log t)^{1/4}\rfloor\) for small fixed \(c>0\) at large \(t\). If the stronger local and pressure inputs under consideration in YM-R322 and YM-R320 hold, one may instead take \(b=\lfloor c t^{1/4}\rfloor\). The corresponding orders are
\[
\begin{array}{c|c|c|c}
 b & \text{lower threshold on }\theta
 &\Gamma_{U_S}(\theta)/(n_b(S)V)
 &\Gamma_U(\theta)/(mV)\\ \hline
 c(t/\log t)^{1/4}& C(t\log t)^{-1/2}
       & O(t^{-3/4}(\log t)^{7/4}) & O(t^{-1}(\log t)^2)\\
 c t^{1/4}& C t^{-1/2}
       & O(t^{-3/4}\log t)&O(t^{-1}\log t).
\end{array}                                                     \tag{3}
\]
The table assumes \(S\ne\varnothing\) and \(m\ge4b\). These are bounds per unit of the displayed normalizations.

There is a separate absolute test using only transfer identities. For \(k\ge2\) spatial observations \(Y_i=X_{s_i}\) around the ring let
\[
   \mathscr D(Y)=\sum_{i=1}^k I(Y_i:Y_{i+1})-{\rm TC}(Y),
   \qquad {\rm TC}(Y)=D(P_Y\Vert\textstyle\bigotimes_i P_{Y_i}).
\]
Indices are cyclic, so the pair term for \(k=2\) counts both directions. At fixed spatial geometry and coupling write
\[
      Z_j={\rm Tr}\,T^j,\quad z_j=\log(Z_j/\|T\|^j),\qquad
      K_j=2z_j-z_{2j}
\]
for the ordinary positive projected transfer. If no gap between successive observations exceeds \(m/2\), then
\[
                \boxed{\quad K_m/2\le z_m\le\mathscr D(Y)
                       \le I(X_0:X_{m/2})\le K_{m/2} .\quad}        \tag{4}
\]
A value below \(1/40\) suffices for \(K_m<1/20\). Conversely, if the vacuum already dominates over the window from \(m/2\) through \(m\) in the sense \(K_{m/2}\to0\), every such test vanishes. Section 5 reduces a sufficient upper test to finite tags, one-step conditional information with a neighboring tag, and just **one** joint residual between two raw slices. Section 6 exhibits a positive sector in which that last residual is essential. None of (4)–(12) below requires a dynamical identification of the unpinned heat with the transfer.

## Labels

**conjectured**. Paper synthesis. Equations (1)–(3) use the unreviewed inputs specified below, including the local arguments in YM-R309 and YM-R318. The stronger scale is conditional separately. The transfer identities, tag bookkeeping and finite examples are paper claims for independent review. No measurement or formal replay.

## Evidence

### 1. Precisely which inputs are local

For an integer \(d\le h\le b\) let \(B\) be an open slab between spatial caps of time separation \(2h\). It contains the \(2h-1\) interior spatial fields and all \(2h\) crossing layers of time links. Both spatial caps are in the complement \(U_{\ne B}\). The two inputs are
\[
 \begin{aligned}
  I(A:B\mid U_{\ne B})
       &\le C V\log t/h^3+C(h^2/t)E_B,                            &&\text{(L)}\\
             z_d &\le C V\log t/d^3 .                            &&\text{(P)}
 \end{aligned}                                                   \tag{5}
\]
For the separate sparse-slice formula in Section 2 one can leave the actual cap information unevaluated and omit (P).

Here is the localization from the paper argument of YM-R318 at \(t\ge A_0 b^4\log(2b)\). Use its conditional proof before the cost of the caps. The final capacity inequality alone does not permit conditioning on new data. With \(h\) in place of \(b\), all the following costs are averaged under the original equilibrium law.

* Hold the entire exterior fixed. In the reference Wilson probability the open slab then has exactly its conditional law given the two raw spatial caps. Every face is supported on one time layer or on two neighbors and their crossing, so there is no additional interaction across those caps. A label likelihood restricted to this fiber stays invariant under interior gauges equal to identity at the caps. No invariance under a transformation of the fixed exterior is needed.
* Reveal the exact temporal products at the spatial anchors of YM-R318 Section 1. At each step the conditioning variables other than the label are functions of the complement of the last time link \(e\) on the corresponding path. The cost is at most \(I(g_p:U_{\ne e})+I(g_p:A\mid U_{\ne e})\). Indeed enlarge the other argument of the information by the complement. The first term costs \(O(\log t)\) by the one-link conditional density comparison to Haar. In the second, given that complement the product is a translate of \(U_e\). The small-rectangle argument of YM-R309 (5) and YM-R318 (4) pays \(C\log t+Ct^{-4}E_e\) after integration. The chosen last links are distinct and all in \(B\). This costs at most \(C V h^{-3}\log t+Ct^{-4} E_B\).
* Use the finite record of YM-R318 Sections 4–6 on the remaining variables, with the same caps and reported products. The record depends on nothing else outside. Its mean conditional entropy cannot be increased by also revealing the exterior. Thus its cost remains \(C V h^{-3}\log t\) under the record estimate there. The cell law, convex reference and penalty estimates are unchanged. The extra exterior data are held fixed throughout each cell.
* The derivative comparison of YM-R318 (11) now uses \(f_a\) at the actual fixed exterior. Its representative changes only interior spatial links and time links of \(B\). The variable distributed over a temporal stack changes \(2h\) such links at derivative norm at most \(C/\sqrt{2h}\) apiece. Other variable sites or spatial links have disjoint supports as in that comparison. The derivative norm is gauge-invariant under the interior frame change. The right side of (11) is therefore \(C E_B\). In particular there is no derivative of a constant or a bin computed from the exterior.
* Within each cell the conditional label probabilities multiply the priors by the cell means of the respective likelihoods. The likelihood in that cell is divided by the same mean. They cancel on averaging, precisely as in the conditional entropy identity YM-R309 (3). The unused frames have no label dependence. The relative Fisher estimate of YM-R318 (19)–(21) then gives \(C(h^2/t)E_B+C V h^3 t^{-7}\) on the remaining information. The additive term is absorbed in (L).

This argument does not assume a uniform probability of a regular cell for each boundary or each posterior label. For the range \(t\ge A_0 b^4\), the use of YM-R322 here means specifically an argument furnishing (L) under the same exterior convention. An unconditioned single-slice estimate at that range would not alone furnish (L).

For (P), \(0\le z_d\le K_d\) follows from the nonnegative normalized transfer eigenvalues in \([0,1]\). The spatial comparison of YM-R165 at this same coupling gives \(K_d\le (2m/d-1)^3 K_d^{\rm small}\), where the small comparison uses spatial sides \(2d\). Thus \(K_d^{\rm small}\le C\log t\) suffices. The shift and the power of the one-link normalizer in YM-R314 cancel in this ratio. This gives the first range conditional on those papers. In the second range the pressure input required from YM-R320 is just the same upper bound at \(t\ge A_1 d^4\).

### 2. Sparse slices and the exact price of their caps

Use cyclically ordered centers \(s_1,\ldots,s_k\) with gaps \(g_i=s_{i+1}-s_i\) in the forward direction summing to \(m\), allowing \(k=1\) with \(g_1=m\). For now assume every \(g_i\ge2h\). Set \(Y_i=X_{s_i}\), \(D_i=(X_{s_i-h},X_{s_i+h})\), and let \(D\) list all distinct caps. Neighboring slabs \(B_i\) can share the same cap. Their open interiors and crossing layers are disjoint.

Conditional on \(D\), the \(B_i\) and the remaining exterior are independent in the field marginal by factorization of the face density. This assertion imposes no conditional independence given \(A\). Consequently
\[
 \begin{aligned}
   I(A:Y)&\le I(Y:D)+I(A:Y\mid D)\\
          &\le I(Y:D)+\sum_i I(A:B_i\mid U_{\ne B_i})\\
          &\le I(Y:D)+ C k V\log t/h^3
                       +C(h^2/t)E_{\cup_i B_i}.                  \tag{6}
 \end{aligned}
\]
Indeed enlarge \(Y\) inside the conditional term to the joint interiors. Reveal one interior at a time. Given \(D\), adding the others and the exterior to the conditioning can only increase each label information here. The identity for this step is
\[
 I(A:B_i\mid Z,F)-I(A:B_i\mid Z)
              = I(B_i:F\mid A,Z)-I(B_i:F\mid Z)\ge0
\]
where \(Z\) contains \(D\) and already revealed interiors, and \(F\) is the remaining exterior and unrevealed other interiors. The last subtracted term vanishes in the original field marginal. This also proves the same conditional estimate for a collection of slabs of different lengths satisfying (5), with the separate costs summed.

For the cap term put \(\lambda=\|T\|\) and
\[
 L_j=\mathbb E_\mu\log T^j(X_0,X_j),\qquad
 C_j=L_j-L_m+(m-j)\log\lambda,\qquad C_m=0 .
\]
Use symmetric transfer kernels relative to the spatial Haar probability. At \(j=m\) the arguments coincide. Finite cyclic densities are products of the appropriate transfer powers divided by \(Z_m\). This follows by integrating the crossing links and assigning half of each spatial weight to either incident step. At each fixed positive \(t\) and finite lattice the kernels are continuous and strictly positive.

First, for \(1\le j\le m\),
\[
             0\le C_j\le z_j-z_m.
\]
For the lower bound at \(j<m\) compare the true \(m-j\) step conditional density
\(T^{m-j}(x,y)T^j(y,x)/T^m(x,x)\)
to \(T^{m-j}(x,y)\phi(y)/(\lambda^{m-j}\phi(x))\) for a positive top eigenfunction \(\phi\). The two means of \(\log\phi\) cancel by stationarity, yielding \(C_j\) as the mean divergence. Positivity of \(\phi\) follows by taking the absolute value in the top Rayleigh problem and using strict positivity of the compact kernel. For the upper bound use
\(T^j(x,y)\le\sqrt{T^j(x,x)T^j(y,y)}\)
from positive semidefiniteness. This bounds \(C_j\) by \(z_j-z_m-D(\rho_m\Vert\rho_j)\), where \(\rho_j(dx)=T^j(x,x)dx/Z_j\).

Directly averaging the log ratio of the cyclic law to the product of the one-time marginals gives
\[
              {\rm TC}(Y)=(k-1)z_m+\sum_i C_{g_i}.                 \tag{7}
\]
Indeed it gives \(\sum_i L_{g_i}-kL_m+(k-1)\log Z_m\), which is (7) since the gaps sum to \(m\). For \(k=1\) this means zero. Given its caps, the density of \(Y_i\) is the bridge
\(T^h(x_-,y)T^h(y,x_+)/T^{2h}(x_-,x_+)\).
Thus \(I(Y_i:D_i)=z_m+2C_h-C_{2h}\). Conditional independence of the centers given \(D\), with each conditional law depending only on \(D_i\), yields
\[
 \boxed{\quad
 I(Y:D)=\sum_i I(Y_i:D_i)-{\rm TC}(Y)
      =z_m+\sum_i(2C_h-C_{2h}-C_{g_i}) .
 \quad}                                                         \tag{8}
\]
This follows by writing the density of \(Y\) given \(D\) as a product and subtracting the log density of \(Y\). In particular \(I(Y:D)\le 2k z_h\) by \(C_h\le z_h-z_m\). At common gap \(2h\) the exact price is \(z_m+2k(C_h-C_{2h})\). The \(z_m\) term is paid just once even when there are many observations.

### 3. Densely observed intervals and the whole field

Write \(k=\lceil m/(2b)\rceil\). Partition the time circle into \(k\) slabs of even lengths \(2h_j\) by distributing \(m/2\) among \(k\) integers as equally as possible. Since \(m\ge4b\),
\[
            2b/3\le m/(2k)\le b,\qquad d\le h_j\le b.
\]
The half-open intervals of starting times include the left boundary and exclude the right one. In particular the last crossing into the right boundary belongs to the open slab. Call a slab active when its half-open interval meets \(S\), and let \(l\) be the number of active slabs. If \(S\) is empty the result is immediate. Otherwise \(l\le3 n_b(S)\) because any \(b\) consecutive starting times meet at most three such intervals of lengths at least \(2d\).

Let \(D'\) list the distinct boundary spatial slices of active slabs. Their number is at most \(2l\) and their successive gaps are at least \(2d\). Denote the active open interiors including crossing layers by \(B'_j\). These interiors together with \(D'\) contain \(U_S\), so
\[
 \begin{aligned}
    I(A:U_S)
      &\le I(A:D')+I(A:\textstyle\bigcup_j B'_j\mid D')\\
      &\le I(A:D') + C l V\log t/b^3
                             + C(b^2/t) E_{\cup_j B'_j}.           \tag{9}
 \end{aligned}
\]
The second term uses the argument of (6) at the actual \(h_j\). Now apply (6) to the **boundary observations** \(D'\) themselves, centering slabs of radius \(d\) on those times. Their price (8) is at most \(4l z_d\), covered by (P). The newly charged interiors are pairwise disjoint. An original link is charged by at most one slab at each of the two stages. Every charged link has starting time at distance at most \(2b+d\) from \(S\). This proves (1) since \(d\ge b/3\). For \(S\) the entire circle, \(n_b(S)=\lceil m/b\rceil\), giving (2). The orders in (3) follow by substitution.

This proof handles a final short gap without extending the Euclidean ring or changing \(t\). It also handles two active slabs covering the entire circle. In that case the two boundaries are shared, the two open interiors are disjoint and both conditional laws are bridges given the same pair of caps. Simply summing unconditional slice information could miss a label such as the parity of two independent fair bits, which each bit alone fails to predict.

### 4. A signed subtraction and a vacuum test

Return to \(k\ge2\) distinct spatial slices in cyclic order. There is no lower bound on the positive gaps in this section. By the two-slice formula \(I(X_0:X_j)=z_m+C_j+C_{m-j}\), which also follows from (7) at \(k=2\),
\[
               \boxed{\quad \mathscr D(Y)=z_m+\sum_i C_{m-g_i} .\quad}
                                                               \tag{10}
\]
All short-gap terms \(C_{g_i}\) have canceled. When the separated slabs of Section 2 are available, there is an exact alternative to (8),
\[
             I(Y:D)=\mathscr D(Y)+
                       \sum_i I(Y_i:D_i\mid Y_{i+1}) .
\]
Indeed the two caps separate the center from the next center, which is outside its open slab. Subtract each pair information from the corresponding one-center cap information. The extra terms need not be small.

For the refinement and upper bounds put \(g'_j=C_j-C_{j+1}\) for \(1\le j<m\). These numbers are nonnegative and nonincreasing. To see this, \(g'_{m-1}=C_{m-1}\ge0\). For \(j<m-1\), computing the two bridge densities of \(X_1\) with and without \(X_{j+1}\) given \(X_0\) gives
\[
 I(X_1:X_{j+1}\mid X_0)
      = L_j-L_{j+1}-L_{m-1}+L_m
      = g'_j-g'_{m-1}.
\]
The conditional chain with \(X_0\) fixed is a Markov bridge. Conditional data processing gives monotonicity. Thus \(F(l)=C_{m-l}\), \(0\le l<m\), has nonnegative nondecreasing increments and \(F(0)=0\). Splitting any gap \(l=l_1+l_2\) gives \(F(l_1)+F(l_2)\le F(l)\), proving that inserting a new slice cannot increase (10). If \(l\le r=m/2\), \(F(l)\le l F(r)/r\). Summing over gaps at most \(r\) gives \(\mathscr D(Y)\le z_m+2 C_r=I(X_0:X_r)\le 2z_r-z_m=K_r\). The lower bounds in (4) use \(C_j\ge0\) and \(z_{2m}\ge0\).

The upper endpoint concerns a possibly stronger property than the target at \(m\). For example, take an integer \(m\) even and a uniform finite space of size \(n=\lceil e^{m^2}\rceil\). Let \(T=\Pi+\alpha(I-\Pi)\) be the transition operator, with \(\Pi\) the uniform averaging projection and \(\alpha=(1/(m n))^{1/m}\). This kernel is symmetric, strictly positive and positive definite. Then \(z_m=\log(1+(n-1)/(mn))\to0\), hence \(K_m\to0\). But on a half period the conditional probability \(p\) that the opposite state equals the starting state is
\[
              p=\frac{(1+(n-1)\alpha^{m/2})^2}
                         {n(1+(n-1)\alpha^m)}\asymp1/m.
\]
This follows from squaring the half-period kernel and dividing by the common diagonal at time \(m\). Independent uniform draws coincide with probability \(1/n\). The opposite information is at least \(p\log n-\log2\) by projecting to coincidence and using the binary entropy bound. Thus for two opposite readings the test in (4) can diverge even with a vanishing target. This example has a rapidly growing finite alphabet.

### 5. Local residuals for finite tags

Independently at each chosen slice, draw a finite tag \(S_i\) from a prescribed channel given \(Y_i\). Channels may differ, and all their additional randomness is independent given \(Y\). In this section \(S_i\) denotes a tag, unrelated to the time set in (1). Use the same definition of \(\mathscr D\) on the tags. Then
\[
 \boxed{\quad
  \mathscr D(Y)\le \mathscr D(S)+
      \sum_i I(Y_i:S_{i-1}\mid S_i)
       +\min_j I(Y_j:Y_{j-1}\mid S_j,S_{j-1}) .
 \quad}                                                         \tag{11}
\]
The reverse orientation also works. The two first terms on the right combine to
\(\sum_i I(Y_i:S_{i-1})-{\rm TC}(S)\). No joint information of three or more **raw** slices appears on the right.

To prove (11), replace coordinates one at a time. Write \(Z_{-i}\) for the current other coordinates, some raw and some already replaced. The decrease in total correlation in this step is \(I(Y_i:Z_{-i}\mid S_i)\) by the chain rule and the local channel property. Each incident pair loses \(I(Y_i:Z_{i\pm1}\mid S_i)\). Both of these losses are at most the total-correlation decrease. Thus the decrease in \(\mathscr D\) is bounded above by the predecessor loss alone. This remains true when \(k=2\), since the single neighboring coordinate occurs in two directed pairs. Start the replacement at \(j\) and continue forward cyclically. All subsequent predecessor losses use an already replaced predecessor. The first is
\[
 I(Y_j:Y_{j-1}\mid S_j)=I(Y_j:S_{j-1}\mid S_j)
                         +I(Y_j:Y_{j-1}\mid S_j,S_{j-1}),
\]
again by the local channel property. Minimize over \(j\).

For completeness a lower comparison is
\[
     \mathscr D(Y)\ge \mathscr D(S)-
              \sum_i I(Y_i:Y_{i-1},Y_{i+1}\mid S_i) .              \tag{12}
\]
The decrease at each step is at least minus the total-correlation decrease. The latter is bounded above using the original neighboring pair since the cyclic density factors into consecutive transfers and \(S_i\) is local. In fact the other raw observations are independent of \(Y_i,S_i\) given the two neighbors. Project them through the other channels and apply conditional data processing. Repeated neighbors at \(k=2\) count as a single conditioning variable in this argument.

In particular a right side below \(1/40\) in (11) certifies \(K_m<1/20\). For a translation-invariant test with equal gaps and identical channels, the sum in (11) is \(k\) times a single conditional information under the ordinary neighboring pair law. If \(k\) is comparable to \(m/b\), one sufficient asymptotic allocation is \(\mathscr D(S)=o(1)\), \(I(Y_i:S_{i-1}\mid S_i)=o(b/m)\) and the joint residual \(o(1)\). This is an absolute budget. A vanishing cost per spatial site would not by itself achieve it.

### 6. Translation and sector checks

A common Euclidean time shift translates all the slabs and labels in (1)–(3). Under the stationary law the same bound holds with the shifted energy support, or a shifted joint law of the label and the field. No single likelihood has been assumed translation invariant. Equations (7) and (10) retain only the successive gaps. Averaging a label law over all translations can reduce its information with a specified observation, so such an averaging is not a justification for (1).

To test the last term of (11), use the translation-invariant two-state transfer on a uniform bit, with staying probability \(1-p\), flipping probability \(p=1/(2m^2)\) and eigenvalues \(1,1-2p\). It is strictly positive and positive definite. Uniformly over any lists of \(2\le k\le m\) distinct slices,
\[
                      z_m,\ K_m,\ \mathscr D(Y)\longrightarrow\log2 .
\]
For \(z_m,K_m\) take the two eigenvalue powers. For \(\mathscr D\), the increments are independent flips conditioned to have even sum. The probability of any flip under this conditioning is at most \(2\binom m2 p^2=O(m^{-2})\) since the even event has probability at least \(1/2\). Each pair information is therefore \(\log2-O(m^{-2}\log m)\) by uniformity and bit-flip symmetry. The joint entropy is between \(\log2\) and \(\log2+O(m^{-2}\log m)+O(k/m^2)\) by first revealing whether any flip occurs. This gives the claim even after adding the \(k\) pair errors.

If every tag is constant, \(\mathscr D(S)=0\) and every term with the preceding tag is zero. The final raw residual tends to \(\log2\). If the tags reveal the bits, all residuals vanish but the tag term persists. Taking a common time shift has no effect. This tests the transfer and coarse information formulas only. The finite-state chain supplies no estimate for the Wilson energy in (1).

## Not done / not checked

GAP: The local and pressure inputs in (5) are conditional on the corresponding paper arguments. The strengthened range requires both. Even at \(t\asymp\log M,\ m=LM\) the total bounds in (3) grow with the volume. There is no estimate here proving the absolute test (11) small for Wilson rings. No continuum construction, uniqueness, or physical mass gap follows.

## Resume here

For the compression check every derivative in (5) against the open slab, and count the boundary and interior families separately in (9). For a vacuum test, seek local channels whose raw residual on one neighboring pair and total tag-conditioned prediction error satisfy (11), retaining the signed tag term. In particular a channel erasing a common sector can pass every preceding-tag test and still miss the target.
