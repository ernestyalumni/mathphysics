# YM-N41Q — one-corner rotational covariance criterion for the full connected row

## Result and status

The separated two-corner bound N41 (16) can be strengthened by an exact one-corner fourth-moment test. It captures the spread of the centered conditional response across conjugation multiplicity channels while retaining the physical common relative rotation. It needs one additional fourth-moment scalar and its invariant-color component for each corner, rather than a six-input joint optimization. In symmetric uniform bounds it is at least as sharp as the previous trace-based mixed estimate whenever the same color-resolved second-moment information is available. The strict physical uniform inequality is open. This is a paper derivation from N41 (6c), the stronger row diameter lemma N38k, and the E2c-color-stream exact color identities. No new numerical run or claim.

## 1. Exact ANOVA with centered conditional response

Use the fixed ordinary isotropic-coupling two-corner geometry, with true shared-frame law \(\nu(dg)\), product magnetic laws \(\lambda_A,\lambda_B\) on each corner's three chords, and common Haar conjugation of the two outputs. Both corners may have arbitrary fixed ancestor chords. Retain the H kernels of N41, their full ordinary means \(M_C=\mathbb E_{g,Y}H_C>0\), and normalized functions \(F_C=H_C/M_C\), \(C=A,B\).

Let the real Hilbert space \(\mathcal H_C=L^2_0(\lambda_C)\) consist of centered output functions. Define
\[
 \eta_C(g)=\mathbb E_Y F_C(g,Y)-1,\quad
 b_C(g)=F_C(g,\cdot)-\mathbb E_Y F_C(g,Y),\quad
 a_C=\mathbb E_g b_C(g),\quad \zeta_C(g)=b_C(g)-a_C.
\]
This is exactly N41's ANOVA decomposition \(F_C=1+\eta_C+a_C+\zeta_C\). The shared law is the same for A and B. Write \(u_C=\mathbb E_g \eta_C^2\), and let \(P_C\) be the Haar projection to the conjugation-invariant functions of corner C. As before \(e_C^0=\|P_C a_C\|^2\), \(w_C^0=\mathbb E_g\|P_C\zeta_C(g)\|^2\).

For each r in SU(2), let \(U^C_r\) be the unitary common conjugation operator on the three output chords of C. It is unitary because \(\lambda_C\) is central on each chord. The true physical projection on both corners is
\[
 \Pi_{AB}=\int U_r^A\otimes U_r^B\,dr .
\]
It acts on \(\mathcal H_A\otimes\mathcal H_B\) and is an orthogonal projection. It does not change an output constant. The four parts of the physical normalized two-corner kernel are the constant
\[
 \mu_{AB}=1+\mathbb E_g\eta_A(g)\eta_B(g),
\]
two centered single-corner parts
\[
 A_A=P_Aa_A+P_A\mathbb E_g[\eta_B(g)\zeta_A(g)],\qquad
 A_B=P_Ba_B+P_B\mathbb E_g[\eta_A(g)\zeta_B(g)],
\]
and the centered mixed part
\[
 C_{AB}=\Pi_{AB}\mathbb E_g[b_A(g)\otimes b_B(g)].                 \tag{1}
\]
The last three are orthogonal in the product magnetic law. In particular the physical row's relative variance is exactly \((\|A_A\|^2+\|A_B\|^2+\|C_{AB}\|^2)/\mu_{AB}^2\). When \(\sqrt{u_Au_B}<1\), \(\mu_{AB}\ge1-\sqrt{u_Au_B}>0\). These statements follow by expanding \(F_A F_B\) and using the separate mean-zero identities. The ordinary true-return and two-direction conditional criterion of N41 remains unchanged.

## 2. Rotational covariance and a sharp Cauchy reduction

Define the positive trace-class covariance on \(\mathcal H_C\)
\[
 Q_C=\mathbb E_g |b_C(g)\rangle\langle b_C(g)|,\qquad
 \overline Q_C=\int U_r^C Q_C (U_r^C)^*\,dr .
\]
The actual full-spin Wilson functions are bounded at fixed coupling and finite geometry, so these operator integrals exist, and their traces are \(\mathbb E_g\|b_C(g)\|^2=e_C+w_C\). All ensuing products are Hilbert–Schmidt or trace-class. Let
\[
 T_C=\|\overline Q_C\|_{\rm HS}^2,\qquad
 T_{C,0}=\|P_C Q_C P_C\|_{\rm HS}^2 .
\]
With \(g,g'\) independent from the actual shared law and r Haar, there is an exact identity
\[
 T_C=\mathbb E_{g,g',r}\,
             \langle b_C(g),U_r^C b_C(g')\rangle^2.             \tag{2}
\]
Indeed the right side is \(\int \operatorname{Tr}(Q_C U_r^C Q_C(U_r^C)^*)\,dr=\langle Q_C,\overline Q_C\rangle_{\rm HS}\), and Haar averaging on Hilbert–Schmidt operators is an orthogonal projection. The square is a real square (or the absolute square on complexification). The same relative rotation r appears in the two factors of the square in (2). For \(T_{C,0}\) replace the squared integrand by the square of its r-average, equivalently use two independent rotations in the two factors. Thus these are distinct fourth moments.

By self-adjoint idempotence of \(\Pi_{AB}\), (1) gives
\[
 \|C_{AB}\|^2=
 \mathbb E_{g,g',r}
 \big[\langle b_A(g),U_r^A b_A(g')\rangle
      \langle b_B(g),U_r^B b_B(g')\rangle\big]
 \le \sqrt{T_A T_B}.                                           \tag{3}
\]
This is Cauchy–Schwarz in the common triple \((g,g',r)\); neither g-law nor the common relative rotation has been independently averaged between the two corners. Equation (3) directly includes the sum of the mean-product and shared-frame covariance terms, avoiding a triangle estimate between those two contributions.

For an axis, define the covariance of the invariant part of the fluctuating response,
\[
 R_{C,0}=\mathbb E_g |P_C\zeta_C(g)\rangle\langle P_C\zeta_C(g)|.
\]
The map \(Z_C:L^2(\nu)\to P_C\mathcal H_C\), \(Z_C f=\mathbb E_g f(g)P_C\zeta_C(g)\), satisfies \(Z_C Z_C^*=R_{C,0}\). Therefore
\[
 \|Z_C\eta_D\|^2\le u_D \|R_{C,0}\|_{\rm op}.
\]
Now \(\operatorname{Tr}R_{C,0}=w_C^0\) and \(P_CQ_CP_C=R_{C,0}+|P_Ca_C\rangle\langle P_Ca_C|\). Positivity gives
\[
 T_{C,0}=\operatorname{Tr}R_{C,0}^2
       +2\langle P_Ca_C,R_{C,0}P_Ca_C\rangle+(e_C^0)^2
       \ge \operatorname{Tr}R_{C,0}^2+(e_C^0)^2.
\]
Consequently an admissible explicit axis bound is
\[
 s_C=\min\{w_C^0,\sqrt{T_{C,0}-(e_C^0)^2}\}
 \ \ge\ \|R_{C,0}\|_{\rm op}.                                  \tag{4}
\]
Its radicand is nonnegative for the exact physical covariance. If only T_C is computed, use \(T_{C,0}\le T_C\) in (4) for a weaker valid bound.

Combining the three orthogonal contributions gives the proposed sufficient physical row inequality
\[
 e_{\rm joint}\le
 \frac{(\sqrt{e_A^0}+\sqrt{u_Bs_A})^2+
       (\sqrt{e_B^0}+\sqrt{u_As_B})^2+
       \sqrt{T_AT_B}}
      {(1-\sqrt{u_Au_B})^2}.                                   \tag{5}
\]
One can take the minimum of this numerator (or each corresponding term) and the previous N41 (16) bound. In the symmetric uniform package, for example, suppose across the entire ancestor domain that
\[
 e_C^0\le\tfrac1{20},\quad u_C\le\tfrac1{20},\quad
 s_C\le\tfrac3{100},\quad \sqrt{T_C}\le\tfrac15 .
\]
Then (5) is strictly below \(5/24\): the two axis amplitudes are below \(.224+.039=.263\), and the bound is \([2(.263)^2+.20^2]/.95^2<5/24\). By the strengthened N38k row-diameter inequality \(v(e)^2\le e/(1-e)^2\), this would suffice for its one-step q=1/2 true-return comparison. These are proposed testing thresholds only; no proof of any of the four actual uniform premises is provided here.

## 3. Why this can improve the existing trace bound

Decompose the centered output Hilbert space under common conjugation (complexify if convenient) as \(\bigoplus_R V_R\otimes\mathcal M_{C,R}\). Only even twice-spins R occur because the center acts trivially. The dimension \(d_R=R+1\) is at least three in every nontrivial sector. Let \(Q_{C,R}\) be the corresponding diagonal block of Q_C. Schur averaging is
\[
 \overline Q_C\big|_R=\frac{I_{d_R}}{d_R}\otimes L_{C,R},
 \qquad L_{C,R}=\operatorname{Tr}_{V_R}Q_{C,R}.
\]
The partial trace is positive trace class. Thus
\[
 T_C=\sum_R\frac{\operatorname{Tr}L_{C,R}^2}{d_R}.              \tag{6}
\]
This follows by irreducibility and Schur's lemma; no positivity of a formal signed grid substitute is used. In particular \(\operatorname{Tr} L_{C,R}\) is the sum of e and w in that sector. Write \(e_C^\perp=e_C-e_C^0\), \(w_C^\perp=w_C-w_C^0\). The trace inequality \(\operatorname{Tr}L^2\le(\operatorname{Tr}L)^2\) yields
\[
 \sqrt{T_C}\le
 \sqrt{(e_C^0+w_C^0)^2+(e_C^\perp+w_C^\perp)^2/3}
 \le \sqrt{(e_C^0)^2+(e_C^\perp)^2/3}
       +\sqrt{(w_C^0)^2+(w_C^\perp)^2/3}.                      \tag{7}
\]
The last inequality is the two-component Euclidean triangle inequality. In the symmetric uniform bounds this reproduces or improves the N41 (16) mixed amplitude, while (4) reproduces or improves its axis bound. For asymmetric A,B one may simply take the smaller of the two proved estimates.

The possible strict gain in (6) comes from multiplicity rank: if a positive \(L_{C,R}\) of trace t is proportional to the identity in a rank-m subspace, its contribution to T_C is \(t^2/(d_Rm)\), whereas the trace-only upper is \(t^2/d_R\). This is an abstract covariance example, not evidence for such a rank distribution in the physical Wilson row. It specifies a diagnostic the actual tensors can resolve.

## 4. Exact tensor expression and directed error budget

Use unnormalized \(B_C(g,Y)=H_C(g,Y)-m_C(g)\), \(m_C(g)=E_YH_C(g,Y)\). The required raw quantities are
\[
 M_C^4 T_C=\mathbb E_{g,g',r}
 \big(\mathbb E_Y B_C(g,Y)B_C(g',rYr^{-1})\big)^2,
\]
\[
 M_C^4 T_{C,0}=\mathbb E_{g,g'}
 \big(\mathbb E_{r,Y} B_C(g,Y)B_C(g',rYr^{-1})\big)^2.          \tag{8}
\]
For T_C two output samples in the squared inner mean are independent conditional on g,g',r. For T_C,0 the rotations in the two copies are independent as well. Each factor is a finite four-copy moment of the same corner at rim cutoff K. Thus an E1/E2 source can compute them either by exact local tensor contraction in (8), or by fusing the three local conjugation colors into total R using the E0 rational intertwiner/dual and computing the rotationally averaged covariance partial-trace Gram in (6) in the correct bilinear metric. E2c-color-stream's compact identity (3) covers the R=0 component explicitly. A future implementation must verify the total-color multiplicities and metric as in E0; merely using a Euclidean Frobenius norm on nonorthonormal coefficient arrays would be incorrect. It is also not sufficient to replace the common r of T_C by two independent rotations (that produces T_C,0 and can erase the nontrivial-color contribution).

For a finite rim cutoff, both raw scalars are exact rational polynomial contractions at a frozen rational coefficient table. Their reconstruction and signed-error interval can be prepared without using any physical oracle value. Here is a conservative uniform charge at the isotropic benchmark, following the reviewed directed density perturbation argument 6bd6d5b32. Set \(P=5/2\), \(\delta=2\cdot10^{-20}\) for grid20, \(R_{\rm rim}=180\delta\) for K<=5, and
\[
 \Delta_K=\sum_{n>K}(n+1)^2\alpha_n^2 .
\]
The full and truncated rim polynomials have supremum at most P; their difference is bounded by \(\Delta_K\). The grid perturbation of the finite rim has supremum at most \(R_{\rm rim}\). Expand the four centered factors \(B_C=H_C-m_C\) in each expression (8) into at most 16 terms. Each term contains at most twelve rim polynomials. In each term there are at most two independent shared frames (g,g'), eight independent nonshared frames, and twelve independently sampled output chords, hence at most 22 perturbed central probability variables. Each shared frame occurs twice in the four-copy product, of total degree at most 8K<=40; every other such variable has degree at most 2K<=10. The Haar relative rotations stay exact, and any higher coefficients beyond degree40 have no effect. As in the earlier directed perturbation argument the finite-coefficient signed-density L1 charge per variable is at most \(155\delta\) by character orthogonality.

A common raw absolute charge for either of (8), comparing full physical moments with the finite grid-convolution contraction, is therefore
\[
 \varepsilon_{\rm raw}=16\left(
    12(\Delta_K+R_{\rm rim})P^{11}
       +P^{12}\big[(1+155\delta)^{22}-1\big]\right).             \tag{9}
\]
To prove it, first telescope the twelve rim factors under the unaltered probability measures, dropping omitted factors and replacing finite rim coefficients. Then telescope the independent measures in the grid-rational polynomial integral, bounding the altered measure norms by \(1+155\delta\). Finally triangle the 16 centered expansion terms. The original complete spin model uses a genuine probability law; the signed grid replacement is only an exact algebraic contraction and needs no positivity. The appearance of 22 variables, rather than the 21 used for a different joined-corner six-moment bound, pays both independent shared frames here.

A positive directed lower bound \(M_L\) for the exact physical mean yields usable one-sided bounds \(T_C\le(\widetilde t_C+\varepsilon_{\rm raw})/M_L^4\) and the corresponding \(T_{C,0}\) bound, where \(\widetilde t_C\) denotes the exact rational raw moment. For (4) use directed lower bounds on \(e_C^0\) as well as upper on \(T_{C,0}\) and \(w_C^0\). The factorial omitted-rim tail in (9) may be too conservative at small K, so it must be evaluated prospectively before any physical decision. No numerical estimate of these new tensors, no sign, and no uniform-domain verification has yet been made.

The next useful exact control is a cap-one four-copy moment regression against a direct small source, including a test that replacing the common r by independently drawn rotations changes T_C but not T_C,0 in a nontrivial-color fixture. Then the same representation ingredients may be streamed at larger cap. A valid finite-wing sign still requires the full ancestor cover and the actual proof of gluing/scale hypotheses. The physical continuum gap remains open.
