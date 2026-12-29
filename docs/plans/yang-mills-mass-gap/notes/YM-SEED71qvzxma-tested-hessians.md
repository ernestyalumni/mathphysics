# YM-SEED71qvzxma. Covariance tests for a low Wilson Hessian beyond the three-quarter power

## Result and scope

Use the four-dimensional periodic fundamental SU(2) Wilson law with price \(1-\operatorname{Re}U_p\) on unit quaternions, product probability Haar and common coupling t. Take periods \(b\le N_i\le2b\), \(W=\prod_i N_i\). Set
\[
 \lambda=t^{-1/2},\quad d=b^{-1},\quad \theta=d/\lambda,\quad
 L=\log t,\qquad b\asymp t^\alpha,\quad r=t^{-\gamma},\qquad
 \boxed{\tfrac12<\alpha<1,\qquad \alpha-\tfrac12<\gamma<\tfrac\alpha2.} \tag{1}
\]
The powers are fixed. For example \(\alpha=4/5,\ \gamma=8/25\) are admissible. Constants are uniform for powers in compact subsets of the indicated open set and fixed comparison factors for b. We use \(\lesssim_L\) and \(O_L\) to permit a fixed power of L, and \(\ll_{\rm pow}\) for an upper bound with a strict power saving in t. Useful consequences are
\[
 \lambda\ll_{\rm pow}\sqrt d\ll_{\rm pow} r\ll_{\rm pow}\theta
      \ll_{\rm pow}1,\qquad
 \iota:=\lambda+d/r\ll_{\rm pow}\sqrt d,\qquad d\ll_{\rm pow}\theta^2 .
                                                                    \tag{2}
\]

Use the sharp, disjoint Fourier split in R373, with the larger high radius in R404 §7. In scaled coordinates with fixed angular tuple a, define the high conditional potential and low marginal potential by (3) below. Our proposed bounds are
\[
       V_a''|_{\mathscr H}\succeq D/2,\qquad
               cD|_{\mathscr L}\preceq\Phi_a''\preceq C D|_{\mathscr L}.
\]
They concern a specified local chart. The joint normalized integral on that chart at fixed a has superpolynomially small probability of exceeding half either norm cutoff. Section 8 states the separate coverage hypothesis under which the information estimate R397 (2) then follows. There is no claim of such coverage in the extended range, of a full pointwise Hessian lower bound at low frequencies, or of an absolute thermal bound on the physical lattice.

**Conjectured**, pending independent review. The argument is conditional on the deterministic chart, constant-angle curvature, trace cancellation and variance inputs listed below. No numerical or formal verification.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 19c482e7f "$N" | grep -E '/YM-R(318-|343-|351-|358-|369-|373-|375-|397-|404-)'
~~~

We use R351 for the constant-background curvature on the transverse slice, R369 (6)–(8) including its R358 comparison, R373 §§1–2 for the complement matrix and inverse kernels, R375 for injectivity, and the cubic and weighted high estimates in R404 §§2,7. The log-Sobolev and information argument uses R318, R397 and its R343 observation comparison. The power restrictions of the earlier integrated Hessian estimates are **not** assumed to change on their own. The new comparison tests two specific contractions of the covariance, including a loop with one extra inverse Laplacian. It uses translation invariance only in the reference contractions or at zero low field.

### 1. Local law and variance

Use counting metrics on imaginary quaternion links, ordinary divergence zero and zero means in each direction. Call this linear space \(\mathscr V\). Let D be the positive scalar Laplacian componentwise. Write
\(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\),
\(\rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|\).
The low space \(\mathscr L\) has \(\rho_\infty<r\), the high space \(\mathscr H\) has \(\rho_\infty\ge r\). Both are in \(\mathscr V\). Let \(P_H\) project to the latter, and put \(G=D^{-1}|_{\mathscr H}\), \(A=G^{1/2}\), extended by zero. In each of the sixteen wrapping-sign images use the pinned representation \(g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\), \(g_0=1\), with \(\max_i N_i|a_i|<.55\pi\) and \(b\,{\rm dist}(a,\mathcal C)<\kappa\), where \(\mathcal C\) is the collinear cone. Let \(S_a(v)\) be the action, \(j_a(v)=\log(J(a,v)/J(a,0))\) with the full chart Jacobian including the angle columns. Put
\[
 \begin{aligned}
 v&=\lambda x,\qquad x=z+y,\qquad z\in\mathscr L,\quad y\in\mathscr H,\\
 \|z\|_\infty&<\epsilon_*\theta,\qquad \lambda\|y\|_\infty<d_*r,\\
 V_a(x)&=\lambda^{-2}(S_a(\lambda x)-S_a(0))-j_a(\lambda x),\\
 \Phi_a(z)&=-\log\int_{\lambda\|y\|_\infty<d_* r}e^{-V_a(z+y)}\,dy .
 \end{aligned}                                                       \tag{3}
\]
The three positive constants \(\kappa,\epsilon_*,d_*\) are sufficiently small and fixed. All expectations through §7, unless specified otherwise, are under the normalized high conditional at fixed a and z.

R375 (2) and the R373 complement inverse remain valid on the closure. The controlling sum is \(b\|\lambda z\|_\infty+r^{-1}\|\lambda y\|_\infty\le\epsilon_*+d_*\). R373 (5) gives a bounded ambient Jacobian Hessian, and \(Q_a=S_a''(0)\) satisfies \(cD\preceq Q_a\preceq CD\) on the slice. By the first-difference argument R404 (7), for \(q=|a|+\|v\|_\infty\) the action Hessian difference from D on two slice tests \(f,g\) has absolute form bound
\[
 Cq\big(\|D^{1/2}f\|\,\|g\|+\|f\|\,\|D^{1/2}g\|\big)
                                      +Cq^2\|f\|\|g\|.
\]
This follows by moving the one difference of the cubic onto tests by summation by parts. Higher terms use bounded local coefficients. Since \(q/r\le d_*+o(1)\) and \(\lambda^2/r^2=o(1)\), the high Hessian is at least \(D/2\), including the Jacobian. Thus for \(m=E y,\ u=y-m=A\chi\), the whitened variable \(\chi\) has Poincaré constant at most two and centered linear sub-Gaussian bounds \(E e^{p\cdot\chi}\le e^{\|p\|^2}\). Use convex exhaustion and the same variance bound for all linear tilts as in R373 §2.

Temporarily assume \(\|m\|_\infty\le\epsilon_*\theta\). Write \(w=z+m,\ \zeta=\|w\|_\infty\le 2\epsilon_*\theta\). Since the diagonal of G is bounded by the normalized inverse-square sum, entries of u and x have bounded fixed moments, and their maxima have fixed moment norms \(O(\sqrt L)\). As in R373 §2, integrations by parts on the high space are valid with error smaller than every inverse power of t. Insert the product of smooth entry cutoffs between one half and three quarters of the y radius. The removed probability is at most \(CW\exp(-c r^2/\lambda^2)\) by (2) and the centered bounds. The dimensions, cutoff derivatives, inverse operators and all tests and derivatives used below cost only fixed powers of t on this bounded domain. Constant score identities apply per component and after sums of polynomial size. These negligible errors are suppressed below. Section 4 closes the assumption.

### 2. A centered estimate for the full Jacobian

We need both the component gradient and the tested Hessian at the mean. For an ambient coordinate vector \(e_i\) and any real unit link test h,
\[
 \begin{split}
 |E(j'_a(\lambda x)-j'_0(0))[e_i]|&\lesssim_L d+\lambda^2,\\
 |E(j''_a(\lambda x)-j''_0(0))[h,h]|&\lesssim_L d+\lambda^2 .
 \end{split}                                                       \tag{4}
\]
The ambient extension here is R373 (4). First replace the base \(a,\lambda w\) by \(0,0\) in these derivatives. The Hessian cost at the two deterministic bases is \(O(d\sqrt L)\) by R373 (5). For the coordinate derivative it is \(O(d)\) by the local row estimate below. The remaining issue is evaluating the expected change from \(\lambda w\) to \(\lambda w+\lambda u\) at the same a.

Here are the determinant details. Use \(E_0=\mathscr V^\perp\), with projection \(P\), and R373 (4) on \(E_0\),
\[
 M(v)= I+P\{C-I+\operatorname{ad}(v) B_0+
                    (C+\operatorname{ad}(v)/2)B_{\rm ang}\}|_{E_0}.
\]
Here \(C_e=(\operatorname{ad}(v_e)/2)\coth(\operatorname{ad}(v_e)/2)\) is analytic near zero and \(B_0,B_{\rm ang}\) are the fixed multipliers of that formula. Besides \(\log|\det M|\) the v dependence of j is a sum over individual links of smooth log determinants, where (4) follows at once by centering u and Taylor expansion.

The kernels of \(P,B_0P,B_{\rm ang}P\) have respective bounds
\[
        C(1+\mathrm{dist})^{-4},\qquad C(1+\mathrm{dist})^{-3},
                         \qquad C d(1+\mathrm{dist})^{-3}.
\]
Indeed the gradient projection is order zero, and solving for the mean-zero site input in a gradient is order minus one, with the extra angle factor for the last kernel. On a smooth shell of frequency size s the derivatives through order six cost \(C_j s^{-j}\) or \(C_j s^{-1-j}\), respectively. The kernel proof in R373 §2 gives \(C s^4(1+s\,\mathrm{dist})^{-6}\) or \(Cs^3(1+s\,\mathrm{dist})^{-6}\). Sum geometrically on both sides of the inverse distance, handling the bounded number of lowest modes by \(C/W\) or \(Cb/W\), including the constant columns. Here distance is maximum circular distance. In particular all these kernels have bounded squared row and column norms.

For clarity, a product of two of these kernels separated by entrywise multiplication of size \(a_1\) has row and column second norms \(O(a_1\sqrt L)\). Indeed the convolution of two copies of \((1+\mathrm{dist})^{-3}\) is bounded by \(C(1+\mathrm{dist})^{-2}\), by summing first around the two endpoints out to half their separation and then over doubling shells. Its squared sum is \(O(L)\). Also a product with a diagonal of second norm one between the kernels has Hilbert–Schmidt norm \(O(\sqrt L)\) by the normalized inverse-fourth convolution of R373 (5), or by summing the squares in the Fourier basis. These estimates allow bounded-size component blocks.

Set \(M_*=M(\lambda w),\ N=M_*^{-1},\ \Delta=M(\lambda x)-M_*\), and \(l=\lambda\|u\|_\infty\). Multipliers in \(\Delta\) are bounded by \(Cl\), in \(M_*-I\) by \(Cd\) after counting the angle factor. In particular \(\|M_*-I\|\le C,\ \|\Delta\|\le Cl/r\), the latter using R369 (7) for the co-closed high part and \(\|B_{\rm ang}\|\le C\). Both inverses are uniformly bounded. In operator norm \(E\Delta=O(\lambda^2 L)\) since the linear term is centered and only local factors or factors with \(B_{\rm ang}\) have a second derivative.

Write \(H=M_h(\lambda w)\), \(J_2=M_{hh}(\lambda w)\). H has bounded Hilbert–Schmidt norm and \(J_2\) has bounded nuclear norm. More explicitly H is a fixed finite sum of kernels \(P\,\mathrm{diag}(c)\,B\) with \(\|c\|_2\le C\), and \(B=P,B_0P,B_{\rm ang}P\), using \(P\) in place of identity on \(E_0\). The second derivative is a sum of column-row products of \(P\) and B with absolute coefficient sum at most C. So is \(M_{e_i}\). This also proves the coordinate bound at the two deterministic bases above by using \(N-I=-N(M_*-I)\) on a column of P and changing the local derivative coefficients.

We record the two-sided estimates
\[
 \|\Delta N H\|_{\rm HS}+\|H N\Delta\|_{\rm HS}\lesssim_L l .
                                                                    \tag{5}
\]
With N replaced by identity, use the product with a second-norm diagonal in \(\Delta H\), removing the outer bounded factors and taking out \(Cl\). For \(H\Delta\) use the squared row estimate for \(B\Delta\) and sum with the squares of the coefficients of H. The same bounds with d hold for \(M_*-I\) in place of \(\Delta\). To insert N, expand \(N-I=-N(M_*-I)=-(M_*-I)N\), placing \(M_*-I\) adjacent to H. The extra cost is \(O_L(dl/r)\). For a column \(P e_i\) and row \(e_j^*B\) the corresponding bounds are
\(\|\Delta N P e_i\|+\|e_j^* B N\Delta\|\lesssim_L l\), by the same column and row estimates.

Expand the inverse exactly as
\[
 M(\lambda x)^{-1}=N-N\Delta N+N\Delta M(\lambda x)^{-1}\Delta N .
\]
In the trace against \(J_2\) or \(M_{e_i}\), the last term costs \(O_L(l^2)\) using the column and row bounds. In the trace of the square of the inverse times H, a single second remainder paired with \(NH\) costs \(O_L(l^2)\) by (5) after cyclic permutation. A product of two first differences costs the same since \(\|(M^{-1}-N)H\|_{\rm HS}\lesssim_L l\). Changes of H and of the local second and coordinate derivatives cost \(O(l)\) in their respective norms, with means \(O(\lambda^2 L)\) by centering. In the single-trace terms a changed local coefficient times an inverse difference costs \(O_L(l^2)\) by the column bound, and in the square term use the Hilbert–Schmidt bounds. Terms linear in \(\Delta\) cost \(O(\lambda^2 L)\) after expectation. This proves (4) by the two trace derivative formulas. Keeping just the operator norm \(Cl/r\) for one extra inverse variation here would instead cost \(O_L(\lambda^2/r)\).

### 3. Two covariance tests

Write \(S_j=S_0^{(j)}(0)\), \(T_f=S_3[f,\cdot,\cdot]\), using ambient local derivatives, with projections understood when testing on the slice. Let h be a real unit low test. Put
\[
 F=A T_h A,\qquad J=\chi^*F\chi,\qquad W_1=A F\chi.
\]
The real symmetric F acts on the whitened high space. The following estimates use the full four-dimensional torus.
\[
 \begin{aligned}
     \|F\|_{\rm HS}&\le C,\qquad \|A F\|_{\rm HS}^2\le C L,\\
     \|A e_i\|&\le C,\qquad \|A^2 e_i\|^2\le C L,\\
     \|A T_f A\|_{\rm HS}&\le C\sqrt L\,\|f\|\quad
                                      \text{for any ambient } f .
 \end{aligned}                                                       \tag{6}
\]
For the first line use R369 (8). At low external frequency k the two high frequencies \(p,p+k\) are comparable since \(\rho_k\le2r\) and both lengths are at least r. The cubic has numerator \(O(\rho_p+\rho_{p+k})\) apart from the external coefficient and \(W^{-1/2}\). Thus the first squared norm uses a normalized inverse-square sum, the second an inverse-fourth sum. Sum against squared Fourier amplitudes of h. The second line follows directly. For the last, even without using the cubic difference, the squared norm is bounded by
\[
      C\sum_k|\widehat f(k)|^2 W^{-1}
         \sum_{p,\ p+k\ {\rm high}}\rho_p^{-2}\rho_{p+k}^{-2}
         \le C L\|f\|^2 ,
\]
where both internal legs are high. This estimate holds for any bounded sum of local multiplications by translated entries of f between two As, with fixed translations of their inputs and outputs. In particular with \(S_4[h,u,\cdot,\cdot]\) in place of \(T_f\) the expected squared norm is at most \(CL\), by bounded second moments of u and \(\|h\|=1\).

Let the negative log density in \(\chi\) have gradient \(\chi+U\), centering U by subtracting its negligible constant mean. Use \(H=\partial_\chi U\) in the rest of the proof. Then
\[
     H=\lambda A T_u A+A D_1 A,\qquad
            (E\|D_1\|_{\rm op}^4)^{1/4}\le C d .                    \tag{7}
\]
In fact \(D_1\) includes \(Q_a-D\) on the slice, \(\lambda T_w\), the change of the cubic coefficients, the higher action terms and the scaled Jacobian Hessian. These cost \(C(d+\lambda\zeta+\lambda d\sqrt L+\lambda^2 L)\) by the entry maximum estimates and R373 (5). The angle and w terms are allowed to be as large as d. The action linear term in the score is irrelevant to (7).

For \(M=F,\ A e_i\), or a sum or difference of two such columns, we have
\[
 \begin{aligned}
     E\|H M\|_{\rm HS}^2+ E\|M^* U\|^2&\lesssim_L\iota^2,\\
     |\operatorname{Tr} M^*(E\chi\chi^*-I) M|&\lesssim_L d .
 \end{aligned}                                                       \tag{8}
\]
Use columns \(M_j\). Symmetry of \(S_3\) and \({\rm Cov}(u)\preceq2G\) give
\[
   \sum_j E\|A T_u A M_j\|^2
       \le 2\sum_j\|A T_{A M_j} A\|_{\rm HS}^2
       \le C L\|A M\|_{\rm HS}^2 .
\]
The term with \(D_1\) costs \(C(d/r)^2\|AM\|_{\rm HS}^2\) in squared norm. Apply (6) and then the whitened Poincaré inequality to \(M^*U\) to obtain the first line. Integration by parts against linear coordinates and against U gives
\[
 E\chi\chi^*-I=-E U\chi^*=-E H+E U U^* .
\]
Here \(E H=A(E D_1) A\) since \(E u=0\). Its trace against \(MM^*\) costs \(Cd\|A M\|_{\rm HS}^2\), with **no** factor \(1/r\). Use \(\iota^2\ll_{\rm pow}d\) for the other term. The covariance estimate in (8) is for these tests only. In particular
\[
 |E u_i u_j-G_{ij}|\lesssim_L d,\qquad
 |E\|F\chi\|^2-\operatorname{Tr}F^2|\lesssim_L d .
                                                                    \tag{9}
\]

We record a second use of the first line of (8). For any centered linear forms \(L_1,L_2\) in \(\chi\), with coefficient norms \(l_1,l_2\), integration in the direction \(Ae_i\) gives
\[
 \begin{aligned}
  |E u_i L_1-E_{\rm G}u_i L_1|&\lesssim_L \iota l_1,\\
  E u_i L_1 L_2&=-E(A U)_i L_1 L_2,\qquad
          |E u_i L_1 L_2|\lesssim_L \iota l_1 l_2 .
 \end{aligned}                                                       \tag{10}
\]
The reference \(E_{\rm G}\) uses a standard Gaussian \(\chi\) on the same high space. In the second line the differentiated product is linear of mean zero. Use the linear fourth moments for the bound. In particular the coordinate third moments with any three indices are \(O_L(\iota)\). For \(L_1=(W_1)_j\), the squared coefficient norms sum in j to \(O(L)\) by (6).

### 4. Closing the high mean

Return to the original y variables. With \(R_{\rm amb}\) as in R373 §2,
\[
 \begin{aligned}
 m&=-G E R_{\rm amb},\\
 R_{\rm amb}
  &=\lambda^{-1}(S'_a(\lambda x)-S'_a(0))-S_2 x
                                             -\lambda j'_a(\lambda x).
 \end{aligned}
\]
Indeed \(P_H S'_a(0)=0\), and \(P_H S_2 z=0\). The fixed linear term \((Q_a-D)w\) after projection can be estimated before projection by its ambient version of size \(O(d\zeta)\) per coordinate. The cubic score has main term \(\lambda S_3[\cdot,x,x]/2\). The contraction with G is constant in space, hence killed by G on the left. The rest of its mean costs \(O_L(\lambda(\zeta^2+d))\) per coordinate by (9), including the change of coefficients at angle a. For the fourth action derivative the expected local triple product costs \(O_L(\zeta+\iota)\) by (10). The next remainder costs \(O(\lambda^3)\) by the fourth moments. The Jacobian term costs \(O_L(\lambda(d+\lambda^2))\) after removing the constant \(j'_0(0)\), by (4).

The inverse bound \(\|G\|_{\infty\to\infty}\le C r^{-2}L^4\) from R373 §2 needs just \(br\to\infty\) and polynomial b. Thus
\[
    \|m\|_\infty\lesssim_L r^{-2}
       [d\zeta+\lambda(\zeta^2+d)+\lambda^2(\zeta+\iota)+\lambda^3]
                 \lesssim_L (d/r^2)\theta=o(\theta).              \tag{11}
\]
The last step uses \(\lambda\theta=d,\ \lambda^2\ll_{\rm pow}d,\ \iota\ll_{\rm pow}\theta\). This closes the temporary assumption. At \(z=0\) the true high law is translation invariant, so \(m=0\) by absence of a constant mode. Along each low segment the mean is continuous by the fixed bounded high domain. A first exit at \(\epsilon_*\theta\) contradicts (11). All the estimates in §§1–3 now hold throughout the low domain.

### 5. A random input to the residual Hessian

Put \(R=U\cdot F\chi\). We claim
\[
              {\rm sd}(R)\lesssim_L\iota,\qquad
              {\rm Var}(J)=2\operatorname{Tr}F^2+O_L(d).           \tag{12}
\]
It would not suffice to use (8) on a random vector in place of M. The derivative of R is \(F U+H F\chi\). The first term is covered by (8). For the second,
\[
               H F\chi=\lambda A T_u W_1+A D_1 W_1 .
\]
The last term has second moment norm \(O_L(d/r)\) by (7) and \((E\|W_1\|^4)^{1/4}\lesssim_L1\), from the rowwise fourth moments and (6). For the first term, the derivative of \(A T_u W_1\) in \(\chi\) is
\[
                    A T_{W_1} A + A T_u A F .
\]
The expected squared Hilbert–Schmidt norm is \(O_L(1)\) by (6) and the estimate preceding (9). Thus the centered vector has second moment norm \(O_L(1)\) by summing the scalar variance bounds.

For the mean, \(E_{\rm G} A T_u W_1=0\) **exactly**. As a function of h this reference contraction is linear and commutes with simultaneous spatial and temporal translations. Indeed \(F=A T_h A\) carries the translated h into the translated F and the reference Gaussian is invariant. Every translation-invariant linear map on the torus preserves each frequency, including all direction and color multiplicities at that frequency. Its input here is strictly low and the output is high. In the true mean subtract this zero. Each local product \(u_i(W_1)_j\) then costs \(O_L(\iota)\) times the coefficient norm of row j by (10). Summing the squares using bounded incidence gives \(O_L(\iota^2)\) before the outer A. Consequently the first term has second moment norm \(O_L(\lambda+\lambda\iota/r)=O_L(\iota)\). This proves the first assertion of (12) by variance.

Next integrate the divergence of \(F\chi(B-E B)\) for scalar B. This gives
\[
        {\rm Cov}(J,B)=E\,F\chi\cdot\nabla_\chi B-{\rm Cov}(R,B).
                                                                    \tag{13}
\]
For \(B=R\) the differentiated term is
\[
  \operatorname{Tr} F^2(I-E\chi\chi^*)+
          \lambda E\, S_3[u,W_1,W_1]+E\,W_1^*D_1 W_1 .
\]
The first and last terms are \(O_L(d)\) by (9) and (7). In the middle term apply (10) to the two linear rows of \(W_1\). Each sums in squared norm to \(O(L)\) over its translated local list, so the term costs \(O_L(\lambda\iota)=O_L(d)\). Since \({\rm Var}(R)\lesssim_L\iota^2\), (13) yields \({\rm Cov}(J,R)=O_L(d)\). Now take \(B=J\) in (13) and use (9) to obtain (12).

### 6. The low score and its variance

For \(d_h=\|D^{1/2}h\|\), we have \(c d\le d_h\le2r\). Write
\[
 \lambda^{-1}\partial_h V_a(x)=J/2+p\cdot\chi+B,\qquad
         p=A T_h w,\qquad \|p\|\le C\zeta .                       \tag{14}
\]
This defines B, including any constant. The last estimate is R373 (10), moving a difference to h or to the high test. In particular it carries no logarithm. We show
\[
               {\rm sd}(B)\lesssim_L\iota,\qquad
               |{\rm Cov}(J,B)|\lesssim_L d .                     \tag{15}
\]
In the high gradient in \(\chi\), \(A Q_a h=0\) by translation invariance. The gradient of \(J/2+p\cdot\chi\) is precisely \(A T_h x\). The remainder satisfies
\[
 \nabla_\chi B = \tfrac{\lambda}{2} A\,S_4[h,u,u,\cdot]+A B_1,\qquad
                              (E\|B_1\|^2)^{1/2}\le C d .          \tag{16}
\]
To verify the last estimate expand the action Hessian through degree two in \(\lambda x\) before dividing by \(\lambda\). The changed cubic costs \(O(d)\) after division, since \(|a|=O(d)\). The fourth derivative terms containing w cost \(O(\lambda\zeta)=O(d)\), and changing their coefficients costs \(O(\lambda d)\), using bounded local coordinate moments. The next Taylor terms cost \(O(\lambda^2)\). Each bound is in second probability norm of the counting norm by bounded local incidence and \(\|h\|=1\). In the Jacobian contribution \(-\lambda A j''_a(\lambda x)h\), remove \(A j''_0(0)h=0\) by translation invariance. R373 (5) then costs \(O(\lambda^2 L+\lambda d\sqrt L)=O(d)\) before the outer A. This proves (16).

The centered part of \(A S_4[h,u,u,\cdot]\) has second moment norm \(O_L(1)\). Its derivative is \(2A S_4[h,u,\cdot,\cdot] A\), so apply the last estimate in §3 after (6) and variance. Its reference Gaussian mean is zero by the same low-to-high translation argument as in §5. Subtracting that mean, (9) gives an actual mean of norm \(O_L(d/r)\), since every local covariance error multiplies a translated h entry before applying A. Thus the first assertion of (15) follows by variance. In (13) the differentiated term for this B is
\[
         \tfrac{\lambda}{2} E\,S_4[h,u,u,W_1]+E\,W_1\cdot B_1 .
\]
The first costs \(O_L(\lambda\iota)\) by (10), Cauchy on the h entries and on the row norms of \(W_1\). The second costs \(O_L(d)\) by (16). The covariance with R costs \(O_L(\iota^2)\), proving (15).

For the linear part of (14), (13) gives
\(|{\rm Cov}(J,p\cdot\chi)|=|{\rm Cov}(R,p\cdot\chi)|\lesssim_L\iota\zeta\)
since \(E\chi=0\). Its own variance is at most \(2\|p\|^2\). Combining this with (12) and (15), using \(\zeta\le2\epsilon_*\theta,\ \iota\ll_{\rm pow}\theta,\ d\ll_{\rm pow}\theta^2\), gives
\[
 \left|\lambda^{-2}{\rm Var}(\partial_h V_a)
                         -\tfrac12\operatorname{Tr}F^2\right|
             \le C\zeta^2+O_L(d+\iota\zeta)
             \le (C'\epsilon_*^2+o(1))\theta^2 .                 \tag{17}
\]
Only the term \(C\zeta^2\) can be of the target order. The coefficient of that term is independent of the scale and of sufficiently small chart thresholds.

### 7. Curvature and the two tails

The fixed-domain identity is
\(\Phi_a''[h,h]=E V_a''[h,h]-{\rm Var}(\partial_h V_a)\).
For its first term,
\[
 \begin{split}
 &\left|E V_a''[h,h]-Q_a[h,h]
       -\lambda^2\left(\tfrac12\operatorname{Tr}(G S_4[h,h,\cdot,\cdot])
                                   -j''_0(0)[h,h]\right)\right|\\
 &\hspace{18mm}\le C\lambda\zeta(d_h+d)+C\lambda^2\zeta^2
                                      + O_L(\lambda^2 d) .
 \end{split}                                                       \tag{18}
\]
The first-order term has only w in its mean. Move the first difference to h for the zero-angle cubic and use bounded incidence for the \(O(d)\) change in coefficients. At second order the two w entries cost \(C\zeta^2\). Use (9) for the remaining covariance and pay \(O(d)\) for the changed fourth derivative. At third order the expected local products cost \(O_L(\zeta+\iota)\) by (10), hence the term is \(O_L(\lambda^2 d)\) since \(\lambda\zeta\le C d,\ \lambda\iota\le C d\). The fourth-order remainder in the Hessian costs \(O(\lambda^4)\) by bounded sixth action derivatives and the entry moments. Use (4) for the Jacobian. The sums over products of two h entries in all these local terms have bounded absolute total.

The combination
\[
   \tfrac12\operatorname{Tr}(G S_4[h,h,\cdot,\cdot])
       -j''_0(0)[h,h]-\tfrac12\operatorname{Tr} F^2
\]
is \(O(r^2+d_h+d)\) by R369 (8). This is the full angular-column cancellation at the identity. The frequency extension here requires only \(br\to\infty,\ r\to0\). In particular if one deleted internal line has length below \(2r\), the other is at most \(4r\), and the normalized inverse-square cost on these modes is \(O(r^2)\). The comparison on the full slice in R369 §4 has no dependence on the split.

Divide (17) after multiplication by \(\lambda^2\), (18), and the trace error by \(d_h^2\). The terms without strict margin are bounded by \(C(\epsilon_*+\epsilon_*^2)\), since \(\lambda\theta=d\). The trace error costs at most \(C((r/\theta)^2+\lambda^2/d)=o(1)\). This gives the proposed marginal Hessian after choosing \(\epsilon_*\) sufficiently small.

At fixed a the low mean in (3) is zero by translation invariance on the product and absence of constants. Its convex variance bound for linear tilts uses the low inverse diagonal at most \(C r^2\), by the four-dimensional frequency count. The conditional high mean is bounded by (11). Hence the joint probability of exceeding half either of the two norm cutoffs is at most
\[
           C W\left(e^{-c\theta^2/r^2}+e^{-c r^2/\lambda^2}\right).
                                                                    \tag{19}
\]
The constants depend on the fixed cutoffs. Both exponents have a positive power of t. This calculation is inside a prescribed chart, before any sign selection.

### 8. Entropy conditional on coverage

Assume additionally that with probability at least \(1-t^{-60}\) under the **original** periodic Wilson law \(\mu\), there exists a representation in one of the sixteen signs with
\[
 \max_i N_i|a_i|\le.54\pi,\qquad b\,{\rm dist}(a,\mathcal C)\le\kappa/2,
 \qquad b\|\lambda z\|_\infty\le\epsilon_*/2,\qquad
                         \|\lambda y\|_\infty\le d_*r/2 .          \tag{20}
\]
For a finite label I with priors \(\pi_i>0\) and smooth positive gauge-invariant likelihoods \(f_i\) of \(\mu\)-mean one, \(\sum_i\pi_i f_i=1\) everywhere, put \(\bar E=\sum_i\pi_i\int|d\sqrt{f_i}|^2\,d\mu\) in the round link metrics. Under (20), the R397 argument gives
\[
      I(I:U)\le C(L+(b/s)^4)+C_E(s^2/t)\bar E,\qquad 1\le s\le b.
                                                                    \tag{21}
\]
We give the checks for this application, in particular where the high width \(d_*r\) changes the curvature estimate.

First use unscaled low and high variables \(x_L=\lambda z,\ x_H=\lambda y\), keeping all angle-dependent factors of the actual density. The negative log transverse potential \(\mathcal V=tS_a-\log J(a,\cdot)\) satisfies
\[
 \mathcal V''\succeq c t D-Ct(q^2+\lambda^2)I,\qquad
       \|A\,\partial_H\partial_L \mathcal V\|_{\rm op}\le C t r .
                                                                    \tag{22}
\]
For the lower bound apply Young's inequality in the first-difference form of §1. For the second test the mixed Hessian on a unit low direction h and \(A f\) with \(\|f\|=1\). The D contribution vanishes. The cubic after division by t costs \(C q(1+d_h/r)\), and the remaining terms \(C(q^2+\lambda^2)/r\). Use \(q\le C d+d_*r\). These are the weighted estimates in R404 §7.

In the unselected comparison posterior of R397 §§2–3 observe successively all coefficients of \(x_L+x_H\) at \(\rho_\infty<1/u\), with independent Gaussian errors of standard deviation \(u/\sqrt t\). Start at b without observations and halve down to s, shortening the final step as necessary. For \(u\le1/r\) the most recent precision penalty supplies \(t/u^2\) on these frequencies and the free term controls all others. The loss in (22) is absorbed for small \(d_*\), giving the full Hessian lower bound \(c't/u^2\). For \(u\ge1/r\) only low coefficients have been observed. The conditional high law is unchanged and has a log-Sobolev bound
\[
          {\rm Ent}_H(g^2)\le C t^{-1} E_H\|A\nabla_H g\|^2
                              \le C(t r^2)^{-1} E_H\|\nabla_H g\|^2
\]
by the linear metric change and convex exhaustion of R397 §3. The low marginal has curvature at least \(c't/u^2\) by §7 and the most recent penalty, or the nonconstant spectral minimum at \(u=b\). In a unit low direction p the high log moment generating function of the centered mixed score \(\partial_p\mathcal V\) at multiplier l is at most \(C l^2 t r^2\). Indeed apply the first high log-Sobolev bound to the exponential tilt and use the weighted estimate (22). It follows by the entropy inequality optimized over l that
\[
  |\operatorname{Cov}_H(g^2,\partial_p\mathcal V)|
            \le C(E_H g^2)^{1/2}\sqrt{t r^2\,{\rm Ent}_H(g^2)}
            \le C(E_H g^2)^{1/2}(E_H\|\nabla_H g\|^2)^{1/2}.
\]
Thus the low gradient of \((E_Hg^2)^{1/2}\) is bounded by \(C(E_H\|\nabla g\|^2)^{1/2}\), with no factor of dimension, by differentiating on the fixed high domain and taking the supremum over p. The conditional entropy decomposition gives the same fixed-angle log-Sobolev constant \(Cu^2/t\) as in the first case.

The other steps of R397 transfer as follows.

* Its chart differential bounds (6)–(7) use the complement inverse from §1, and therefore still give \(|\dot a|\le C/\sqrt W,\ \|\dot v\|\le C(1+b)\) for a unit raw variation modulo simultaneous conjugation, and \(\|\partial_a\mathcal V\|\le C W(t+b)\). The four cutoff functions in a sign chart are invariant under the simultaneous conjugation. Angular transitions cost \(Cb/\sqrt W\) in gradient. The other transitions cost at most \(C(b+r^{-1})(1+b)\), supported where (19) applies. Integrate (19) against the actual angle weights of each unselected chart, whose total mass is at most one by injectivity. Thus the sum of integrated squared gradients of the sine and cosine selection amplitudes, including fallback, is at most \(C/b^2\). Hypothesis (20) bounds the fallback probability.
* Record the sign and angle bin of side \(t^{-6}\), or fallback, at entropy \(O(L)\). In a retained bin use the entire unselected product domain, with its density and all angle factors, as in R397 (10). The angle variation of its log density is bounded since \(W\le C b^4,\ b\le Ct,\ W(t+b)t^{-6}=o(1)\). The observation likelihoods have no explicit angle dependence. Since \(Wt^{-12}=o(t^{-1})\), the bounded ratio and the uniform cube comparison in R397 §3 give its (13) with angle gradient weighted by \(W^{-1}\). Sign selection has not been imposed on that comparison law.
* At a record of probability \(P_d\) the actual law has comparison divergence at most \(-\log P_d\) because the squared selection amplitude and the unselected mass are each at most one. Apply R397 §4 to the entire history with this single divergence. The consecutive scale ratios are at most two, the row map has norm at most one, and the total row count is \(O((b/s)^4)\). Together with the preceding posterior inequality these give observation cost \(O(L+(b/s)^4)\) as in R397 (18).
* On retained records apply that posterior inequality to the selection amplitude times \(\sqrt{f_i}\) with the scalar normalization of R397 §5. Integrating over histories and record masses cancels the normalizations. Since the forward differential has bounded norm from the metric \(\|dv\|^2+W|da|^2\), the resulting energy costs at most \(C(s^2/t)(\bar E+b^{-2})\). The original Haar fallback estimate R397 (20)–(21) costs \(C t^{-1}(\bar E+b^{-2})+C W(t+\log t)t^{-60}\). Together these prove (21).

### Checks and remaining dependence

The test (8) estimates a covariance trace using \(\|AM\|_{\rm HS}\) on **both** sides of \(E D_1\). Bounding a full covariance operator instead would reintroduce a power of \(1/r\). The zero reference means in §§5–6 require disjoint low and high frequencies. No smooth overlapping split is used. In (17)–(18) the terms with \(\zeta^2\) and \(\zeta d_h\) are kept without any logarithmic factor.

As a check on dependence on §2, retaining only the one-sided resolvent estimate there gives \(O_L(d+\lambda^2/r)\) in (4). This is still sufficient for \(1/2<\alpha<5/6\) if \(\alpha-1/2<\gamma<\min(\alpha/2,1/3)\), since \(\lambda^2/r\ll_{\rm pow}\theta^2\) then. In (11) the additional contribution is \(O_L(\lambda^3/r^3)=o(\theta)\). The larger range (1) uses the two-sided estimate.

**GAP.** Independent paper readers checked the two-sided row bounds in (5), the high mean continuity step (11) and the two distinct Gaussian contractions in §§5–6. The original-law placement (20) remains a separate hypothesis for any application. No extension of the long-rectangle or gauge-continuation estimates is assumed to follow from (19). The paper alone does not extend the unconditional width of a pressure estimate.
