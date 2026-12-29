# YM-SEED71qvzxnf. Three frequency bands in the Wilson information estimate

## Result

Use the ordinary four-dimensional fundamental SU(2) Wilson probability \(\mu\) on integer periods \(b\le N_i\le2b\), unit quaternions, product probability Haar, elementary price \(1-\operatorname{Re}U_f\), and coupling t. Use round link metrics. Put
\[
  W=\prod_i N_i,\quad L=\log t,\quad\lambda=t^{-1/2},\quad
  d=b^{-1}\asymp\lambda^{2+\sigma},\quad 0\le\sigma\le0.0005,\quad
  r=\lambda^{1.001},\quad R=\lambda^{0.01},\quad J=12.
\]
For a finite label I, take priors \(\pi_i>0\) of sum one and smooth positive site-gauge-invariant likelihoods \(f_i\) of \(\mu\)-mean one with \(\sum_i\pi_i f_i=1\) pointwise. Thus the joint probability of i and \(dU\) is \(\pi_i f_i(U)\mu(dU)\). Put \(\bar E=\sum_i\pi_i\int |d_U\sqrt{f_i}|^2\,d\mu\).

Under the **local curvature and tail hypotheses** (3) and the separate **original probability placement** (4), uniformly for \(1\le s\le b\) the proposal is
\[
  \boxed{\displaystyle I(I:U)\le C\big(L+(b/s)^4\big)
                                  +C_E(s^2/t)\bar E .}               \tag{1}
\]
Information is in nats. In particular R397 (3) holds with these widths, for the class of slice labels there. At \(s=b\) the duration coefficient in (1) is of order \(t^{1+\sigma}\). The \(O(L)\) allowance remains.

## Labels and dependencies

**Conjectured**, conditional on the inputs specified below. This extends the argument of R397 and SEED71qvzxma §8. The intermediate range \(R^{-1}\le u\le r^{-1}\) requires a lower bound on the **joint** Hessian of the first marginal with its noise penalty. Separate positive diagonal blocks in (3) alone would not give that bound. Section 3 supplies the additional comparison from the Wilson action, independently of the fourth-order expansion of SEED71qvzxna.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 3c56c1249 "$N" | grep -E '/YM-(R(318|343|351|358|369|373|375|388|397|404)-|SEED71qvzx(ma|na)-)'
~~~

The internal **Source-claims** are the constant-angle comparison R351, the finite-grid identities and estimates R369 (7)–(8), R373 §§1–2 and the paired-gradient argument R375, the convex-domain log-Sobolev inequality of R318 (20), and the information comparison R397 §§2–5 with R343. We give the changes needed at the present powers. No large-box placement follows from these local calculations. All constants may depend on fixed cutoffs and fixed comparison factors. \(O_L\) and \(\lesssim_L\) allow fixed powers of L.

### 1. Two probability hypotheses

Use the ordinary mean-zero co-closed link space \(\mathscr V\) of imaginary quaternions, with counting metrics. Let D be the positive componentwise Laplacian with symbol \(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2\), and put \(\rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|\). Split \(\mathscr V\) orthogonally into S below r, M from r inclusive to R exclusive, H from R inclusive, by \(\rho_\infty\). Write \(A_B=P_B D^{-1/2}\) on any such band B, extended by zero, where \(P_B\) is the orthogonal projector.

For each of the sixteen spatial and temporal wrapping signs use \(U'_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\) with \(g_0=1\) on the signed field. Use the product domain of SEED71qvzxna,
\[
 \begin{split}
  \max_i N_i|a_i|<.55\pi,\qquad b\,{\rm dist}(a,\mathcal C)<\kappa,\qquad
          v=\lambda(z+m+y),\\
 z\in S,\quad m\in M,\quad y\in H,\qquad
 \|\lambda z\|_\infty<\epsilon d,\quad
 \|\lambda m\|_\infty<\lambda R L^J,\quad
 \|\lambda y\|_\infty<c_*R.
 \end{split}                                                        \tag{2}
\]
Here \(\mathcal C\) is the collinear cone. Use fixed sufficiently small \(\kappa,\epsilon,c_*\). The scaled potential at fixed a is \(V(w)=tS_a(\lambda w)-\log J_a(\lambda w)\), with \(J_a\) the absolute full chart Jacobian. Use the two successive negative log integrals
\[
 \Psi(x)=-\log\int_H e^{-V(x+y)}dy,\quad x=z+m,\qquad
 \Phi(z)=-\log\int_M e^{-\Psi(z+m)}dm ,
\]
over the domains in (2). Additive factors independent of the link variables must be retained when comparing angles. The local hypothesis from SEED71qvzxna is
\[
   V''|_H\succeq D/2,\qquad
   cD|_M\preceq\Psi''|_M\preceq C D|_M,\qquad
   cD|_S\preceq\Phi''\preceq C D|_S .                                \tag{3}
\]
We require these bounds throughout the corresponding domains. Also assume that at each admissible fixed angle under the normalized unselected product-domain density in (2), exceeding half **any** of the three link cutoffs has probability at most \(t^{-60}\).

Separately assume with probability at least \(1-t^{-60}\) under the **original** Wilson measure that at least one sign admits (2) with
\[
 \max_i N_i|a_i|\le .54\pi,\quad b\,{\rm dist}(a,\mathcal C)\le\kappa/2,\quad
 \max\left\{\frac{\|\lambda z\|_\infty}{\epsilon d},
 \frac{\|\lambda m\|_\infty}{\lambda R L^J},
 \frac{\|\lambda y\|_\infty}{c_*R}\right\}\le\tfrac12 .             \tag{4}
\]
We only use (4) for the fallback probability.

### 2. Injectivity, inverse and derivative estimates

The controlling quantity on (2) is
\[
   \alpha(v)=b\|\lambda z\|_\infty+
            r^{-1}\|\lambda m\|_\infty+R^{-1}\|\lambda y\|_\infty
       \le \epsilon+\lambda^{0.009}L^J+c_* .                         \tag{5}
\]
In R375 (3) apply the low pairing to S and the high pairing separately to M and H. For each high piece of threshold \(\omega=r,R\), the term with both site frequencies below \(\omega/3\) vanishes. The co-closed skew form is symmetric in the site inputs, so the undifferenced one can always be assigned frequency at least \(\omega/3\), costing at most \(3/\omega\) times the gradient norm. The constant-output estimate uses the same separation with threshold \(\omega\) in the other input.
In particular for two candidate representatives v and \(v'\) in one sign, set \(B_e q=v'_e q-qv_e\). Write \(\partial k=k_x-k_{x+i}\) and \(E_e=k_x-e^{a'_i}k_{x+i}e^{-a_i}\) for their relative pinned frames k. R375 (4)–(6) give
\[
    E_e=(1-e^{-B_e})k_x,\quad
    |E_e-B_e k_x|\le C\alpha_* |E_e|,\quad
    \langle\partial k,E\rangle\ge(1-1.1\pi/4)\|\partial k\|_2^2
\]
with \(\alpha_*=\alpha(v)+\alpha(v')\). The nonconstant part of E costs \(C\|\partial k\|_2\) by ordinary site Poincaré and the angular cap. The constant part costs \(C\alpha_*(\|\partial k\|_2+\|E\|_2)\) by the first pairing. Absorb first to bound \(\|E\|_2\), then the quadratic pairing bounds \(|\langle\partial k,E\rangle|\) by \(C\alpha_*\|\partial k\|_2^2\). This forces k constant and hence pinned to the identity. Both logarithms are unique inside their small balls.

For the differential use the mean-zero gauge velocity \(\xi\), transverse velocity and constant angular columns of R373 (4). Use its notation \(E_0=\mathscr V^\perp,\ P=P_{E_0}\), \(A_e=\operatorname{ad}v_e\) and \(C_e=(A_e/2)\coth(A_e/2)\). On \(f=\partial\xi+c'\), put
\[
   (B_0f)_e=(-\xi_x-\xi_{x+i}+c_i')/2,\quad
   (B_af)_e=-(\operatorname{Ad}(e^{a_i})-I)\xi_{x+i}
                                    +(L_{a_i}-I)c_i',
\]
where \(L_q=(e^{\operatorname{ad}q}-I)/\operatorname{ad}q\) by analytic extension. Factoring the row exponential differentials leaves the complement matrix
\[
      M_a(v)=I_{E_0}+P\big(C-I+A B_0+(C+A/2) B_a\big)|_{E_0}.
\]
At v zero its constant blocks are \(L_{a_i}\), and on nonzero modes the deviation from identity is at most \(1.1\pi/4\), using \(|1-e^{\mathrm i p_i}|\ge4/N_i\) on each nonzero component. Apply R369 (7) separately at r and R to the **linear** term \(P A B_0\) as in (5). The other changes cost \(C(\|v\|_\infty^2+\|v\|_\infty b|a|)\) since \(\|B_a\|\le Cb|a|\). This gives a uniform inverse up to the boundary. Passing to the pinned convention is a fixed determinant factor and a shear restoring constant gauge motion by simultaneous conjugation of a and v.

For \(j_a=\log J_a\), R373 (5) now gives
\[
 \|\nabla_v^2 j_a(v)\|\le C,\quad
 \|\nabla_v^2 j_a(v)-j_0''(0)\|\le C(\|v\|_\infty+|a|)\sqrt L,
 \qquad \sup_i |\partial_{v_i}j_a(v)|\le C .                        \tag{6}
\]
Indeed after bounded inversion the derivative estimates there use the row and column second norms of the original kernels, bounded by the normalized inverse-square sum, and their Hilbert–Schmidt products across one marked multiplication bounded by the square root of the normalized inverse-fourth sum. These are unchanged. The ambient derivatives in (6) use the extension by the displayed complement determinant and local factors \(\det L_v\).

For a unit raw link velocity the mean-zero differential gives
\[
 |\dot a|\le C/\sqrt W,\quad
 \|\dot v\|_2\le C(1+b),\qquad
 \|\partial_a(tS_a(v)-j_a(v))\|\le C W(t+b).                        \tag{7}
\]
For the first two statements invert on \(E_0\) to bound the orthogonal sum \(\partial\xi+\dot a\), then use \(\|\xi\|_2\le C b\|\partial\xi\|_2\) in the remaining columns. The possible extra conjugation in pinned velocities leaves all scalar cutoffs used below unchanged. For the last statement the action has bounded incidence, and the full log determinant trace has dimension \(O(W)\), bounded inverse and angular differential of norm \(C(1+b)\). The other determinant factors in this representation are independent of a.

### 3. The common estimates for observation scales

For a band cutoff \(\omega\) write \(A_{\ge\omega}\) for the inverse square root of D on the upper band in the split being considered, extended by zero. In the first split this is \(A_H\) at R and in the second it is \(A_M\) at r. A subscript hi or lo refers to the upper or lower space in that split. For the two pairs
\[
        (F,\omega)=(V,R),\quad(\Psi,r)
\]
in scaled variables, we claim
\[
 \begin{split}
 F''&\succeq c D-\epsilon_0\,\omega^2 I,\\
 \|A_{\ge\omega}\,\partial_{\rm hi}\partial_{\rm lo}F\|_{\rm op}
                 &\le C\omega .                                    \tag{8}
 \end{split}
\]
Here \(c>0\) is fixed, \(\epsilon_0\) can be taken sufficiently small compared with c and one, and the first line is on the whole space of the respective potential.

For V, set \(q=|a|+\|v\|_\infty\le(c_*+o(1))R\). For any two tests h,k put \(d_h=\|D^{1/2}h\|_2\) and similarly for k. The R404 first-difference bound and (6) give
\[
 |(V''-D)[h,k]|\le C q(d_h\|k\|+\|h\|d_k)
                         +C(q^2+\lambda^2)\|h\|\|k\|.
\]
This follows by moving a cubic difference onto the tests by summation by parts, then using bounded local coefficients at higher orders. Apply Young's inequality for the first assertion of (8). For the second use \(d_h\le 2R\) on a unit lower test and \(k=A_H f\) with \(d_k\le1,\ \|k\|\le R^{-1}\) for unit f. The D term between the bands vanishes.

For \(\Psi\) we use the stronger form
\[
           -o(1)(D+r^2 I)\preceq \Psi''-Q_a
                         \preceq o(1)(D+r^2 I),\qquad Q_a=S_a''(0) . \tag{9}
\]
The comparison \(c_1D\preceq Q_a\preceq C_1D\) is R351 (2) at zero transverse argument. Translation invariance gives no cross block in \(Q_a\). Hence (9) gives the lower bound of (8) and, by testing on \(d_h\le2r,\|h\|=1\) in S and \(k=A_M f\) for unit f, a mixed bound \(o(r)\). Equation (9) follows from SEED71qvzxna (13) and the estimates after its (14) applied also to soft and mixed tests, using \(\lambda R L^C=o(r)\). We include a direct derivation which needs only one-loop precision.

**Proof of (9).** Take expectations over H conditional on \(x=z+m\). Write \(A=A_H,\ G=A^2,\ y=\mu_H+A\chi\) with \(\mu_H=Ey\), and center \(\chi\). Then
\[
  \|\mu_H\|_\infty\lesssim_L \lambda/R^2,\qquad
  \|\,\|y\|_\infty\|_{L^p}\lesssim_{L,p}1,\qquad
  \|w\|_\infty\lesssim_L R,\quad w=x+\mu_H.                            \tag{10}
\]
For completeness, temporarily assume the mean is bounded by one. From (3) and convex exhaustion, \(\chi\) has variance constant at most two also under linear tilts, and the diagonal of G is bounded by the normalized inverse-square sum. The centered coordinates of y have sub-Gaussian tails, so their maximum costs \(O_p(\sqrt L)\) in fixed moment norms. Ordinary integration by parts in H has negligible boundary errors for polynomially bounded tests and derivatives, by inserting the smooth product cutoff of R373 §2 between one half and three quarters of the radius \(c_*R/\lambda\). The exceptional probability costs \(C W e^{-cR^2/\lambda^2}\) and the dimension and derivatives are polynomial. The mean score differs from \(D\mu_H\) by a projected array of maximum norm \(O_L(\lambda+d)\), using (6), the local action Taylor bound, \(P_H Q_a x=0\), the \(O(d)\) change from D in the local quadratic and vanishing of the constant score after projection. Applying G costs \(O_L(R^{-2})\) in maximum norm by R373 §2, a smooth dyadic sum with the sharp rectangular cut of first norm \(O(L^4)\). This closes the hypothesis by continuity from \(x=0\), where translation gives mean zero. This proves (10). Suppress the negligible errors below.

Write \(U_0=\nabla_\chi V-\chi\), differentiating at fixed x and mean. By (6), (10) and bounded local third derivatives,
\[
   \|\,\|\partial_\chi U_0\|_{\rm op}\|_{L^p}
        \lesssim_{L,p} \eta,\qquad \eta=\lambda/R^2 .
\]
Indeed \(\partial_\chi U_0=A(V''-D)A\) on H. The variance bound for linear tests of \(U_0\) therefore gives \({\rm Cov}(U_0)\preceq O_L(\eta^2) I\), and \(EU_0=0\) up to the boundary error. Integration by parts against \(\chi\) gives \(\|E\chi\chi^*-I\|_{\rm op}=O_L(\eta)\).

For a unit h below R let \(T_h=S_0'''(0)[h]\), \(F=A T_h A\) and \(B=\chi^* F\chi\). By R369 (8), \(\|F\|_{\rm HS}\le C\) and
\[
 \left|\tfrac12\operatorname{Tr}(G S_0^{(4)}(0)[h,h])-j_0''(0)[h,h]
                     -\tfrac12\operatorname{Tr}(F^2)\right|
                      \le C(R^2+d_h+d).                            \tag{11}
\]
The proof there is a finite-grid comparison. It applies with R since \(b^{-1}\ll R\). At a normalized external wave k the two internal lengths on retained \(p,p+k\) are comparable by \(\rho_k\le2R\). The whole cubic costs \(C(\rho_p+\rho_{p+k})\) after wave normalization. Removing either small internal frequency costs \(O(R^2)\) by inverse-square summation. The full-slice comparison to the constant wave costs \(O(\rho_k+d)\), by splitting near the singularities and using an integrable inverse-cube first derivative elsewhere. This uses the additive determinant with the original constant columns from R358 and R369. Average in the external spectral weights using Cauchy.

By the variance bound, \({\rm sd}(B)\le C\). Also \({\rm sd}(U_0\cdot F\chi)\lesssim_L\eta\). Indeed its gradient consists of \(F U_0\), controlled by the covariance against the Hilbert–Schmidt operator F, and \((\partial_\chi U_0)^* F\chi\), controlled by Cauchy with the bounded fourth moment of \(\|F\chi\|\). The latter follows rowwise from the linear sub-Gaussian bound. Integrate the divergence of \(F\chi(B-E B)\) to get
\[
 {\rm Var}(B)=2 E\|F\chi\|^2-{\rm Cov}(U_0\cdot F\chi,B)
                    =2\operatorname{Tr} F^2+O_L(\eta).
\]
The gradient in \(\chi\) of
\[
       \lambda^{-1} V'[h]-B/2-\langle A T_h w,\chi\rangle
\]
is \(O_L(\lambda/R)\) in second moment norm. To see this use \(A Q_a h=0\), remove \(A T_h(x+y)\), and bound the remaining changes of the cubic, the local quadratic remainder in the action Hessian and the Jacobian by \(C(d+\lambda(1+\|x+y\|_\infty^2))/R\). By the first difference transferred onto h or \(A f\) as above, \(\|A T_h w\|\le C\|w\|_\infty(1+d_h/R)\). Hence
\[
        {\rm Var}(V'[h])
                  =\tfrac12\lambda^2\operatorname{Tr} F^2
                                        +O_L(\lambda^2 R).
\]
This coarse error is sufficient because \(R=\lambda^{0.01}\) and \(\lambda^2 R/r^2=\lambda^{0.008}\).

In \(E V''[h,h]\) the first-order change is \(O_L(\lambda R d_h+\lambda d R)\) by the same cubic difference with w and the change of angle. In the second-order term replace \(E[(x+y)(x+y)^*]\) entrywise by G at cost \(O_L(R^2+\eta)\) using (10) and the row norms of A. The absolute sum of coefficients is bounded by local incidence and \(\|h\|=1\). The remaining action changes cost \(O_L(\lambda^2 d+\lambda^3)\) by Taylor, and the change in the scaled Jacobian Hessian costs \(O_L(\lambda^3)\) by (6). Consequently
\[
 E V''[h,h]=Q_a[h,h]+\lambda^2\big(\tfrac12
        \operatorname{Tr}(G S_0^{(4)}(0)[h,h])-j_0''(0)[h,h]\big)
                         +O_L(\lambda R d_h+\lambda^2R).
\]
Subtract the score variance using the fixed-domain differentiation identity for \(\Psi''\). With (11) the total error from \(Q_a\) is \(O_L(\lambda R d_h+\lambda^2 R+\lambda^2 d_h)\). Divide by \(d_h^2+r^2\), using \(\lambda R/r=\lambda^{0.009}\), to prove (9).

### 4. Observation histories and the posterior inequality

Use the unscaled link variable v for observations. Start with \(u_0=b\), no observations, and take \(u_k=\max(s,u_{k-1}/2)\) until s is reached. If \(s=b\) take no observations. At step k read
\[
        Z_k=M_k v+\sigma_k G_k,\quad
            \sigma_k=u_k/\sqrt t,\quad
     M_k:\text{ orthonormal real rows on }\rho_\infty<1/u_k
                         \text{ in }\mathscr V .                    \tag{12}
\]
Use every coefficient there exactly once at that step and allow repeated readings in later steps. The \(G_k\) are fresh independent standard real Gaussian vectors. The row dimension \(n_k\) is at most \(C(b/u_k)^4\) by the sine bound on centered frequency indices, including any self-conjugate ones with their real multiplicities. Since all ratios are two except possibly the last, \(\sum n_k\le C(b/s)^4\).

Take the full product-domain law at fixed a, unweighted by selection or labels, and condition on the observations through scale u. At each step the negative log gains \(t\|M_k v-Z_k\|^2/(2u_k^2)\). We claim for this comparison conditional probability \(\eta_a\), uniformly in all outputs,
\[
       \operatorname{Ent}_{\eta_a}(g^2)
                        \le C(u^2/t) E_{\eta_a}|\nabla_v g|^2.       \tag{13}
\]
Here \(\operatorname{Ent}_\eta(g^2)=\int g^2\log(g^2/\int g^2d\eta)d\eta\). We use the convex-domain log-Sobolev inequality after a linear metric change whenever a Hessian is bounded below by a positive constant matrix. As in R397 §3, apply R318 (20) on smooth convex exhaustions of each required product, for example via sublevels of sums of large even powers of all individual Euclidean link lengths divided by their respective radii. Take limits up to null boundaries. When applying the argument to a marginal, keep its full defining integral fixed during this exhaustion.

Here is the lifting step. At the split \((F,\omega)\) suppose no upper frequency has been observed. In unscaled coordinates the conditional upper potential is F at scaled inputs, up to terms independent of the upper variable. By (3) its curvature is at least \(ctD_{\rm hi}\), so
\[
      {\rm Ent}_{\rm hi}(g^2)\le C t^{-1}E_{\rm hi}
           \|A_{\ge\omega}\nabla_{\rm hi}g\|^2
          \le C(t\omega^2)^{-1}E_{\rm hi}|\nabla_{\rm hi}g|^2 .
\]
Let Q be the unscaled derivative of this potential in any unit lower direction p, omitting the conditional normalization. The weighted gradient of Q in the upper space has norm at most \(Ct\omega\) by (8). Applying the first entropy bound to \(e^{lQ/2}\) and integrating the derivative of the centered log moment divided by l bounds that log moment by \(C l^2 t\omega^2\) for either sign. For \(h=(E_{\rm hi}g^2)^{1/2}>0\) apply the entropy inequality to \(g^2/h^2\) and optimize l. This gives
\[
 \begin{split}
  |\operatorname{Cov}_{\rm hi}(g^2,Q)|
       &\le C h\sqrt{t\omega^2\,{\rm Ent}_{\rm hi}(g^2)}
        \le C h(E_{\rm hi}|\nabla_{\rm hi}g|^2)^{1/2},\\
 \partial_p h&=h^{-1} E_{\rm hi}(g\partial_p g)
                    -(2h)^{-1}\operatorname{Cov}_{\rm hi}(g^2,Q).
 \end{split}
\]
The domain is fixed. Taking the supremum over p yields \(|\nabla_{\rm lo} h|^2\le C E_{\rm hi}|\nabla g|^2\), independent of dimension. Approximate the inside square by \(g^2+\delta\) at its zeros. Entropy splits into the average of the conditional entropy and the lower entropy of \(h^2\). Thus when \(u\ge1/\omega\), a lower marginal inequality at cost \(Cu^2/t\) lifts to the same order with an absolute factor.

Apply this argument in the following three ranges.

* For \(u\le1/R\), at least one observation has occurred. Combine (8) for V with the latest precision penalty on all \(\rho_\infty<1/u\). On the orthogonal complement D is at least \(u^{-2}\). Since \(R^2\le u^{-2}\), the total Hessian is at least \(c't/u^2\) in unscaled coordinates. Earlier penalties are positive semidefinite.
* For \(1/R\le u\le1/r\), all observations avoid H, so the potential on S and M is \(\Psi\) with the same penalties. Apply (8) there with \(\omega=r\) and \(r^2\le u^{-2}\) for joint curvature \(c't/u^2\) after the latest penalty, and lift H.
* For \(u\ge1/r\), all observations avoid M and H. The potential on S is \(\Phi\) with the same penalties and (3) gives curvature \(c't/u^2\) as above. At \(u=b\) the ordinary nonconstant spectral minimum suffices without a penalty. Lift M first using \((\Psi,r)\), then H using \((V,R)\).

The cut is strict in (12), so both arguments at either endpoint are valid. The step sequence need not land on a band boundary. These alternatives prove (13).

### 5. Selection and angle bins

For sign image j take a Lipschitz cutoff \(\chi_j\in[0,1]\) supported inside the chart. Multiply the five scalar cutoffs on the two angular and three transverse constraints, each one through (4) and zero starting halfway between its inner and outer bounds. Extend by zero outside the image. The cutoffs are site-gauge invariant since pinning a changed frame induces only a simultaneous conjugation of a and all bands. Smooth inversion on the chart and compact support in it imply Lipschitz regularity at each fixed geometry. Use the successive amplitudes
\[
       s_j=\sin(\pi\chi_j/2)\prod_{i<j}\cos(\pi\chi_i/2),\qquad
       s_\perp=\prod_j\cos(\pi\chi_j/2).
\]
Choose the sign or fallback \(\perp\) given U with probabilities the squares of these amplitudes, summing to one. The fallback probability \(P_\perp\le t^{-60}\) by (4). Also
\[
        \int\Big(\sum_j|d_U s_j|^2+|d_U s_\perp|^2\Big)d\mu
                                                \le C/b^2.          \tag{14}
\]
Indeed the angular cutoff derivatives cost at most \(C b/\sqrt W\le C/b\) by (7). The transverse cutoff derivatives cost at most \(C(1+b)(b+(\lambda R L^J)^{-1}+R^{-1})=O(b^2)\) and are supported at a transition beyond half a cutoff. Integrate the hypothesis following (3) against the actual angle mass of each unselected image, of total mass at most one by injectivity. Then \(O(b^4)t^{-60}=o(b^{-2})\), proving (14) by the finite product rule. There is no rare-angle estimate here.

Record the selected sign together with the angle bin of the actual pinned a in a cubic grid of side \(\ell=t^{-9}\) in twelve real coordinates, or the fallback symbol. Denote this finite record by \(\mathcal D\). Boundary ties have a fixed convention. Its entropy is \(O(L)\). Each relevant bin Q lies fully inside the angle domain by the cutoff margin and \(b\ell=o(1)\). For each positive-probability retained record e let \(\gamma_e\) be the unselected measure from \(\mu\) in that sign chart restricted to Q and the full product of transverse domains. Drop the independent pinned gauge frames. Selection amplitudes and likelihoods depend only on \(a,v\) there by gauge invariance. The auxiliary bins and observations need no gauge invariance. Put
\[
    p_e=\gamma_e(s_j^2),\qquad
    \nu_e=s_j^2\gamma_e/p_e,\qquad
    \omega_e=\gamma_e/\gamma_e(1).
\]
Then \(D_{\rm KL}(\nu_e\Vert\omega_e)\le-\log p_e\) since \(s_j^2\le1\) and \(\gamma_e(1)\le1\).

Use the same channel (12) under both laws. There is no reading at fallback. For the comparison posterior \(\eta\) from \(\omega_e\) through any scale u,
\[
 {\rm Ent}_\eta(g^2)\le C(u^2/t)\int
            \big(|\nabla_v g|^2+W^{-1}|\nabla_a g|^2\big)d\eta .      \tag{15}
\]
Freeze the full potential \(t S_a(v)-j_a(v)\) at the center of Q. Its log weight changes by at most \(C\ell W(t+b)=o(1)\) by (7), as \(b\le C t^{1.00025}\). The likelihoods of the observations at fixed v are unchanged. The frozen posterior is a product of the fixed-angle posterior and uniform probability on Q. The latter has log-Sobolev bound \(C\ell^2\) by the interval inequality and entropy tensorization of R397 §3, and \(W\ell^2=o(t^{-1})\). Tensor with (13), and compare via the two bounded density ratios. Indeed entropy is the infimum over \(c>0\) of the integral of the nonnegative function \(g^2\log(g^2/c)-g^2+c\). This proves (15) with the required angular weight.

### 6. One cost for the history and the final energy

For clarity here is the R397 argument at these parameters. Conditional on each retained record e, let P and Q' denote the output-list laws from \(\nu_e\) and \(\omega_e\) respectively. Use the comparison prediction
\[
      R_k=\sigma_k^{-1}(Z_k-M_k E_{\omega_e}[v\mid Z_{<k}]).
\]
By (15) at the previous scale and the exponential tilt argument, under Q' conditionally on previous outputs
\[
     \log E_{Q'}(e^{p\cdot R_k}\mid Z_{<k})
      \le |p|^2/2+C\frac{u_{k-1}^2}{t\sigma_k^2}|M_k^*p|^2
      \le C'|p|^2 .
\]
Integrate p against independent centered Gaussian of covariance \(2cI\) with small fixed c. The conditional exponential moment of \(c|R_k|^2\) is at most \(e^{C n_k}\). Iterate from the last step. Use data processing \(D_{\rm KL}(P\Vert Q')\le-\log p_e\) and the entropy inequality once on the sum to get
\[
                  E_P\sum_k |R_k|^2\le C(-\log p_e+\sum_k n_k).
\]
At each step the true channel information on its input, which bounds that on I, is at most \((E_P|R_k|^2-n_k)/2\) averaged over preceding histories. This is the expected divergence of the channel given its input from the Gaussian with the comparison mean and the same noise covariance. The fresh noise is independent. The chain rule and average over records yield
\[
          I(I:Z\mid\mathcal D)\le C\big(L+(b/s)^4\big).
\]
There is only one divergence cost per record.

At a retained record and full history use the comparison posterior as common reference for all label divergences. For label i the square root of the conditional density ratio is a scalar times \(s_j\sqrt{f_i}\) on the fixed domain. Indeed if \(l_Z\) is the product of the observation densities at v, the actual joint weight for this record, label and output is \(\pi_i\int s_j^2 f_i l_Z\,d\gamma_e\), and the comparison posterior is proportional to \(l_Z\,d\gamma_e\). The gauge coordinates are independent Haar in both. Integrate (15) at \(u=s\) against the actual weights. The scalar normalizations cancel, and the integral of \(l_Z\) over histories is one. No bin or output likelihood is differentiated. The forward map from metric \(\|dv\|^2+W|da|^2\) to the link space has bounded norm by the exponential derivative and frame isometries.
Consequently the total retained contribution to \(I(I:U\mid\mathcal D,Z)\) is at most
\[
 C(s^2/t)\sum_{j,i}\pi_i\int|d_U(s_j\sqrt{f_i})|^2d\mu
                  \le C(s^2/t)(\bar E+b^{-2}).
\]
Use disjoint bins at fixed sign, (14), \(\sum_i\pi_i f_i=1\), and the sum of squared amplitudes. The same proof uses the empty output list if \(s=b\).

On fallback let \(\sigma_0\) be full product probability Haar and \(q=d\mu/d\sigma_0\). The corresponding contribution is at most \(\sum_i\pi_i{\rm Ent}_{\sigma_0}(s_\perp^2 f_i q)\) by comparison with \(\sigma_0\). R397 (20) gives
\[
 {\rm Ent}_{\sigma_0}(g^2)\le C t^{-1}\int|d_U g|^2d\sigma_0+
                                C W \log t\int g^2d\sigma_0.
\]
This uses only the round heat kernel supremum at time \(1/t\), bounded by \((Ct^{3/2})^{4W}\) by the one-link harmonic sum, and the entropy loss up to that time at most \(4/t\) times the initial square-root energy by convolution and Cauchy. Since \(|d_U\log q|^2\le C W t^2\), the fallback cost is at most
\[
       C t^{-1}(\bar E+b^{-2})+ C W(t+\log t)t^{-60}.
\]
Thus even energy concentrated on this exceptional set is paid. Add the entropy of \(\mathcal D\), the conditional output information and these two residual terms to bound \(I(I:U)\), proving (1).

## Scope and review

**Open inputs.** The fixed-angle assumptions in (3) and the tail hypothesis require the separate SEED71qvzxna analysis. Hypothesis (4) is a statement about the original Wilson probability. A typical representative in an unselected chart need not give (4). No extrapolation to \(b\) exponential in t, physical spectral inequality or continuum mass gap is obtained here.

**Checks.** The two thresholds in (5) enter through separate linear terms. The order in which the bands are integrated matters in (8) and (13). In (15) the log-Sobolev comparison uses the full unselected law before the divergence of a retained record is charged.
