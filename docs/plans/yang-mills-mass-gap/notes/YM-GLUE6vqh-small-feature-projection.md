# YM-GLUE6vqh. Small-feature certificate with an actual scalar residual budget

## Result

For the isolated diagonal source/shell channel of GLUE6lq, a low-dimensional source feature test can be promoted to a **full-space sufficient upper bound** using a scalar Hilbert–Schmidt residual budget. It need not construct the dense feature Gram of GLUE6vqt. For a projection of the source onto chosen features and any trial matrix \(M\), the resulting exact bound takes the form
\[
 r^2\le \theta+H-
       [2\operatorname{Tr}(M^TC)-\operatorname{Tr}(M^TBMC)],
              \qquad C\preceq\theta B,                         \tag{1}
\]
with just the low-dimensional source and explained covariances \(B,C\) and the scalar full trace \(H\). The scalar trace admits a uniform quadratic upper expression on each two-exterior mixture interval using four cross integrals. A residual trace-power alternative and a harmonic tail using the hidden color geometry are included.

This is a storage reduction and a concrete sufficient sign criterion, conditional on certifying scalar Wilson integrals and small covariance matrices. It does not establish a benchmark sign or the speed of computing those integrals. **Prospective analytic result, pending independent review.** Uses GLUE6lq (ec33d3cf7), GLUE6v (c020530c5), GLUE6vq (93d78a5ee), total-spin tail analysis 9c9cf1565, and the finite PSD pair certificate a5759fa92 (review 718cf17ea).

## 1. Actual source and shell measures

Use the four-link sufficient statistic \(D\) of GLUE6lq. For fixed common pins \(z\), write \(A=A_z\) for its normalized source-only law, \(F_y(D)\) for the positive integrated hidden kernel with four normalized shared factors, \(J_y=\int A(dD)F_y(D)>0\), and \(\ell_y(D)=F_y(D)/J_y\). The full conditional source channel factors through \(D\), so its maximal correlation is exactly that on \(D\), as in GLUE6vq.

For exterior \(e\), let \(\lambda_e(dy)=Z_B(y)W_{z,e}(y)\,dy/N_e\), where \(N_e=\int J_y Z_B(y)W_{z,e}(y)\,dy\). Thus the normalized shell law is \(\nu_e=J_y\lambda_e\). The positive measure \(\lambda_e\) need not itself be a probability. For an exterior mixture \(\alpha\) define
\[
 \lambda=\int\lambda_e\,\alpha(de),\quad
 \nu=J_y\lambda,\quad
 d(D)=\int F_y(D)\lambda(dy),\quad
 \mu(dD)=A(dD)d(D).
\]
These are the actual smoothed prior and source marginal, with \(\int J_y\lambda(dy)=\int d\,dA=1\). No renormalized prior is substituted. At fixed mesh all quantities have the strictly positive bounds from GLUE6lq and GLUE6v. For example \(C_*= [Z_\mathrm{tilt}(6\beta)/Z_\mathrm{tilt}(4\beta)]^4\) satisfies
\(C_*^{-1}\le\ell_y(D),d(D)\le C_*\).

Define the centered row
\[
 g_y(D)=\frac{\ell_y(D)}{d(D)}-1,\qquad
 Tf(y)=\langle g_y,f\rangle_\mu .
\]
Each row has source mean zero and the row family has shell mean zero, so \(T\) is the centered conditional expectation. Its squared norm is \(r^2\) and it is Hilbert–Schmidt. Its full squared Hilbert–Schmidt norm is the scalar
\[
 H=\int\nu(dy)\|g_y\|_\mu^2
    =\int\lambda(dy)\int A(dD)\frac{F_y(D)^2}{J_y d(D)}-1.       \tag{2}
\]
The cancellation of one \(J_y\) comes from the actual shell mass \(\nu=J_y\lambda\). It would be invalid to replace \(\lambda\) by a normalized exterior Haar average.

## 2. Orthogonal projection plus a nonnegative residual

Choose any real finite feature vector \(\phi(D)\in\mathbb R^p\), for instance the low-degree product harmonics with the constant removed. Put
\[
 \begin{split}
 m&=E_\mu\phi,\quad \psi=\phi-m,\quad B=E_\mu\psi\psi^T,\\
 c_y&=E_{p_y}\phi-m,\quad C=E_\nu c_yc_y^T,\quad
                p_y(dD)=A(dD)\ell_y(D).
 \end{split}
\]
The orthogonal projection \(P\) in \(L^2(\mu)\) onto the span of the feature coordinates \(\psi\) is meaningful even with dependent features. The retained operator satisfies \(\|TP\|^2\le\theta\) exactly when \(C\preceq\theta B\), by evaluating variance on each feature linear combination. A null direction of \(B\) represents the zero function and is also annihilated by \(C\).

The projection of \(g_y\) onto the feature span has squared norm \(c_y^T B^\dagger c_y\), where the pseudoinverse is on the range of \(B\). Therefore the retained trace is \(\operatorname{Tr}(B^\dagger C)\). Decompose \(TT^*=TPT^*+T(1-P)T^*\), a sum of positive operators since \(P\) is orthogonal. The tail norm is bounded by the tail trace, yielding
\[
               r^2\le\theta+H-\operatorname{Tr}(B^\dagger C).    \tag{3}
\]
This bound includes **every** source test, so there is no unsupported feature restriction. It can be useful when the trace is substantially carried by modes whose retained norm is already small.

A computable lower bound on the retained trace needs no pseudoinverse. For any real trial matrix \(M\), the projection's least-squares identity gives
\[
 c_y^TB^\dagger c_y
     =\sup_w (2w^Tc_y-w^TBw)
     \ge 2c_y^T M^T c_y - c_y^T M^TBM c_y .
\]
Here \(c_y\) lies in the range of \(B\). The inequality follows by completing the square and holds for any trial, singular or nonsingular. Integrating gives
\[
       L_M:=2\operatorname{Tr}(M^T C)-\operatorname{Tr}(M^TBMC)
             \le\operatorname{Tr}(B^\dagger C).
\]
Consequently (1) follows. A small positive retained sign by itself remains insufficient. A certified scalar upper \(H^+\ge H\) and the numerical margin \(\theta+H^+-L_M<1/2\), uniformly over the required family, would suffice for \(\bar q<1\).

## 3. Quadratic shell-mixture trace upper and finite all-weight signs

Fix a pair of exterior assignments \(e,e'\). By GLUE6v's sharp two-exterior result it suffices to search pair mixtures and weights; no independence of the laws within the two exteriors is assumed. For \(v\in[0,1]\) put \(\lambda_v=(1-v)\lambda_e+v\lambda_{e'}\), and let \(d_v\) be the corresponding source density. The positive function
\[
                   A_v(D)=\int\lambda_v(dy)\frac{F_y(D)^2}{J_y}
\]
and \(d_v\) are both affine in \(v\), with \(H(v)+1=\int A(dD)A_v(D)/d_v(D)\).

Take any interval \([a,b]\) in the mixture-weight domain with \(a<b\), and put \(t=(v-a)/(b-a)\). Convexity of the positive reciprocal yields
\[
       H(v)+1\le
         (1-t)^2 Q_{aa}+t(1-t)(Q_{ab}+Q_{ba})+t^2 Q_{bb},
       \qquad Q_{ij}=\int A(dD) A_i(D)/d_j(D).                 \tag{4}
\]
Both mixed integrals in (4) are needed. This is a quadratic upper polynomial on the segment using four fixed scalar integrals, not a numerical search over weights. Any certified upper intervals for the four positive integrals can be used, since all four signs in the convex combination of cross terms are nonnegative.

This family of upper polynomials converges uniformly to \(H(v)+1\) on finer subdivisions. The exact relative reciprocal excess is
\[
     d_v\left[(1-t)/d_a+t/d_b-1/d_v\right]
              =t(1-t)\frac{(d_a-d_b)^2}{d_a d_b}.
\]
The right side is bounded by \((b-a)^2(C_*-C_*^{-1})^2 C_*^2/4\). Also \(A_v=E_{\nu_v}[\ell_y^2]\le C_* d_v\), hence \(H(v)+1\le C_*\). These inequalities supply an explicit uniform absolute approximation error for (4), without expanding \(1/d_v\) in powers of \(v\).

For the ordinary source feature vector \(\phi\), the feature mean \(m_v\) is affine in the exterior weight. Both raw second moments \(E_{\mu_v}\phi\phi^T\) and \(E_{\nu_v}(E_{p_y}\phi)(E_{p_y}\phi)^T\) are affine because the actual conditional row laws are independent of the exterior. Hence \(B_v,C_v\) are quadratic, each with the same between-exterior covariance term. In particular
\[
 \theta B_v-C_v=(1-v)(\theta B_e-C_e)+v(\theta B_{e'}-C_{e'})
     -(1-\theta)v(1-v)(m_e-m_{e'})(m_e-m_{e'})^T .
\]
For \(0\le\theta<1\) this is exactly a positive-endpoint pair matrix minus a nonnegative rank-one correction, of the type covered by the finite PSD sign certificate a5759fa92. Here the multiplier \(1-\theta\) is carried in the determinant correction, without any irrational square root. This finite test only certifies the retained features; (3) supplies the full-space correction.

Choose constant trial matrices \(M\) (possibly independently for different intervals). Then \(L_M(v)\) is polynomial of degree at most four. For each interval the matrix sign and the strict scalar sign
\[
                 \theta+H^+(v)-L_M(v)<1/2                      \tag{5}
\]
may therefore be tested by finite polynomial signs, rather than sampling \(v\). For rational moment data the scalar and matrix certificate methods in the accepted finite PSD work apply, including tangencies. With nontrivial coefficient error intervals those errors must be charged. For example Loewner bounds \(B^-\preceq B\preceq B^+\), \(C^-\preceq C\preceq C^+\) yield a sufficient retained sign using \(\theta B^- -C^+\). With a symmetric positive semidefinite trial \(M\), a lower bound on \(L_M\) is \(2\operatorname{Tr}(MC^-)-\operatorname{Tr}(M B^+ M C^+)\). This follows by trace monotonicity against positive matrices, including \(C\succeq0\). Non-symmetric trial matrices can instead be handled by signed scalar error bounds.

All identities above hold for the actual positive shared kernel, without replacing it by a harmonic truncation. If using the positive approximate row family of GLUE6vq in these tests instead, one must replace the exterior normalizers and transport the mixtures as in that note, and use its smaller threshold \(1-R/2\) or its angular variant in place of the target \(1/2\). When evaluating certified integral bounds for the exact kernel, there is no such approximation of the prior.

## 4. A positive two-shell tail norm, without a projection inverse

If the tail trace in (3) is large because many small orthogonal modes contribute, a stronger scalar tail upper may use a trace power. Define trial row residuals
\[
     \widetilde g_y=g_y-(M c_y)^T\psi .
\]
Their operator \(\widetilde T\) on the source Hilbert space satisfies \(T(1-P)=\widetilde T(1-P)\); the trial feature term vanishes on the orthogonal complement. Hence \(\|T(1-P)\|^2\le\|\widetilde T\widetilde T^*\|\). Its Hilbert–Schmidt bound is a positive squared kernel integral on two shell draws.

Write \(U_y=\int A(dD)\phi(D)F_y(D)\), \(w_y=U_y-J_y m\), and \(D_M=M+M^T-M^TBM\). Then
\[
 \widetilde K_M(y,y')
      =\int A(dD)\frac{F_y(D)F_{y'}(D)}{d(D)}
           -J_yJ_{y'}-w_y^TD_Mw_{y'}
]
satisfies \(\langle\widetilde g_y,\widetilde g_{y'}\rangle_\mu
=\widetilde K_M(y,y')/(J_yJ_{y'})\), by expanding the two residuals. This gives
\[
       \|T(1-P)\|^2\le
          \left[\int\lambda(dy)\lambda(dy')
                   \frac{\widetilde K_M(y,y')^2}{J_y J_{y'}}\right]^{1/2}.
                                                                    \tag{6}
\]
Again exactly one reciprocal per shell draw remains. In particular the positive diagonal trace also gives the budget in (1) as \(H-L_M=\int\lambda(dy)\widetilde K_M(y,y)/J_y\). It can be evaluated as the integral of the squared trial residual rather than as a subtraction of certified traces. The squared scalar in (6) can be bounded by interval methods even when the overlap itself is signed. Higher cyclic trace powers exist, though for odd cycle products the signs must be retained or explicitly overbounded. Formula (6) avoids such signed products and any matrix inverse. It can be compared with the trace budget in (1) to use whichever upper is smaller.

## 5. Alternative tail budget using actual color-conditioned harmonics

A second option aligns the small retained space with the proof of the total-spin cutoff. Let \(F_y^{[N]}(D)=b_N(y)^T\Phi_N(D)\) be the hidden-integrated total-degree harmonic sum at a low degree \(N\), and use centered **weighted** features
\[
            \psi(D)=\Phi_N(D)/d(D)-E_A\Phi_N
]
for the projection \(P\). Here the constant harmonic may become a nonconstant centered feature, since \(d\) varies. All priors and denominators remain exact. The Gram of these features is \(E_A[\Phi_N\Phi_N^T/d]-(E_A\Phi_N)(E_A\Phi_N)^T\), with the second term from the source-centering projection. This is a small matrix at low \(N\).

Indeed put \(d_N=\int\lambda(dy)F_y^{[N]}\) and \(e_y=(F_y-F_y^{[N]})/J_y\). The function \((F_y^{[N]}/J_y-d_N)/d\), centered further under \(\mu\), lies in the retained span. Thus by orthogonal projection minimization and source centering,
\[
 \begin{split}
  \operatorname{Tr}[T(1-P)T^*]
  &\le \int A(dD)\frac{\operatorname{Var}_\nu(e_y(D))}{d(D)}\\
  &\le \int\lambda(dy)\int A(dD)
              \frac{(F_y-F_y^{[N]})^2}{J_y d(D)} .              \tag{7}
 \end{split}
\]
The first inequality subtracts the exact shell mean of the discarded numerator. It needs no assumption on positivity of the retained approximant. Unlike a uniform relative tail estimate, (7) is an actual-law mean square with the correct denominators.

The exact hidden four-cycle permits a positive upper on the last integrand that uses only **one** draw of the uneliminated hidden variables. Let
\(P_\beta(D,\Xi)=\prod_i K_\beta(D_i\cdot\Xi_i)\)
and \(P_N\) its raw total-degree character sum. Condition under the true hidden-only law \(B_{z,y}\) on the 12 other hidden links and one transverse color. For either choice of integrated opposite pair \(\mathcal B\), denote
\[
             \Delta_{\mathcal B}
               =E_{B_{z,y}}[P_\beta-P_N\mid\text{remaining links}].
\]
The exact first term is the product of the two unintegrated shared factors and, for each integrated link with transported field \(S_i\), the factor
\[
    \frac{Z_\mathrm{tilt}(|S_i+\beta D_i|)}
         {Z_\mathrm{tilt}(|S_i|)Z_\mathrm{tilt}(\beta)} .
\]
The exact conditional expectation of the retained character sum is obtained by replacing the character on that link by \(\rho_j(|S_i|)U_j(D_i\cdot S_i/|S_i|)\), with the Haar limit at zero field. The two opposite links are conditionally independent, as proved in GLUE6vqt. Hence conditional Jensen gives the positive bound
\[
       (F_y-F_y^{[N]})^2
            \le E_{B_{z,y}}[\Delta_{\mathcal B}^2]               \tag{8}
\]
for either color. The expectation in (8) uses the marginal of the actual remaining hidden variables, including the two eliminated tilt normalizers. The entire square of the conditional residual is used, preserving cancellation among character terms before squaring. It is not a claim that independent conditional integrations of *both* colors can be multiplied.

Equations (7)–(8) can replace the residual trace subtraction by an actual positive tail integral and still be added to the retained norm bound. For \(N=2\) or 3 the conditional retained sum contains only \(\binom{N+4}{4}=15\) or 35 spin multi-indices, respectively. No high-spin coefficient matrix needs to be enumerated for that scalar tail. The cost of the remaining 14-link hidden integration and the other source and shell integrals is separate. The weighted projection depends on \(d\), so its retained Gram no longer has the simple quadratic weight dependence of §3.

## 6. Feasibility and required scalar certificates

Low-degree ordinary harmonic source features are small enough to store as dense matrices. Through total twice-spin 2 there are 149 features including the constant, and hence 148 ordinary features after removing it, with 11,026 entries per symmetric matrix. Through degree 3 the corresponding counts are 901 and 900, with 405,450 entries per symmetric matrix. These are storage counts, not estimates of the time to integrate their entries. In a direct replica representation the squared numerator of the scalar trace uses two hidden copies, each with 14 links after the exact opposite-color integration. Together with the full 64-link source action and 48-link shell this is 140 quaternion variables (420 real coordinates on the group manifolds) before paying the nested denominators. A brute-force grid of that integral is not thereby feasible. Unlike the multi-billion total-degree truncation features of GLUE6vqt, the low-order scheme uses only small retained matrices and the scalar trace/residual bounds. Neither a small retained norm nor a small true tail follows merely from the low feature count.

For a rigorous scalar integration design one may equivalently absorb the hidden-only partition mass into \(\widetilde F_y=Z_B(y)F_y\), \(\widetilde J_y=Z_B(y)J_y\), and use \(\widetilde\lambda_e=W_{z,e}dy/N_e\). All preceding expressions then agree after cancellation. The hidden integral now has an unnormalized Wilson density, and its only shell-dependent denominator in the trace (2) is the joint partition \(\widetilde J_y\). Both \(\widetilde J_y\) and \(d\) have uniform positive finite bounds at the fixed coupling and pin domain. Reciprocal polynomial lower and upper bounds as in GLUE6vq can be applied to each scalar denominator. Products and powers of the unnormalized partition functions can be treated as replica integrals with shared shell or source arguments.

In principle product integrals of the resulting polynomial approximations to the finite Wilson actions can be reduced by the exact Cartesian sphere moments. For example the moment of a degree-\(2k\) even monomial in coordinates on SU(2) is \(\prod_{i=0}^3(2k_i)!/[2^{2k}\prod_i k_i! (k+1)!]\) with \(k=\sum_i k_i\); odd-coordinate powers integrate to zero. All finite exponential and reciprocal approximation charges must be propagated through signed coefficients with absolute or interval errors, including partition normalizers and chosen feature moments. No cancellation of such errors or polynomial-degree feasibility is assumed. For the shell-pair squared integral (6), replicate integrations must retain its exact square or a certified scalar upper. This procedure needs no array indexed by the entire harmonic Gram. It can nevertheless have substantial integration and replica degree costs. No run or implementation has been registered here.

These reductions furnish computable sufficient sign tests *if* their low-order moment and scalar error inputs are certified on the prescribed pin domain. Neither positive benchmark signs, certified scalar integral approximations, a practical runtime, nor a joint path moment has been obtained. The comparison concerns the single smoothed singleton cost only.
