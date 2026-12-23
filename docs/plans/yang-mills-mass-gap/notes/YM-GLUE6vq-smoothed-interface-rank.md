# YM-GLUE6vq. Finite-rank smoothed separator test at the isolated diagonal

## Result

Combine the four-link sufficient statistic and harmonic approximation of GLUE6lq (ec33d3cf7) with the Wilson-smoothed separator prior of GLUE6v (c020530c5). The correct approximation changes both the conditional rows and their exterior-normalized prior weights. Transporting the exterior mixture by its corresponding partition masses preserves the two-exterior reduction and gives the relative odds bound
\[
          R^{-1}(1+\bar q^{,J})\le 1+\bar q
                              \le R(1+\bar q^{,J}),             \tag{1}
\]
where \(R=((1+\eta)/(1-\eta))^4\) and \(\eta=1/1000\) is available with the degree-10 shared-interface harmonic truncation at \(\beta=11949/5000\).

The squared maximal correlation for each finite-interface smoothed prior is an exact finite positive matrix norm. Positive reciprocal-series upper enclosures give sufficient signed matrix tests, without assuming the source or separator moment matrices are invertible. The strict threshold for the singleton budget \(\bar q<1\) is given below with the approximation error included. No physical sign or uniform benchmark bound has been obtained.

**Prospective analytic result, pending independent review.** All statements are for the fixed isolated diagonal geometry of GLUE6li/GLUE6lq, not a dense mask or a path-product conclusion.

## 1. The exterior normalizer is part of the approximation

Fix the common pins \(z\). Let \(D\) denote the four-link source statistic of GLUE6lq, and \(A=A_z\) its normalized source-only distribution. The conditional source-only law of the remaining source links given \(D\) is fixed and independent of the separator. It is therefore enough to use \(D\) throughout conditional expectation and maximal correlation. Namely, replacing a full-source test by its conditional expectation given \(D\) preserves its shell prediction and can only decrease its variance. Conversely every test of \(D\) is already a full-source test.

Use the normalized interface factor \(K_\beta=e^{\beta s}/Z_\mathrm{tilt}(\beta)\), where \(Z_\mathrm{tilt}(\beta)=\int e^{\beta\operatorname{Re} U}\,dU\). Define
\[
 F_y(D)=\int B_{z,y}(d\Xi)\prod_{i=1}^4K_\beta(D_i\cdot\Xi_i),
 \quad J_y=\int A(dD)F_y(D),\quad \ell_y=F_y/J_y,
\]
where \(B_{z,y}\) is the normalized hidden-only distribution. Write \(Z_B(y)\) for its full hidden-only normalizer before integration, and \(Z_A\) for the source-only normalizer. These normalizers use the actual 56 and 188 plaquette terms, respectively. In the notation of GLUE6v the partition mass is
\[
     Z_z(y)=Z_A Z_B(y) Z_\mathrm{tilt}(\beta)^4 J_y.
\]
For an exterior assignment \(e\) put \(\lambda_e(dy)=Z_B(y)W_{z,e}(y)\,dy\); this is a positive finite measure, not a probability law. The factor \(W_{z,e}\) includes all shell-only terms as in GLUE6v (1). The actual conditional shell prior and reduced source/shell joint law are
\[
 \begin{split}
    \nu_e(dy)&=\frac{J_y\lambda_e(dy)}{N_e},\quad
       N_e=\int J_y\lambda_e(dy),\\
    P_e(dD,dy)&=A(dD)\ell_y(D)\nu_e(dy).
 \end{split}                                                     \tag{2}
\]
The inactive separator coordinates can still enter \(W_{z,e}\), and are fully retained in (2).

Use the strictly positive harmonic approximation \(K_J\) from GLUE6lq, retaining the same overall factor \(Z_\mathrm{tilt}(\beta)^4\) in the replaced shared action. Define \(F_y^J,J_y^J,\ell_y^J,N_e^J,\nu_e^J,P_e^J\) by these same formulas with the four interface factors replaced. In particular \(A,B_{z,y},Z_B,W_{z,e}\) remain the actual distributions or factors from the separate source, hidden and shell actions. Define
\[
 \kappa(D,y)=F_y^J(D)/F_y(D),\qquad
 k(y)=J_y^J/J_y,\qquad s_e=N_e^J/N_e=E_{\nu_e}k.
\]
Because of the relative bound on each shared factor, all three quantities lie in \([l,u]\), with \(l=(1-\eta)^4\), \(u=(1+\eta)^4\) and \(R=u/l\). Equation (2) gives the exact transport identities
\[
     \nu_e^J=\frac{k}{s_e}\nu_e,qquad
     \ell_y^J=\frac{\kappa}{k}\ell_y,qquad
     P_e^J=\frac{\kappa}{s_e}P_e.                                \tag{3}
\]
The same \(\kappa(D,y)\) applies to every exterior. In particular the hidden normalization and both uses of the shared-action partition mass are accounted for. Replacing rows while holding the actual \(\nu_e\) fixed would not produce the conditional joint law of this approximation.

For a given (possibly true-history) mixing law \(\alpha\) of exteriors put \(P_\alpha=\int P_e\,\alpha(de)\). Its determined transported mixing law and joint distribution are
\[
     \alpha^J(de)=\frac{s_e\alpha(de)}{\int s_{e'}\alpha(de')},
     \qquad
     P^J_{\alpha^J}=\frac{\kappa}{\int s_e\alpha(de)}P_\alpha .   \tag{4}
\]
This reweighting is a bijection on probability measures of exteriors (inverse with weights \(s_e^{-1}\)) and preserves supports, including the cardinality of a two-exterior mixture. No independence of the exterior and shell is assumed. Equation (4) transports the actual mixture, while the uniform comparison subsequently maximizes over all allowable mixtures as in GLUE6v.

## 2. Relative variance error for arbitrary smoothed priors

For a joint distribution \(P\) of the source \(D\) and shell \(Y\), set
\[
 V_P(f)=\inf_c E_P|f(D)-c|^2,\quad
 U_P(f)=\inf_g E_P|f(D)-g(Y)|^2 .
\]
The second infimum is the conditional prediction error with the whole shell observed. The squared maximal correlation satisfies \(1-r(P)^2=\inf_{f:\,V_P(f)>0}U_P(f)/V_P(f)\). This is the usual total-variance identity on the two marginal probability spaces.

In (4), write \(s=\int s_e\alpha(de)\). Both infima for \(P^J_{\alpha^J}\), multiplied by \(s\), lie between \(l\) and \(u\) times the corresponding infimum for \(P_\alpha\). This follows directly from \(sP^J_{\alpha^J}=\kappa P_\alpha\). Thus
\[
 R^{-1}(1-r(P_\alpha)^2)
       \le 1-r(P^J_{\alpha^J})^2
       \le R(1-r(P_\alpha)^2).
\]
All marginals here have comparable strictly positive densities, with the same spaces of square-integrable functions. Taking reciprocal residual fractions and then maximizing over the exterior mixtures using the bijection (4) proves (1). If instead the numerical weights \(\alpha\) are held fixed between the two separately normalized exterior families, (3) bounds their joint density ratio in \([R^{-1},R]\). The same argument costs \(R^2\) in (1) in that case. The stronger factor \(R\) from (4) is available for the GLUE6v convex hull and for a specified mixture whose weights are transported rather than discarded.

There is also a useful angular variant. Let \(\tau=(R-1)/(R+1)\). For a pair of observables \(f(D),g(Y)\) of unit variance and correlation \(c\ge0\) under \(P_\alpha\), apply the constant-center variance comparison to \(f+g\) and \(f-g\). Their variance ratio under \(P^J_{\alpha^J}\) is bounded above by \(R(1-c)/(1+c)\). Polarization and the arithmetic-geometric mean bound on the two variances then imply a correlation at least \((c-\tau)/(1-c\tau)\) when \(c>\tau\). Taking the supremum over the two observables gives
\[
         r(P_\alpha)\le
         \frac{r(P^J_{\alpha^J})+\tau}
              {1+\tau r(P^J_{\alpha^J})}.                       \tag{5}
\]
This also holds when the true correlation is at most \(\tau\). The proof uses no norm bound on the observables.

## 3. Exact finite-rank centered operator

Choose a real coordinate polynomial feature vector \(\Phi(D)\) containing a constant and all features needed by the product of four degree-\(J\) harmonic factors. Let
\[
  F_y^J(D)=b(y)^T\Phi(D),\qquad
  m=\int A(dD)\Phi(D),\qquad
  a(y)=b(y)/(m^Tb(y)).
\]
Then \(J_y^J=m^Tb(y)>0\), \(\ell_y^J=a(y)^T\Phi(D)\), and \(a(y)^Tm=1\). A redundant polynomial feature list is allowed. For any mixture \(\nu=\int\nu_e^J\,\alpha(de)\) of the truncated but separately normalized shell priors, let
\[
    \bar a=E_\nu a,\qquad S=\operatorname{Cov}_\nu(a),\qquad
    d(D)=\bar a^T\Phi(D)>0.
\]
The source marginal is \(\mu(dD)=A(dD)d(D)\). Its centered conditional expectation operator to \(L^2(\nu)\), extended by zero on constants, has kernel
\[
             \frac{(a(y)-\bar a)^T\Phi(D)}{d(D)} .
\]
Indeed the conditional expectation minus the full source mean equals \((a(y)-\bar a)^T\int A(dD)\Phi(D)f(D)\), which has mean zero under \(\nu\) and vanishes on constants by the row normalization. Factor this operator as the map \(f\mapsto\int A\Phi f\) to coefficient vectors, followed by the map \(v\mapsto(a-\bar a)^T v\). The product of the first map with its adjoint is
\[
                     G(\bar a)=\int A(dD)\frac{\Phi(D)\Phi(D)^T}{d(D)},
\]
and the adjoint product of the second is \(S\). Consequently
\[
              r_J(\nu)^2=\lambda_{\max}(S^{1/2}G(\bar a)S^{1/2}). \tag{6}
\]
This is an exact finite-rank spectral representation, including singular moments or linearly dependent polynomial features; no truncation of the source function space beyond the shared-interface approximation was introduced.

The first and second coefficient moments of a single exterior are exactly
\[
 \begin{split}
 a_e&=E_{\nu_e^J}a
       =\frac{\int\lambda_e(dy)b(y)}{N_e^J},\\
 M_e&=E_{\nu_e^J}aa^T
       =\frac{1}{N_e^J}\int\lambda_e(dy)
                         \frac{b(y)b(y)^T}{J_y^J},\\
 S_e&=M_e-a_ea_e^T .
 \end{split}                                                     \tag{7}
\]
One shared-action partition denominator cancels in the first moment and exactly one remains in the second. Both moments use the entire shell weight \(\lambda_e\) and the same exterior partition normalizer.

For a two-exterior mixture of \(\nu_e^J,\nu_{e'}^J\) with weights \(1-v,v\),
\[
 \begin{split}
   \bar a&=(1-v)a_e+va_{e'},\\
   S&=(1-v)S_e+vS_{e'}+
          v(1-v)(a_e-a_{e'})(a_e-a_{e'})^T .
 \end{split}                                                     \tag{8}
\]
In particular the between-exterior term cannot be omitted. The sharp two-exterior argument of GLUE6v §2 uses only normalized positive row laws and their mixtures, so applies verbatim to these positive finite-interface families. This proves that it suffices to bound (6) for all pairs and weights in (8) at fixed \(z\), then to take a uniform bound over \(z\) for the desired singleton budget.

## 4. Loewner enclosures without an inverse spectral truncation

The reciprocal appearing in each Gram matrix has a positive uniform lower and upper bound. For \(d(D)\) in (6), GLUE6lq (5), (8) give
\[
        H^{-1}\le d(D)\le H,\qquad
        H=R[Z_\mathrm{tilt}(6\beta)/Z_\mathrm{tilt}(4\beta)]^4.
\]
For \(J_y^J\) in (7), write \(m_\pm=Z_\mathrm{tilt}((5\pm1)\beta)/Z_\mathrm{tilt}(5\beta)\). Valid bounds are
\[
 j_-=l[m_-/Z_\mathrm{tilt}(\beta)]^4
       \le J_y^J\le
 j_+=u[m_+/Z_\mathrm{tilt}(\beta)]^4 .
\]
Both follow by conditional integration of the five-staple fields and the interface relative truncation. They may be replaced by any better certified positive bounds.

For a scalar denominator \(t\in[t_-,t_+]\), \(t_->0\), put
\[
 L_N(t)=t_+^{-1}\sum_{n=0}^N(1-t/t_+)^n,\qquad r_0=1-t_-/t_+ .
\]
Then \(0\le t^{-1}-L_N(t)=(1-t/t_+)^{N+1}/t\le r_0^{N+1}/t_-\). For a positive integration measure and a real vector \(\psi\), this gives
\[
 \begin{split}
 B_N^-&=\int\psi\psi^T L_N(t)\ \preceq           B=\int\psi\psi^T/t\ \preceq           B_N^+=B_N^-+\frac{r_0^{N+1}}{t_-}\int\psi\psi^T,\\
 B&\preceq B_N^-/(1-r_0^{N+1}).
 \end{split}                                                     \tag{9}
\]
All the comparisons are Loewner comparisons, since the scalar integrands multiply positive rank-one matrices. In particular the first series is a *lower* approximation; it must not be used alone for a sufficient upper bound on the angle.

Apply (9) with \(\psi=\Phi\), measure \(A\), \(t=d\) for (6), to obtain \(G^+\succeq G\). Its coefficients are ordinary finite moments of the actual \(A\) since \(d(D)\) is a finite polynomial in the features. Apply the same construction with \(\psi=b(y)\), \(t=J_y^J\), measure \(\lambda_e/N_e^J\) for (7). This gives an upper enclosure \(M_e^+\succeq M_e\), hence \(S_e^+=M_e^+-a_ea_e^T\succeq S_e\succeq0\) when using the exact mean. Insert the latter upper covariances in (8), keeping its exact between-exterior term and mean, to obtain \(S^+\succeq S\). These are finitely many integrals of powers of the corresponding finite-interface coefficient expressions under their actual source and shell weights; the argument does not supply numerical intervals for them. If approximating the means or normalizers separately, their errors must also be charged in these Loewner enclosures.

Since the finite positive matrix norm in (6) increases in either positive argument (exchange the roles by the equality of the two Gram spectra), it is at most \(\lambda_{\max}((S^+)^{1/2}G^+(S^+)^{1/2})\). A sufficient signed matrix test avoiding square roots or inverses is
\[
                         G^+ S^+ G^+\preceq\theta G^+.           \tag{10}
\]
Indeed for any \(G^+\succeq0\) the inequality is equivalent, by testing on the range of \((G^+)^{1/2}\), to \((G^+)^{1/2}S^+(G^+)^{1/2}\preceq\theta I\). The latter matrix vanishes on the kernel of \(G^+\), so for \(\theta\ge0\) the equivalence holds even if the coefficient features are redundant. At uniform \(\theta<1\), every pair and exterior mixture has \(r_J^2\le\theta\) by (6)–(10). Equations (1) and (5) supply two sufficient ways of paying the shared-interface approximation for the singleton budget:
\[
 \begin{split}
 &\theta < 1-R/2,\
 &\text{or}\qquad
 \sqrt\theta < \frac{1/\sqrt2-\tau}{1-\tau/\sqrt2}
                  \quad(\tau<1/\sqrt2).
 \end{split}                                                     \tag{11}
\]
The first follows from \(1+\bar q\le R/(1-\theta)<2\) and the second from the angular transport. In the exact finite-interface case \(R=1\), both reduce to \(\theta<1/2\).

## Scope

The finite-rank calculation is conditional on the fixed pin assignment, before taking any supremum or annealed path moment. A uniform strict sign in (10) with either threshold of (11) would certify the smoothed singleton unit-weight budget. Neither such sign, the single-exterior bound needed by it, nor any dense mask or path-product bound has been established here. No arithmetic tables, physical measurements, runs or master changes are involved.
