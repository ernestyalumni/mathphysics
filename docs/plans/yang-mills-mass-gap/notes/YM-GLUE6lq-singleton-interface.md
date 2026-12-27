# YM-GLUE6lq. Four-link sufficient statistic for the isolated diagonal neighbor

## Result

In the exact isolated \(s=2\) geometry of GLUE6li, the normalized GLUE6j odds of the source against the separator reduce to a channel on just four SU(2) source links. Its normalized hidden interface and all remaining source action are retained. A pin-uniform bound in this geometry is
\[
        q_M(z)\le \sinh^2\!\left(2\log
                   \frac{Z_\mathrm{tilt}(6\beta)}
                        {Z_\mathrm{tilt}(4\beta)}\right),           \tag{1}
\]
where \(Z_\mathrm{tilt}(r)=\int e^{r\operatorname{Re}U}\,dU\) uses probability Haar. The four-face comparison and the five-staple fields, rather than the full 248-face action oscillation, determine this estimate.

A conditional integration and a uniformly controlled harmonic approximation below give a finite reduced sign criterion for the singleton unit-weight budget. The explicit bound (1) is still too large to establish \(q_M<1\) at \(11949/5000\). No claim of a counterexample to that inequality is made.

**Prospective analytic result, pending independent review.** Sources are GLUE6j (8a32c425f), GLUE6l (614d69032), GLUE6li exact geometry receipt (901ef2361, independently continued at 48f803d60), and GLUE6o's harmonic normalization (9bd65607e, review 11faa60d1).

## 1. Exact factorization and sufficient statistic

Use site coordinates \(h=(2,-1,0,0)\), \(b=h-t+x\), and \(i\in\{0,u,v,u+v\}\). The source owns 64 links, and the singleton \(Y=t-x\) has 16 hidden links, all at sites \(h+i\), and 48 separator links. Its four shared plaquettes with the free source are precisely the \(xt\) squares at \(a_i=h-t+i\). To check this, the source anchors have both \(t,x\in\{0,1\}\), whereas the hidden anchors have \(t=2,x=-1\); the only site plaquette square spanning both differences is in the \(tx\) plane. The two remaining coordinates agree and take the four indicated values.

Define
\[
 D_i=U_t(b+i),\quad X_i=U_x(h+i),\quad
 P_i=U_x(a_i),\quad Q_i=U_t(a_i).
\]
Both \(P_i,Q_i\) are in the common pins \(z\). With the standard orientation the shared square contributes
\[
 \operatorname{Re}(P_i D_i X_i^{-1}Q_i^{-1})
     =D_i\cdot \Xi_i, \qquad \Xi_i=P_i^{-1}Q_iX_i.              \tag{2}
\]
The transport to \(\Xi_i\) preserves Haar. In particular no separator-dependent gauge choice is made on \(D\).

Split the active terms into the 188 source-only plaquettes, the 56 hidden-only plaquettes, and the four shared plaquettes. The counts follow from the independent geometry receipt's 192 source-touch, 60 hidden-touch and four shared. Let \(A_z\) be the normalized distribution of the four \(D_i\) under the source-only action on all 64 free source links (integrate the other 60). Let \(B_{z,y}\) be the normalized distribution of the four \(\Xi_i\) under the hidden-only action on all 16 free hidden links given common pins and separator \(z,y\) (integrate the other 12). Dropping these separate constants is harmless at fixed \(z,y\) in the conditional row; the shared-action normalizer below is necessary. Define
\[
 F_y(D)=\int B_{z,y}(d\Xi)\prod_i e^{\beta D_i\cdot\Xi_i},
 \qquad J_y=\int A_z(dD)F_y(D),\qquad
 \ell_y(D)=F_y(D)/J_y.                                           \tag{3}
\]
Then the conditional source statistic has law \(A_z(dD)\ell_y(D)\). The other 60 source links given \(D\) have exactly the conditional distribution under the source-only action, independent of \(y\). Consequently the GLUE6j binary overlap integral for the full source equals
\[
 h(z,y,y',v)=\int A_z(dD)
       \frac{\ell_y(D)\ell_{y'}(D)}
            {(1-v)\ell_y(D)+v\ell_{y'}(D)},\quad 0\le v\le1.      \tag{4}
\]
One can check this directly by factoring the common conditional density given \(D\) from numerator and denominator before integrating out the other source links. Thus \(1+q_M(z)=1/\min_{y,y',v}h(z,y,y',v)\) exactly. Both actions in (3) are those from the original Wilson conditional law. Integrating the hidden action at fixed \(D\) is just the kernel definition; the subsequent \(A_z\)-integral is essential and the result is not a fixed-source prediction test.

## 2. Pin-uniform analytic upper bound

Before putting in the shared faces, the conditional law of one hidden \(X_i\) given all other hidden links is a spherical tilt with field vector of length at most \(5\beta\). Exactly one of its six incident plaquettes was removed in the hidden-only action, namely (2). The same bound applies after its fixed left transport to \(\Xi_i\). In the full hidden-only distribution, adding just its shared factor has conditional expectation
\[
 \frac{Z_\mathrm{tilt}(|S+\beta D_i|)}{Z_\mathrm{tilt}(|S|)},
                          \qquad |S|\le5\beta .
\]
For unit \(D_i\), the maximum over the relative direction for fixed \(|S|=r\) is \(Z_\mathrm{tilt}(r+\beta)/Z_\mathrm{tilt}(r)\) and the minimum is \(Z_\mathrm{tilt}(|r-\beta|)/Z_\mathrm{tilt}(r)\). The first ratio increases with \(r\) since the axial mean \(A(r)=(\log Z_\mathrm{tilt})'(r)\) increases by the variance identity. The second ratio decreases in both intervals \(r\le\beta\) and \(r\ge\beta\), by the same identity and \(A(r)\ge0\). Hence put
\[
      m_- = Z_\mathrm{tilt}(4\beta)/Z_\mathrm{tilt}(5\beta),\qquad
      m_+ = Z_\mathrm{tilt}(6\beta)/Z_\mathrm{tilt}(5\beta).
\]
Every one-link conditional factor lies in \([m_-,m_+]\). Removing the four shared factors by successive conditional expectations yields
\[
                  m_-^4\le F_y(D)\le m_+^4.                     \tag{5}
\]
There is no conditional independence assumption here. At each removal, all remaining shared factors are measurable in the conditioning on the other hidden links.

In the log cross ratio of two source values and two separator inputs, the separate normalizers of the hidden-only laws and source-only factors cancel. Equation (5) gives
\[
 \sup_{D,D',y,y'} \log\frac{F_y(D)F_{y'}(D')}
                              {F_{y'}(D)F_y(D')}
             \le 8\log(m_+/m_-).
\]
The GLUE6j overlap bound (5) of that note gives (1). At any positive \(\beta\), \(\log(m_+/m_-)<2\beta\) since \(A(r)<1\). In particular (1) improves the direct shared-face bound \(\sinh^2(4\beta)\), itself independent of all 244 nonshared faces. It remains large at the target coupling. Formula (5) also gives \(C^{-1}\le\ell_y\le C\) with \(C=(m_+/m_-)^4\), which will bound a reciprocal in the finite approximation.

## 3. Exact conditional integration of two hidden quaternions

The quartet of hidden \(X_i\) has induced adjacency graph the four-cycle in the \(u,v\) transverse square. Two distinct same-direction \(x\) links share a plaquette only if their anchors differ by a unit step in a direction other than \(x\); among these four anchors only the four transverse edges qualify. In particular the black pair \(i=0,u+v\) has no joint plaquette, even with all 12 other hidden directions free.

For fixed \(D,z,y\), the two white \(X_i\) and the remaining 12 hidden links specify every staple of the two black links. Each black link's action is linear in that quaternion and comes from six actual plaquettes, including its shared face. The unnormalized hidden partition with shared action can be integrated over the black pair exactly as
\[
 \int \exp(E_{\neg\mathrm{black}})\,
       \prod_{i\in\{0,u+v\}} Z_\mathrm{tilt}(\beta|S_i|)
       \prod_{e\notin\mathrm{black}}dU_e .                       \tag{6}
\]
Here \(E_{\neg\mathrm{black}}\) contains precisely all active hidden/shared terms not incident to the eliminated pair, and \(S_i\) is its unscaled sum of six staple quaternions in the Wilson convention. The corresponding hidden-only normalization is obtained by deleting the shared factors (five staples). This reduces the hidden integral to 14 SU(2) variables without expansion of the source action or ignoring any pinned interaction. In (6) the source quartet is the argument left for (3)–(4).

## 4. Uniform harmonic reduction and a finite signed test

The interface factors alone admit a useful uniformly positive truncation. From GLUE6o,
\[
 K_\beta(s)=e^{\beta s}/Z_\mathrm{tilt}(\beta)
   =\sum_{j\ge0}(j+1)\rho_j(\beta)U_j(s),\qquad
 \rho_j(\beta)=I_{j+1}(\beta)/I_1(\beta).
\]
For \(J\ge0\) let \(K_J\) be the finite sum through \(j=J\). The termwise bound \(\rho_j(\beta)\le(\beta/2)^j/(j+1)!\) follows by comparing the Bessel series for \(I_{j+1}\) and \(I_1\) at the same series index. Since \(|U_j(s)|\le j+1\),
\[
 \|K_\beta-K_J\|_\infty
       \le T_J:=\sum_{j>J}(j+1)^2\frac{(\beta/2)^j}{(j+1)!},
 \quad
 \left|\frac{K_J}{K_\beta}-1\right|
       \le T_J e^\beta Z_\mathrm{tilt}(\beta).                    \tag{7}
\]
At the target \(\beta<2.4\) and \(J=10\), the first tail bound term is less than \(96/39000000\) because \((6/5)^{11}<8\) and \(11!>39000000\). Its successive ratios are at most .12. Also \(e^\beta Z_\mathrm{tilt}(\beta)<3^5=243\). Thus the last bound in (7) is strictly below \(\eta=1/1000\). All four truncated factors are positive.

Let \(F_y^J\) be as in (3) with the product of \(K_J\)'s and normalize it separately for each row. The constant \(Z_\mathrm{tilt}(\beta)^{-4}\) in the exact product cancels from the conditional rows. The four relative factors lie between \((1-\eta)^4\) and \((1+\eta)^4\); paying also the row normalization yields
\[
 R^{-1}\ell_y\le\ell_y^J\le R\ell_y,
                 \qquad R=\left(\frac{1+\eta}{1-\eta}\right)^4.    \tag{8}
\]
The integrand \(ab/[(1-v)a+vb]\) is increasing separately in both positive arguments and homogeneous of degree one. Applying (8) therefore gives the two-sided estimate
\[
 R^{-1} h\le h_J\le Rh,
 \qquad R^{-1}(1+q_M^J)\le1+q_M\le R(1+q_M^J).                   \tag{9}
\]
All minima over the pair of separator priors and their mixing ratio are retained. In particular a uniform strict \(q_M^J<2/R-1\), equivalently a uniform lower bound \(h_J>R/2\), would prove the unit-weight singleton inequality. There is no high-temperature or spin-cutoff limit taken in (9).

Each \(K_J(D_i\cdot\Xi_i)\) is a real polynomial of coordinate degree at most \(J\) in either variable. The coefficients of \(F_y^J(D)\) are finite linear combinations of monomial moments under the actual \(B_{z,y}\). Thus each normalized \(\ell_y^J(D)\) is a finite polynomial whose denominator is its exact \(A_z\)-mean. All resulting pair features can be computed using the single source distribution \(A_z\). For example put \(\ell_v^J=(1-v)\ell_y^J+v\ell_{y'}^J\) and \(H=RC\). Then
\[
 \begin{split}
 h_{J,N}&=\frac1H\sum_{n=0}^N\int A_z(dD)\,
       \ell_y^J\ell_{y'}^J(1-\ell_v^J/H)^n,\\
 0&\le h_J-h_{J,N}\le(1-H^{-2})^{N+1}.
 \end{split}                                                     \tag{10}
\]
This follows by the geometric series for \(1/\ell_v^J\) on \([1/H,H]\), and \(h_J\le1\) by the weighted harmonic-arithmetic inequality. It is a finite moment criterion for a signed lower bound with no inverse density integral to approximate. Its global reciprocal convergence estimate can be slow. A second, potentially simpler sufficient sign follows from
\[
 1-h_J=v(1-v)\int A_z(dD)
                      \frac{(\ell_y^J-\ell_{y'}^J)^2}{\ell_v^J}.
\]
For a pair-specific lower polynomial bound \(\ell_v^J\ge a_0>0\), a sufficient condition is
\[
 \int A_z(dD)(\ell_y^J-\ell_{y'}^J)^2
                    <4a_0(1-R/2).                               \tag{11}
\]
Its left side is a finite quadratic form of the coefficient difference in the common source moment matrix. A pair-specific bound could substantially improve using \(a_0=H^{-1}\). The moment integrals in (10) or (11) concern the true source and hidden-only actions. They have not been evaluated here.

For completeness, an all-pin net can be paid without an untracked continuity assumption. The geometry receipt counts 314 active common pins and 32 active separator links. Since the 80 free links occur in six active plaquettes each, the 248 plaquettes contain \(4\cdot248-6\cdot80=512\) incidences of pinned links. If both sets of active pins of a conditional row change in chord by at most \(\delta\), its full exponent changes by at most \(512\beta\delta\). Normalizing and projecting to the source gives a density ratio bound \(e^{\pm1024\beta\delta}\). Monotonicity and homogeneity of the harmonic integrand in (4) yield the same relative error on \(h\) for simultaneously approximated rows with the common pins approximated once. With pins fixed, differentiating (4) gives \(|\partial_v h|\le(C^2-1)h\le C^2-1\), using \(C^{-1}\le\ell_y,\ell_{y'}\le C\). Compact finite quaternion nets and a finite mixing-ratio net could therefore suffice with strict margins in (9)–(11). This is a finite criterion, not an implementation or a claim of a feasible full net size.

## Open estimate

The analytic upper bound (1) is much smaller than an oscillation budget on all 248 faces, but does not prove \(q<1\). No actual all-pin signed inequality in the reduced four-link statistic has been certified. The finite representation need not be computationally cheap, and no new physical or synthetic run, source code, seed selection, or moment acquisition was made. The scope is the isolated diagonal neighbor only, not the dense masks, a joint path bound, or the running continuum family.
