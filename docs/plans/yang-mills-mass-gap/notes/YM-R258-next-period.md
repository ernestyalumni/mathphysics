# YM-R258 | One additional time step as a relative reference

## Result

Use the fundamental \(SU(2)\) Wilson transfer \(T\) on a spatial slice of sides \(2m\), with even time period \(m=2r\ge4\). Keep the spatial box and coupling fixed in all changes of period. Write
\[
 Z_j={\rm Tr}\,T^j,\quad S_j=Z_j/\lambda_0^j,\quad
 K_m=2\log S_m-\log S_{2m},\quad
 \delta=1-\frac{S_{m+1}}{S_m},\quad p_*=1-e^{-1/40},
\]
where \(\lambda_0\) is the top transfer eigenvalue. For \(r\le b\le m\) define
\[
 F_b(y,v)=\frac{T^b(y,v)}{\sqrt{T^b(y,y)T^b(v,v)}} .
\]
Define \(M_b\) to be the mean of \(F_b\) on opposite slices **of period \(m\)** minus its mean on independent slices with that same marginal. We obtain
\[
 \boxed{\quad
 M_m<\frac1{32}(1-\delta/p_*)_+^{m/2}
                    \quad\Longrightarrow\quad K_m<1/20 .
 \quad}                                                            \tag{1}
\]
Thus the reference can be the change from \(m\) to \(m+1\), with the top state normalized. This uses the feature of \(T^m\) on the original pair. An interpolation is
\[
 \boxed{\quad
 \frac{S_b}{S_m} M_b<\frac1{67}(1-\delta/p_*)_+^{b-r}
                    \quad\Longrightarrow\quad K_m<1/20 .
 \quad}                                                            \tag{2}
\]
Use \(x_+=\max(x,0)\) and \(0^0=1\) here. In particular \(b=r\) needs no slope. For a positive exponent and \(\delta\ge p_*\) the tests are vacuous. Both estimates have versions using typical slices.

At bounded next-period slope \(D=m\log(S_m/S_{m+1})\) on fine meshes the exponential price in (1) is \(D/(2p_*)+o(1)\) on the log scale. Its coefficient is between \(20\) and \(20.26\) by \(1/40-1/3200\le p_*<1/40\). When \(D\to\infty\) and \(D^2/m\to0\), a universal test \(M_m<C e^{-\beta D}\) with fixed \(C>0,\ \beta<20\) fails even among strictly positive finite transfers. The logarithmic expansion still has error \(o(1)\) in that regime. The exponential filter of YM-R254 allows slope bounds growing sublinearly in the physical multiplier, subject to a low-energy projection estimate.

## Labels

**conjectured**. Finite paper argument for independent review. Uses the projected transfer of YM-R215, the Gram comparison of YM-R247 and the temporal filter of YM-R254. All spatial center sectors are included. The physical bounds on the slope and the selected projection are open. No measurement or formal verification.

## Evidence

### 1. A common observable on different rings

For the transfer inequalities take a real symmetric, positive semidefinite transfer with a continuous strictly positive kernel on a compact metric space with full-support reference probability \(dy\). Write \(t_j(y,v)=T^j(y,v)/\lambda_0^j\). For \(j\ge2\) the powers are trace class. Their diagonal integrals give \(S_j\), for example by splitting into two Hilbert–Schmidt powers. For even \(j\) the marginal and opposite pair are
\[
 d\mu_j(y)=t_j(y,y)\,dy/S_j,\qquad
 C_j(dy,dv)=B_j(y,v)\,dy\,dv/S_j,\qquad
 B_j(y,v)=t_{j/2}(y,v)^2 .
\]
Use the same marginal formula for every integer \(j\ge2\). The square in \(B_j\) is pointwise. In particular \(\int B_j(y,v)\,dv=t_j(y,y)\).

Each \(F_b\) is the inner product of continuous unit vectors \(h_b(y),h_b(v)\) in a separable real Hilbert space. Indeed, testing positivity on approximations to point masses gives positive semidefinite finite Gram matrices. Complete the span of formal vectors with these inner products after removing null vectors. Continuity and compactness give separability. In the projected Wilson transfer independent site gauges at the endpoints preserve \(F_b\), so each \(h_b\) is constant along site gauge orbits.

For any bounded measurable feature \(f\) with values in a separable real Hilbert space, let
\[
 {\cal M}_j(f)=\int\langle f(y),f(v)\rangle\,dC_j(y,v)
                                  -\|\mu_j f\|^2 .
\]
In particular \(M_b={\cal M}_m(h_b)\). We will also use \(M_b(E)={\cal M}_m(\mathbf1_E h_b)\). For even \(n\ge m\),
\[
 S_m{\cal M}_m(f)\ \ge\
 S_n{\cal M}_n(f)+S_n\|\mu_n f-\mu_m f\|^2 .                       \tag{3}
\]
Indeed \(0\preceq t_{n/2}\preceq t_r\) by the transfer spectrum. This order also holds for finite Gram matrices by continuity. The pointwise product of the sum and the difference is positive semidefinite by tensoring the two Gram representations. Thus \(0\preceq B_n\preceq B_m\) as kernels, hence as integral operators. For each constant vector \(c\),
\[
 \iint B_j(y,v)\langle f(y)-c,f(v)-c\rangle\,dy\,dv
       = S_j\big({\cal M}_j(f)+\|\mu_j f-c\|^2\big).
\]
One may project onto finitely many components and use bounded convergence. The infimum over \(c\) is attained at \(\mu_j f\), so the covariances are nonnegative. Comparing at \(c=\mu_m f\) gives (3). In fact if \(S_m>S_n\), completing the square in the difference of the two forms improves the coefficient of the squared distance to \(S_m S_n/(S_m-S_n)\). If the two masses coincide, testing all \(c\) forces the means to agree.

Two conventions matter for mixtures. For a bounded family of features with an independent common mixing law, apply (3) separately and integrate, or take the Hilbert space of square-integrable functions of the label. The minimizing vector may depend on that label. For a mixture of kernels \(\sum_l a_l B_{n_l}\) with even \(n_l\ge m,\ a_l\ge0,\ \sum a_l\le1\), domination by \(B_m\) still holds. If its total mass is positive, the minimizing constant for a common \(f\) is the average of \(\mu_{n_l} f\) with weights proportional to \(a_l S_{n_l}\). Its minimized form is the sum of \(a_l S_{n_l}{\cal M}_{n_l}(f)\) plus the sum of squared distances of those means from their average with unnormalized weights \(a_lS_{n_l}\). This follows by expanding the displayed identity before taking the infimum. Dropping this extra term is a lower bound. A period-dependent law of the feature label cannot be changed for free.

### 2. Three squares and the intermediate period

Set \(\mu=\mu_m,\ a(y)^2=t_m(y,y)/S_m\) with \(a>0\). Use the kernel
\[
             A(y,v)=\frac{t_r(y,v)}{\sqrt{S_m}\,a(y)a(v)}
                   \qquad\text{on }L^2(\mu).
\]
It is unitarily equivalent to \(t_r/\sqrt{S_m}\) on \(L^2(dy)\). Its pointwise square is the opposite pair density against \(\mu\otimes\mu\), with row integrals one. Put \(R(y,v)=A(y,v)^2-1\). The corresponding operator is positive semidefinite by Section 1 and kills constants. The **operator** square of \(A\) has kernel \(F_m\). In particular \(M_m={\rm Tr}(R A^2)\).

Write \(\alpha_i\) for the positive eigenvalues of \(T/\lambda_0\) with multiplicities, \(\alpha_0=1\). The top eigenspace is simple and has a positive eigenfunction. Indeed replacing a sign-changing real maximizer by its absolute value strictly increases the quadratic form by pointwise strict positivity, and the eigenfunction equation gives strict positivity for a nonnegative maximizer. Take real orthonormal eigenfunctions \(v_i\) of \(A\) for the nonzero spectrum, with \(v_0>0\), and define
\[
 w_i=\alpha_i^r/\sqrt{S_m},\qquad \lambda=w_0,\qquad
 p=1-\lambda^2=\sum_{i>0}w_i^2,\qquad u=b-r .
\]
Each \(v_i\) is continuous and bounded at this fixed volume. We have
\[
             \sum_i w_i^2 v_i(y)^2=1,\qquad 0<\lambda v_0(y)\le1 .
\]
For the first equality expand the row of \(A\) by Parseval. It is orthogonal to the null space by continuity of the image of \(A\). More generally if \(e_i=a v_i\) denotes the corresponding transfer eigenfunction in \(dy\), then
\(t_j(y,y)=\sum_i\alpha_i^j e_i(y)^2\) for \(j\ge2\), by expanding the two rows in the split into positive powers. These expansions also show \(t_b(y,y)\ge t_m(y,y)\).

Take any measurable \(E\) and write
\[
 z(y)=\mathbf1_E(y)\sqrt{t_m(y,y)/t_b(y,y)},\qquad
 Q_b(E)=\frac{S_b}{S_m}\mu_b(E)=\int_E\frac{t_b(y,y)}{t_m(y,y)}\,d\mu(y).
\]
For \(E\) the whole slice write \(Q_b=S_b/S_m\). Put
\[
 c_k=\int z v_k\,d\mu,\qquad
 d_{ijk}=\int z v_i v_j v_k\,d\mu .
\]
We claim the nonnegative expansion
\[
 M_b(E)=\sum_{i,j,k}\frac{\alpha_k^b}{S_m}\,w_i w_j
                            (d_{ijk}-\mathbf1_{i=j}c_k)^2 .         \tag{4}
\]
Indeed the Gram kernel of \(\mathbf1_E h_b\) is the kernel of the operator with eigenvalues \(\alpha_k^b/S_m\) in this basis, multiplied on each side by \(z\). This follows from conjugation by \(a\). Pair it with \(R\), a bounded operator. The trace-class expansion gives \(\sum_k(\alpha_k^b/S_m)\langle z v_k,R z v_k\rangle\). For each \(k\), center \(z v_k\) at \(c_k\) and replace \(R\) by the pointwise square of \(A\). Squaring the finite spectral sums for \(A\) gives (4) in the limit. Indeed these sums converge in second norm on \(\mu\otimes\mu\), so their squares converge in first norm by Cauchy–Schwarz, and the centered test at fixed \(k\) is bounded.

For each \(i>0\) keep only the ordered triples \((i,i,0),(i,0,i),(0,i,i)\), sharing \(d=d_{ii0}\). Their combined contribution is
\[
       \lambda^2 w_i^2\big((d-c_0)^2+2\alpha_i^u d^2\big)
        \ \ge\ \lambda^2 w_i^2\frac{2\alpha_i^u}{1+2\alpha_i^u}c_0^2 .
\]
Write \(\varepsilon=\mu(E^c)\). Hölder gives
\[
 c_0^2 Q_b(E)\ \ge\
       \left(\int_E v_0^{2/3}d\mu\right)^3
       \ \ge\ \frac{(\lambda^2-\varepsilon)_+^3}{\lambda^2}.
\]
The first step uses \(z^{-2}=t_b/t_m\) on \(E\), and the second uses
\((\lambda v_0)^{2/3}\ge(\lambda v_0)^2\). Hence
\[
 \boxed{\quad Q_b(E) M_b(E)\ge
          \frac23(1-p-\varepsilon)_+^3
                        \frac{S_{m+u}-1}{S_m} .\quad}               \tag{5}
\]
At \(b=m\) and full \(E\), \(c_0=\int v_0\,d\mu\ge\lambda\) and
\(\alpha_i^u=w_i/\lambda\le\sqrt{p/(1-p)}\) for \(i>0\). Thus
\[
            M_m\ge\frac{2(1-p)^2}{1+2\sqrt{p/(1-p)}}
                                  \frac{S_{m+r}-1}{S_m}.           \tag{6}
\]
These estimates lose strength when the top state carries little thermal weight. The comparison with period \(2b\) will handle that case.

### 3. A slope that can omit exceptional slices

Put
\[
 \delta(y)=1-\frac{t_{m+1}(y,y)}{t_m(y,y)},\qquad
 \delta_G=\int_G\delta(y)\,d\mu(y)
\]
for a measurable set \(G\) with \(\mu(G)\ge1-\eta\), where \(0\le\eta<p_*\). The pointwise deficit belongs to \([0,1]\), and the full integral is \(\delta\). Use
\[
               H=1-\eta/p_*,\qquad
               B=(1-\delta_G/(p_*-\eta))_+ .
\]
The following versions include (1) and (2). Whenever \(K_m\ge1/20\),
\[
 \begin{split}
     M_m &\ge H B^r/32,\\
     Q_b M_b &\ge H B^u/67,\\
     Q_b(E) M_b(E)&\ge H B^u/72
         \quad\text{if }\min(\mu_m(E),\mu_{2b}(E))\ge127/128 .
 \end{split}                                                       \tag{7}
\]
The set \(G\) for the slope and the set \(E\) for the observable can differ. Even the first two bounds charge no slope outside \(G\). The loss \(H\) and the change from \(p_*\) to \(p_*-\eta\) account for the omitted mass.

To prove this, \(K_m\le2\log S_m=-2\log(1-p)\), so \(p\ge p_*\). Give the pair \((y,i)\) the probability \(w_i^2 v_i(y)^2\,d\mu(y)\) with counting measure over indices. Its marginal on \(y\) is \(\mu\). Its mean of \(\mathbf1_G(y)(1-\alpha_i)\) is \(\delta_G\). The mass in \(G\) with \(i>0\) is at least \(p-\eta\), and the total mass in \(G\) is at least \(1-\eta\). By Jensen for the nonnegative integer power \(k\),
\[
 \begin{split}
 \frac{S_{m+k}-1}{S_m}
       &\ge(p-\eta)(1-\delta_G/(p-\eta))_+^k,\\
 \frac{S_{m+k}}{S_m}
       &\ge(1-\eta)(1-\delta_G/(1-\eta))_+^k .
 \end{split}                                                       \tag{8}
\]
Indeed the left sides sum the corresponding \(\alpha_i^k\) with the restriction to \(G\) dropped. For a retained mass \(h\), the bound \(h(1-\delta_G/h)_+^k\) is increasing in \(h>0\), with \(k=0\) immediate. In particular the first line is at least \(Hp B^k\).

Suppose first \(p_*\le p\le1/2\). Since \(1/41<p_*<1/40\), the function \(p(1-p)^3\) on \([1/41,1/2]\) is minimized at \(1/41\), by its derivative and endpoint values. Therefore
\[
      \tfrac23 p(1-p)^3\ge128000/8477283>1/67 .
\]
This and (5), (8) give the second line of (7). For \(\varepsilon\le1/128\), \(1-p-\varepsilon\ge(63/64)(1-p)\), and \((63/64)^3/67>1/72\). This gives the third line. For (6), on \([1/41,1/19]\) use \(\sqrt{p/(1-p)}\le1/\sqrt{18}<6/25\) and \(p(1-p)^2\ge1600/68921\). On \([1/19,1/2]\) use \(\sqrt{p/(1-p)}\le1\) and \(p(1-p)^2\ge324/6859\), again by the derivative and endpoints. Thus the coefficient of \(HB^r\) in the bound for \(M_m\) is at least
\[
               \min\left(\frac{80000}{37\cdot68921},
                                 \frac{216}{6859}\right)>1/32 .
\]

### 4. Many thermal states and the role of both periods

Now suppose \(p\ge1/2\), take \(n=2b=m+2u\), and allow the set \(E\) in (7), including the full slice. Write \(\lambda_n=S_n^{-1/2},\ p_n=1-\lambda_n^2,\ z_n=S_n/S_m\). By (3) with the **same** feature \(\mathbf1_E h_b\),
\[
       Q_b(E) M_b(E)
        \ge z_n^2
          \frac{S_b}{S_n}\mu_b(E)\,{\cal M}_n(\mathbf1_E h_b).      \tag{9}
\]
Both factors of \(z_n\) have a source. One comes from comparing the covariances and one from changing the trace ratio. The mean used on the right is the period-\(n\) mean.

If \(\lambda_n\ge7/9\), apply (5) on period \(n\) with \(b=n/2\). The factor after \(z_n^2\) in (9) is at least
\[
            \tfrac23(49/81-1/128)^3 p_n\ \ge\ p_n/8 .
\]
If \(\lambda_n<7/9\), YM-R254 (2) on period \(n\) bounds this factor below by
\(\mu_n(E)^2(\mu_n(E)-\lambda_n)^2>1/25\).
For completeness, in the notation of Section 2 now based on \(n\) let \(d(y)=A(y,y)\), \(w=\mathbf1_E/\sqrt d\), and \(N={\rm Tr}(M_w R M_w A)\) with \(M_w\) multiplication by \(w\). Here \(N={\cal M}_n(\mathbf1_E h_b)\). Removing \(\langle w,Rw\rangle\ge0\) gives a lower bound by the integral on \(E^2\) of
\((A-1)^2(A+1)/\sqrt{d(y)d(v)}\) in product measure \(\mu_n\otimes\mu_n\). The integral on \(E^2\) of \(A\sqrt{d(y)d(v)}\) is at most \(\lambda_n\int_E d\,d\mu_n=(S_b/S_n)\mu_b(E)\). By Cauchy–Schwarz the square root of the factor after \(z_n^2\) in (9) thus dominates the integral on \(E^2\) of
\(|A-1|\sqrt{A(A+1)}\ge A(A-1)\). For the latter integral, \(C_n(E^2)\ge\mu_n(E)^2\) by nonnegative covariance, and the integral of \(A\) on \(E^2\) is at most \(\lambda_n\mu_n(E)\) by operator norm. This proves the asserted bound when \(\lambda_n<7/9\).

We have consequently obtained either \(Q_b(E)M_b(E)\ge z_n^2 p_n/8\) or \(Q_b(E)M_b(E)\ge z_n^2/25\). By (8),
\[
 z_n^2 p_n\ge(1-\eta)(p-\eta) B^u,\qquad
 z_n^2\ge(1-\eta)^2 B^u .
\]
Indeed \(z_n^2p_n=(S_n/S_m)((S_n-1)/S_m)\). In its lower bound the two bases from (8) are each raised to \(2u\). The product of their squares is at least \(B\), since
\[
            \frac{2}{1-\eta}+\frac{2}{p-\eta}
                    \le\frac1{p_*-\eta}
\]
and \(\prod(1-x_i)\ge1-\sum x_i\) for \(0\le x_i\le1\). If \(B=0\) and \(u>0\) the claimed lower bounds vanish. At \(u=0\) one has \(n=m,\ z_n=1,\ p_n=p\) and \(B^0=1\). The estimate for \(z_n^2\) uses \(4/(1-\eta)\le1/(p_*-\eta)\). Since \(\eta<1/40\) and \(p\ge1/2\), each resulting lower bound exceeds \(HB^u/32\) when \(B^u>0\). This proves all of (7), using \(b=m\) for the first line. The second marginal condition on \(E\) in (7) cannot simply be ignored in (9). One sufficient check is \(\mu_m(E^c)\le z_n/128\), since \(t_n(y,y)\le t_m(y,y)\).

### 5. Choosing the comparison period and normalizing the price

In the full-slice version (2), for \(B>0\) and a common upper estimate on all the tested covariances, the log price is
\[
                   J(b)=\log(S_b/S_m)-(b-r)\log B .
\]
The same expression with \(B\) from (7) applies when only the slope is localized. The adjacent difference \(J(b+1)-J(b)\) is \(-\log(S_b/S_{b+1})-\log B\). It is increasing in the weak sense because \(S_b\) is log convex by Cauchy–Schwarz on the eigenvalue powers. Thus choose the first \(b\ge r\) below \(m\) with \(\log(S_b/S_{b+1})\le-\log B\), or \(m\) if none exists. This can improve both endpoint prices in (2). The stronger constant in (1) remains available at \(m\). When the covariance estimates depend on \(b\), compare the actual products instead. For fixed \(E\) the price \(Q_b(E)\) also has log convexity by the diagonal spectral expansion, provided it is positive. The two marginal checks for \(E\) must hold at the chosen \(b\).

There are finite comparisons avoiding exact knowledge of \(\lambda_0\). For an auxiliary integer \(v\ge2\), replacing it by \(Z_v^{1/v}\) gives
\[
 \begin{split}
 D^{(v)}&=m\log\frac{Z_m Z_v^{1/v}}{Z_{m+1}}
                     =D+\frac m v\log S_v,\\
 \log Q_b^{(v)}
       &=\log\frac{Z_b Z_v^{(m-b)/v}}{Z_m}
                     =\log Q_b+\frac{m-b}v\log S_v .
 \end{split}                                                       \tag{10}
\]
These are upper bounds for the full-slice prices. Formula (10) does not compute a localized \(Q_b(E)\). Use \(1-e^{-D^{(v)}/m}\) in place of \(\delta\) in the sufficient tests. Likewise the bound on \(\delta(y)\) obtained by replacing \(\lambda_0\) in \(1-T^{m+1}(y,y)/(\lambda_0 T^m(y,y))\) by \(Z_v^{1/v}\) has excess at most \((\log S_v)/v\) at every slice. For the Wilson normalization with each plaquette action \(t(1-\operatorname{ReTr}(U_p)/2)\in[0,2t]\), the projected transfer kernel lies between \(e^{-12tV}\) and one at spatial volume \(V=(2m)^3\). This uses three spatial and three temporal plaquettes per site per step, with the spatial price split between the endpoints. Thus \(Z_2\le1,\ \lambda_0\ge e^{-12tV}\) by the constant trial vector, and \(\log S_v\le\log S_2\le24tV\). In particular \(v\ge24mtV/\xi\) suffices for excess at most \(\xi>0\) in either line of (10). This is a finite comparison at fixed spatial size. It gives no automatic estimate of a ratio at that accuracy.

### 6. The physical multiplier and the field filter

Take the unconditioned periodic Wilson law with time slices \(Y_j\). For any chosen feature above set \(f_j=f(Y_j)-\mu_m f\). Let \({\cal L}\) be the nonnegative generator of the full-field gradient energy for unit round link metrics, \(P_{<\Lambda}\) its projection on energies in \((0,\Lambda)\), and \(\Pi_l\) the orthogonal projection onto temporal momentum \(2\pi l/m\) for cyclic time translation. These operators act on field functions, component by component. Put
\[
 x=\frac m{\max(1,\sqrt{t/\Lambda})},\qquad
 D_s(f)=\left\|P_{<\Lambda}
         \sum_{\substack{|l|\le s\\ l\ {\rm even}}}\Pi_l f_0\right\|_2^2 .
\]
The slope \(D\) and the projected squared norm \(D_s(f)\) are different quantities. For a positive integer \(s\) with \(2s<m\), YM-R254 (7) gives
\[
                  {\cal M}_m(f)\le D_s(f)+C_s x^{-(2s+1)} .
\]
For \(x\ge32,\ s=\lfloor x/16\rfloor\), YM-R254 (8) gives
\[
         {\cal M}_m(f)\le D_s(f)+e^{-x/64}
                          +2e^{-13x/64}+(2s+1)2^{-s}.              \tag{11}
\]
Indeed the filter proofs use only a centered slice feature with second norm at most one and the minimum of its covariance at opposite lag. The latter follows in a transfer eigenbasis by pairing the two orders of the eigenvalues in each scalar trace and applying the arithmetic-geometric mean inequality, as in YM-R254 Section 2. The change to \(h_b\) preserves these properties. Choose \(E\) invariant under site gauges if using a projection restricted to site-gauge-invariant functions.

Take \(m=LM\) even, \(t\sim a_0\log M\) with \(a_0>0\), and \(\Lambda=c t/M^2\) with \(c>0\). Then \(x=\sqrt c L\) on fine meshes at fixed \(L\). Suppose for arbitrarily large fixed multipliers \(L\) that on arbitrarily fine simultaneous meshes
\[
        \limsup_M D\le A(L)<\infty,\qquad
        e^{A(L)/(2p_*)}\limsup_M D_s(h_m)\longrightarrow0
                                   \quad (L\longrightarrow\infty).
\]
The inner limits use those same meshes. Here \(s=\lfloor\sqrt c L/16\rfloor\) when using (11), and a fixed positive integer for the polynomial bound. Since \(\delta=1-e^{-D/m}\), at fixed \(L\)
\[
          \liminf_M(1-\delta/p_*)_+^{m/2}
                           \ge e^{-A(L)/(2p_*)} .
\]
This follows by Taylor expansion with error \(O_L(1/m)\) in the log. With the choice of \(s\) in (11), the sufficient growth condition is
\[
                  A(L)/(2p_*)-\sqrt c L/64\longrightarrow-\infty .
\]
The other two errors of (11) decay faster than its first. In particular \(A(L)\le\kappa L\) with \(\kappa<p_*\sqrt c/32\) suffices on the slope side. For a fixed \(s\) one can instead require \(A(L)/(2p_*)-(2s+1)\log L\to-\infty\). These conditions give (1) for arbitrarily fine meshes at some fixed sufficiently large multiplier. At \(s=1\) only the zero temporal harmonic enters. The localized slope version uses an upper bound for \(m\delta_G\) and replaces \(p_*\) by \(p_*-\eta\) in the exponential cost for fixed \(\eta<p_*\). The prefactor \(H>0\) stays fixed. For (2), if \(b/m\to\gamma\in[1/2,1]\) at fixed \(L\), the corresponding slope cost in the log is \((\gamma-1/2)A(L)/p_*\) in addition to a bound on \(\log Q_b\).

### 7. A lower limit on the universal exponent

Use \(N\) independent binary coordinates with uniform reference and one-coordinate transfer kernel \(1+\alpha yv\), \(y,v=\pm1,\ 0<\alpha<1\). These strictly positive kernels have eigenvalues \(1,\alpha\) and the product transfer has top eigenvalue one. Let \(c_0>0\) be fixed in this example and let \(N\to\infty\), \(m\) even with \((\log N)^2=o(m)\), and \(a=c_0/N,\ \alpha=a^{1/m}\) for sufficiently large \(N\). Then
\[
 \begin{split}
 S_j&=(1+\alpha^j)^N,\qquad K_m\longrightarrow2c_0,\\
 D&=mN\log\frac{1+a}{1+a\alpha}
                               =c_0\log(N/c_0)+o(1),\\
 \log(S_r/S_m)&\sim\sqrt{c_0N}.
 \end{split}
\]
Indeed \(m(1-\alpha)=\log(N/c_0)+O((\log N)^2/m)\), and expanding \(-\log(1-a(1-\alpha)/(1+a))=\log((1+a)/(1+a\alpha))\) gives the second line. All one-slice marginals are uniform. The opposite pair has independent coordinate pairs with correlation \(\rho=2\sqrt a/(1+a)\), by squaring the kernel of \(T^r\) and normalizing. Since \(F_m\) is the product of the factors \((1+a yv)/(1+a)\),
\[
                  M_m=\frac{(1+a\rho)^N-1}{(1+a)^N}
                       \sim\frac{2 c_0^{3/2}e^{-c_0}}{\sqrt N} .
\]
Consequently a universal sufficient condition \(M_m<C e^{-\beta D}\) for \(K_m<1/20\) with fixed \(C>0\) and \(\beta<20\) fails. Choose \(c_0>1/40\) so that \(\beta c_0<1/2\). Then the proposed condition holds eventually while \(K_m>1/20\). This leaves a small interval between \(20\) and \(1/(2p_*)\) for the asymptotic coefficient.

A different choice illustrates the gain over a shorter-period charge. For fixed \(1/2\le\gamma<1\), put \(b=\lfloor\gamma m\rfloor\) and \(c_0=N^{-\theta}\) with \(0<\theta<(1-\gamma)/\gamma\). The same formulas give \(D\to0,\ M_m\to0\), yet
\[
                   \log(S_b/S_m)\sim N^{1-\gamma-\gamma\theta}
                           \longrightarrow\infty .
\]
The rounding of \(b\) changes \(\alpha^b\) by a relative \(o(1)\). Here the threshold (1) is eventually met. The slope alone cannot upper bound the old charge at any fixed fractional shortening, even with uniform slice marginals. These examples are checks in the class of positive transfers. They assert no obstruction specific to Wilson dynamics.

## Not done / not checked

GAP: Neither a next-period slope estimate at physical running nor the required low-energy projection bound has been established for the Wilson field. The normalization comparison (10) may involve a very long auxiliary period. The bounded feature \(F_m\) itself requires transfer integrations. The results are conditional finite criteria for \(K_m<1/20<\log(53/50)\). They supply no continuum construction or physical mass gap.

## Resume here

Seek an upper bound on the one-step diagonal deficit on slices of high period-\(m\) probability, together with a bound on the chosen projected feature on the same physical meshes. For an intermediate-period test compare the full price of Section 5 and retain both marginal conditions if localizing the observable.
