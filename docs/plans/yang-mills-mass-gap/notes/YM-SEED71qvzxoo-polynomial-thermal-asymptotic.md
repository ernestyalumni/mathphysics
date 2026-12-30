# YM-SEED71qvzxoo. The Wilson thermal coefficient at every fixed polynomial time

## Result

Write \(t=\beta\), \(L=\log t,\ \lambda=t^{-1/2}\). Use the ordinary periodic four-dimensional fundamental SU(2) Wilson law and the same positive site-projected transfer \(T_B\) as SEED71qvzxol (OL). Let \(B=(B_1,B_2,B_3)\), \(V_B=\prod B_i\), \(U_B=T_B/\|T_B\|\), and
\[
 z_B(h)=\log\operatorname{Tr} U_B^h,\quad
 K(h;B)=2z_B(h)-z_B(2h),\quad
 \Omega(h)=-6\int_{[-\pi,\pi]^3}\log(1-e^{-h\omega(p)})\,\frac{d^3p}{(2\pi)^3},
 \qquad \omega(p)=2\operatorname{asinh}\sqrt{\sum_i\sin^2(p_i/2)} .
\]
Take **any fixed** \(\alpha>0,\ U_*\ge0,\ M\ge1\), and \(A\in4\mathbb N\) with \(t^\alpha L^{-U_*}\le A\le t^\alpha L^{U_*}\). For integer periods the claim is
\[
 \boxed{\quad
 |z_B(h)/V_B-\Omega(h)|\le C_{\alpha,U_*,M} L/A^3
 \qquad(B_i\ge A,\ h\ge A/L^M).
 \quad}                                                            \tag{1}
\]
In particular for \(h\asymp t^\alpha L^u\) with fixed real u and \(B_i\ge 2 h L\),
\[
          h^3 z_B(h)/V_B\longrightarrow c=\pi^2/15,\qquad
          h^3 K(h;B)/V_B\longrightarrow\pi^2/8.                     \tag{2}
\]
Take \(A=4\lceil hL/4\rceil\) and \(M=2\). Real h in (2) follow by squeezing the individual positive traces at the neighboring integers. The errors in (1) are per spatial site. At \(m\) with \(\log m\asymp t,\ B_i=2m\), these estimates do not bound \(z_B(m)\) by a small constant.

**Conjectured** paper deduction conditional on **Source-claims** OL §§1–5, SEED71qvzxom (OM) (2)–(3), SEED71qvzxon (ON) §§1–4, SEED71qvzxop (OP) §§1–8 and their hypotheses and cited estimates. In particular the fixed-order estimates of SEED71qvzxof enter through OM. We use the local change of variables from OP without assuming its two reference inputs at any new width. We obtain those inputs successively from the scalar integrals themselves. All source dependencies are analytic paper claims. No physical sequence measurement is used.

**Evidence.**

~~~sh
git ls-tree -r --name-only d55ffc105 docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(o[flmnp]-|ma-appendix)'
~~~

## 1. One width with coverage

Let \(N_i\in[A/L^M,A]\) be integer periods and \(W=\prod N_i,\ d=A^{-1}\). All bounds below allow constants depending on the fixed exponents. A logarithmic subscript allows fixed powers of L. Enlarge M by a fixed amount for auxiliary estimates if needed to compare L and \(\log A\).

Use the OP coordinates with one pinned site, angles a, and the co-closed mean-zero field v. Take boundedly many bands \(I=[q,s)\) in maximum chord frequency from d to 8, with \(s/q\le C\lambda^{-.04}\). Equally spaced endpoints on the log scale in a sufficiently large fixed number of bands work. Use OP (1),
\[
 \max_i N_i|a_i|<.55\pi,\qquad
 {\rm dist}(a,\mathcal C)<d\lambda^{1/4},\qquad
 X_I=\lambda^{-1}P_Iv,\qquad \|X_I\|_\infty<\lambda^{-.04}s L^P .  \tag{3}
\]
Here \(\mathcal C\) consists of the collinear tuples. Take P sufficiently large as in ON and OP. These angles lie in OM (1), for example with \(\nu=1/(16\alpha)\) at large t. OP §§7–8 give injectivity and a nonsingular differential separately in every wrapping sign.

For now assume that the union of the sixteen images covers the original law up to \(O_F(t^{-F})\) for any fixed \(F>0\), uniformly over these periods. We show that this one width supplies both reference inputs for the next. We will also establish (1) at this width.

## 2. Uniform scalar comparison on the larger domain

Use ON with \(\Delta=.08\). We record why its uniform comparison holds with (3). Choose a fixed integer grade limit J such that
\[
                      .60(J+1)>8\alpha+2 .
\]
In ON §1 the unscaled bound for X becomes \(O_L(\lambda^{-.04})\). On the complex line \(v=zX,\ |z|\le\lambda^{.16}\), the local changes cost \(O_L(\lambda^{.12})\). The term with one undifferentiated site input, after the co-closed pairing, costs
\[
        O_L\left(|z|\lambda^{-.04}\sum_I s/q\right)
                   =O_L(\lambda^{.08}).
\]
Thus the analytic determinant comparison and the initial Cauchy tail bounds hold on the same disk. In ON (5) a free slot on a dyadic shell u in I sees at most \(O_L(\lambda^{-.04}s)\le O_L(\lambda^{-.08}u)\). The Gaussian interpolation term satisfies the same bound in every fixed moment by the grid count. Open slots and joining covariances still cost \(C_L/q\) and \(C_L/q^2\). The enlarged domains are convex, and the boundary estimate using the temporary mean bound \(\|E_uX_I\|_\infty\le q\) only improves. Consequently ON (5)–(8) apply, giving the same upper bound on the accumulated uniform log error,
\[
                   E=O_L(W\lambda^{.60(J+1)-2})=o(1).
\]
This holds also just before any band integration, conditionally on all remaining fields in their domains. In particular it applies as a **value** comparison without differentiating the error.

Let \(S_a\) denote the price sum and \(j_a\) the logarithm of the full chart Jacobian with the round-volume convention of OL. For fixed a the integral \(\mathcal I_a\) uses counting-orthonormal coordinates \(dX\) and integrand \(\exp[-tS_a(\lambda X)+j_a(\lambda X)]\). From ON (2) and OM (2), with \(c_j(A)=A^{-4}F_j((A,A,A,A),0)\) for \(j\ge2\), we have
\[
 -\log\mathcal I_a=tS_a(0)-\tfrac92(W-1)\log(2\pi)+F_1(N,a)
           + W D_{A,t}+o(1),\qquad
 D_{A,t}=\sum_{\substack{j\ge2\\2j-2\le J}}\lambda^{2j-2}c_j(A).  \tag{4}
\]
Indeed the total higher-order shape and angle error is \(O_L(\lambda^2(1+Wd^4))\). It is essential to keep the same A and J throughout the period comparisons at this width.

## 3. Angles and ordinary pressure

Take the nearest collinear projection \(a^0\), projecting each \(a_i\) onto the same maximizing line, with measurable choice in ties. The segment stays within the caps and its distance from \(\mathcal C\) is at most \(d\lambda^{1/4}\). By OM (2),
\[
              |F_1(N,a)-F_1(N,a^0)|\lesssim_L\lambda^{1/4}=o(1).
\]
Write \(a^0_i=\phi_i n_0\) with a unit imaginary quaternion \(n_0\), and \(D(p)=\sum_i|1-e^{\mathrm i p_i}|^2\) for the four-dimensional symbol. OL (6) gives
\[
 e^{-F_1(N,a^0)}
   = W^{9/2}\prod_i {\rm sinc}^2(\phi_i)
                       \prod_{s=0,\pm1}\prod_{p\ne0}D(p+2s\phi)^{-1}.
\]
Let \(\mathcal D_0=\prod_{p\ne0}D(p)^{-3}\). The deleted momentum is the ordinary zero. OL §3 bounds the last display above by \(\mathcal D_0\exp(CL)\). Its heat comparison before deletion applies to all rectangular periods, and after deletion the upper tail beyond \(A^2\) uses only \(N_i\le A\) and the angle caps. A direct lower bound follows by restricting to \(|a|\le t^{-K_0}\) with \(K_0>6\alpha+3\). This ball is inside the domain, its log volume costs \(O(L)\), the log change of the shifted product costs \(O(WAt^{-K_0})=o(1)\), and \(t S_a(0)\le C tW t^{-4K_0}=o(1)\).

For the full log partition g, coverage and OP (3) therefore give
\[
 g(N)=W[c_0(t)-D_{A,t}]+\log\mathcal D_0+O(L),\qquad
 c_0(t)=-3\log(2\pi^2)+\tfrac92\log(2\pi/t).                       \tag{5}
\]
Indeed the one-image prefactor outside \(\int\mathcal I_a\,da\) is
\((2\pi^2)^{-3W-1}\lambda^{9(W-1)}\). The inequality for g needs only one fixed confidence for coverage. The constants in (5) can then stay fixed when later probability arguments request higher confidence.

Use time n in \([A/L^M,A]\) and spatial sides \(B_i\in[A/2,A]\). OL (7) and the product over temporal frequencies give
\[
 \frac{g(n,B)}{nV_B}
     = P_{A,t}+\frac{\Omega(n)}{n}+O\left(\frac{L}{nA^3}\right),
 \qquad P_{A,t}=c_0(t)-D_{A,t}-3\int\omega(p)\,\frac{d^3p}{(2\pi)^3}.    \tag{6}
\]
For periods in \([A/2,A]^4\) the discrepancy from \(P_{A,t}\) is \(O(L/A^4)\) since \(\Omega(n)=c n^{-3}+O(n^{-5})\) by OL §5.

At fixed other periods write p for pressure per site as a function of the remaining period. Positivity of the transfer in this direction gives \(p(A)\ge p(X)\ge 2p(A)-p(A/2)\) for \(X\ge A\), by convexity of \(X p(X)\) and decreasing sequence norms. Thus a common two-sided error at the two endpoints grows by at most a factor of three. Apply this in all four directions to get \(|p_\infty(t)-P_{A,t}|\le CL/A^4\), with the infinite-volume value the coordinatewise infimum. In particular \(|g(N)-W p_\infty(t)|\le CL\) on \([A/2,A]^4\).

For each fixed n apply the comparison in the three spatial directions of (6). Then use \(n=A/2,A\) and let the temporal period grow to infinity with those spatial periods fixed. The Perron pressure \(\log\|T_B\|/V_B\) differs from \(P_{A,t}\) by \(O(L/A^4)\) for every \(B_i\ge A\). Subtract it in (6) and multiply by n. This proves (1) through A. For larger h use monotonicity of both nonnegative functions at A.

## 4. The second reference input

On the reference torus of side \(A/2\), we need a witness for OP §1 with \(D=A/4\). Put \(A_i=e^{a_i}\) in this paragraph. From (4) and the angular bounds,
\[
 t S_a(0)=\tfrac12 t W\sum_{i<j}|A_i A_j-A_j A_i|^2 .
\]
In any one image the probability of \(\max_{ij}|A_iA_j-A_jA_i|>C_F\lambda\sqrt{L/W}\) is bounded by \(\exp(CL-C_F^2 L/2)\) for large t. The upper estimate discards only this angular price, and the denominator uses the small ball. Thus \(D^2\chi\le C_F'\lambda\sqrt L\) at the requested polynomial confidence.

Use the positive scalar Laplacian \(\Delta_{\rm lat}\) and \(Y=d_1\Delta_{\rm lat}^{-1}v\), so \(v=d_1^*Y\) on the slice. At fixed a and fixed lower input consider each successive band after all higher bands have been integrated out. Section 2 compares the **normalized conditional density** to the polynomial law of ON (4) at interpolation parameter one, with density ratio between \(e^{-2E}\) and \(e^{2E}\). This permits testing tails centered at the mean of that polynomial law. By ON (6) and its proof that mean in scaled X coordinates is bounded in maximum norm by \(O_L(q\lambda^{1-6(.08)})\). The first norm of the potential multiplier restricted to the band is \(O_L(1/q)\) by smooth dyadic decomposition followed by the rectangular projection. Hence the polynomial mean of its contribution to Y is \(o(\lambda)\).

The curvature bound \(c_* \Delta_{\rm lat}\) in scaled coordinates, also after linear tilts, gives the centered sub-Gaussian variance proxy
\[
                    C\lambda^2 W^{-1}\sum_{p\ne0} D(p)^{-2}
                          \le C'\lambda^2 L
\]
for each coordinate of that contribution. For v the inverse first power of D suffices. These grid estimates are on the comparable reference torus. A union over its polynomially many coordinates and the fixed number of bands, followed by the conditional comparison, gives
\(\|Y\|_\infty+\|v\|_\infty\le C_F\lambda L\) outside probability \(O_F(t^{-F})\). Integrate against the lower inputs and angles of each image. Each image has original mass at most one. Sum over the sixteen images, including the angular exceptions, and add the uncovered probability. This supplies a simultaneous witness under the ordinary law without conditioning on a selected sign. In particular the true band estimates refresh the potential even when the previous placement residual in OP (2) is larger than \(\lambda L\).

## 5. Initialization and induction

For \(\alpha\le .002\) use OL §1 and OK §2 on these shapes. With \(\xi=C_F\lambda\sqrt L\) the one-face comparison and a union bound give all face chords at most \(\xi\) with arbitrary polynomial confidence. The sorted handle paths and inverse continuation there use only the upper side A, the componentwise angle caps and the frequency floor. They give \(N_i|a_i|\le\pi/2+O(A^8\xi)\), distance \(O(\sqrt{\xi}+A^7\xi)\) to collinearity and \(\|v\|_\infty\le C A^7\xi\). The angle margin follows since \(A\sqrt{\xi}+A^8\xi=o(\lambda^{1/4})\). For (3) use the \(O(L^4)\) first norm of every rectangular band projector and
\[
            A^8\lambda^{.04}=O_L(t^{.016-.02})=o(1).
\]
All the inequalities allow fixed log powers. This gives the required coverage.

For larger \(\alpha\) choose a finite increasing sequence starting at .002 and ending at \(\alpha\), with positive successive differences at most .004. Allow \(\max(1,U_*)\) for rounding intermediate widths. At intermediate powers \(\alpha_0\) take \(A_0=4\lceil t^{\alpha_0}/4\rceil\). After completing §§1–4 at that width, use \(D=A_0/4\) in OP. The pressure on \([2D,4D]^4\) and the simultaneous witness on \((2D)^4\) are exactly the two preceding conclusions. OP yields coverage at the next width, including the last choice of A in the stated logarithmic range. The fixed pressure loss in OP §2 is charged before choosing the failure exponent in the previous witness. All requests involve only finitely many fixed exponents. The band and expansion orders can be fixed for the entire sequence using the largest \(\alpha\), and P can be increased to cover the finitely many deterministic logarithmic losses. In fact \(n^3\lambda^{.04}\le t^{-.008+o(1)}\) absorbs every such fixed loss in OP §6. This completes the induction.

**GAP.** The proof is conditional on the finite-order estimates listed above. Its orders, constants and onset need not remain controlled when \(\alpha\) varies with t. The law in (2) counts all states at polynomial times. A physical test with \(\log m\asymp t\) still requires control at much longer times or a bound on the extreme low-energy states.
