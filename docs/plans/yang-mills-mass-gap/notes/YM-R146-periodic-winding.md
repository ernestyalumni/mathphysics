# YM-R146 | Winding rectangles at one full period

## Result

On an untwisted finite periodic Wilson lattice the charged transfer gives a plaquette lower bound for a rectangular loop even when one side runs through a whole period. In the winding test of YM-R143 this replaces a squared area by an area. Optimizing the individual charge weights gives a further improvement. For the fundamental \(SU(2)\) action a necessary condition for the six-percent strip is
\[
 m^2\varepsilon\ \ge\ \frac{25-3\sqrt{26}}{170},
\]
where \(\varepsilon\) is the mean mixed plaquette price on the cube of side \(2m\). Conditional on the paper estimate of YM-R144 this eventually rules out the strip if \(\beta/m^2\to\infty\). It does not address the proposed logarithmic tuning.

## Labels

**conjectured** for the finite paper derivations and their combination. **source-claims** for the literature comparisons. Rectangular log convexity is classical. No priority claim, numerical experiment or kernel verification.

## Evidence

### 1. A positive charged transfer on the periodic lattice

Use probability Haar measure, the compact image \(G\subset U(d)\), \(d\ge1\), and a single nonnegative inverse coupling \(\beta\). Each unoriented coordinate plane at each base contributes the price \(c(U)=1-\operatorname{Re}\operatorname{tr}(U)/d\) of its positively oriented plaquette. For periods \(P,N_1,N_2,N_3\) denote the integral of \(e^{-\beta S}\) by \(Z(P,N_1,N_2,N_3)\), where \(S\) is the sum of these prices. All periods in the rectangular argument are at least two. Denote by \(W(a,b)\) the expectation of the real normalized trace of the lifted rectangle, with \(a\) spatial links followed by \(b\) forward time links, then the two reverse sides. Reduce vertices modulo their periods. This defines an ordered word even if a side winds or two edges coincide. Write \(N\) for the spatial period in the chosen direction and \(P\) for the time period. Set \(W(a,0)=1\) for the degenerate word. Write \(\widetilde W(a,b)\) for the complex expected normalized trace in the reverse orientation. We show
\[
 W(a,b)\ge W(1,1)^{ab},\qquad
           1\le a\le N,\quad 1\le b\le P.                         \tag{1}
\]

Let \(x,y\) denote spatial configurations with law \(\nu\) equal to product Haar. Let \(V\) be the spatial sum of prices. Before integrating the time links use the scalar kernel
\[
 D(x,y)=e^{-\beta (V(x)+V(y))/2}
         \prod_e e^{-\beta c(x_e y_e^{-1})}.
\]
It is positive semidefinite. The real inner product of the unitary matrices in normalized Frobenius coordinates gives the real normalized trace term. Exponentiate by the series with nonnegative coefficients, take products over links and apply the two endpoint factors. This proves positivity of the continuous kernel on finite point sets and hence of its integral operator by approximation on a compact space.

Write \((g.y)_{uv}=g_u y_{uv} g_v^{-1}\) for the site gauge action. For the endpoints \(p,q\) of the spatial path \(h(x)\) of length \(a\), define \(R(g)A=g_p A g_q^{-1}\) on \(\mathcal E=M_d(\mathbb C)\), with inner product \(\operatorname{tr}(A^*B)/d\). This representation is unitary, including when \(p=q\). On the scalar and matrix-valued spatial spaces use
\[
 T(x,y)=\int D(x,g.y)\,dg,\qquad
 T_R(x,y)=\int D(x,g.y) R(g)\,dg .
\]
The integrals are over site variables using probability Haar. In the matrix case \(f(x)\mapsto R(g)f(g^{-1}.x)\) is a unitary representation. Averaging it gives an orthogonal projection commuting with \(D\otimes I\) by simultaneous gauge invariance of \(D\). The product of the kernel operator with that projection is \(T_R\), by changing variables in the spatial integral. In operator notation \(T_R=(D\otimes I)P_R=P_R(D\otimes I)P_R\) for this projection \(P_R\). Thus \(T_R\) is positive semidefinite and self-adjoint. The scalar case uses the trivial representation. This argument requires the gauge integration. A fixed nontrivial \(g\) can give a nonsymmetric scalar kernel since \(D(y,g.x)=D(x,g^{-1}.y)\), which need not be \(D(x,g.y)\). Both averaged operators are Hilbert–Schmidt by boundedness and finite fiber dimension.

Use the isometry \(Jf(x)=h(x)f(x)\) from scalar to matrix-valued spatial functions. At every integer \(0\le b\le P\),
\[
 \widetilde W(a,b)=\frac{\operatorname{Tr}(J^* T_R^b J T^{P-b})}
                   {\operatorname{Tr}T^P}.                       \tag{2}
\]
Indeed the mixed plaquette contributes \(x_{uv}g_vy_{uv}^{-1}g_u^{-1}\). Over the \(b\) charged steps the representation factors multiply in path order to \(A\mapsto C_p A C_q^{-1}\), where \(C_p,C_q\) are the products of the \(b\) temporal links at the two endpoints. Thus the insertion is
\(\operatorname{tr}(h(x_0)^* C_p h(x_b) C_q^{-1})/d\), the reverse of the stated loop up to cyclic order. Its real part is the required value. The expansion (3) below will give \(\widetilde W(a,b)=W(a,b)\ge0\). The ordinary remainder uses the same spatial slice and ordinary independent time links. The two half weights at each slice furnish the complete spatial action. When \(b=P\) the two insertions are evaluated on the **same** spatial configuration. When \(a=N\) the two temporal lines are identical and \(R\) acts by conjugation. Both facts are essential for the winding case. At \(b=0\), \(J^*J=I\). In all cases \(P\ge2\) permits cutting the cycle into two nonempty products of Hilbert–Schmidt steps and bounded multipliers. The trace equals its closed kernel integral by Fubini and the Hilbert–Schmidt pairing, including at the endpoints.

Take complete orthonormal eigenbases \((u_i,\lambda_i)\) of \(T\) and \((v_l,\eta_l)\) of \(T_R\), including null spaces. The numerator of (2) is
\[
 \sum_{i,l} |\langle v_l,J u_i\rangle|^2
              \lambda_i^{P-b}\eta_l^b .                            \tag{3}
\]
At zero exponent the factor is one even on the kernel. The sum is finite in value by the trace bound just given, or by Parseval at both endpoints and Hölder between them. For each interior \(b\) each summand is the geometric mean of its two neighbors, also when one eigenvalue is zero. Cauchy–Schwarz gives log convexity. It follows that \(W(a,b)\ge W(a,1)^b\) since \(W(a,0)=1\). If \(W(a,1)=0\) the statement is immediate. Otherwise positivity propagates and the consecutive ratios are nondecreasing. Exchange the roles of the two directions and repeat to get (1). Exchanging the directions only reverses an orientation inside a real trace. The construction permits unequal periods.

### 2. A weighted comparison of the exact midpoint laws

Take three spatial periods and one long temporal period all equal to \(N=2m\), with \(m\ge1\). Set \(X=Z(m,N,N,N)\), \(Y=Z(2m,N,N,N)\). Let \(L=T^m\). Integration gives the short-box slice marginal and the long-box joint law at times \(0,m\),
\[
 d\mu(x)=L(x,x)d\nu(x)/X,\qquad
 dP_2(x,y)=|L(x,y)|^2d\nu(x)d\nu(y)/Y .
\]
The continuous positive kernel satisfies \(|L(x,y)|^2\le L(x,x)L(y,y)\). For instance approximate point masses by probability densities on shrinking neighborhoods using full support of Haar. Positivity of the two-by-two quadratic form passes to the limit. Thus \((Y/X^2)dP_2\le d\mu\,d\mu\). These formulas use direct diagonal integration at \(m=1\).

Use a primitive scalar center element of order \(z\). For \(a\in(\mathbb Z/z)^3\) take the shortest signed representatives \(r(a_i)\), fixing ties, and put \(\ell_a=\sum_i |r(a_i)|\). Let \(U_i(x)\) be the three straight spatial holonomies based at the same point. Define \(H_a(x)=U_1(x)^{r(a_1)}U_2(x)^{r(a_2)}U_3(x)^{r(a_3)}\). For any nonnegative weights \(p_a\), not all zero, use the columns \(\sqrt{p_a}\operatorname{vec}(H_a(x))/\sqrt d\) of \(V_x\), and \(G_x=V_x^*V_x\).

A center multiplication on a fixed spatial seam in **every** time slice preserves the short Wilson measure. Each affected plaquette contains canceling central factors, also at temporal period one. The three independent multiplications give every pair of different charges a nontrivial relative phase. Hence \(\mathbb E_\mu G_x=\operatorname{diag}(p_a)\), and applying the measure inequality to the nonnegative \(\operatorname{tr}(G_xG_y)\) gives
\[
 \frac{X^2}{Y}\sum_a p_a^2\ \ge\
     \mathbb E_{P_2}\operatorname{tr}(G_xG_y)
       =\mathbb E\|V_x\widetilde V_y^*\|_F^2.                     \tag{4}
\]
The last expectation uses all links of the long box. Conjugate all upper words by the **same** temporal transport \(C\) at the base point. This is an isometry of the columns, leaving their Gram matrix unchanged. Cauchy–Schwarz with the identity of size \(d^2\), then Jensen, bounds the last expression below by
\[
 \frac{1}{d^2}\left(\sum_a p_a\,\mathbb E
       \operatorname{Re}\operatorname{tr}(H_a(x)^* C H_a(y) C^{-1})/d\right)^2 .
\]

On this cube \(0\le W(1,1)\le1\). Translation invariance and permutation of the four axes make the mean plaquette price the same in every plane. Write \(\varepsilon=1-W(1,1)\) and \(h=1-(1-\varepsilon)^{2m^2}\). For the normalized distance \(\rho=\|\cdot-\cdot\|_F/\sqrt{2d}\), equation (1) gives
\[
 \mathbb E\rho(U_i(x),C U_i(y) C^{-1})^2
       =1-W(2m,m)\le h\le 2m^2\varepsilon .
\]
The same transport works in all three directions. By telescoping products and using the triangle inequality in \(L^2\), the error for the \(a\)-th word is at most \(\ell_a^2 h\) in mean squared distance, including negative powers. Its mean real normalized overlap is therefore at least \(1-\ell_a^2 h\). Choose \(p_a=(1-\ell_a^2 h)_+\). The zero word has weight one. The linear combination inside the square is at least \(\sum_a p_a^2\), which is positive. This proves
\[
 \boxed{\displaystyle \frac{X^2}{Y}\ge
     \frac1{d^2}\sum_{a\in(\mathbb Z/z)^3}(1-\ell_a^2 h)_+^2 .}      \tag{5}
\]
These weights optimize this last lower bound by Cauchy–Schwarz against the positive part of the vector of individual lower bounds. This optimization concerns only the estimate after projection onto the identity matrix and Jensen's inequality. No optimality for (4) is asserted. No factorization of correlations or commuting holonomies is used. Equal weights and the average squared word length recover the simpler squared positive-part form of the YM-R143 argument with its area error reduced.

### 3. The six-percent test

In fundamental \(SU(2)\) the multiplicities of lengths \(0,1,2,3\) are \(1,3,3,1\). Thus \(50X^2\le53Y\) implies
\[
 1+3(1-h)^2+3(1-4h)_+^2+(1-9h)_+^2\le106/25.
\]
The left side decreases on \([0,1]\). At \(1/9\) it is \(116/27>106/25\), and at \(1/4\) it is \(43/16<106/25\). Between those two values it equals \(7-30h+51h^2\). Solving at \(106/25\) gives the smaller root \(h_*=(25-3\sqrt{26})/85\). Consequently a necessary condition is
\[
 \varepsilon\ge 1-(1-h_*)^{1/(2m^2)},\qquad
 m^2\varepsilon\ge h_*/2 .                                       \tag{6}
\]
The first form is equivalent to \(h\ge h_*\). The second weakens it using Bernoulli's inequality. For the cube, the pressure comparison in `notes/YM-R144-orbit-pressure.md`, (5) and section 5, gives \(\varepsilon\le C_d/(3\beta)\) for \(\beta>0\). It therefore suffices for exclusion in this argument that \(1-(1-C_d/(3\beta))_+^{2m^2}<h_*\), or more simply that \(\beta/m^2>2C_d/(3h_*)\). The constants need not give useful bounds on practical boxes. Thus \(\beta/m^2\to\infty\) implies \(h\to0\). More generally (5) then has lower limit at least \(z^3/d^2\), excluding the strip when \(z^3/d^2>53/50\). There is no converse. In particular this does not rule out a physical strip at \(\beta=O(\log m)\).

### 4. Prior work and checks

For the classical midpoint inequality \(W(a,b)^2\le W(a,b-1)W(a,b+1)\) in its applicable geometries, the following sources provide context. The full-period application here is proved directly. See P. V. Pobylitsa, *Inequalities for Wilson loops, cusp singularities, area law and shape of a drum*, arXiv:hep-th/0702123, p. 1, (1.2), for the rectangular inequality and its attribution to Bachas. R. Nissim, *Deconfinement For SO(3) Lattice Yang-Mills at Strong Coupling*, arXiv:2605.16162v2, pp. 14–15, Lemma 3.13 and (3.23), treats both lattice parities. L. Eriksson, *Exact All-Coupling Static Potential Concavity, Plaquette-to-Tension Upper Bounds …*, AIRR ARR-2026-5X5WNY29FY9HD9T9 v1, Theorem 2.1, pp. 2–3, gives the plaquette comparison for side lengths through half an even torus. That manuscript is not peer reviewed. Equations (2)–(3) explicitly cover one full period and do not assume those results.

The comparison of midpoint laws and the center-charge Gram construction come from YM-R143, equations (1)–(4). The pressure step uses YM-R144. For (6), the discriminant of \(1275h^2-750h+69\) is \(8100\cdot26\), the larger root exceeds \(1/4\), and the smaller root satisfies \(25(7-30h_*+51h_*^2)=106\). The sign-sensitive case is the branch between \(1/9\) and \(1/4\), where the length-three word has zero weight. All estimates above are paper arguments. No lattice data are used.

### Independent readings

Opus 5.5 (60249b3fd68db9a0d5425053171365e504cb9e3f33daabaca945bb0801709bfc) and Kimi (25602628efe5480964d95f83f56eb002ee64f4b67c27f715df0c3c8766fa0aaf) accepted the finite paper argument subject to explicit conventions. The revisions above distinguish the reversed complex loop from its real expectation, give the projection identity, spell out the degenerate and singleton cases, delimit the weight optimization and retain the exact power in the cold test. The pressure input is separate.

## Not done / not checked

The charged transfer identity and the use of the winding obstruction have not been kernel-checked. This lower bound does not prove that the short ratio is near one at any weakly coupled physical scale. It cannot be used as a sufficient condition with its inequality reversed. The pressure estimate controls a local price and gives no positive continuum spectral result.
