## Referee verdict

Within the Wilson-transfer framework stated in the text—positivity, the central one-link electric kernel, and \(h^{2}dX\) as the magnetic probability measure—I can reproduce (1)–(4). I find no gap in the Hessian estimate, the successive conditioning, or the high-\(\beta\) variational argument. The new bound really concerns the **full magnetic average**, not a flat-background supremum.

The conclusion about \(U>8\) is exact rational arithmetic. By contrast, the historical \(12L^{3}\rho^{4}\) supremum statement and the assertions about YM-R129 are quotations from the source, not independently reconstructed here. Nothing in the proof determines the true \(s_n\) or physical purity.

### 1. Character norms and reduction to magnetic expectations

For SU(2), \(\chi(g)=\operatorname{Tr}_{\mathbf2}g=2u_1\) on unit quaternions. Haar measure gives
\[
\int \chi(g)\,dg=0,\qquad \int \chi(g)^2\,dg=1,
\]
the latter also following from \(\chi_{1/2}^2=\chi_1+\chi_0\). A simple plaquette holonomy is Haar distributed when its links are independent Haar variables, so \(\|\chi_p\|_2=1\). For two distinct plaquettes, choose an edge in the symmetric difference of their edge sets and integrate it: the other plaquette is fixed, while the plaquette containing that edge has zero conditional mean. Thus they are orthogonal. The assumption \(L\ge4\) avoids short-periodic-loop complications.

Schur’s lemma gives the one-link matrix average \(\rho I\), with
\[
\rho=\frac12\int \operatorname{Tr}g\,\frac{e^{\beta u_1}}{c(\beta)}\,dg
=\frac{c'(\beta)}{c(\beta)} .
\]
Four links therefore give eigenvalue \(\rho^4\) on each \(\chi_p\), while constants have eigenvalue one. Subtracting the corresponding orthogonal projections from the positive electric operator and conjugating by \(h\) yields, exactly,
\[
\operatorname{Tr}T\ge 1+\rho^4\sum_p\int h(X)^2|\chi_p(X)|^2\,dX .
\]
This is (3). Haar measure is used only to construct the operator projections; the remaining expectations are still under the unmodified magnetic measure.

### 2. The conditional Hessian computation

Fix every spatial link except one edge of \(p\). That edge occurs in four spatial plaquettes, so its conditional density has the form
\[
\frac{e^{b e\cdot u}}{c(b)},\qquad 0\le b\le4\beta ,
\]
and \(\chi_p=2v\cdot u\), with \(e,v\) fixed unit vectors. Consequently
\[
\mathbb E(\chi_p^2\mid\text{other links})
=\frac4{c(b)}\,v^{T}\bigl[\operatorname{Hess}c(|y|)\bigr]_{y=be}v .
\]
The Hessian has longitudinal eigenvalue \(c''(b)\) and transverse eigenvalue \(c'(b)/b\). From
\[
c(b)=\sum_{k\ge0}a_kb^{2k},\qquad
a_k=\frac{4^{-k}}{k!(k+1)!},
\]
one obtains
\[
c''(b)-\frac{c'(b)}b
=\sum_{k\ge1}2k(2k-2)a_kb^{2k-2}\ge0 .
\]
Thus the smallest eigenvalue is \(c'/b\). At \(b=0\), its continuous limit is \(1/4\), giving conditional second moment \(1\); there is no division-by-zero gap.

Now put weights \(w_k=a_kb^{2k}/c(b)\). Differentiation gives
\[
\mathbb E_w k=\frac{bc'(b)}{2c(b)}\le\frac b2,
\]
because \(c'/c\) is the mean of a coordinate of a unit vector. An index shift using \(a_{k+1}=a_k/[4(k+1)(k+2)]\) verifies the stated identity
\[
\frac{4c'(b)}{bc(b)}=\mathbb E_w\!\left[\frac2{k+2}\right].
\]
Jensen and \(\mathbb E_wk\le b/2\) therefore give
\[
\mathbb E(\chi_p^2\mid\text{other links})
\ge \frac{4c'(b)}{bc(b)}
\ge \frac2{2+\mathbb E_wk}
\ge\frac4{4+b}
\ge\frac1{1+\beta}.
\]
Taking \(b=\beta\) also proves \(\rho(\beta)\ge\beta/(4+\beta)\). An adverse special case is \(b=0\), possibly through cancellation even when \(\beta>0\): the conditional second moment is exactly \(1\), comfortably above the claimed bound.

### 3. Successive conditioning and the exponential bound

The specified \(xy\)-plaquettes with even \(x,y\) base coordinates and arbitrary height are edge-disjoint and number \(L^3/4\). For a subset \(S\), let \(\Psi_S=\prod_{p\in S}\chi_p\). These products are Haar-orthonormal and have electric eigenvalue \(\rho^{4|S|}\).

To estimate \(\mathbb E_{\rm mag}\Psi_S^2\), select an edge of one member of \(S\). Every other factor is measurable with respect to the remaining links because the plaquettes are edge-disjoint. The conditional bound above removes one factor at the cost of \(1/(1+\beta)\). Repeating gives
\[
\mathbb E_{\rm mag}\Psi_S^2\ge(1+\beta)^{-|S|}.
\]
No factorized magnetic measure has been substituted. Summing all subset projections therefore proves
\[
\operatorname{Tr}T\ge
\sum_S\left(\frac{\rho^4}{1+\beta}\right)^{|S|}
=\left(1+\frac{\rho^4}{1+\beta}\right)^{L^3/4},
\]
which is (2).

### 4. The all-\(\beta\) entropy trial

Let \(N=3L^3\), \(A=\sum_p\chi_p/2\), and \(Z_{\rm mag}=\int e^{\beta A}dX\). Cubic symmetry and convexity give
\[
F'(\beta)=\mathbb E_{\rm mag}(\chi_p/2),
\qquad F'(\beta)\ge F(\beta)/\beta .
\]
For the product trial \(q_a(u)=e^{au_1}/c(a)\), both oriented and inverse-oriented links have expected matrix \(\rho(a)I\). Hence every plaquette has trial mean half-trace \(\rho(a)^4\). Jensen’s variational inequality yields, since there are equally many spatial links and plaquettes,
\[
F(\beta)\ge \beta\rho(a)^4-H(a),\qquad
H(a)=a\rho(a)-\log c(a).
\]
At \(a=8\), \(H(8)\le8\), and \(\rho(8)\ge2/3\). Therefore
\[
F'(\beta)\ge\rho(8)^4-\frac8\beta
\ge\frac{16}{81}-\frac8\beta .
\]
For \(\beta\ge64\),
\[
\frac{16}{81}-\frac18=\frac{47}{648}.
\]
Since \(\mathbb E\chi_p^2\ge(\mathbb E\chi_p)^2=4F'(\beta)^2\),
\[
\mathbb E\chi_p^2\ge4\left(\frac{47}{648}\right)^2>\frac1{65},
\]
because \(4\cdot47^2\cdot65=574340>419904=648^2\). In fact this high-\(\beta\) branch is slightly sharper: \(47/648>1/14\), so it gives \(\mathbb E\chi_p^2>1/49\).

For \(0\le\beta\le64\), the conditional estimate already gives \(\mathbb E\chi_p^2\ge1/(1+\beta)\ge1/65\). Combining the branches with (3) proves (1), including its maximum.

### 5. Exact finite-box arithmetic and \(L\)-dependence

At \(L=8\), \(\beta=23/10\),
\[
\rho\ge\frac{23}{63},\qquad \frac1{1+\beta}=\frac{10}{33},
\]
so (1) gives
\[
U\ge1536\left(\frac{23}{63}\right)^4\frac{10}{33}
=\frac{5120}{11}\left(\frac{23}{63}\right)^4 .
\]
This exceeds \(8\), since
\[
5120\cdot23^4=1\,432\,785\,920
>
1\,386\,260\,568=8\cdot11\cdot63^4 .
\]
Thus \(U>8\) is derived, not an unverified numerical quotation.

At fixed \(\beta>0\), (2) is exponential in \(L^3\). Uniformly for \(\beta\ge\beta_0>0\), with \(r_0=\beta_0/(4+\beta_0)\),
\[
U\ge \frac{3r_0^4}{65}L^3 .
\]
If instead \(U\le1\) along growing \(L\), the uniform floor forces \(\rho\to0\), hence \(\beta\to0\). Eventually the \(1/(1+\beta)\) branch applies, and \(\rho=\beta/4+O(\beta^3)\) gives
\[
3L^3\frac{\beta^4}{256}(1+o(1))\le1+o(1),
\]
hence the stated necessary scaling \(\beta\le(4\,3^{-1/4}+o(1))L^{-3/4}\).

### 6. Scope and vocabulary

All character and moment calculations here are **SU(2)** calculations. \(\mathbb Z_2=\{\pm I\}\) is the center; “center-neutral” does not turn the computation into a \(\mathbb Z_2\) character calculation. Likewise \(Z_{\rm mag}\) and \(Z(n)\) denote partition functions, not the center.

At a flat background, \(\chi_p^2=4\), so the formal sum in (3) would produce the factor \(4\cdot3L^3=12L^3\). This is consistent with the quoted old supremum coefficient, but does not independently prove that old result. The new theorem instead controls magnetic expectations uniformly, including arbitrarily large \(\beta\).

Finally,
\[
1+s_1=\frac{\operatorname{Tr}T}{\lambda_0}=\frac{U+1}{\lambda_0}.
\]
Thus large \(U\) obstructs replacing \(\lambda_0\) by one in the comparison, but does not show that \(s_1\), \(s_n\), or physical purity is large: an unknown growing \(\lambda_0\) could compensate. The text correctly states this limitation.
