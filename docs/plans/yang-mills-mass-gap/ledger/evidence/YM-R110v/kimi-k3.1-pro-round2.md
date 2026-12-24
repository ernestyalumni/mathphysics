Second referee report by kimi-k3.1-pro (hosted model), December 24, 2026 (UTC). Prompt: referee-prompt-round2.txt. Unedited.

**A. Correct.** At \(l=2\), put \(a_k=1-\cos(\pi k/6)\), \(k=0,\dots,11\), with multiplicity \(d_0=d_6=1\) and \(d_k=2\) otherwise. The parity condition gives, for each \(k\), four modes at each of
\[
\cosh\omega=c=2+a_k,\quad 3+a_k,\quad 4+a_k .
\]
Writing \(q(c)=(c+\sqrt{c^2-1})^{-6}\) and \(F(c)=2\log((1+q)/(1-q))\), one therefore has
\[
\kappa_G=4\sum_kd_k\sum_{r=2}^4F(r+a_k),\qquad F=4q+O(q^3).
\]
For example, \(q(2)=(2+\sqrt3)^{-6}=3.70096\times10^{-4}\), and the \(k=0\) contribution is
\[
16(q(2)+q(3)+q(4))=0.0063969\ldots .
\]
The \(k=\pm1\) and \(k=\pm2\) shells contribute approximately \(0.00832\) and \(0.00302\); completing the shells gives \(0.01942\). The same finite summation gives \(0.00799\) and \(0.00559\) at \(l=3,4\).

For the monotonicity, with \(p=x/l\),
\[
\frac{d}{dl}(l\omega)=\omega-\frac{\sum_jp_j\sin p_j}{\sinh\omega}\ge0,
\]
by the two displayed inequalities. Thus the modes already present at \(l=4\) do not increase thereafter. For new modes, \(\omega\ge.484|p|\) gives \(q\le e^{-1.452|x|}\); the geometric tail is below \(3\times10^{-6}\). Hence the \(l\ge4\) bound, and consequently both stated bounds, follow.

**B. Correct.** Here
\[
E\le C'V^{5/2}\Lambda^3\sqrt{\log\beta/\beta}
\le C l^{13}\sqrt{\log\beta/\beta}.
\]
Taking \(\beta\ge Cl^{27}\) makes this \(O(l^{-1/2}\sqrt{\log l})\), so an absolute \(C\) gives the required smallness for all \(l\ge2\). The power \(27\) is sufficient, though not optimal.

Since \(V_D=2V_B\), the powers \(t^{-9V/2}\) cancel in \(2\log G_B-\log G_D\). Also \(r_X=O(\beta^{-1})\), so the sector-dependent term disappears. The \(\beta\to\infty\) identification is therefore valid. Finally,
\[
.0195+.01=.0295<1/19=.0526315\ldots .
\]
With \(n=3l\), \((\lambda_2/\lambda_1)^n\le12/95\) gives the stated gap on circles \(3l\,2^i\), \(i\ge1\).

**C. The algebra follows, but the RG input is not yet justified.** Indeed, the class-\(a\) scalars contribute at most \(\eps_1\), while
\[
r_X\le e^{C^b-C^a}\frac{\int\rho_b}{\int\rho_a}
\le e^{\eps_1+2v}/t=q .
\]
For \(q\le1/2\), the last logarithm in (1) is at most \(6q\); replacing the two Laplace integrals costs \(3(v+E)\), and (R3) contributes \(u\). This proves the displayed estimate. The thresholds also work: \(.0195+.033<1/19\) and \(.0056+.046<1/19\).

A common \(\phi_j\) for \(B\) and \(D\) is plausible for a local RG flow: finite-volume dependence can be confined to winding polymers, as remark (d) says. The same argument does **not** justify independence of \(z\). The additional signed stack can change polymer activities locally on its sheet; pointwise (H1) with one common \(\phi_j\) forces such differences to be exponentially small. Without that estimate, the crucial bound on \(e^{C^b-C^a}\), and hence on \(q\), is unavailable.

Likewise, one common \(H\) at all four flat connections is an extra symmetry/determinant assumption, not something a generic effective action supplies; otherwise one must retain separate \(H_\Gamma\). (R3) itself assumes the essential determinant comparison. Remarks (a)–(c) and (e) are conditionally correct, but (a) requires strong uniformity and \(\beta\)-independence.

**D. “Scalars of any size do no harm” is false without uniformity.** An arbitrary box scalar \(s_X\) changes \(\kappa\) by \(2s_B-s_D\): taking \(s_B=s_D=s\) leaves an arbitrary \(s\). Sector-dependent scalars also multiply \(r_X\) by \(e^{C^b-C^a}\). Even within (H1)–(H2), the error is proportional to \(A\); growing \(A\), shrinking \(\kappa\), or sector-dependent activities can invalidate the argument. Uniform bounds—not mere extensivity or size—are essential.
