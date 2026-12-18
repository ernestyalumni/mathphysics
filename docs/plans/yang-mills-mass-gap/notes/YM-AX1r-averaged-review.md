# YM-AX1r. Cross-family review of the averaged estimate

## Verdict

**Changes** to AX1 at `a2d2f577`. Accept the averaged split,
Theorem A for independent cells, and the two individual Gaussian
quadratic formulas. Correct the universal assertion about the
gauge-invariant maximal correlation and the constant in Result 3.
The original HEX7b review `e12089cae` and tracker comment 1902 already
cover the sufficiency of averaged (X) for Theorem 114. This review
reopens the source and confirms it. No new numerical acquisition.

## 1. Source and independent-cell theorem

The source is Hexagon 2610.00341v7, main.tex lines 8955–9018
(Theorem 114), 9308–9367 (Theorem 119), and 9490–9515
(Corollary 121 and proof). In Theorem 114 the input (X) is
used only after summation, with the family
\(g_x=F_f-P_{T(x)}F_f\) from a single function \(F_f\).
The two surviving bounds are
\[
 \sum_x\|g_x\|^2-\sum_x\|\Pi_{\mathcal F_x}(g_x\circ c)\|^2
 \ge(1-\bar\rho^2)\sum_x\|g_x\|^2
\]
and
\[
 \Big\|\sum_x w_x\Big\|^2\le R\bar\rho^2\sum_x\|g_x\|^2.
\]
The latter uses (D) on this same family and orthogonal projection
onto the complement of the coarse functions. With (F) the Young
bound is the printed one with \(\bar\eta=\bar\rho\sqrt{RC_F}/n'^2\).
The unequal-charge variant has the separate condition
\(\bar\rho^2+\bar\eta^2<1\), as established in `e12089cae`. A summable
tower of these losses still requires the stated scale control on
\(C_F\) and \(R/n'^4\) (uniform bounds suffice). The averaged form
alone supplies neither. Theorem 119(ii) gives the coarse operator
form by the conditional Wilson lift in (i).

The positive-coupling constant in E5 is correct:
\(\xi=9\beta/2,\ q=\xi/(1-\xi)\), in particular \(q=9/191\)
at \(\beta=1/100\), and \(q<1\) for \(\beta<1/9\).
The proof does not enlarge that range by averaging.

Theorem A is sound on the independent-cell product model.
Each Hoeffding component is a tensor product of centered
coordinate spaces, with closure allowed. In a window, the component
vanishes if a represented cell is wholly hidden. Otherwise at
least one observed cut cell contracts by \(\sqrt{\lambda_*}\).
The projected components for distinct support sets remain
orthogonal by independence and conditional mean zero. This
proves both statements in Lemma 1 and allows summation on
nonnegative squared norms even for an infinite lattice.

In Lemma 2, associate to each boundary-only translate \(y\)
the \(m\) interior-hitting translates \(y-sv_{j(y)}\).
For a fixed index \(j\), a collision of two such targets would
put the witness point of the later translate into the interior
of the earlier translate. The injectivity argument is correct.
Thus each interior-hitting translate is charged at most \(J\)
times. This proves \(N_1/(N_1+N_{\rm interior})\le J/(J+m)\).

For the geometry stated in E2 the worst class has \(J=4\) and
\(m=n'/2-1\), so the general counting formula gives
\(8/(n'+6)\), as in E2 itself, rather than the \(8/(n'+8)\) in
Result 3. In the independent fine-sign realization, if \(u\) of
four signs are seen and \(v=4-u\) are hidden, the one-cell ratio is
\[
 \frac{\tau^{2v}(1-\tau^{2u})}{1-\tau^8}
 =\frac{\sum_{j=v}^3(\tau^2)^j}{\sum_{j=0}^3(\tau^2)^j}
 \le \frac u4.
\]
The numerator averages the smallest \(u\) terms. Thus if at most
three signs are seen, \(\lambda_*<3/4\) for \(0<\tau<1\) and the
E2 bound \(6/(n'+6)\) is valid for the independent geometry.
The product constraint in the actual control invalidates the
independent-cell decomposition. All the class values reported
from the constrained control require their own argument.

## 2. Gaussian second-order ratios

Use nested Gaussian linear records \(\mathcal G\subset\mathcal F\).
For scalar flux \(Z\) centered before conditioning write
\(Z=M+Y+U\), where \(M=\Pi_{\mathcal G}Z\), \(Y=\Pi_{\mathcal F}Z-M\),
and \(U=Z-\Pi_{\mathcal F}Z\) are independent centered Gaussians.
Write their variances \(m_2,\ v-v_F,\ v_F\), respectively;
\(v=V_{\mathcal G}>0\). Set \(\lambda=(v-v_F)/v\).
For the already conditionally centered quadratic
\((Z-M)^2-v\) its projected squared norm relative to its original
squared norm is \(\lambda^2\), by the Gaussian fourth moment.
For the ordinary square the coarse residual and its fine
projection are
\[
 Z^2-\Pi_{\mathcal G}Z^2=2M(Y+U)+(Y+U)^2-v,
 \qquad
 \Pi_{\mathcal F}(Z^2-\Pi_{\mathcal G}Z^2)=2MY+Y^2-(v-v_F).
\]
The two terms within each expression are orthogonal.
Their total squared norms are \(4m_2v+2v^2\) and
\(4m_2\lambda v+2\lambda^2 v^2\). The ratio is therefore
\[
 \frac{\lambda(\lambda v+2m_2)}{v+2m_2}.
\]
Independent identical colors add their variances and give the same
ratio. These are the formulas in E4 and justify the square-mark
calculations. They do not determine the all-function norm.

**Counterexample to the inference about invariant maximal correlation.**
Let \(X,Y,Z'\) be independent standard three-component normal
vectors. The coarse record is \((X,Y)\), its exterior is \(Y\),
and the fine exterior records \(Y\) and
\(E=rX+\sqrt{1-r^2}Z'\) with \(0<r<1\). The law and records respect
simultaneous SO(3) color rotations. The squared linear
correlation of the innovations is \(r^2\). The real quadratic
color-invariant coarse mark \(g=X\cdot Y\) is centered given \(Y\).
Its conditional mean given the fine exterior is \(rE\cdot Y\).
The squared norms of \(g\) and this conditional mean are \(3\) and
\(3r^2\), respectively. The invariant maximal correlation thus
equals \(r\), as the unrestricted conditional Gaussian
correlation is also \(r\). It need not equal \(r^2\).
A product of an interior innovation and an exterior coordinate
is invariant but is first order **in the innovation**. Conditional
centering and removal of the exterior record are the issue.

The Gaussian canonical-correlation theorem on the entire jointly
Gaussian system, with no shared record and with restrictions to
homogeneous chaos of degree at least two, would have a squared
correlation in the resulting norm. The nested projection in
(X) has a shared record. Also nonlinear adjoint-invariant functions
can have higher odd degrees, so no blanket restriction to quadratic
functions follows from invariance. Retain the numerical one-mark
ratios and lower bound from the squared innovation in E4. Remove the
assertion \(\rho_{\rm inv}=\rho_{\rm lin}^2\) in general. To infer a
numerical value for the unrestricted or invariant norm one would
need additional estimates on the full centered spaces.

## 3. Scope

The averaged operator acts on the coherent family of coarse residuals,
so the single-cut dual norm of R552 remains separate. No change to the
original registration or results is needed for the individual square
marks. Predictions for an all-function Wilson constant must reflect the
distinction in Section 2. This review used the source and hand algebra,
without rerunning the recorded solvers or making a Wilson continuum
claim.
