# YM-R145br | An explicit full-cut trial at all positive couplings

This is an additional author observation, separate from the first readings of YM-R145b. It uses (W3)–(W4) and the injectivity argument of `ledger/evidence/YM-R145b/wilson.md`. The claim concerns the defining \(\mathrm{SU}(2)\) group on a **fixed finite geometry** under that appendix's assumptions.

## 1. An operator independent of the unknown slab kernel

Let \(C\) be multiplication by the sum of normalized real spatial plaquette traces on the left cut. Let \(w=e^{-\beta V/2}\) be the known magnetic half weight on that cut. Define the real rank-one operator \(P=w\otimes w\) and the bounded skew-adjoint operator
\[
               L=[C,P]=(w C)\otimes w-w\otimes(w C).
\]
The notation \(wC\) inside a tensor means the function \(x\mapsto w(x)C(x)\). No division by \(\|w\|^2\) is made. The replacement kernel is
\[
                  k(x,z)=w(x)w(z)\,[C(x)-C(z)] .
\]
It is skew and bounded on the product of two copies of the full cut. Thus it belongs to (4) of `notes/YM-R145b-cut-rotations.md` with the set \(E\) of **all** links of the left cut. It is not a single-link observable. Its specification needs neither the integrated \(X_s\) nor a partition ratio.

## 2. Strict positive leading coefficient

Write \(j=a/2\), \(u=T^j w\), and use real inner products. Substitution into the last factor of (W4) yields exactly
\[
 \begin{split}
 \langle T^j(w C),L u\rangle
 &=\langle w C,T^j(w C)\rangle\,\langle w,T^j w\rangle
                                  -\langle w C,T^j w\rangle^2 .
 \end{split}
\]
This is the Gram determinant of \(wC,w\) in the quadratic form with operator \(T^j\). The two functions are linearly independent because \(C\) is nonconstant and \(w>0\). Both are continuous and gauge invariant. At \(j=0\) the operator is the identity. For \(j>0\) it is positive semidefinite, and at every \(\beta>0\) the argument following (W4) shows it is injective on the span of these functions. A vector of zero quadratic form for a positive semidefinite operator is in its kernel, by the square root or Cauchy for that form. Thus the restricted form is positive definite and its determinant strictly positive.

Since \(Q_k>0\), (W4) implies \(d_L(s)>0\) for all sufficiently small \(s>0\) at each fixed positive coupling and geometry. The Gram identity in YM-R145b (6) then gives \(G_{LL}>0\) on this interval and a strictly positive reduction \(d_L^2/G_{LL}\) of squared speed. Integrating gives a strict length improvement over the raw path. This proof has no exceptional positive couplings. It supplies no bound on the size of the interval or the resulting gain uniform in the cutoff.

## 3. Limitation

The local trial of (W1) uses only one replacement link and can have a zero leading coefficient not decided by that test. The present operator replaces the whole cut. The conditional ratio in (4) may have large fluctuations and computing the corresponding expectation can be difficult. A strict finite length improvement does not ensure that either criterion crosses a target threshold.
