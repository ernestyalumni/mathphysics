# YM-R150 | A periodic conditional expectation for the surviving observables

## Result

Under the hypotheses of YM-R149 the positive-time projection on bounded slice marks has bounded representatives obtained by conditioning on a single slice of the actual periodic box. On these classes it is a conditional expectation. Compressed observables commute, and they recover products at strictly separated times. Compression can fail to preserve a product at a coincident time. A centered variance of a periodic prediction tests survival without a ground-state computation.

## Labels

**conjectured** for this paper argument, including the operator estimates. The finite partition inputs of YM-R149 have their own separate records. No new kernel check or measurement.

## Evidence

### 1. Periodic predictions and the finite error

Use exactly the group, common coupling on four boxes, proper filter, seed-selecting ultrafilter \(\mathcal U\) and units of YM-R149. In particular \(M\to\infty,\ m=LM,\ n/m\to\infty\) with fixed positive integer \(L\). The assumed frequent event is \(\beta\ge0\) and \(50Z(m,2m)^2\le53Z(2m,2m)\), with time listed first. On the selected boxes of side \(2n\) let \(W,\Omega\) be the normalized transfer and positive unit leading vector of that note. In this argument the exact spectral inputs are
\[
 W\Omega=\Omega,\qquad 0\le W\le I,\qquad
 \sum_{i\ne o}\lambda_i^n\le\delta=(425/6796)(99/100)^{n/m}<1
\]
with \(o\) the leading index. Use \(Z'=\operatorname{Tr} W^{2n}\), \(\pi\) the single-slice law on this periodic box, and \(\nu=\Omega^2\,dx\) with \(dx\) product probability Haar.

For a bounded function \(f\) define two predictions
\[
 Q_k f(x)=\mathbf E_{2n}[f(X_k)\mid X_0=x],\qquad
 S_k f=W^k(f\Omega)/\Omega .
\]
Take both maps to be the identity at zero. For \(0<k<2n\), the first uses the density
\[
 \frac{W^k(x,y)W^{2n-k}(y,x)}{W^{2n}(x,x)}\,dy.
\]
Here the superscripts on kernels denote integral powers. The denominator is positive continuous and \(\pi(dx)=W^{2n}(x,x)\,dx/Z'\). The kernel gives a continuous version even for bounded Borel marks. Both maps preserve one, positivity and supremum bounds. \(Q_k\) preserves \(\pi\) and is self-adjoint there. \(S_k\) preserves \(\nu\), is self-adjoint there and satisfies the exact semigroup law. For \(k>0\) in this range both maps give site-gauge-invariant functions, by separate invariance of the kernel in each argument.

Put \(d_k=\delta^{2-k/n}\) for \(0\le k\le n\). For all unit-bounded \(h,f\), keeping the normalization unchanged gives
\[
 \left|\langle h,Q_k f\rangle_\pi
       -\langle h,S_k f\rangle_\nu/Z'\right|\le d_k/Z'.                \tag{1}
\]
In the cyclic trace replace the exterior power \(W^{2n-k}\) by the leading projection. The error in trace norm is \(\sum_{i\ne o}(\lambda_i^n)^{2-k/n}\le d_k\), and the rest of the product has operator norm at most one. The same proof works for \(k=0\). Applying (1) also at zero to \(h,S_k f\) and taking the supremum over \(h\) gives
\[
 \|(Q_k-S_k)f\|_{L^1(\pi)}\le (d_k+\delta^2)/Z'.                     \tag{2}
\]
The squared \(L^2(\pi)\) error is at most twice this bound. The squared \(L^2(\nu)\) error is at most \(Z'\) times the squared \(L^2(\pi)\) error since \(\nu\le Z'\pi\) by the nonnegative spectral expansion. No lower bound on \(\min\Omega\) uniform in the regulator is required.

If \(j+k\le n\), then
\[
 \|Q_j Q_k-Q_{j+k}\|_{L^\infty\to L^1(\pi)}
 \le(d_j+d_k+d_{j+k}+\delta^2)/Z'.                                 \tag{3}
\]
Indeed, replacing \(Q_k f\) by \(S_k f\) costs (2) by \(L^1(\pi)\) contraction. Pair the remaining two terms with \(h\) and use (1) for \(j\) and \(j+k\). Their main terms cancel because \(S_jS_k=S_{j+k}\). Thus for any unit-bounded complex mark and \(2k\le n\),
\[
 \left|\operatorname{Var}_\pi(Q_k f)
       -\Big(\mathbf E_{2n}\overline{f(X_0)} f(X_{2k})
             -|\mathbf E_\pi f|^2\Big)\right|
 \le (2d_k+d_{2k}+\delta^2)/Z'.                                     \tag{4}
\]
Use \(Q_k^*=Q_k\) and preservation of means. This tests a variance by a two-time correlation on the same torus. It does not assert an exact Markov property for the periodic process.

### 2. Lifting a projected vector to one bounded family

Recall \(\eta_f=[f_r\Omega_r]\), \(B=[W_r^{M_r}]\), \(\Pi=1_{(0,1]}(B)\), \(\boldsymbol\Omega=[\Omega_r]\) from YM-R149. Take all uniformly bounded continuous slice families modulo the ideal \(\eta_f=0\). It is an ideal by the supremum inequality, and is closed under conjugation. Equivalence is also zero limiting squared norm under \(\pi\) by (1) at zero and \(Z'\to1\). Denote the subalgebra of classes satisfying \(\Pi\eta_f=\eta_f\) by \(\mathcal A_0\). Closure under products follows by the time difference test (6) of YM-R149 and the two-term product identity. Write \(\mathcal J\) for the closed span of all bounded vectors and \(\mathcal K\) for the closed span from \(\mathcal A_0\).

For every \(t>0\), (2) gives
\[
 \eta_{Q_{\lfloor tM\rfloor} f}= B^t\eta_f \in \mathcal K.
\]
As usual ignore the complement of an ultrafilter member on which \(1\le\lfloor tM\rfloor\le n\), defining arbitrary bounded continuous representatives there. The displayed membership follows because the vector is in the range of \(\Pi\) and has a uniformly bounded representative. Let \(t\downarrow0\). Thus \(\Pi\mathcal J=\mathcal K\), and \(\mathcal K\) reduces the semigroup. In particular a bounded family with a contact component can still leave a nonvacuum projection.

The projected vector has a **single** bounded representative with the original bound. Rescale to a unit bound. For each fixed positive integer \(a\) let \(c_a\) be the ultralimit of the uncentered autocorrelation at delay \(2\lfloor M/a\rfloor\), equal to \(\langle\eta_f,B^{2/a}\eta_f\rangle\). At each regulator take the largest integer \(p\le\sqrt M\) for which \(2M\le n\) and the corresponding correlations are within \(1/a\) of \(c_a\) for all \(1\le a\le p\). Use a zero representative if none exists. Each finite list is eventually satisfied along \(\mathcal U\), so \(p\to\infty\) there. With \(k=\lfloor M/p\rfloor\), \(k\to\infty\), \(k/M\to0\), and the autocorrelation at \(2k\) tends to \(\|\Pi\eta_f\|^2\).

For \(R=[W^k]\) the vanishing-delay bound gives \(\Pi\le R\le I\), hence \(R\Pi=\Pi R=\Pi\). By (1) the squared norm of \(R\eta_f\) equals this last autocorrelation limit. Its component in the range of \(\Pi\) already has that norm, so \(R\eta_f=\Pi\eta_f\). By (2) the bounded family \(Q_k f\) represents the same vector. This construction works for a prescribed countable list at once by imposing the tests for families \(1,\ldots,a\) at index \(a\). It supplies no common vanishing delay for an arbitrary uncountable list.

### 3. The conditional expectation and its scope

Let \(E f\) denote the unique class with \(\eta_{Ef}=\Pi\eta_f\). The construction gives a positive, unit-preserving linear projection onto \(\mathcal A_0\), where positivity means admitting a nonnegative representative. It respects conjugation and preserves the limiting mean. Linearity and independence of all selected representatives follow from the vector equality. For \(h\in\mathcal A_0\), multiplication \(D_h\) by any bounded representative reduces \(\mathcal K\) by closure under products and adjoints. On \(\mathcal J\) any two such choices act identically by the ideal property. Since \(\Pi\) restricted to \(\mathcal J\) is the orthogonal projection onto \(\mathcal K\), one has \(E(hf)=hE(f)\). This is a conditional expectation on the algebra of bounded classes.

The orthogonal compression of \(D_f\) to \(\mathcal K\) equals multiplication by \(E f\) there, first on the dense vectors \(\eta_h\) and then by boundedness. Thus all these compressions commute. Moreover
\[
 A_{|f|^2}-A_f^* A_f\ge0,\qquad
 \langle\boldsymbol\Omega,(A_{|f|^2}-A_f^*A_f)\boldsymbol\Omega\rangle
      =\|(I-\Pi)\eta_f\|^2,
\]
where \(A_f\) denotes the compression. Positivity is the squared norm of the component outside \(\mathcal K\) after applying \(D_f\). Equality as operators holds exactly for \(f\in\mathcal A_0\), by the vacuum test in one direction and reduction in the other. Equivalently, multiplication by this class passes through compression against **every** other class in both orders. Equality for an individual pair need not force this.

In the ordered correlation of YM-R149 at strictly separated scaled times, replace each bounded mark by \(E f\) on \(\mathcal K\). Indeed each intervening positive power of \(B\) sends \(\mathcal J\) into \(\mathcal K\) and kills the part of \(\mathcal J\) orthogonal to \(\mathcal K\). For coincident insertions first multiply the marks, then apply \(E\). For instance at zero coupling the mean-zero real half trace of a fundamental two-color plaquette has \(A_f=0\) but \(A_{|f|^2}=I/4\) on the surviving line. For unbounded marks with small square tails on the periodic law, clipping and \(\nu\le Z'\pi\) give \(\eta_f\in\mathcal J\) and \(\Pi\eta_f\in\mathcal K\). This last statement concerns vectors only.

## Not done / not checked

GAP: no uniform lower bound for (4) on any calibrated family. The representative can depend on the entire spatial slice, on the chosen ultrafilter and on the word. This conditional expectation does not supply local continuum fields, or identify a physically preferred algebra or time unit. All statements assume the seed or the displayed operator estimate. No four-dimensional mass gap follows.

## Resume here

Compare the surviving bounded space with the full continuous space. Seek an event on one slice with positive centered covariance at one fixed scaled separation. Check whether joint total variation or an isolated low eigenvalue suffices.
