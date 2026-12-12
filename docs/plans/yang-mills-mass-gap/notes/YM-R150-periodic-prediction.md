# YM-R150 | A periodic conditional expectation for the surviving observables

## Result

Under the hypotheses of YM-R149 the positive-time projection on bounded slice marks has bounded representatives obtained by conditioning on a single slice of the actual periodic box. On these classes it is a conditional expectation. Compressed observables commute, and they reproduce ordered correlations at strictly separated times. Compression can fail to preserve a product at a coincident time. A centered variance of a periodic prediction tests survival without a ground-state computation.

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
Use \(Q_k^*=Q_k\) and preservation of means. This tests a variance by a two-time correlation on the same torus. More explicitly, for \(k/M\to t>0\) the limiting prediction variance is
\[
 \left\|e^{-tH}(I-P)\Pi\eta_f\right\|^2,
\]
where \(P\) projects on the vacuum. It is positive exactly when \((I-P)\Pi\eta_f\ne0\). This is the correlation test of YM-R149 at time \(2t\). It supplies no new lower bound and does not assert an exact Markov property for the periodic process.

### 2. Lifting a projected vector to one bounded family

Recall \(\eta_f=[f_r\Omega_r]\), \(B=[W_r^{M_r}]\), \(\Pi=1_{(0,1]}(B)\), \(\boldsymbol\Omega=[\Omega_r]\) from YM-R149. Take all uniformly bounded continuous slice families modulo the ideal \(\eta_f=0\). It is an ideal by the supremum inequality, and is closed under conjugation. Equivalence is also zero limiting squared norm under \(\pi\) by (1) at zero and \(Z'\to1\). Denote the subalgebra of classes satisfying \(\Pi\eta_f=\eta_f\) by \(\mathcal A_0\). Closure under products follows by the time difference test (6) of YM-R149 and the two-term product identity. Write \(\mathcal J\) for the closed span of all bounded vectors and \(\mathcal K\) for the closed span from \(\mathcal A_0\).

For every \(t>0\), (2) gives
\[
 \eta_{Q_{\lfloor tM\rfloor} f}= B^t\eta_f \in \mathcal K.
\]
As usual ignore the complement of an ultrafilter member on which \(1\le\lfloor tM\rfloor\le n\), defining arbitrary bounded continuous representatives there. Indeed \(\nu\le Z'\pi\) and (2) give \(\|(Q_kf)\Omega-W^k(f\Omega)\|_2^2\le 2(d_k+\delta^2)\) for a unit bound. The displayed membership follows because the vector is in the range of \(\Pi\) and has a uniformly bounded representative. Let \(t\downarrow0\). Thus \(\Pi\mathcal J=\mathcal K\), and \(\mathcal K\) reduces the semigroup. In particular a bounded family with a contact component can still leave a nonvacuum projection.

The projected vector has a **single** bounded representative with the original bound. Rescale to a unit bound. For each fixed positive integer \(a\) let \(c_a\) be the ultralimit of the uncentered autocorrelation at delay \(2\lfloor M/a\rfloor\), equal to \(\langle\eta_f,B^{2/a}\eta_f\rangle\). At each regulator take the largest integer \(p\le\sqrt M\) for which \(2M\le n\) and the corresponding correlations are within \(1/a\) of \(c_a\) for all \(1\le a\le p\). Use a zero representative if none exists. Each finite list holds on a member of \(\mathcal U\), so \(p\to\infty\) there. With \(k=\lfloor M/p\rfloor\), \(k\to\infty\), \(k/M\to0\), and the autocorrelation at \(2k\) tends to \(\|\Pi\eta_f\|^2\).

For \(R=[W^k]\) the vanishing-delay bound gives \(\Pi\le R\le I\), hence \(R\Pi=\Pi R=\Pi\). By (1) the squared norm of \(R\eta_f\) equals this last autocorrelation limit. Its component in the range of \(\Pi\) already has that norm, so \(R\eta_f=\Pi\eta_f\). By (2) the bounded family \(Q_k f\) represents the same vector. This construction works for a prescribed countable list at once by imposing the tests for families \(1,\ldots,a\) at index \(a\). The selection depends on ultralimits that are unknown from finite data.

One cannot generally require a single such delay for **all** bounded marks. For an abstract example take \(M=r,n=r^2,L=1\) and \(r\) independent symmetric binary chains with second eigenvalues \(e^{-j/r}\) for \(1\le j\le r\). Their product is strictly positive and positive semidefinite. Its excited trace at \(n\) is
\(\prod_{j=1}^r(1+e^{-jr})-1\le\exp(e^{-r}/(1-e^{-r}))-1\),
which satisfies the displayed spectral bound eventually. Given any integer delays \(k=o_{\mathcal U}(r)\) with \(k\ge0\), choose the coordinate \(j=\lfloor\sqrt{r/(k+1)}\rfloor\), replacing it by one if necessary. Then \(j\to\infty\) and \(jk/r\to0\). Its sign mark has mean zero and norm one under the uniform ground law. Its \(B\)-eigenvalue in the quotient is zero but \([W^k]\) fixes it. This example concerns the abstract operator assumptions only.

### 3. The conditional expectation and its scope

Let \(E f\) denote the unique class with \(\eta_{Ef}=\Pi\eta_f\). The construction gives a positive, unit-preserving linear projection onto \(\mathcal A_0\), where positivity means admitting a nonnegative representative. It respects conjugation and preserves the limiting mean. Linearity and independence of all selected representatives follow from the vector equality. For \(h\in\mathcal A_0\), multiplication \(D_h\) by any bounded representative reduces \(\mathcal K\) by closure under products and adjoints. On \(\mathcal J\) any two such choices act identically by the ideal property. Since \(\Pi\) restricted to \(\mathcal J\) is the orthogonal projection onto \(\mathcal K\), one has \(E(hf)=hE(f)\). This is a conditional expectation on the algebra of bounded classes.

Here the quotient of uniformly bounded **continuous** families by the closed ideal of zero limiting \(L^2(\nu)\) norm is a commutative unital C*-algebra. Indeed the input with the uniform norm is a product of algebras of continuous functions on compact spaces, and closedness follows from the uniform bound on the \(L^2\) norm by the supremum norm. Its representation on \(\mathcal J\) is faithful by evaluation on \(\boldsymbol\Omega\). To see the norm directly, if the operator norm there is \(b\) and \(a>b\), test multiplication against the bounded continuous family \((|f|-a)_+\). Its vector must vanish, since on its support the multiplying modulus exceeds \(a\). Clipping \(f\) at \(a\) thus changes no class. The opposite bound is immediate from any representative. Positivity in this representation is equivalent to admitting a nonnegative representative, by replacing a self-adjoint class by its real part and testing against its negative part. The construction of \(E\) preserves any chosen representative bound, so \(E\) is contractive in the quotient norm. Its range is closed. There is no further completion of the bounded algebra required.

The orthogonal compression of \(D_f\) to \(\mathcal K\) equals multiplication by \(E f\) there, first on the dense vectors \(\eta_h\) and then by boundedness. Thus all these compressions commute. Moreover
\[
 A_{|f|^2}-A_f^* A_f\ge0,\qquad
 \langle\boldsymbol\Omega,(A_{|f|^2}-A_f^*A_f)\boldsymbol\Omega\rangle
      =\|(I-\Pi)\eta_f\|^2,
\]
where \(A_f\) denotes the compression. Positivity is the squared norm of the component outside \(\mathcal K\) after applying \(D_f\). Equality as operators holds exactly for \(f\in\mathcal A_0\), by the vacuum test in one direction and reduction in the other. Equivalently, multiplication by this class passes through compression against **every** other class in both orders. Equality for an individual pair need not force this.

In the ordered correlation of YM-R149 at strictly separated scaled times, replace each bounded mark by \(E f\) on \(\mathcal K\). Indeed each intervening positive power of \(B\) sends \(\mathcal J\) into \(\mathcal K\) and kills the part of \(\mathcal J\) orthogonal to \(\mathcal K\). For coincident insertions first multiply the marks, then apply \(E\). For instance at zero coupling every unmarked partition is one, so the assumed seed holds. Yet the mean-zero real half trace of a fundamental two-color plaquette has \(A_f=0\) but \(A_{|f|^2}=I/4\) on the surviving line. For unbounded marks with small square tails on the periodic law, clipping and \(\nu\le Z'\pi\) give \(\eta_f\in\mathcal J\) and \(\Pi\eta_f\in\mathcal K\). This last statement concerns vectors only.

### 4. Independent challenges

Opus 5.5, response 71b55f28080f2b70acb7db0940e3a42af7f1ca9526f3ccf1942b36208ebcede6, and Kimi K3.1, ed8eafd0acf9ae58c3ad79ec974534c36549369c90e5b8d7aaa96996df7705e9, rederived the estimates at 9a624856. Both accepted the conditional operator argument. Opus requested explicit norms, the lift bound, the variance criterion, precise product language and a test against a common delay. The example above adapts its product challenge with an explicit summable bound. Kimi independently emphasized the distinction between selected and arbitrary sublinear delays. Its sharpening is to replace \(d_k\) throughout by the exact excited trace at \(2n-k\), and \(\delta^2\) representing the zero-delay error by \(Z'-1\). The same proof gives those bounds.

In this packet site rotations mean independent gauge rotations at vertices. The claims hold without requiring a mark to be a scalar under spatial permutations. The event optimization and total variation challenge from the original task are in YM-R150b and YM-R150c.

## Not done / not checked

GAP: no uniform lower bound for (4) on any calibrated family. The representative can depend on the entire spatial slice, on the chosen ultrafilter and on the word. This conditional expectation does not supply local continuum fields, or identify a physically preferred algebra or time unit. All statements assume the seed or the displayed operator estimate. No four-dimensional mass gap follows.

## Resume here

Find a concrete calibrated family with nonvanishing prediction variance. The optimization over all marks in YM-R150b need not preserve spatial support.
