# A spatial-volume obstruction to the one-step electric comparison

## Result

Take the full isotropic four-dimensional SU(2) Wilson transfer of YM-R129 on an even spatial torus of side \(L\ge4\). Normalize its electric constant eigenvalue to one and the magnetic half weight by \(\int h^2=1\). Write \(T=hPKPh\) and \(U=\operatorname{Tr}T-1\). For every \(\beta\ge0\),
\[
 U\ \ge\ 3L^3\,\rho(\beta)^4
       \max\!\left\{\frac{1}{1+\beta},\,\frac1{65}\right\},
 \qquad \rho(\beta)=\frac{c'(\beta)}{c(\beta)}\ge\frac{\beta}{4+\beta}.
 \tag{1}
\]
There is an exponential lower bound at fixed positive coupling,
\[
 U+1\ \ge\left(1+\frac{\rho(\beta)^4}{1+\beta}\right)^{L^3/4}.
 \tag{2}
\]
In particular \(U>8\) at \(L=8,\ \beta=23/10\). For every \(\beta_0>0\), \(U\) grows at least proportionally to \(L^3\), uniformly over \(\beta\ge\beta_0\). Thus even retaining the magnetic spatial average exactly cannot turn the bound \(s_1\le U\) and the subsequent estimate \(s_n\le U^n\) into a small-seed certificate on growing slices. The actual normalized excited trace \(s_n\) and the physical purity remain undetermined.

## Labels

The statements above are finite-volume paper derivations. Independent review is pending. The comparison of YM-R129 applies at fixed small coupling and small side.

## Evidence

### Orthogonal local electric loops

Put \(\chi(g)=\operatorname{Tr}_{\mathbf 2} g\) and use probability Haar link measure. For each of the \(3L^3\) elementary spatial plaquettes \(p\), the gauge-invariant function \(\chi_p=\chi(U_p)\) has unit norm and mean zero. Distinct plaquettes have distinct edge sets. Integrating one edge belonging to only one proves orthogonality, since each fundamental matrix entry and its conjugate have zero Haar integral. The unit norm follows from the Haar law of the product on a single simple loop and \(\int|\chi|^2=1\).

The one-link normalized electric convolution multiplies every fundamental matrix entry by \(\rho(\beta)\). Indeed the kernel is central, its mean defining matrix is scalar by Schur's lemma, and its half-trace is the mean of \(u_1\) under \(e^{\beta u_1}/c(\beta)\) on unit quaternions. Conjugation gives the same real scalar for inverse orientations. Consequently \(PKP\) has eigenvalue \(\rho^4\) on every \(\chi_p\) and eigenvalue one on constants. Positivity leaves a positive operator when the corresponding weighted orthogonal projections are subtracted. Multiply by \(h\) on both sides and take the trace. Writing \(\mu_{\rm mag}(dX)=h(X)^2dX\), this gives
\[
 \operatorname{Tr}T\ge 1+\rho^4\sum_p\mathbb E_{\rm mag}|\chi_p|^2 .
 \tag{3}
\]
The full transfer and the general fixed-graph spin-network framework are classical. Only the elementary orthogonal family above is needed here. [Lüscher, physical Wilson transfer positivity (1977)](https://doi.org/10.1007/BF01614090). [Baez, spin networks on fixed graphs (1996)](https://doi.org/10.1006/aima.1996.0012).

### A uniform single-link estimate

Condition in the magnetic probability measure on all spatial links except one edge of \(p\). Its four incident spatial plaquettes give a density \(e^{b e\cdot u}/c(b)\) on \(S^3\), where \(0\le b\le4\beta\), \(e\) is a unit vector, and \(\chi_p=2v\cdot u\) for another unit vector \(v\) fixed by the conditioning. The second moment matrix before normalization is the Hessian of the radial moment function \(c(|y|)\) at \(y=be\). Its transverse eigenvalue is \(c'(b)/b\), and its longitudinal eigenvalue is \(c''(b)\). The latter is at least the former by the nonnegative even series \(c(b)=\sum_{k\ge0}a_k b^{2k}\), \(a_k=4^{-k}/[k!(k+1)!]\). The expressions at zero mean their continuous limits. The series also follows from \(c(b)=2I_1(b)/b\). [NIST DLMF, Eq. 10.25.2](https://dlmf.nist.gov/10.25.E2).

Put weights \(a_k b^{2k}/c(b)\) on the nonnegative integers. Their mean is \(bc'(b)/(2c(b))\le b/2\), since \(c'/c\) is the mean of a coordinate of a unit vector. The series gives \(4c'(b)/(bc(b))=\mathbb E[2/(k+2)]\). Jensen's inequality now gives
\[
 \mathbb E_{\rm mag}(|\chi_p|^2\mid\hbox{other links})
 \ge\frac{4c'(b)}{bc(b)}
 \ge \frac4{4+b}\ge\frac1{1+\beta}.
 \tag{4}
\]
The same inequality with \(b=\beta\) gives the stated lower bound on \(\rho\).

For (2), take all \(xy\)-plaquettes with both base coordinates even at every height. They have disjoint edges and number \(L^3/4\). Products of their characters over distinct subsets are orthonormal by Haar independence and are electric eigenvectors of eigenvalue \(\rho^{4|S|}\). For a subset \(S\), integrate one selected edge in one member of \(S\). All other factors are measurable given the other links, so (4) can be applied successively under the original magnetic measure. The squared product has expectation at least \((1+\beta)^{-|S|}\). Summing the corresponding projections proves (2).

### A bound that survives arbitrarily large bare coupling

The elementary conditional bound (4) deteriorates as \(\beta\) grows. To obtain (1) uniformly, let \(F(\beta)=\log Z_{\rm mag}(\beta)/(3L^3)\), with the magnetic weight \(e^{\beta\sum_p\chi_p/2}\). Cubic symmetry and convexity give \(\mathbb E_{\rm mag}[\chi_p/2]=F'(\beta)\ge F(\beta)/\beta\) at \(\beta>0\), since \(F(0)=0\). In Jensen's lower bound for \(\log Z_{\rm mag}\) use independent links with density \(e^{8u_1}/c(8)\). Their expected SU(2) matrix and expected inverse are \(\rho(8)I\), hence every plaquette has mean half-trace \(\rho(8)^4\). There are as many edges as plaquettes. The entropy per edge is \(8\rho(8)-\log c(8)\le8\). It follows that
\[
 F'(\beta)\ge \rho(8)^4-8/\beta\ge 16/81-8/\beta .
\]
For \(\beta\ge64\), the right side is at least \(47/648>0\), giving \(\mathbb E|\chi_p|^2\ge4(47/648)^2>1/65\). For \(\beta\le64\), (4) already gives \(1/65\). This proves (1) using (3). The finite-box example follows directly from
\[
 3\cdot 8^3 (23/63)^4(10/33)>8.
\]
Its rational inputs represent the specified box, with no mass-scale interpolation.

### What the obstruction measures

YM-R84b, “Scaling and remaining physical input,” already observed the \(12L^3\rho^4\) lower bound for the *supremum* at a flat background. The new step is the lower bound for the physical magnetic average itself, even when the coupling grows arbitrarily fast. In particular, if \(U\le1\) along increasing \(L\), the uniform floor in (1) first forces \(\rho\to0\), hence \(\beta\to0\). Inserting \(\rho=\beta/4+O(\beta^3)\) from its series into (1) then yields \(\beta\le(4\,3^{-1/4}+o(1))L^{-3/4}\). This is a necessary scaling for the one-step comparison, with the same exponent as the earlier supremum obstruction.

If \(\lambda_0\) is the actual leading eigenvalue, then \(s_1=\operatorname{Tr}T/\lambda_0-1\). The derivation of YM-R129 used \(\lambda_0\ge1\), which is sufficient on its strong-coupling box. An extensive contribution from contractible, center-neutral electric loops appears in the numerator of that estimate. In particular any upper bound on the unweighted supremum diagonal, or on its magnetic average, faces (1) once it replaces \(\lambda_0\) by one. A stronger comparison must keep some of the vacuum normalization or work with a higher transfer power before bounding its full trace.

## Not done / not checked

No lower bound on \(s_n\), on \(2\log Z(n)-\log Z(2n)\), or on their physical continuum limits follows from (1)–(4). No calculation of the true Perron eigenvalue is supplied. This is an analytic calculation with no dynamical measurements.
