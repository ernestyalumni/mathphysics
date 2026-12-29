# YM-SEED71qvzxd. Signed rank at a Wilson cut

## Result

Use the fundamental SU(2) Wilson law at \(\beta\ge1\) on a three-dimensional periodic slice of sides \(2m,2m,b\), \(2\le b\le2m\), \(m\ge4\), with \(V=b(2m)^2\) sites. This includes the original cube at \(b=2m\) and the transverse slice in a spatial sweep of a b-ring.
On every finite periodic return of length \(j\ge2\), the joint law of two adjacent slices requires rank \(\exp(cV)\) even for a signed approximation to small **constant** error in absolute mass. The obstruction holds already with one randomized bit per observed square or translated pair of squares, including in the half-translation-even law. It transfers to the positive grid in SEED71qvzx under the error condition in §3.
Separately, at precision \(2^{-\lceil100\beta(2m)^3\rceil}\), operator-norm approximation of the entire one-step transfer costs log rank at least \(cV\log m\) on transverse slices with b polynomial in \(\beta\) and \(\log m\asymp\beta\to\infty\). On the original cube the corresponding lower bound is \(cV\log\beta\). This second argument also covers fixed center charges and a static fundamental pair.
These are obstructions to retaining particular boundary data. A contraction that only estimates a scalar trace ratio can discard other information.

## Labels

**Conjectured** for both lower bounds pending independent review. **Source-claims** for the transfer convention, one-face softening and the noisy observation identity adapted below. Paper argument only.

## Evidence

~~~sh
git merge-base --is-ancestor 19c482e7f HEAD
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qvzx-deterministic-thermal-count SEED71qvzf-spectral-cubature SEED71qvzq-lower-count SEED71qvzg-poisson-seam R436-static-charge-winding
do
   git show 19c482e7f:"$N/YM-$f.md" | grep -n '^#'
done
~~~

The conventions are SEED71qvzf §1 and SEED71qvzx §§2,5. Sections 1–3 below adapt SEED71qvzq (3)–(4) and its use of successive centered observables. The finite-return construction uses only elementary squares. The vacuum extension at longer lags uses the hypotheses of SEED71qvzq. All constants in those sections are independent of the sizes, return and coupling.

### 1. Two finite-time laws and an observable

Use probability Haar and \(a(x)=\exp[-\beta M_{\rm sp}(x)/2]\), with \(M_{\rm sp}\) the sum of \(1-\operatorname{Re}U_f\) over spatial squares in the slice. In ambient real quaternion coordinates put
\[
  D(x,y)=a(x)e^{-\beta|x-y|^2/2}a(y),\qquad T=D\Pi=\Pi D .
\]
Here \(\Pi\) averages the site gauges, optionally also translation by m along a length-\(2m\) axis. The latter choice projects onto the even sector. Both kernels are positive semidefinite and pointwise positive. Set \(Z_j=\operatorname{Tr}T^j\). For \(1\le d<j\), use
\[
 P_d(dx\,dy)=Z_j^{-1} T^d(x,y)T^{j-d}(y,x)\,dx\,dy,\qquad
             \mu(dx)=Z_j^{-1}T^j(x,x)\,dx.                         \tag{1}
\]
Both marginals are \(\mu\). For the stationary vacuum version one can instead take \(P_d=\psi(x)T^d(x,y)\psi(y)\,dx\,dy/\lambda^d\) with \(\lambda=\|T\|\) and \(\psi>0\) its normalized top state. This is the limit at fixed geometry and coupling as \(j\to\infty\). The simple top state of D is invariant under the projections. The limit for fixed d is in absolute mass by the spectral theorem and Hilbert–Schmidt Cauchy–Schwarz applied to the two factors in (1).

Choose \(M\ge V/12\) disjoint elementary squares \(p_i\) in the first two axes, also disjoint from all their translated copies if using the even sector. Indeed in the first half of one long axis one can place \(\lfloor m/2\rfloor m b\) disjoint squares and use their translates in the second half. In the even version take this first axis to be the translation axis. Assign to each observation
\[
                f_i(x)=\beta(1-\operatorname{Re}U_{p_i}(x)),
\]
using the average of the two prices times \(\beta\) in the even case. We first need, uniformly in the index,
\[
       E_\mu f_i^4\le C,\qquad
       \inf_c E_\mu|f_i-c|^2\ge c_0>0,                            \tag{2}
\]
where the infimum is over functions of the earlier observations.

For the ordinary ring, softening the coupling of one square by half gives \(E e^{\beta(1-\operatorname{Re}U_f)/2}\le 2^{3/2}\). As in SEED71qvzg §2, take one of the long axes of that square as transfer time. The normalized crossing convolution decreases in positive order at the selected step, since the multipliers \(I_{l+1}(\beta)/I_1(\beta)\) increase with coupling. This follows also by writing each consecutive Bessel ratio as the mean of u for density proportional to \(e^{\beta u}(1-u^2)^{l-1/2}\) for \(l\ge1\). Trace against the unchanged positive power on the other steps. The one removed normalization costs at most \(2^{3/2}\) by rescaling the Haar price density proportional to \(\sqrt{u(2-u)}\) on \([0,2]\). This argument allows a period-two transverse direction with the two positive links kept distinct.

For the second bound reveal everything in the ring except one link private to the selected square. Its conditional density is proportional to \(e^{k n\cdot x}\) on \(S^3\), \(0\le k\le6\beta\), \(|n|=1\), by the six incident squares. For any unit vector w,
\[
             \operatorname{Var}(w\cdot x)\ge c(1+k)^{-2}.
\]
Indeed \(u=1-n\cdot x\) has density proportional to \(e^{-ku}\sqrt{u(2-u)}\). Its normalizer is at most \(C(1+k)^{-3/2}\) by integration, and each of the intervals \([1/8,1/4]/(1+k)\), \([1/2,3/4]/(1+k)\) has probability bounded below. This proves the longitudinal bound. The three perpendicular eigenvalues are \(E[u(2-u)]/3\). The real part of the square is a unit linear form in the free link, even for reversed orientation. Its coefficient in the price is at least \(\beta/2\) in magnitude. Earlier readings and the partner square are fixed under this variation. This proves (2) in the ordinary law, also for pair averages. For the projected law its marginal density relative to the ordinary one lies between \(1/2\) and 2. Indeed the half-translated diagonal is nonnegative and at most the ordinary diagonal by kernel Cauchy–Schwarz and translation symmetry. This transfers both bounds, including the infimum.

Given x, draw independent bits \(w_i\) of success probabilities
\[
      \varphi(f_i)=1-(1-f_i/(4\beta))^{\lceil\beta\rceil}.
\]
Use fresh coins at both ends. In the one-end law define
\[
    G_i(w)=w_i-E[w_i\mid w_1,\ldots,w_{i-1}],\qquad
    g_i(x)=E[G_i(w)\mid x].
\]
These are bounded by one. The \(G_i\) are centered successively and the \(g_i\) are invariant. Moreover \(E_\mu g_i f_i\ge c_1>0\) uniformly. Indeed let \(A,A'\) be independent copies of \(f_i\) given the preceding bits. We have \(E(A-A')^2\ge 2c_0\), since these bits are obtained from the preceding observations by independent randomization. The fourth moment in (2) lets us restrict to \(A,A'\le B_0\) for a fixed large \(B_0\), retaining at least \(c_0\) of this second moment by Cauchy–Schwarz. On \([0,\min(B_0,2\beta)]\) we have \(\varphi'\ge e^{-B_0/2}/4\) by \(\log(1-x)\ge-2x\) for \(0\le x\le1/2\). Thus
\[
     E_\mu g_i f_i=\tfrac12 E[(\varphi(A)-\varphi(A'))(A-A')]
                       \ge c_0 e^{-B_0/2}/8 .
\]

### 2. Prediction with the return retained

Let \(\delta=\beta^{-1/2}\) and let G be an independent standard Gaussian in the ambient space. For each \(g=g_i\) and any real square-integrable noisy predictor q we have
\[
  E_{P_1}g(X)g(Y)
      \ \ge\ \frac{|E[g(X)q(X+\delta G)]|^2}{E|q(X+\delta G)|^2}      \tag{3}
\]
when the denominator is positive. To see this, replace the first T in (1) at \(d=1\) by D. The return \(T^{j-1}\) is separately invariant and so are the g factors. The resulting positive joint law still has the stated marginals, by integrating the other argument. Factor \(T^{j-1}(x,y)=\langle h_x,h_y\rangle\) in a real Hilbert space and put \(B_x=a(x)h_x/\sqrt{Z_j}\). With \(J(z,x)\) proportional to \(e^{-\beta|z-x|^2}\), normalized to have Lebesgue second norm one in z, take the two vector-valued functions
\[
     \int J(z,x)B_x g(x)\,dx,\qquad
     \int J(z,y)B_y q(2z-y)\,dy .
\]
The first squared norm is the left side of (3). In the product of the two J factors the conditional z is \((x+y+\delta G)/2\), with total mass \(e^{-\beta|x-y|^2/2}\). Thus the cross term is the expectation in the numerator. The second squared norm is the expectation of \(q(X+\delta G)q(Y+\delta G)\) under the modified law with common independent G. It is at most the denominator by Cauchy–Schwarz. Apply Cauchy–Schwarz to the two vector-valued functions, first for bounded q and then by truncation. This proves (3) without assuming conditional independence of endpoints.

Extend the square price off the sphere by \(F=\beta|1-U_f|^2/2\), using quaternion conjugation on reversed links. Average the two extensions if needed. Set \(q=e^{-\delta^2\Delta/2}F\), a finite polynomial. It has conditional mean \(f_i(X)\) given X under the noisy observation. By the Gaussian polynomial identity in SEED71qvzq (4),
\[
      E|q(X+\delta G)|^2=\sum_{k=0}^8
                   \frac{\delta^{2k}}{k!} E\|\partial^k F(X)\|^2
                   \le C .
\]
The identity follows by matching coefficients in the Gaussian exponential generating function. The zeroth term uses (2). On unit links the first derivative costs \(C\beta |1-U_f|\) per square and all higher derivatives cost \(C\beta\) on a fixed number of coordinates. This choice of extension removes a large first radial derivative. Thus \(E_{P_1}g_i(X)g_i(Y)\ge a_0\) with \(0<a_0<1\) absolute.

For the same g at lag d the expectation is
\[
 Z_j^{-1}\sum_{u,v}|\langle\psi_u,g\psi_v\rangle|^2
                            \lambda_u^d\lambda_v^{j-d}
\]
in an eigenbasis of T. Include the null space at lag zero with \(T^0=I\). The sequence is log convex by Cauchy–Schwarz and its initial value is at most one. Hence the lag-d expectation is at least \(a_0^d\). This is useful at fixed lag and deteriorates with d.

### 3. A rank test allowing signs

Send both arguments through the bit channels of §1 and denote the resulting joint probability matrix by P, with first marginal \(\mu_i\) here indexed by words i. Write \(w,w'\) for the two outputs. For \(a=a_0^d\) form the event
\[
             A=\left\{\sum_{l=1}^M G_l(w)G_l(w')\ge aM/2\right\}.
\]
The independent coins preserve the product means of the \(g_l\). Boundedness and the preceding mean imply \(P(A)\ge a/2\). At each fixed word y in the second argument the sum as a function of w has centered successive increments in \([-1,1]\). Its exponential moment at t is at most \(e^{Mt^2/2}\) by iterating the conditional convex chord bound \(\cosh t\le e^{t^2/2}\). Hence
\[
             \sup_y\mu(A_y)\le e^{-a^2 M/8}.
\]
Choose bounded versions of the \(G_l\) also at null histories.

Let Q be any real signed matrix of rank k with \(\sum|Q-P|\le\epsilon\). Discard its rows with \(\|Q_i\|_1>2\mu_i\). Their total first-marginal mass is at most \(\epsilon\). In the span of the retained rows choose a basis of unit first norm maximizing absolute determinant in fixed linear coordinates. Every unit vector of the span has basis coefficients of magnitude at most one by replacing a column. Thus each retained row has coefficients of magnitude at most \(2\mu_i\). Sum each basis contribution on A, first over rows for a fixed column and then against the absolute values of that unit basis vector. This gives
\[
      a/2-2\epsilon\le |Q_{\rm retained}(A)|\le 2k e^{-a^2 M/8}.
                                                                    \tag{4}
\]
In particular for \(\epsilon\le a/8\) the rank is at least \((a/8)e^{a^2 M/8}\). Complex approximations cost at most a factor two in rank upon taking real parts. Applying independent channels to an integrable sum of separable signed terms gives a matrix of no larger rank and does not increase the absolute mass error. Free endpoint multipliers can be absorbed into those terms. The vacuum law follows by taking the fixed-lag limit of the bit probabilities and the distance to matrices of each bounded rank in finite dimension, or by (3) with the rank-one vacuum return.

For example take \(j=2d\). If an operator L of rank k approximates \(T^d\) with relative Hilbert–Schmidt error \(\theta\), the density \(|L(x,y)|^2/Z_{2d}\) has separated rank at most \(k^2\) over the complex numbers. Its absolute mass error is at most \(\theta(2+\theta)\) by Cauchy–Schwarz. Equation (4) then gives log rank at least \(c_d V\) for sufficiently small constant \(\theta\) and large V. This last application uses the special return \(2d\).

**Longer lags at constant accuracy.** On the original cubic vacuum
take \(m\ge\beta\to\infty\). For the genuine probability or its
half-translation projection, SEED71qvzq §7 gives centered
successive \(b_i\) of absolute value at most one on
\(M\ge cN/r^3\) cells, \(r_0\le r\le c_0\sqrt\beta\), with
\[
        E_{\rm vac}\, b_i(X)b_i(Y)\ge c'e^{-Cd/r}
\]
at lag d. The conditional centering is with respect to the previous
readings from which the previous \(b_i\)'s are formed. Use fresh
signs with conditional means \(b_i\), independently at the two ends.
Each resulting one-end vector is exactly product fair. Indeed every
nonempty product has zero mean on conditioning on all readings
strictly before its last index. Apply (4) to the sign vectors with
\(G_i(w)=w_i\). For \(d\le c_0\sqrt\beta\), take \(r=\max(r_0,d)\)
with integer rounding. Even fixed small absolute mass error then
requires log rank \(\gtrsim N/d^3\) for the physical stationary pair.

For example \(d=\lceil512\beta^{1/3}\rceil\) is allowed eventually.
The lower bound is then \(cN/\beta\) in log rank. SEED71qvzq §8 uses operator norm for its fixed error comparison. It applies to
the jointly weighted endpoint law
\(\psi(x)(T/\lambda)^d(x,y)\psi(y)\). An operator-norm error by
itself need not control its absolute mass error.

**Grid transfer.** Use SEED71qvzx §2 with its \(l=64B\), \(\theta_{\rm pol}=\exp[-l+2(\mathrm e-1)\beta]\) and the degree-\(12l\) Haar rule. Take either the original ring or the ordinary periodic ring swept along a long spatial axis. In the latter case the first two axes of our slice are the two remaining original spatial axes. Group the two original half factors of a spatial square into its full weight before changing sweep direction. Any half-translation projection here is in the new slice, along the first axis.

All joint bit probabilities in the continuous polynomial law agree exactly with those on the grid. Indeed each original spatial link has degree at most \(4(2l)+2l=10l\) on the ring. A link in the original time direction has degree at most \(6l\). The bit factors use only original spatial links, and each link appears in at most one bit, increasing the degree by at most \(\lceil\beta\rceil\). The same counting works term by term for a translation average, since each crossing relabels its endpoints bijectively. If a within-plane weight was split by square roots the two factors at a given slice recombine before applying the cubature.

The polynomial unnormalized ring density is between \((1-\theta_{\rm pol})^{12jV}\) times the true one and the true one, termwise in every positive projection. Thus the absolute mass difference of the normalized bit laws is at most \(24jV\theta_{\rm pol}\), by the common submeasure bound. If this is at most \(a/16\), any signed approximation to the grid law with absolute mass error at most \(a/16\) still pays (4) with total error at most \(a/8\). This condition holds at fixed d on the growing boxes of SEED71qvzx with \(j\le 2m\).

### 4. The high-precision one-step comparison

Put \(N=(2m)^3,\ u=2m/b=N/V\ge1\). We give a separate operator obstruction at precision \(2^{-\lceil100\beta N\rceil}\). It applies to the true transfer and to the continuous polynomial transfer of SEED71qvzx §2, including the ordinary closed ring reoriented to sweep across a long spatial axis. Keep the common scalar factors in the polynomial weights. Each full face then has weight \(L_\beta\) or \(L_{\beta/2}^2\) in that note, according to the original direction. In a rotated transfer take the positive square root of the within-plane face weight at each end. All such half products are at least \(e^{-3\beta V}\).

Let \(J=\lfloor\beta u/\log(10u)\rfloor\), assumed at least one. For a link character of twice-spin \(0\le l\le J\) the unnormalized electric multiplier is at least
\[
          e^{-2\beta}\frac{(\beta/2)^l}{l!(l+1)}
                         \ \ge\ e^{-2\beta-2\beta u}.             \tag{5}
\]
Indeed with \(z=\chi_1/2\) the term \((1+z)^l\) contributes at least \(2^{-l}\) to the coefficient of \(\chi_l\) by the SU(2) product rule, and every term has nonnegative coefficients. Both polynomial weights have the exact Taylor coefficients in \(1+z\) through degree \(64B\) of SEED71qvzx, larger than J at this precision. Convolution divides the character coefficient by \(l+1\). Use \(l\log_+(2l/\beta)\le\beta u\) and \(\log(l+1)\le\beta u\) for the last estimate.

On disjoint elementary squares take products of characters of their holonomies with independently chosen labels through J. They are orthonormal in Haar, by independence and character orthogonality. Each product is invariant under site gauges. On each edge it has the indicated representation degree or degree zero. The projected electric operator therefore has Rayleigh quotient at least \(e^{-(6\beta+6\beta u)V}\) on their span. Pull the trial span back by the inverse magnetic half multiplier. By min–max the transfer has at least \((J+1)^{cV}\) singular values at least
\[
           e^{-(12\beta+6\beta u)V}\ge e^{-18\beta N}.             \tag{6}
\]
All these operator norms are at most one. Thus an absolute or relative operator-norm tolerance \(2^{-\lceil100\beta N\rceil}\) requires at least this rank. For \(b\) polynomial in \(\beta\) with \(\log m\asymp\beta\), \(\log(J+1)\asymp\log m\). This yields the spatial sweep scale \(bm^2\log m\) in log rank for the whole one-step operator.

The ordinary polynomial transfer on the grid has the same nonzero spectrum also in the rotated direction. Indeed write its projected electric kernel as the Gram kernel of a finite vector of polynomials, by expanding the dot-product powers before applying the commuting projection. Each component has degree at most \(2l\) per link with \(l=64B\). Multiply those vectors by the magnetic half weights. Their covariance is integrated exactly on the grid since the two halves recombine and the resulting degree is at most \(4(2l)+2(2l)=12l\) per link. The site integral at fixed endpoints is also exact by the six incident links. The covariance and the kernel have the same nonzero spectrum.

**Charges.** The same bound holds in each electric winding sector. Multiply by the fundamental character of one straight winding loop in every desired odd direction, choosing disjoint edge sets, and omit all squares touching those edges. A center sign on the corresponding transverse seam changes just the specified parity. The seam positions are equivalent by site gauges on invariant functions. The new products stay orthonormal and each occupied winding edge has label one. Only \(O(m)\) squares are lost. The argument also permits even or odd half translation along a long axis. Use the disjoint half packing of §1, remove squares meeting winding edges or their translates, and require one designated square to have label one. Add or subtract each translated product and normalize by \(\sqrt2\). The two lists are orthogonal by that designated edge, and translation preserves each winding sector. At large m these counts still leave \(cV\) freely labeled squares.

Separately, for a static fundamental pair at distinct sites use the matrix-valued equivariant sector of YM-R436 §2 with inner product from half the matrix trace. In temporal gauge the unprojected transfer acts componentwise, restricted to functions transforming at the two ends. Multiply the square products by the parallel transporter on a fixed shortest path joining the sites and omit squares sharing a path edge. The path has \(O(m)\) distinct edges of label one and unit normalized matrix norm pointwise. Orthogonality, (5) and the magnetic comparison persist. This statement uses the external-charge projection, since applying the scalar gauge projection to an open line would kill it. No simultaneous translation restriction on fixed sources is used.

## Not done / not checked

**GAP.** The probability argument uses positive ordinary or translation-even kernels. Winding, odd translation and external charges in §4 are spectral statements only. A translation on the original box need not become the same sector projection after rotating a torus. The rotated application uses the ordinary periodic circuit, with any stated sector imposed in the new transfer direction itself.

**GAP.** An \(L^1\) approximation to an entire adjacent pair and a uniform high-precision approximation to a whole one-step operator are stronger requirements than computing a weighted count. Equation (4) allows a costly short-distance boundary even when a long cylinder has tiny excited weight. Neither obstruction prices arbitrary algorithms for the scalar thermal test, proves a long-distance excitation or decides a continuum mass gap.

## Resume here

Check the finite-return prediction inequality and the degree of the bit channel under a change of sweep direction. For a cheaper scalar algorithm, identify which conditional contraction can avoid approximating the full pair in (1).
