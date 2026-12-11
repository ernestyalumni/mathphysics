# A finite-box certificate and the estimate needed to carry it across cutoffs

**Conjectured.** This paper argument gives a sufficient multiscale estimate for the periodic Wilson seed. The estimate on Yang–Mills fields is open. The comparison uses whole boundary distributions and allows a correlated coarse reference. The finite-box quadrature construction below is an algorithm; the large contractions required at physical parameters have not been evaluated.

## The physical target

Fix an even positive integer physical length \(L\) and a regulator of spacing \(a\) on the original isotropic Wilson family with \(n=L/a\) even. Set \(B=(n,2n,2n,2n)\), with \(D\) the time double. Use the same native coupling on both and normalized product Haar measures. Write \(P=Z_D/Z_B^2=e^{-\kappa}\). At fixed bare coupling the stronger seed costs at most \(1/80\). In the selected continuum implication YM-R56 the required threshold is \(1/45\), frequently on the original ordered mesh–volume filter, for every short axis on the same regulator, together with the stated eventual dyadic outer periods. Eventual uniform bounds suffice. Arbitrarily many integer sizes on an unrelated sequence do not settle this filter condition. Axis symmetry of the isotropic seed boxes is available in YM-R57. Fixing an even \(L\) makes the two opposite slices below literal time slices on the source schedule.

Let \(\lambda_0>0\) be the top transfer eigenvalue and let \(s=\sum_{j>0}(\lambda_j/\lambda_0)^n\), counting multiplicities and every gauge-invariant sector. With \(q=\sum_{j>0}(\lambda_j/\lambda_0)^{2n}\) one has \(\kappa=2\log(1+s)-\log(1+q)\). YM-N06 gives \(q\le \min(s,s^2)\). For \(0<d<\log2\) two useful thresholds are
\[
s\le e^{d/2}-1\ \Longrightarrow\ \kappa\le d\ \Longrightarrow\
s\le \frac{e^d-1}{1+\sqrt{1-(e^d-1)^2}} .
\]
Indeed \(\kappa\ge\log(1+s)\) puts \(s<1\) under the seed. Inverting \((1+s)^2/(1+s^2)\le e^d\) on that interval gives the last bound. The necessary endpoint is attained by one excited eigenvalue. Splitting a fixed \(s\) over increasingly many equal excited eigenvalues gives the supremal cost \(2\log(1+s)\). At \(1/80\) the bounds on \(s\) are 0.0062695720 and 0.0062894746. At \(1/45\) they are 0.0111730688 and 0.0112369062. Only the first in each pair is sufficient. Twisted sector weights determine how often each sector occurs. The zero-flux excitations also enter \(s\) (YM-N09, YM-N14r).

## A sufficient estimate on conditional boundary laws

Take the positive transfer kernel \(A=T^{n/2}\) of the finite Wilson box in normalized spatial-link Haar coordinates as in YM-R13. The joint probability \(p\) of opposite boundary slices has density \(A(x,y)^2/Z_B\). The positive unit amplitude \(\psi=\sqrt p\) has reduced density \(\rho_x=AA^*/Z_B\). Its purity \({\rm tr}\,\rho_x^2=P\) uses exactly the time-double partition. This identity uses the positive kernel and the common spatial geometry.

Choose a finite number \(J\) of measurable block maps of the *two boundaries separately*, from fine level \(J\) to coarse level 0. The spaces can be finite sets or standard Borel spaces with disintegrations. Let \(p_j\) be the image of this **one** Wilson boundary law at level \(j\); its marginals at intermediate levels come from this regulator. Choose a coarse two-boundary probability \(q_0\), whose positive amplitude has purity \(P_c\), and single-boundary reconstruction kernels \(K_j^x(dx_j|x_{j-1}),K_j^y(dy_j|y_{j-1})\) supported on the corresponding fibers. Different kernels may be used at opposite boundaries. Let \(R q_0\) be the full law obtained by applying their products from coarse to fine.

For densities one can use the disintegrations of dominating product measures on the two boundary spaces. The lift of a coarse single-boundary wave function is its pullback times the square root of the conditional reconstruction density. Integrating its squared modulus over each fiber recovers its original squared norm. The two lifts are therefore local isometries. In particular \(\sqrt{R q_0}\) has the same Schmidt coefficients, and hence the same purity, as \(\sqrt{q_0}\). For singular kernels choose dominating boundary measures on the common spaces (for instance sums of the participating marginals) and use their conditional versions where the kernels have densities. The statement below is asserted for such dominated fiber kernels, including finite partitions and continuous positive Wilson densities with Haar disintegration. Null fibers may be assigned arbitrary conditional versions.

Write \(D\) for relative entropy with natural logs. The concrete missing estimate is an upper bound on
\[
 {\cal E}=D(p_0\Vert q_0)+
 \sum_{j=1}^J \int D\!\left(p_j(dx_j,dy_j\mid u,v)\,\middle\Vert\,
                K_j^x(dx_j\mid u)K_j^y(dy_j\mid v)\right)p_{j-1}(du,dv).
 \tag{1}
\]
The entropy chain rule on the nested fibers gives \({\cal E}=D(p\Vert R q_0)\): write the log density ratio as the sum of its coarse and conditional log ratios and integrate. Singular contributions of infinite entropy provide no bound. Errors add before the square root implicit in the angle comparison below. The first term tests the coarse law against the actual projected fine law. It cannot be discarded by choosing the same geometry at two distinct bare couplings.

Put \(h(d)=\arcsin\sqrt{(1-e^{-d})/2}\). If \(P_c\ge e^{-d_c}\) with \(0\le d_c<d\), the **sufficient bound** is
\[
                    {\cal E}\ \le\ -\log\cos\bigl(h(d)-h(d_c)\bigr).
 \tag{2}
\]
This implies \(\kappa\le d\). To see this, prepare two copies of each unit amplitude and project the two \(x\) variables onto their antisymmetric subspace. For either amplitude the probability of this outcome is \((1-{\rm tr}\,\rho_x^2)/2\), by the swap identity. The inner product of the two-copy amplitudes is \((\int\sqrt{p\,R q_0})^2\ge e^{-{\cal E}}\), by Jensen's inequality under \(p\). By Cauchy–Schwarz on each of the two orthogonal outcomes, their inner product is at most \(\sqrt{w w_c}+\sqrt{(1-w)(1-w_c)}=\cos(\arcsin\sqrt w-\arcsin\sqrt{w_c})\), where \(w,w_c\) are the antisymmetric probabilities. Angles lie in the principal interval. Thus \(h(\kappa)\le h(d_c)+\arccos e^{-{\cal E}}\), which proves the stated claim. As an example \(d_c=1/160,d=1/80\) permits \({\cal E}\le 0.00026564\), rounded downward. A strict margin in the coarse certificate matters. If the coarse reference is exactly a product, the simpler comparison \(\kappa\le 2D(p\Vert Rq_0)\) of YM-R13 is stronger.

Equation (1) suggests an explicit task for a constructive estimate. Exhibit a physical block map, two separate local reconstruction laws, and a coarse reference with certified purity; bound the **sum over the complete two boundaries**, on the required original regulators, by (2). A statement for one chosen plaquette conditional on one favorable exterior gives no such sum. An \(O(1)\) error per spatial site exceeds the available budget as the number of sites grows. If the reconstruction laws are chosen as the one-side conditional marginals on each fiber, the conditional cost at level \(j\) equals \(I_{p_j}(X_j;Y_j)-I_{p_{j-1}}(X_{j-1};Y_{j-1})\) when these mutual informations are finite. This follows by writing their density ratios, with the parent maps deterministic. It describes discarded dependence at all scales. The full conditional distributions of the two sides still have to be controlled. No choice of a blocking kernel or bound on this dependence for Wilson SU(2) at crossover is supplied here.

An obstruction to dropping this term is immediate. Attach to each side an unobserved two-state label. Multiply the coarse amplitude by the normalized symmetric matrix with diagonal entries 1 and off-diagonal entries \(t\), \(0<t<1\). The squared amplitude has the original coarse joint law after the new labels are integrated out. Its extra squared Schmidt coefficients are \((1\pm t)^2/[2(1+t^2)]\). The fine cost tends to \(\kappa_c+\log 2\) at \(t\downarrow0\), although the coarse discrepancy vanishes. This positive-kernel counterexample concerns the proposed inference from coarse information alone. It does not assert that these matrices arise from the Wilson action.

## A finite certificate on a single box

There is a deterministic alternative to the statistical lower sums in YM-N14r. For rational \(\beta\ge0\), shift each plaquette weight to \(\exp z\), \(z=\beta(1+\tfrac12{\rm Tr}\,U_p)\in[0,2\beta]\). The shift is a common scalar per plaquette and cancels from the purity. Replace \(\exp z\) by \(S_k(z)=\sum_{i=0}^k z^i/i!\). With \(x=2\beta\) and \(k+2>x\), a geometric majorant for the Taylor tail gives
\[
 1\le e^z/S_k(z)\le 1+\epsilon_k,\qquad
 \epsilon_k=\frac{x^{k+1}}{(k+1)!\,[1-x/(k+2)]}.
\]
Let \(C_B,C_D>0\) be the Haar integrals of the resulting polynomial products. With \(m=6n(2n)^3\) plaquettes on \(B\) and \(2m\) on \(D\), both the numerator and denominator corrections to the purity have logarithm in \([0,2m\log(1+\epsilon_k)]\). Consequently
\[
 \left|\kappa-\log(C_B^2/C_D)\right|\le2m\log(1+\epsilon_k).
\]
For a unit quaternion link (uniform on \(S^3\)), an odd coordinate exponent integrates to zero. For nonnegative integers \(r_i\) the moment of \(\prod_{i=0}^3 q_i^{2r_i}\) is \(\prod_i (1/2)_{r_i}/(2)_{\sum r_i}\), by squaring a normalized vector of four independent standard Gaussians. Quaternion products and conjugates have rational coefficients. Thus the two polynomial integrals are exactly rational and finite in principle; a rigorous implementation must also enclose logarithms, or compare positive rational intervals directly with a rational enclosure for \(e^{-d}\). The number of terms and contraction complexity can be prohibitive.

At \(n=6,\beta=23/10\), \(m=62{,}208\); degree 24 gives \(2m\epsilon_{24}<0.000362\). This number bounds only the local approximation's contribution to the log ratio. Neither rational integral on this lattice has been computed. A rigorous positive decision requires the **upper** endpoint for \(\kappa\) below the chosen threshold; a rigorous negative decision requires its lower endpoint above. A regulator with strict separation can in principle be decided by increasing \(k\). Equality need not be decidable by finite enclosure. No number of distinct finite certificates by itself yields the frequent or uniform statement of YM-R56.

## Which physics would discriminate?

On a periodic spatial continuum torus of side \(2L\), a single transverse free Maxwell oscillator with nonzero momentum has \(L\omega=\pi\). Its cost is \(\log[(1+e^{-\pi})/(1-e^{-\pi})]>0.086\); other independent oscillators contribute nonnegative costs. The two-boundary estimate (2) with a passing coarse anchor thus fails somewhere for that theory at any \(L\). This test does not assume a continuum identification for compact lattice U(1). The entropy inequality and the cubature algorithm work for either group. A genuinely distinguishing input would have to control the conditional dependence in (1) for the non-Abelian Wilson field; neither positivity nor local Gaussian ultraviolet asymptotics can provide that distinction.

YM-R110 and YM-R115 concern a different candidate anchor with twisted small-plane boundary conditions and two compact directions of physical width \(s\). Their required matched budget is for the pair \((3s,6s,s,s)\) and its first-direction double. They give no matching law or reconstruction bound (1) for an untwisted, isotropic \(L,2L,2L,2L\) seed. A positive physical spectral threshold in the local energy-density channel in an identified continuum phase, with the translation charge and field hypotheses, is a separate proposed sufficient mechanism. A threshold in one vacuum sector does not provide the finite-temperature trace over all finite-volume states at scale \(L\); multiplicities and convergence would require control. Both missing estimates concern infrared dynamics. Neither has been verified in physical four-dimensional Yang–Mills theory.

## Sources and status

YM-R13 gives the two-boundary positive amplitude and the comparison with a product law. YM-N06 gives the excited-trace inequalities. YM-R56, R57, R110 and N14r specify the filter, axis symmetry, twisted budget and limitations of the spectral lower sums. The entropy chain rule is classical (Cover and Thomas, *Elements of Information Theory*, Thm. 2.5.3, finite alphabets). The probability of the antisymmetric outcome uses the standard swap test for purity (Ekert et al., Phys. Rev. Lett. 88, 217901, 2002, doi:10.1103/PhysRevLett.88.217901). The displayed fiber and angle derivation is given for review. No priority claim, physical measurement, or verification of the required Yang–Mills entropy bound is made.
