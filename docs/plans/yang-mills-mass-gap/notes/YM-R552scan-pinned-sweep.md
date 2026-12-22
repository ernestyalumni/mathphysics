# R552scan. A systematic block sweep certificate for a pinned Wilson patch

**Status.** Paper reduction and finite-dimensional certificate design, not run. Dependent on the physical block criterion of R552star at 994556d0e (in particular Section 4). No Wilson contraction factor is measured or proved below. The target gate is for the unnormalized sum of the physical block conditional variance energies. This reduction uses actual heat-bath projections on that same pinned law.

## 1. Projection sweep implies a gate

Let \(P_1,\ldots,P_M\) be orthogonal projections on a possibly infinite-dimensional Hilbert space, \(f_0=f\), \(f_i=P_i f_{i-1}\), \(e_i=f_{i-1}-f_i\), and \(S=P_M\cdots P_1\). Orthogonality gives
\[
 D=\|f\|^2-\|Sf\|^2=\sum_i\|e_i\|^2.
\]
Since \(e_i\) lies in the kernel of \(P_i\),
\[
 D+\|f-Sf\|^2
 =2\operatorname{Re}\sum_i\langle f,e_i\rangle
 =2\operatorname{Re}\sum_i\langle (1-P_i)f,e_i\rangle
 \le 2\sqrt{D}\sqrt{\sum_i\|(1-P_i)f\|^2}.
\]
If \(D>0\), divide by \(\sqrt D\). The case \(D=0\) is immediate. Thus
\[
 1-S^*S\preceq 4\sum_i(1-P_i). \tag{1}
\]
This is Gao's noncommutative union bound. The short vector proof proves it directly on \(L^2\), without a finite-dimensional assumption. See Gao, *Quantum union bounds for sequential projective measurements*, Phys. Rev. A 92 (2015), 052331, DOI 10.1103/PhysRevA.92.052331, arXiv:1410.5688v2, Theorem 1(b) and Corollary 1. For the systematic-scan and random-scan spectral-gap background see Chlebicka, Łatuszyński and Miasojedow, *Solidarity of Gibbs Samplers: the spectral gap*, arXiv:2304.02109v2, Theorem 3.1 and Corollary 3.5. Both cited mathematical ingredients are established results. The present use needs the one-sided explicit coefficient in (1), with one appearance of each physical block.

On a finite free-link space with outer pins \(b\), \(P_i\) is conditional expectation outside one physical block under the actual conditional law \(\mu_b\). Write \(\Pi_b f=\int f\,d\mu_b\). If \(\|S_b-\Pi_b\|\le q<1\), applying (1) to \(f-\Pi_b f\) gives
\[
 \sum_i\|(1-P_i)f\|_{\mu_b}^2
 \ge g\,\operatorname{Var}_{\mu_b}f,\qquad
 g=\frac{1-q^2}{4}. \tag{2}
\]
There is no division by the number of blocks, since the R552star generator is a sum rather than a random-scan average. The conditional-expectation algebra also gives the weak form. Assume for the joint distribution of the actual outer pins and every eligible bounded test \(f_b\),
\[
 \int\|S_b f_b-\Pi_b f_b\|^2\,d\mathbb P(b)
 \le q^2\int\operatorname{Var}_{\mu_b}(f_b)\,d\mathbb P(b)
     +\delta\int\operatorname{osc}(f_b)^2\,d\mathbb P(b).
\]
Then (2) holds after pin averaging with additive error
\(\tfrac14\delta\int\operatorname{osc}(f_b)^2d\mathbb P(b)\).
If the pointwise norm test holds off an exceptional pin set and all scans there are contractions, the uncovered contribution is at most
\((1-q^2)\mathbb E[1_{\rm bad}\operatorname{Var}_{\mu_b}(f_b)]\)
in the assumed weak bound. For real bounded tests this is at most
\((1-q^2)\mathbb E[1_{\rm bad}\operatorname{osc}(f_b)^2]/4\).
A fixed nonvanishing bad-pin probability alone does not give a vanishing defect. These formulas retain the pin law, the eligible test quantifiers, and the return order.

The side-16 R552star gate requires
\(g>434927078912/2043524571361\).
For a genuinely certified \(q\le77/200=0.385\), (2) gives
\(g\ge34071/160000=0.21294375\), strictly above that exact threshold. This numerical target refers to one sweep of the actual physical blocks, including their overlaps. The additional persistence input of R552star remains necessary.

## 2. Exact conjugated Wilson sweep kernel

Fix any finite graph with free links \(E\), \(m=|E|\), and arbitrary pinned exterior links. Use normalized SU(2) product Haar \(\lambda\) on the free links. The ordinary Wilson conditional law has density
\[
 \rho(x)=\frac{e^{V(x)}}{\int e^Vd\lambda},\qquad
 V(x)=\beta\sum_p\tfrac12\operatorname{ReTr}U_p(x).
\]
Only plaquettes with at least one free link affect the law. Let \(B\subset E\) be an update block, \(V_B\) the sum of the plaquette terms touching \(B\), \(d_B\) their count, and
\[
 q_B(u\mid z)=\frac{e^{V_B(u,z)}}{\int_B e^{V_B(v,z)}\,d\lambda_B(v)},\qquad
 z=x_{E\setminus B}.
\]
The omitted plaquettes do not involve the updated variables and cancel. Multiplication by \(\sqrt\rho\) is a unitary from \(L^2(\mu)\) to \(L^2(\lambda)\). Under it each block projection becomes the fiber projection
\[
 (\widehat P_B h)(u,z)=v_B(u,z)\int v_B(y,z)h(y,z)d\lambda_B(y),
 \qquad v_B=\sqrt{q_B}. \tag{3}
\]
In particular every transformed block has unit norm. Its kernel on the updated variables is the positive geometric mean of two densities, \(a_B(u,y\mid z)=v_B(u,z)v_B(y,z)\). Neither the full-volume normalizer nor a reciprocal density floor appears.

For a sweep of single links in an order \(1,\ldots,m\), the transition density relative to \(\lambda(y)\) is
\[
 k_{\rm fwd}(x,y)=\prod_{i=1}^m q_i(y_i\mid y_{<i},x_{>i}).
\]
The reverse order kernel evaluated at \((y,x)\) uses the same contexts and the values \(x_i\). Pathwise detailed balance, or (3), yields
\[
 \widehat k_{\rm fwd}(x,y)=\sqrt{\frac{\rho(x)}{\rho(y)}}k_{\rm fwd}(x,y)
 =\sqrt{k_{\rm fwd}(x,y)k_{\rm rev}(y,x)}
 =\prod_i\sqrt{q_i(x_i\mid y_{<i},x_{>i})
                 q_i(y_i\mid y_{<i},x_{>i})}. \tag{4}
\]
This is an exact formula in the true marginal Hilbert space. For an observable, forward path integrations correspond to the product with the first update on the left. Its adjoint reverses this order and has the same singular values. Equation (1) applies to either order.

For overlapping blocks, let \(x^0=x\), let \(x^j\) replace the coordinates of \(B_j\) by its new independent integration variables, and require \(x^M=y\). Assume every free link is updated at least once. Each link's final draw is its coordinate of \(y\). All earlier draws overwritten later are integration variables \(z'\), numbering
\(\sum_j |B_j|-m\). Then
\[
 \widehat k(x,y)=\int
 \prod_j a_{B_j}(x^{j-1}_{B_j},x^j_{B_j}\mid x^{j-1}_{E\setminus B_j})
       \,d\lambda(z'). \tag{5}
\]
The contexts in (5) are the actual path values before that update. This expression results from telescoping the square-root density ratio between the entire initial and final configurations through each step. If the path density is bounded positively on the finite compact space, as here, (5) is continuous and strictly positive on the compact endpoint pair. Thus \(\widehat S\) is Hilbert--Schmidt and compact.

The common fixed vector of (3) is \(\psi=\sqrt\rho\), normalized in \(L^2(\lambda)\). Also \(\widehat S^*\psi=\psi\). Norm preservation under the product of projections forces membership in their intersection. Equivalence of \(\mu\) and product Haar at each finite mesh, plus coverage of all free links, implies that any function in the original intersection is constant. Indeed membership implies invariance under conditional integration of each individual coordinate in a covered block, and integration successively over all coordinates under product Haar gives a constant. Thus the singular value 1 is simple, and
\[
 \|S-\Pi\|=\sigma_2(\widehat S). \tag{6}
\]
This proof avoids the need to compute or enclose a global vacuum density. It applies on all functions and hence also on an invariant physical subspace when appropriate. A norm on the physical subspace alone could be smaller.

## 3. Explicit directed Haar-cell approximation

Choose a fixed partition of SU(2) into positive Haar-weight cells \(C_l\), each of chord radius at most \(\eta\) about a representative \(r_l\), and write \(w_l=\lambda(C_l)\). For example identify SU(2) with the unit quaternions and use angular coordinates \((\alpha,\theta,\phi)\) on \([0,\pi]^2\times[0,2\pi)\), with Haar density \((2\pi^2)^{-1}\sin^2\alpha\sin\theta\). Use angular intervals of width at most \(\eta/3\) and discard only duplicate-coordinate boundaries of measure zero. The derivative norm in each angle is at most one, so the chord bound holds. All cell weights are products of elementary sine and cosine integrals. They admit directed bounds, and the number \(K\) of cells is at most
\[
 \lceil3\pi/\eta\rceil^2\lceil6\pi/\eta\rceil.
\]
Let \(r(x)\) round each free link to its representative, with outer pins unchanged. A plaquette trace term changes by at most the sum of its four chord changes. Quaternion multiplication by a unit quaternion on either side and inversion preserve chord distances. Therefore the potential error on an update block is
\[
 |V_B(x)-V_B(r(x))|\le4\beta d_B\eta.
\]
This also holds if the pins are rounded to their own cell representatives. Define the normalized block density \(\widetilde q_B(u\mid z)\) to be constant on cell products:
\[
 \widetilde q_B(u\mid z)=
 \frac{e^{V_B(r(u),r(z))}}{Z_{B,\eta}(r(z))},\qquad
 Z_{B,\eta}(r(z))=\sum_{I_B} w_{I_B}e^{V_B(r(I_B),r(z))}. \tag{7}
\]
Here \(w_{I_B}\) is a product of Haar cell weights. Comparing the integral in the true normalizer to this positive quadrature point by point, using the same plaquette error, proves
\[
 \left|\log\frac{q_B(u\mid z)}{\widetilde q_B(u\mid z)}\right|
 \le \epsilon_B=8\beta d_B\eta. \tag{8}
\]
This is a relative enclosure of the exact block densities using only local plaquette counts. It has no \(e^{\beta m}\) prefactor. For an individual link in ordinary nondegenerate geometry in four dimensions \(d_B\le6\). For a physical block \(d_B\) grows with its mesh volume. Larger-scale or induced actions require their own local modulus and the actual normalized conditional law.

Replace \(v_B\) in (3) by \(\widetilde v_B=\sqrt{\widetilde q_B}\). Its fiber norm is still one. For two nonnegative unit vectors \(v,\tilde v\), their rank-one projector distance is \(\sqrt{1-\langle v,\tilde v\rangle^2}\le\|v-\tilde v\|\). Applying (8) gives the operator estimate
\[
 \|\widehat P_B-\widetilde P_B\|
 \le \delta_B=\min(1,e^{\epsilon_B/2}-1). \tag{9}
\]
This is valid even though the external contexts vary. Taking products of contractions and telescoping gives error at most \(\sum_B\delta_B\). A direct application of (8) to the path (5) also gives
\[
 |\widehat k-\widetilde k|\le(e^{\sum_B\epsilon_B}-1)\widehat k,\qquad
 \|\widehat S-\widetilde S\|\le e^{\sum_B\epsilon_B}-1
\]
by positivity domination. The projector method improves the dependence and allows color grouping.

Specifically, group disjoint update blocks into colors so that no plaquette touches two different blocks of one color. For fixed complementary data the block densities then factor, and the projections in that color commute. The same factorization holds for (7). The product of projections in the color is one fiber rank-one projection with product vector. Its squared affinity between the true and rounded versions is the product of squared affinities. Hence
\[
 \|\widehat P_{\rm color}-\widetilde P_{\rm color}\|^2
 \le\sum_{B\ {\rm in\ color}}\delta_B^2,\qquad
 \|\widehat S-\widetilde S\|
 \le d_\eta=\sum_{\rm colors}\left(\sum_{B\ {\rm in\ color}}\delta_B^2\right)^{1/2}. \tag{10}
\]
A coloring is part of the sweep order. A bounded number of colors suffices for fixed overlap geometry with finite-range interactions. For example the single-link conflict graph has degree at most 18 when each plaquette contains four distinct links, so 19 colors suffice. For physical macroblocks use the conflict graph defined by their actual link sets and plaquette incidences. Grouping each layer also preserves the variance-energy direction \(1-\prod_{B\in{\rm color}}P_B\preceq\sum_{B\in{\rm color}}(1-P_B)\).

Equation (10) replaces a sum over all individual errors by a square root within each color, without any global relative bound on the product path. Put \(D_{\rm col}=\sum_{\rm colors}\sqrt{\sum_{B\in{\rm color}}d_B^2}\). For \(\beta>0\), \(D_{\rm col}>0\), choosing
\[
 \eta\le\min(1,(800\beta D_{\rm col})^{-1})
\]
gives every \(\epsilon_B\le1/100\) and
\(d_\eta\le\sum_{\rm colors}\sqrt{\sum_B\epsilon_B^2}\le1/100\),
since \(e^{x/2}-1\le x\) for \(0\le x\le1\). At zero coupling the true density is uniform and each block is exact. The color gain removes a linear dependence on the number of disjoint blocks within a layer in the required mesh fineness. The local conditional modulus still charges the full number of plaquettes touching each block.

## 4. Exact finite table and directed spectral certificates

Let \(Q_l\) be averaging within each Haar cell for coordinate \(l\), and \(Q=\prod_{l\in E}Q_l\). The projection \(\widetilde P_B\) commutes with every external \(Q_l\) because its coefficients depend only on their cells. It satisfies \(\widetilde P_B Q_l=\widetilde P_B=Q_l\widetilde P_B\) for \(l\in B\). Coverage implies \(\widetilde S=Q\widetilde S Q\) exactly. Thus the rounded operator has rank at most \(K^m\), including overlapping sweeps.

Moreover all the densities (7) are the actual conditional densities, relative to the cell Haar weights, for one discrete law
\[
 \widetilde\mu(I)\propto w_I e^{V(r(I))}.
\]
There is a common rounded vacuum and a simple top singular value exactly one, by the same intersection argument. In the orthonormal basis of normalized Haar cell-product indicators the matrix of \(\widetilde P_B\) is
\[
 (M_B)_{IJ}=1_{I_{E\setminus B}=J_{E\setminus B}}\,
       \frac{\sqrt{w_{I_B}w_{J_B}}\,
          e^{(V_B(r(I))+V_B(r(J)))/2}}
            {Z_{B,\eta}(r(I_{E\setminus B}))}.
\]
Its nonnegative entries have entirely local block normalizers. The product \(M\) in the chosen sweep order represents \(\widetilde S\). Singular-value perturbation for compact operators gives
\[
 \sigma_2(\widehat S)\le\sigma_2(M)+d_\eta. \tag{11}
\]
Consequently a directed bound \(\sigma_2(M)\le3/8\), plus the preceding error budget \(d_\eta\le1/100\), suffices to reach \(q\le77/200\). It is essential to compute a true singular value bound or a suitable rigorous trace bound. Entrywise matrix upper bounds do not in general order the second singular value. One usable certificate with positive tensor contractions is
\[
 \operatorname{Tr}((M^*M)^r)-1
    =\sum_{j\ge2}\sigma_j(M)^{2r}
    \ge \sigma_2(M)^{2r}.
\]
For integer \(r\ge1\), a directed trace upper at most \(1+(3/8)^{2r}\) therefore proves the sufficient table bound. Positivity of the individual matrix entries permits upper bounds by directed interval contractions. Each exponential, square root, cell weight and partition denominator can be enclosed with arbitrary precision at fixed finite mesh. The subtraction uses the discrete law's exact simple vacuum. For large \(r\), resolving the small trace excess can be costly. Alternatively direct singular-value enclosures can use a midpoint table with a separately charged operator or Hilbert--Schmidt rounding error.

Neither path (5) nor (11) requires computing the full partition function or a uniform lower bound on \(\rho\). Nevertheless a dense table has \(K^{2m}\) entries, and one brute-force block partition normalization for each active external context has \(K^{|B|}\) terms. A trace network of copies of the sweep uses the same positive local factors and can avoid storing the full table, but its contraction width must be controlled separately. The construction proves the existence of a finite directed certificate at each finite volume when the true singular value is strictly below the target. It gives no feasible uniform complexity bound on the physical side-16 patch as the mesh shrinks. Finely partitioning the exterior pins can produce a uniform finite-box test over pins using the same local modulus, but introduces an additional exponential count in the number of pinned variables. An averaged weak certificate would require the actual pin law and control of the exceptional-pin defect. The table design alone gives neither.

## 5. Fine-link obstruction and the physical gate

For calibration, consider a massive scalar Gaussian on a fixed physical four-dimensional Dirichlet box, at lattice mesh \(a\). Its precision is \(H=\Delta_{\rm lat}+(ma)^2 I\) with \(\Delta_{\rm lat}\) the positive dimensionless nearest-neighbor Dirichlet Laplacian. The first eigenvalue \(\lambda_1(H)\) is \(O(a^2)\) for fixed box and fixed physical mass \(m>0\). Take the linear test \(f(x)=v\cdot x\) for a first eigenvector. Its variance is \(\|v\|^2/\lambda_1(H)\). One-site conditional variance gives exactly
\[
 \frac{\sum_i\|(1-P_i)f\|^2}{\operatorname{Var} f}
 =\frac{\lambda_1(H)}{8+(ma)^2}.
\]
Equation (1) bounds the failure of any systematic fine-site sweep on this \(f\) by four times this ratio. The centered sweep norm is therefore at least
\(\sqrt{1-4\lambda_1(H)/(8+(ma)^2)}\to1\).
The same argument applies to any fixed number of complete fine-site sweeps, with the factor of four multiplied by that number. This occurs even at a fixed positive physical mass. Sharp finite-site heat-bath estimates by themselves cannot be expected to satisfy the requisite large contraction in the continuum mesh limit.

The actual R552star energy uses full overlapping physical-block projections. Replacing a block by its fine-link update sweep is not a projection; the proof of (1) no longer applies with that replacement counted as one projection. Comparing the sum of fine-link energies in one block to its variance costs its number of links in the elementary bound. A sweep of genuine conditional physical blocks, as in (3)--(11), preserves the requisite counting. Disjoint subblocks assigned one per physical block would also permit an energy comparison via the nested conditional variance, but the resulting seam geometry can introduce slow modes and its norm needs separate control.

The finite Wilson route is therefore precise: actual conditional physical-block projection, ordinary pinned Wilson law, exact positive finite table and controlled spectral error, then the variance gate (2). Persistence, good-pin averaging with vanishing defect, the necessary uniform physical mesh bounds, and comparison to an induced/native law if different from this Wilson conditional remain open. No GPU or measurement is required for the above reduction. A future tensor implementation should first register and certify a small block-table test, including overlapping blocks, before testing larger contractions. A favorable fixed finite mesh result remains a finite mesh result.
