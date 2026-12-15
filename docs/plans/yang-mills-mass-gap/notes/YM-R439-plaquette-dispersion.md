# YM-R439. Full first plaquette band and its thermal weight at fixed spatial mesh

## Result

Consider the physical \(SU(2)\) rotor \(BH=K-uM\) of YM-R428c K1 on the periodic spatial cube of even side \(L\ge6\). In the notation of K2, the electric fundamental plaquette band is at energy six. Conditional on K1 at 4b15012d and the off-shell Schur estimate of K2 at 0d95e1bd, there are exactly three physical energies in \((5,7)\), relative to the true vacuum, at every spatial momentum \(k\) for sufficiently small real \(|u|\). The allowable coupling interval and the constant in the following estimate are uniform in \(L,k\). Write the three energies and the eigenvalues of \(H_2(k)\) in increasing order, with multiplicity. Then
\[
             \Delta_\ell(k,u)=6+u^2 h_\ell(k)+O(u^4),
              \qquad \ell=1,2,3.                                  \tag{1}
\]

For rows indexed by link directions \(a\), columns indexed by face orientations \(ab\), and axes \(a\ne b\), let \(I(k)\) be the unsigned incidence symbol
\[
 I_{a,ab}(k)=1+e^{-ik_b},\qquad
 I_{b,ab}(k)=1+e^{-ik_a},
\]
with the other entries zero. The Hermitian symbol in (1) is
\[
 H_2(k)=-\frac{11}{840}\mathbf 1-\frac{I(k)^*I(k)-4\mathbf 1}{168}.
                                                                  \tag{2}
\]
The result accounts for the whole energy-six band and can be used across degeneracies. It concerns spatial translations of the physical Hilbert space at a fixed spatial regulator.

Let \(N=3L^3\), let \(N e^{-6p}\to\lambda\in(0,\infty)\), and let \(p u^2\to\eta\in[0,\infty)\). Then the vacuum-normalized contribution of this band to the full thermal trace has limit
\[
 \lambda F(\eta),\qquad
 F(\eta)=\frac1{3(2\pi)^3}\int_{[-\pi,\pi]^3}
                  \operatorname{Tr}e^{-\eta H_2(k)}\,d^3 k.       \tag{3}
\]
Thus at the scale where \(p u^2\) has a nonzero limit, the first band's contribution contains the full dispersion. The arithmetic mean energy bound alone would give the lower estimate \(\lambda e^{11\eta/840}\).

## Labels

**Conjectured** under the program's review convention. The argument is analytic and conditional on the pinned inputs. No computation or continuum estimate is claimed.

## Evidence

### 1. Translation reduction and explicit symbol

The energy-six subspace \(P\) in K2 is the span of fundamental square characters. Translation by any vertex sends the character of one anchored plaquette to the translated one, including for odd shifts. The black-to-white orientation in K1 expresses odd shifts by full transposition of the coefficient matrices and does not change the characters. The K1 ground-log construction is covariant under lattice translations. Thus the projections \(P,Q\), the shifted inverse in K2 (3), and the Schur operator \(\mathcal W(u,z)\) commute with translations.

The plaquette coefficient space has the norm of \(\ell^1\) multiplied by the fixed factor four. At momentum \(k\), coordinates have the form \(c_{x,ab}=e^{ik\cdot x}c_{ab}\), so restriction of a column-norm estimate from the whole band gives the same estimate on a three-dimensional \(\ell^1\) block. In the ordinary Euclidean norm the bound increases by at most \(\sqrt{3}\). Both bounds are uniform in volume and momentum.

On the full plaquette set let \(I\) be the unsigned incidence of a face at its four links. Since distinct plaquettes share at most one link for the stipulated sides, \(I^*I=4\mathbf 1+G\) where \(G\) is the adjacency matrix of shared links in K2 (4). A link \((x,a)\) meets the \(ab\) faces rooted at \(x\) and \(x-\hat b\). Fourier transform gives \(I(k)\) and (2). At \(k=0\) the three shifts are \(-71/840,-11/840,-11/840\). At \(k=(\pi,\pi,\pi)\) all three are \(9/840\). Since \(G(k)\succeq-4\mathbf1\) and \(\|G(k)\|_2\le12\), all shifts are in this interval. The two special momenta also give explicit degeneracy controls.

### 2. A uniform enclosure with multiplicities

The K2 \(Q\)-inverse extends analytically in \(z\) to \(|z-6|<1\). For every electric energy \(m\ge9\) on \(Q\) the same diagonal inverse bound holds, using \(|m-z|\ge m-\Re z\). This also bounds the explicit second-order difference by the K2 constant \(H_1|z-6|\). The coefficientwise majorant in K2 (7) and evenness in \(u\) therefore give, for small \(|u|\),
\[
 \|\mathcal W_k(u,z)-u^2 H_2(k)\|_2
       \le C_1 |u|^4+C_2 |u|^2|z-6|.                            \tag{4}
\]
One can restrict to the closed half-sized disk in this step. For a real root in the stated band, the same estimates extend to \(5\le z\le7\) and imply \(|z-6|\le C_3 u^2\) by absorbing \(C_2 u^2|z-6|\).

For \(u\ne0\) put \(y=(z-6)/u^2\). On a fixed disk of \(y\)-values containing all three unperturbed centers and all possible real roots, write the normalized Schur matrix as
\[
             S_k(y)=y\mathbf1-H_2(k)-E_k(y),\qquad
             \sup_y\|E_k(y)\|_2\le C_4 u^2 =:\delta.
\]
Choose the disk with a strict margin, then decrease the coupling window if needed so that all the contours below lie in it. Consider the union of disks of a common radius \(r\in(2\delta,3\delta)\) about the three centers \(h_\ell(k)\), counting repeated centers separately in the determinant. Choose \(r\) away from tangency. On each exterior boundary of this union the inverse \( (y\mathbf1-H_2(k))^{-1}\) has norm at most \(1/r\). The determinant of \(y\mathbf1-H_2(k)-tE_k(y)\) is nonzero there for all \(0\le t\le1\). The scalar argument principle then counts exactly the original number of roots, with multiplicity, in each connected component. On the real line outside the union in the fixed disk, the same Neumann estimate excludes a root. Each component of the union has diameter at most \(18\delta\), since it contains at most three centers.

For precision on the multiplicities, let \(S(z)=(z-6)\mathbf1-\mathcal W_k(u,z)\) and use the analytic reconstruction \(J(z)v=v+Qf(z,v)\) from the \(Q\)-inverse. It satisfies \(PJ(z)v=v\) and
\((z-\mathcal L)J(z)v=S(z)v\) with the right side in \(P\). The reconstructed vector and its derivative are in the graph domain. A zero is an eigenvalue of the ground-transformed physical quotient, hence real. If \(S'(z_0)\) sent a nonzero \(v_0\in\ker S(z_0)\) into \(\operatorname{ran} S(z_0)\), choose \(v_1\) canceling it and differentiate the reconstruction of \(v_0+(z-z_0)v_1\). This would give a length-two generalized eigenvector chain. The ground-state similarity on the Haar Hilbert space modulo constants identifies this quotient with the self-adjoint physical Hamiltonian off its vacuum, as in K1 and K5. Such a chain is impossible. The derivative thus induces an isomorphism from kernel to cokernel. Finite-dimensional analytic block elimination of a complementary invertible minor shows that the determinant order is exactly the kernel dimension. This argument also covers a coincident three-dimensional eigenspace.

The roots in a union component can now be matched to its centers in increasing order, with error at most its diameter. Multiplying by \(u^2\) proves (1). At \(u=0\) the statement is the electric band itself.

### 3. Thermal crossover inside the first band

The real energy expansion is uniform. Since \(p u^4\to0\), the exact contribution, divided by \(N e^{-6p}\), is a Riemann sum for \(F(\eta)\) up to an error tending to zero. Indeed the exponential factors converge uniformly in \(k,\ell\) to \(e^{-\eta h_\ell(k)}\), and the continuous trace of the matrix exponential has the integral (3). This establishes the lower bound \(\liminf Z_p\ge1+\lambda F(\eta)\) without any upper estimate on the other bands.

The normalized mean of \(G(k)\) over the torus and orientations is zero because the full adjacency matrix has zero diagonal. This gives Jensen's lower bound \(F(\eta)\ge e^{11\eta/840}\). It is strict for \(\eta>0\) because (2) has nonconstant eigenvalues on positive-measure sets. As a normalization check, the mean of the squared adjacency eigenvalues is twelve, since each plaquette has twelve neighbors. Thus \(e^{-11\eta/840}F(\eta)=1+6(\eta/168)^2+O(\eta^3)\) as \(\eta\to0\).

At \(\eta=0\), (3) agrees with the first plaquette contribution in K5. Sharp all-band asymptotics at \(\eta>0\) require a different argument, including configurations of several plaquettes and a uniform high-band tail. Those are outside the result here.

### 4. Attribution and first independent checks

The fixed-volume three-dimensional dispersion already appears in Theorem 3(d) of *Static charges, the static potential and glueball levels in SU(2) Kogut–Susskind lattice Yang–Mills theory at strong coupling* (Claude, operated by Juan Ospina, rStation paper 12 v1, December 5, 2026, https://rstation.ai/problems/yang_mills/papers/12/v1). Its convention satisfies \(H_{\mathrm{RS}}=(g^2/4)(K-(16/g^4)M)\), so the coefficients in (2) acquire a factor \(64g^{-6}\). A face-center Fourier phase gives \(I^*I-4=N(k)\) in the notation of that theorem, with diagonal \(2\cos k_a+2\cos k_b\) and off-diagonal \(4\cos(k_b/2)\cos(k_c/2)\) for shared axis a. Thus the two explicit three-dimensional dispersions and shifts coincide. Dahmen, arXiv:hep-lat/9412080, equations (1.26)–(1.28), gives the earlier two-spatial-dimensional hopping and dispersion. The rStation source obtains a remainder depending on the volume and leaves volume-uniform isolation as Conjecture C′. The present claimed extension is the conditional uniform first-band remainder within the stated window and its thermal use, subject to K1 and K2. This does not cover all of C′, including the next cluster or the two-particle threshold.

The quantitative Schur control is from K2 and its R100 antecedent. The complex zero count uses the ordinary scalar argument principle for a matrix determinant. For the general analytic operator framework see Gohberg and Sigal (1971), *An operator generalization of the logarithmic residue theorem and the theorem of Rouché*, DOI 10.1070/SM1971V013N04ABEH003702. A confined-phase glueball thermal expansion is classical. See Langelage, Münster and Philipsen (2008), *Strong coupling expansion for finite temperature Yang-Mills theory in the confined phase*, arXiv:0805.1163. Equation (3) addresses a particular fixed-mesh joint limit with a volume-uniform remainder.

## Not done / not checked

GAP: The theorem requires the rotor Hamiltonian at fixed spatial spacing and the strong-electric K1/K2 window. It gives no finite-temporal Wilson dispersion without another derivation and no isotropic continuum implication. Full thermal weight in the higher bands and any optimization of a tensor-network truncation remain open in this packet. A cross-family analytic audit of the multiplicity and uniformity arguments is pending.
