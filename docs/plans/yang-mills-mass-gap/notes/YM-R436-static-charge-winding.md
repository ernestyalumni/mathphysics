# YM-R436. Static fundamental charges and winding energies in the strong-electric rotor

## Result

For the continuous-time SU(2) Hamiltonian on even spatial tori of side \(L\ge4\), assume the logarithmic ground-state expansion of YM-R428c K1. For two distinct static fundamental sources at graph distance \(R\), all energies in the source sector above the ordinary vacuum obey
\[
 B(E_{\rm source}-E_{\rm vac})\ge \tfrac32 R\sqrt{1-\tfrac83|u|+\tfrac5{18}|u|^2}
 \qquad \left(|u|<\frac{24-9\sqrt6}{5}\right).
\]
The bottom of this sector is at most \(3R/(2B)\) above the vacuum. A normalized shortest open line gives matching upper and lower area exponent bounds for its temporal-gauge two-time reading. A nonzero winding sector has a lower bound proportional to \(L\) times the number of nonzero center bits. These are fixed-spatial-mesh estimates in the strong-electric window.

## Labels

**Conjectured** for the extension to static source and flux sectors. It uses the independent source-audited ground expansion in K1. This note gives a conditional paper proof. No measurements or numerical replays were performed.

## Evidence

### 1. Product bound with one invariant operand

Use K1's black-to-white orientation and its Fourier trace-norm algebra \(\mathcal A\). Write \(\mathcal H=BH=K-uM\), \(K=-\frac12\sum_e\Delta_e\), \(M=\frac12\sum_P\chi_1(U_P)\), with \(\chi_1\) the unscaled fundamental trace. Let \(\psi=e^g\) denote the normalized positive ground state and \(E\) its dimensionless energy. The additive constant in \(g\) does not enter the drift. Put \(w=|u|\), \(D(w)=1-\frac83w+\frac5{18}w^2\), and \(r(w)=\frac32(1-\sqrt{D(w)})\). K1 gives
\[
           R(g)=\|Kg\|_{\mathcal A}/(3L^3)\le r(w).
\]
The first operand \(g\) is spatially symmetric and gauge invariant. We show that the second operand in the quadratic multiplication estimate can be arbitrary.

For two Fourier blocks, fix a joined link with labels \(i,j\). A unit singular vector of a gauge-invariant block at label \(i\) has reduced matrix \(I_{d_i}/d_i\) on that link. A unit singular vector of the second block may have any link density matrix \(\sigma\) at label \(j\). Let \(Q_\ell\) project \(V_i\otimes V_j\) onto the irreducible output label \(\ell\). Its partial trace over \(V_i\) commutes with \(V_j\)'s irreducible action, since \(Q_\ell\) commutes with the diagonal group action. Its trace is \(d_\ell\), so
\[
 \operatorname{Tr}_{V_i} Q_\ell=\frac{d_\ell}{d_j}I_{d_j},
 \qquad
 \operatorname{Tr}\big[Q_\ell(I_{d_i}/d_i\otimes\sigma)\big]
       =\frac{d_\ell}{d_i d_j}.
\]
This is the same weight as if both link marginals were maximally mixed. It holds separately for each of the two singular vectors of the first matrix paired with a singular vector of the second. Sum all other joint output labels before Cauchy–Schwarz exactly as in K1. The signed Casimir is the same, and K1's \(2k_i k_j/3\) bound for the absolute average applies. Summing input blocks and using transitivity on the links of the first operand gives
\[
 \|\Gamma(g,f)\|_{\mathcal A}\le \tfrac23 r(w)\|Kf\|_{\mathcal A},
 \qquad \Gamma(g,f)=\sum_e \nabla_e g\cdot\nabla_e f.
 \tag{1}
\]
This is valid for all scalar \(f\) with finite \(K\)-norm. For matrix-valued \(f\) use the sum of the scalar norms of its entries. No invariant marginal is assumed for any of those entries.

If a preserved linear sector has free Fourier costs at least \(k_*>0\), the ground-transform equation for any excitation in that sector reads
\[
                    (K-\lambda)f=\Gamma(g,f).
\]
Here \(\lambda\) is the dimensionless energy over the vacuum, and \(f\) is the eigenfunction divided by \(\psi\). As in K1, smoothness on a fixed compact finite torus ensures a finite Fourier \(K\)-norm, even for finitely many matrix components. The division preserves the sector because \(\psi\) is invariant under site gauges and center twists. When \(0<\lambda<k_*\), the lower bound on the norm of the left side is \((1-\lambda/k_*)\|Kf\|_{\mathcal A}\), since the electric costs in the Fourier blocks are diagonal. Equation (1) yields \(\lambda\ge k_*\sqrt{D(w)}\). The same conclusion holds automatically for \(\lambda\ge k_*\). There is no zero eigenfunction in a sector with \(k_*>0\), since the exact ground Dirichlet form has only constants in its kernel after division by \(\psi\). This derivation concerns spectral minima without a bound on the total charged thermal trace.

### 2. External static sources

For distinct vertices \(a,b\), use matrix-valued functions \(F\) satisfying \(F(U^h)=h_aF(U)h_b^{-1}\) under site gauge rotations. The Hamiltonian acts on the link variables, with the external color factors inert. The matrix inner product uses \(\frac12\operatorname{Tr}(F^*G)\) and probability Haar. This is the fundamental source-antifundamental sector. At \(a,b\), the local gauge center acts by \(-1\), so the set of links with odd twice-spin has odd degree there. It has even degree at every other vertex. The two odd vertices must lie in the same connected component of that set. A connecting path contains at least \(R\) distinct links, so the free cost of every nonzero block is at least \(3R/2\). The operator preserves the sector. Apply (1) with \(k_*=3R/2\) to get the claimed lower bound.

For a shortest edge path \(\gamma\) from \(a\) to \(b\), let \(U_\gamma\) be its fundamental parallel transporter. Put \(\Phi_\gamma=\psi U_\gamma\), of norm one. For an invariant derivative of any link on the path, differentiating either that link or its inverse inserts an imaginary quaternion generator between unitary matrices. In the normalized matrix norm its square is one for each of the three orthonormal tangent directions. Hence the ground-transform Dirichlet form gives
\[
 \langle\Phi_\gamma,(\mathcal H-E)\Phi_\gamma\rangle
    =\tfrac12\int\psi^2\sum_e\|\nabla_e U_\gamma\|^2\,dU
    =3R/2 .
\]
Rayleigh–Ritz supplies the upper bound. Because the path is shortest it uses each edge at most once. At \(u=0\) its Fourier block has exactly this electric energy, giving equality of both bounds.

For real physical time \(\tau\ge0\) in the Euclidean semigroup reading, write \(W_\gamma(\tau)=\langle\Phi_\gamma,e^{-\tau(\mathcal H-E)/B}\Phi_\gamma\rangle\). Its spectral measure is a probability measure. The source lower bound and Jensen's inequality using the above mean, respectively, give
\[
        e^{-3R\tau/(2B)}\le W_\gamma(\tau)
             \le e^{-3R\tau\sqrt{D(w)}/(2B)}.
 \tag{2}
\]
The finite ground-state rotor paths realize this same scalar as the expectation of \(\frac12\operatorname{ReTr}(U_\gamma(0)^*U_\gamma(\tau))\) with the temporal links set to identity. Indeed ground transformation acts on each matrix entry and the normalized matrix inner product sums the stationary pair expectations with the appropriate adjoint. This is a temporal-gauge rectangle in the continuous-time rotor. In the Gibbs uniqueness window of YM-R433, (2) also passes to its stationary path limits, since it is a bounded continuous cylinder reading at fixed \(\gamma,\tau\). Statement (2) is an area comparison at fixed mesh, without a claim about an isotropic Wilson return.

### 3. Winding sectors

On an even spatial torus the three center transformations multiply each link crossing a chosen dual coordinate seam by \(-1\). Let \(\sigma\in\{0,1\}^3\setminus\{0\}\) be their characters. At each site the odd labels of a physical block have even degree, so the net parity across a seam does not depend on the choice of parallel seam. In a direction with \(\sigma_a=1\) at least one bond in that direction has an odd label at every cross-section. These sets of links are disjoint both between the \(L\) cross-sections and between different axes. Thus the free cost is at least \(\frac32 L|\sigma|_1\). The positive vacuum has trivial character. Equation (1) gives
\[
       B(E_\sigma-E_{\rm vac})\ge\tfrac32 L|\sigma|_1\sqrt{D(w)} .
 \tag{3}
\]
The free lower bound is achieved with mutually disjoint straight fundamental winding loops in the selected directions.

For an upper comparison use the \(x\) loop at \(y=z=0\), the \(y\) loop at \(x=0,z=1\), and the \(z\) loop at \(x=y=1\), keeping only the selected directions. Let \(F\) be the product of their normalized fundamental traces \(W_a\). It has center character \(\sigma\). On a link of the \(a\)-th loop, \(\sum_j|D_{e,j}W_a|^2=1-W_a^2\) by the unit sphere metric: the other links turn the half-trace into a real unit coordinate of the varied quaternion. The link conditional density under \(\psi^2\,dU\) is at least \(e^{-(8/3)r(w)}\) relative to Haar. Indeed the sum of absolute block norms of \(2g\) containing that link is at most \((4/3)r(w)\) since each active label costs at least \(3/2\). The parts of the log weight depending on that link therefore lie in \([-(4/3)r(w),+(4/3)r(w)]\). Haar integration gives \(\mathbb E_{\mathrm{Haar}}W_a^2=1/4\) at fixed other links. The other loops do not use the conditioned link, so
\[
   \mathbb E_\psi F^2\ge\tfrac14e^{-(8/3)r(w)}\,
                 \mathbb E_\psi\prod_{b\ne a} W_b^2 .
\]
Use these inequalities for the ground-form Rayleigh quotient of \(\psi F\). They give
\[
       B(E_\sigma-E_{\rm vac})\le
                    \tfrac12 L|\sigma|_1(4e^{(8/3)r(w)}-1).
 \tag{4}
\]
The rate per winding link tends to \(3/(2B)\) uniformly over the allowed tori as \(|u|\to0\). This controls the bottom of the sector, without a multiplicity bound on its complete thermal trace.

### 4. Prior scope

Static-source confinement at strong lattice coupling is classical. See Osterwalder and Seiler, *Gauge field theories on a lattice*, Annals of Physics 110 (1978), strong-coupling section, and Kogut and Susskind, *Hamiltonian formulation of Wilson's lattice gauge theories*, Phys. Rev. D 11 (1975), pp. 395–408. Borgs and Seiler distinguish external charges and center flux in their Section II, covered by the audited source digest YM-R123. The contribution here is the one-invariant-operand extension of K1 and the resulting explicit constants in its fixed-mesh window.

## Not done / not checked

GAP: The extension of the product estimate, static-sector affiliation, and two-time rectangle identity await independent review. The estimates give no weak-bare-coupling spatial continuum bound or neutral excitation count.

## Resume here

Audit the partial trace with a polarized second singular vector, the periodic graph distance and the open-line Rayleigh energy. Check the extension separately for a finite-time jump generator once the finite Wilson proof is pinned.
