# YM-R552starc. Independent Green-limit and relative-Hodge audit

**Reviewed:** R552star at 994556d0e, and Grok's independent R552starr review at 4e4aa85bb. **Proposed verdict:** accept the Gaussian conclusions of Theorem 2.1(b3),(c) with the proofs below and the scope amendment in Section 5. The vector corner proof is restricted to the particular conserved currents needed for the upper bound. It does not assume convergence of a general gauge-fixed Green function. No numerical computation or new reduction was run.

The box part of Theorem 2.1(a), the uncovered-crossing geometry from its proof, and the Gram criterion of Theorem 4.1 are inputs here. The latter's rational arithmetic was reviewed by Grok; this audit does not duplicate it.

## 1. Scalar continuum and corner limits

### 1.1. The finite-volume mesh limit

Let $a=1/n$. The positive overlap satisfies $h/n\to w\in(0,1)$. Denote by $D$ the open union of the corresponding fixed physical boxes in a finite family $I$, and by $D_a$ its discrete base-site union. Use zero extension outside the union.

The set $D$ is locally Lipschitz. To see this, at any boundary point, along each coordinate all faces passing through that point have the same inward direction. Indeed the lower face locations are integral, and the upper face locations are integral plus (w), with $0<w<1$. In a sufficiently small neighborhood each contributing block is a product of half-spaces in a subset of these coordinates. Their union is monotone in a common inward direction (v), obtained by adding the signed coordinate normals. Along each line parallel to $v$ it is an upper interval. Shifting along $v$ by the maximum coordinate displacement covers any transverse change of the same size. Its graph function is therefore Lipschitz in the transverse hyperplane. At a boundary point at least one coordinate constraint is present in every contributing block. This argument applies also to reentrant corners.

The scalar covariance in continuum normalization is the variational quadratic form
$$
 V_a(J)=\sup_{u=0\text{ off }D_a}
 \left\{2\langle J_a,u\rangle_a-
 \left(a^4\sum_{x,i}|D_i^a u(x)|^2+a^4m^2\sum_x|u(x)|^2\right)\right\},
 \quad D_i^a u(x)=\frac{u(x+ae_i)-u(x)}a,
 \quad\langle J_a,u\rangle_a=a^4\sum_x J_a(x)u(x).
$$
Here $J_a$ samples a fixed smooth compactly supported source $J$ in $D$. The original precision $L+(ma)^2 I$ differs by the common normalization $a^2$ of this energy form. The covariance ratio or gate is unchanged by the corresponding common field rescaling.

For completeness, the convergence proof can be made at the quadratic-form level, without a pointwise lattice Green-function theorem.

* Zero extension and the discrete Dirichlet Poincaré inequality on a common enclosing cube give a uniform $L^2$ bound by the discrete gradient norm. The latter inequality follows by telescoping along one coordinate from a pinned end and applying Cauchy–Schwarz. The maximizing fields in the display consequently have bounded energy and $L^2$ norm, by completing a scalar square.
* Identify nodal fields with piecewise-constant functions on mesh cubes. For a translation by one lattice step the $L^2$ difference is at most $a\|D_i^a u\|_2$. Telescoping gives the translation bound for lattice shifts. For a fractional shift of one lattice step only the corresponding fraction of each cube moves to its neighbor, giving a bound at most $a\|D_i^a u\|_2$. Thus arbitrary translations $y$ have modulus bounded by $C(|y|+a)\|D^a u\|_2$. Bounded support and this estimate give compactness in $L^2$. Discrete summation by parts against smooth tests identifies the weak limits of the discrete derivatives as the continuum derivatives, with lower semicontinuous energy. The limit vanishes almost everywhere outside $D$, since the discrete boundary moves by $O(a)$. The zero-extension characterization on a Lipschitz set gives $u\in H_0^1(D)$.
* Conversely sample any $u\in C_c^\infty(D)$. For small $a$ it is supported in $D_a$; the Riemann sums of its energy and source converge. Density of these trials in $H_0^1(D)$, together with the upper compactness argument, gives the variational limit
$$
 V_a(J)\longrightarrow
 V_D(J)=\sup_{u\in H_0^1(D)}\{2\langle J,u\rangle-\|\nabla u\|_2^2-m^2\|u\|_2^2\}.
$$
Both diagonal and mixed covariance convergence follow, the latter by polarization.

Thus the fixed-volume scalar statement in Step 1 of Theorem 2.1(c) holds for smooth interior volume profiles. We will use such profiles approaching the desired face; no evaluation of pointwise or boundary lattice fields is needed.

### 1.2. Magnification at an uncovered crossing

Choose the uncovered crossing from Theorem 2.1(a). In a small ball about it there are two half-space blocks, one with normal in each of the first two coordinates, and at most a quadrant block contained in their intersection. All others are absent. Up to rigid motions the open union in this ball is a sector of opening $T=3\pi/2$ in the first two coordinates times the two edge directions. Write $W=S_T\times\mathbb R^2$ for the resulting infinite domain.

If $D_\epsilon=(D-p)/\epsilon$, every compact subset of the interior of $W$ eventually belongs to $D_\epsilon$, and every compact subset of its exterior is eventually outside. The dilation rescales the mass to $\epsilon m$. The common scalar factor of the rescaled covariance cancels from its normalized correlation.

For a fixed smooth compact source in $W$, the Dirichlet quadratic forms on $D_\epsilon$ converge to the massless homogeneous Dirichlet form on $W$. Here is a proof that does not require global containment of $D_\epsilon$ in $W$. On zero-extended fields in four dimensions the homogeneous Sobolev inequality $\|u\|_4\le C\|\nabla u\|_2$ gives a uniform bound on the maximizing fields in the gradient norm and $L^4$, since $J\in L^{4/3}$. Weak global gradient compactness and local strong $L^2$ compactness identify a finite-energy zero-extended limit supported in $\overline W$. Such a limit lies in $\dot H_0^1(W)$: cut it off at large radius $R$, and bound the squared cutoff-gradient contribution by
$$
 C R^{-2}\int_{R<|x|<2R}|u|^2
 \le C'\|u\|_{L^4(R<|x|<2R)}^2\longrightarrow0.
$$
Then use the local Lipschitz zero-trace characterization and smooth approximation. Lower semicontinuity of the gradient and omission of the nonnegative scaled mass give the upper variational bound. Sampling compact smooth trials supported in $W$ gives the lower bound with the scaled mass tending to zero. This identifies the limit with the massless wedge covariance, including cross covariances by polarization.

The same argument can also be performed directly on a magnified lattice of spacing $s=a/\epsilon$ as $s\to0$. For the uniform discrete homogeneous Sobolev bound use multilinear interpolation on each cube: its gradient energy is bounded by a fixed multiple of the discrete gradient energy, and the finite-dimensional norm equivalence for multilinear polynomials on a unit cube bounds the nodal $L^4$ norm by the interpolated one. The continuous Sobolev inequality gives the desired constant independent of (s). The local compactness and weak-difference argument of Section 1.1 applies after multiplication by a fixed compact cutoff. Compact sampled trials give recovery. Boundary locations differ by $O(s)$ after magnification. This direct variant is useful for comparing the limiting procedure with the vector proof below.

### 1.3. Edge-direction spreading and the angular covariance

Put $x\in S_T$ in the two normal directions and $z\in\mathbb R^2$ along the edge. Take a source $f(x)g_L(z)$ where $g_L(z)=L^{-1}g(z/L)$ and $g\in C_c^\infty(\mathbb R^2)$ is nonzero. Partial Fourier transformation in $z$ gives the massless wedge covariance
$$
 \int_{\mathbb R^2}|\widehat g_L(k)|^2
   \langle f,(-\Delta_{S_T,D}+|k|^2)^{-1}f\rangle\,dk ,
$$
with a unitary Fourier convention. This identity also follows directly by diagonalizing the quadratic form in the edge variables. The scalar resolvent at $k=0$ is a finite quadratic form on smooth compact sources inside $S_T$. Indeed in polar coordinates $\tau=\log r,\theta\in(0,T)$, the Dirichlet gradient energy equals
$\int (|\partial_\tau v|^2+|\partial_\theta v|^2)\,d\tau d\theta$, and angular Dirichlet Poincaré bounds the $L^2$ norm in these coordinates. The source transforms to $e^{2\tau}f(e^\tau,\theta)$. As $|k|\downarrow0$, the mass term in the two-dimensional variational form decreases to zero; compact smooth trials show that the resolvent quadratic forms increase to the finite zero-mass value. They are bounded above by that value. Change variables $u=Lk$ and apply dominated convergence; polarization gives the mixed entries. The common factor \(\|g\|_2^2\) cancels from normalized correlations.

In the strip $\mathbb R\times(0,T)$, choose transformed sources $F_M(\tau)\eta_i(\theta)$ with $F_M(\tau)=M^{-1/2}F(\tau/M)$ and fixed nonzero smooth compact $F$. These correspond to smooth compact sources away from the wedge corner for each fixed $M$. Fourier transformation in $\tau$ and $M\to\infty$ selects the zero-frequency angular Green function, by the same dominated convergence using the positive first angular eigenvalue. Choose the angular smears \(\eta_i\) of unit integral in thin one-sided neighborhoods of the internal rays at $\theta=\pi/2$ and $\theta=\pi$, on the sides belonging to the respective exclusive half-space blocks. The angular inverse is continuous there, with
$$
 K(s,t)=\frac{\min(s,t)(T-\max(s,t))}{T}.
$$
Hence as the angular smears approach those rays, the two diagonal covariances tend to $\pi/3$ and the cross covariance to $\pi/6$, apart from the common radial and edge factors. Their normalized correlation tends to $1/2$.

All limits have a test-selection interpretation: for any desired tolerance first choose the angular profiles, then the large log-radial scale, then the large edge scale, then the small magnification length, and finally a sufficiently fine lattice. Every actual test is smooth with compact support strictly inside one exclusive region and fits in a fixed neighborhood of the crossing. This avoids having to take a distribution-valued trace on a lattice boundary.

## 2. The same corner upper bound for Maxwell and Proca

The phrase that tangential vector components locally behave as scalar Dirichlet fields needs justification. A generic coupled vector Green-function convergence would be stronger than needed. We prove the requisite scalar reduction for the following special conserved sources, directly by a curl-energy variational argument.

In the scaled coordinates of Section 1.2 let $H(x,z)=f(x)\Psi(z)$, compactly supported in one exclusive region. On the fine lattice define the observable source coupling by
$$
 \langle H_s,F^s_{z_1z_2}\rangle_s,\qquad
 F^s_{ij}=D_i^s A_j-D_j^s A_i.
$$
Equivalently the currents have components
$J^s_{z_1}=-(D^s_{z_2})^* H_s$ and
$J^s_{z_2}=(D^s_{z_1})^* H_s$, with the other components zero. Their discrete divergence $\sum_i (D_i^s)^*J_i^s$ vanishes exactly. The corresponding continuum current is $J=(0,0,\partial_{z_2}H,-\partial_{z_1}H)$, as in R552star. The support increases by at most one lattice step in the edge directions, and remains in the exclusive region for a sufficiently fine lattice.

The covariance for this source is the quadratic form
$$
 V_{s,\epsilon}(H)=\sup_{A\text{ with free base-site links in }D_{s,\epsilon}}
 \{2\langle H_s,F^s_{z_1z_2}\rangle_s
        -\|F^s\|_2^2-(\epsilon m)^2\|A\|_2^2\}.              \tag{A}
$$
All fields are zero extended, the curl norm sums once over $i<j$, and the spacetime measure is the scaled lattice counting measure $s^4$. At $m=0$ the energy has a kernel. The source is invariant under that kernel because it couples to curvature only, so (A) is the finite Gaussian quotient covariance. No gauge-fixing determinant or infinite-volume gauge choice is necessary.

For the upper bound take nearly maximizing fields. The Cauchy–Schwarz bound $2|\langle H_s,F^s_{z_1z_2}\rangle_s|\le2\|H_s\|_2\|F^s\|_2$ bounds their curl energy uniformly, including at zero mass, and the mass term is nonnegative. Piecewise-constant curvatures admit a weak $L^2(\mathbb R^4)$ limit (F) as $\epsilon\to0,s\to0$. Discrete Bianchi identities pass to distributions by summation by parts. The limit (F) is zero on the exterior of $W$, since every discrete curl stencil of a compact exterior test eventually contains only pinned zero links. Lower semicontinuity bounds its energy by the liminf of the discrete energies. The linear pairing converges.

Now partially Fourier transform in (z). For almost every $k\ne0$, put
$$
 b(k,x)=\widehat F_{z_1z_2}(k,x)/(i|k|).
$$
The Bianchi identity in $(x_i,z_1,z_2)$ gives, up to harmless consistent orientation signs,
$$
 \partial_{x_i} b(k,x)
   =\bigl(k_1\widehat F_{x_i z_2}(k,x)-k_2\widehat F_{x_i z_1}(k,x)\bigr)/|k|.
$$
It follows from Cauchy–Schwarz and Plancherel that
$$
 \int dk\left(\|\nabla_x b(k)\|_2^2+|k|^2\|b(k)\|_2^2\right)
 \le \|F\|_2^2.                                               \tag{B}
$$
For almost all $k\ne0$, the two-dimensional function $b(k)$ is in $H^1(\mathbb R^2)$ and vanishes almost everywhere off $S_T$. Thus it belongs to $H_0^1(S_T)$. The source pairing against $F_{z_1z_2}$ has partial Fourier amplitude $i|k|\widehat \Psi(k)f(x)$, with complex conjugation as prescribed by the real quadratic form. Using (B) in the variational upper bound gives
$$
 \limsup V_{s,\epsilon}(H)
 \le
 \int dk\,|k|^2|\widehat\Psi(k)|^2
       \langle f,(-\Delta_{S_T,D}+|k|^2)^{-1}f\rangle .         \tag{C}
$$

For the matching lower bound, take any compact smooth vector trial (A) with only the two edge components, supported inside $W$. Sample it on the magnified lattice. Its energy and pairing converge, and the scaled Proca term vanishes. The identity $\|dA\|_2^2=\|\nabla A\|_2^2-\|\operatorname{div} A\|_2^2$ for such zero-extended trials gives $\|dA\|_2^2\le\|\nabla A\|_2^2$. Taking the supremum of the smaller scalar-component variational form over these trials yields exactly the right-hand side of (C): the two component sources are $f\partial_{z_2}\Psi$ and $-f\partial_{z_1}\Psi$, and partial Fourier transformation in $z$ gives the sum of their squared amplitudes. Density of compact trials in the scalar homogeneous Dirichlet space justifies this supremum, as in Section 1.2; partial Fourier diagonalization of the scalar Dirichlet form can first be done for regular sources in bounded frequency subsets and then extended by the positive quadratic form. The value is finite by the homogeneous Sobolev bound, or by the massless two-dimensional inverse estimate of Section 1.3.

This proves convergence to (C) for the special currents. The proof holds for every joint sequence $\epsilon\downarrow0,s=a/\epsilon\downarrow0$, and likewise for finite linear combinations of the fixed separated currents. Thus it also gives the ordered test construction: if the estimate for a fixed profile and given tolerance did not hold uniformly for sufficiently small $\epsilon,s$, one could choose a violating sequence with both tending to zero. Choose a fixed sufficiently small $\epsilon$ and then let the original lattice mesh tend to zero. A general Maxwell Green-function limit on the whole nonbox domain is not asserted or needed.

Use $\Psi_L(z)=\Psi(z/L)$ with nonzero smooth compact $\Psi$. In two edge dimensions,
$$
 |k|^2|\widehat\Psi_L(k)|^2\,dk
 =|u|^2|\widehat\Psi(u)|^2\,du.
$$
Here $u=Lk$.
With the two-dimensional massless inverse bound already proved, dominated convergence reduces (C) to the same angular calculation as Section 1.3, now with the common factor $\|\nabla\Psi\|_2^2$. This is positive and cancels from the normalized correlation. The selected Maxwell and Proca curvature tests therefore also achieve correlation arbitrarily close to $1/2$ at the uncovered crossing. They are exact gauge invariant observations at every lattice mesh.

### 2.1. Consequence for the patch gate

For any of the three fields let $f_A,f_B$ be the two centered, normalized linear observables, with $f_A$ supported outside block A but inside B, $f_B$ inside A but outside B. Both are outside the possible quadrant block and all other blocks. At an actual regulator the projection $Q_A$ kills $f_A$; conditional variance of $f_B$ given that exterior is at most its squared residual after predicting it from $f_A$, namely $1-\rho^2$. The symmetric argument applies to $Q_B$. Thus for $u=f_A+f_B$,
$$
 \frac{\sum_i\|Q_i u\|_2^2}{\operatorname{Var}(u)}
 \le \frac{2(1-\rho^2)}{2(1+\rho)}=1-\rho .
$$
Clipping $u$ to a bounded function gives convergence in $L^2$ to $u$ as the clipping radius grows, and all the projections are contractions. Hence the gate over bounded functions has the same upper test limit. In the Gaussian calibrations this clipping can be made uniformly along a sequence, since the variance of $u$ lies in a fixed bounded interval and its law is normal. If testing a weak defect tending to zero, keep the clipping radius fixed until that return and then increase it. The vector tests preserve gauge invariance under clipping.

The selected profiles show $\limsup_{n\to\infty}g_I\le1/2$ for any connected nonbox with the uncovered-crossing geometry of R552star. This is an upper bound for exact Gaussian gates, and for vanishing weak defects in those Gaussian tests. No transfer of this short-distance limit to interacting native Wilson laws is included.

## 3. Relative Hodge bound and the parallel vector split

Here use precisely the assigned-base-site convention. The cross-section is a box $M=\prod_{i=1}^3\{0,\ldots,L_i-1\}$. Introduce the full relative complex for this box as a tensor product of one-dimensional complexes. In coordinate (i), let $V_i=\mathbb R^{L_i}$ be the vertex functions and $W_i=\mathbb R^{L_i+1}$ the normal-edge functions, including the lower outward edge. The forward derivative $D_i:V_i\to W_i$ uses zero vertex extension on both ends. For (p)-forms take the direct sum of tensor products with $p$ edge factors and the others vertex factors. The graded sum of $D_i$, with the exterior signs, is precisely the restricted discrete exterior derivative on zero-extended forms. In particular the full relative 1-form space includes all normal outward edges, while tangential exterior links are zero. The actual free cross-section links, outgoing from base sites of $M$, embed isometrically as a coordinate subspace by zero on the extra lower outward edges. Call that embedding \(\iota\).

The scalar matrices $D_i^*D_i$ have the Dirichlet sine eigenvalues
$$
 \lambda_{i,k}=2-2\cos(\pi k/(L_i+1)),\quad k=1,\ldots,L_i.
$$
Their singular vectors give orthonormal matching vertex and edge modes; $D_iD_i^*$ has one additional zero mode, the constant normal-edge vector. On the tensor complex the Hodge Laplacian $d^*d+dd^*$ is the sum of these coordinate Laplacians, since graded cross terms cancel. For a tuple of positive coordinate mode labels in dimension three the degree-one sector has a one-dimensional exact gradient line and its orthogonal two-dimensional coexact complement, with eigenvalue equal to the sum of the three coordinate eigenvalues. A tuple with one zero mode has only the degree-one component normal to that coordinate and is coexact, with eigenvalue the sum of the two other positive labels. Two or three zero labels cannot occur in degree one. There is no relative harmonic 1-form, and the least coexact eigenvalue is exactly
$$
 \lambda_{\mathrm{coex}}=\min_{i\ne j}(\lambda_{i,1}+\lambda_{j,1}).
                                                                  \tag{D}
$$

Let $t=0,\ldots,T_s-1$ index slices of the full four-dimensional base-site box, with $a_t$ the free cross-section links and $b_t$ the outgoing normal t-links, viewed as scalar vertex functions on $M$. Write $d_0$ for the cross-sectional gradient and $d_1$ for its curl. Pinned outside links equal zero. The energy, in lattice units, is
$$
 \sum_{t=0}^{T_s-1}
  (\|d_1\iota a_t\|^2+\mu^2\|a_t\|^2
       +\mu^2\|b_t\|^2)
 +\sum_{t=0}^{T_s-1}\|\iota(a_{t+1}-a_t)-d_0b_t\|^2
 +\|a_0\|^2,
 \qquad a_{T_s}=0 .
$$
The last term comes from the pinned lower t-link at $t=-1$. The sum includes the upper endpoint; it includes all plaquettes of the zero-extended field with at least one free link. The $b_t$ are conditionally independent normals. Completing the square gives a chain in $a_t$ with the matrices
$$
 K=\iota^*(d_1^*d_1+\mu^2 I)\iota,\qquad
 R=\iota^*\left(I-d_0(d_0^*d_0+\mu^2 I)^{-1}d_0^*\right)\iota
$$
and gradient terms $(a_{t+1}-a_t)^*R(a_{t+1}-a_t)$. The conditional mean is
$(d_0^*d_0+\mu^2 I)^{-1}d_0^*\iota(a_{t+1}-a_t)$, and the conditional covariance is constant.

For $\mu>0$, on the full relative coexact sector the uncompressed (R) is the identity and $K\ge(\mu^2+\lambda_{\mathrm{coex}})I$. On an exact gradient mode with vertex Laplacian eigenvalue $\lambda_0$, the factors in $K$ and $R$ are respectively $\mu^2$ and $\mu^2/(\mu^2+\lambda_0)$. The ratio is $\mu^2+\lambda_0\ge\mu^2+\lambda_{\mathrm{coex}}$; indeed $\lambda_0$ is a sum of all three positive coordinate eigenvalues. Thus on the free-link subspace,
$$
 K\succeq(\mu^2+\lambda_{\mathrm{coex}})R.                    \tag{E}
$$
Both matrices are positive definite for $\mu>0$. Whitening by (R) and diagonalizing the interior $R^{-1/2}KR^{-1/2}$ gives ordinary independent scalar chains in the model with the lower boundary weight also $R$. In the actual chain that lower boundary is $I\succeq R$. Increasing the one lower end weight cannot increase the canonical correlation between a pair of ordered slices. To check this without assuming modewise boundary commutation, integrate the intervening slices and those outside the pair separately in the quadratic form. The intervening Gaussian integral determines the off-diagonal block (C) of the two-slice precision. Changing the lower end only increases the left endpoint diagonal block (P): minimizing a quadratic form after adding a nonnegative end term increases the Schur-complement form, and that part sees only the left slice. The right endpoint block (Q) is unchanged. The canonical correlation of two Gaussian vectors with precision \(\left(\begin{smallmatrix}P&-C\\-C^*&Q\end{smallmatrix}\right)\) equals
$\sup_{u,v}|u^*Cv|/\sqrt{u^*Pu\,v^*Qv}$. This follows by whitening the two diagonal blocks and taking a singular value decomposition of the cross block, then inverting the resulting independent pairs. It is therefore nonincreasing in either diagonal block.

Each scalar chain has $2\cosh\kappa_j=2+\lambda_j$, $\lambda_j\ge\mu^2+\lambda_{\mathrm{coex}}$. Its positive Dirichlet chain correlation bound at distance $d$ is $e^{-\kappa_j d}$, as already proved in the scalar part of R552star. For a split of the base-site box, the exclusive pieces in t are separated by $h$ omitted overlap sites: if the left piece ends in slice (s), the right starts in slice $s+h+1$. Outgoing b-links of the left piece depend on a up to slice $s+1$, those of the right depend on a from slice $s+h+1$ onward. Their independent conditional noises are disjoint. Conditional expectation through these local noisy maps and the Markov chain data-processing bound give canonical, hence maximal, correlation at most
$$
 \rho\le e^{-\kappa h},\qquad
 2\cosh\kappa=2+\mu^2+\lambda_{\mathrm{coex}} .              \tag{F}
$$
This explains the one-site difference from the scalar separation $h+1$.

### 3.1. Maxwell quotient and Gaussian gates

The massless case follows from the positive-mass one without inverting a singular whitened chain. Fix a discrete box. Let $Q=d_1^*d_1$ denote its full restricted four-dimensional curl precision on actual free links (here $d_1$ is the four-dimensional curl), and $K_0=\ker Q$. The pinned noncompact Maxwell field is the Gaussian on the Euclidean quotient by $K_0$. On zero-extended rectangular boxes, curl-free supported fields are exactly gradients preserving the exterior pins: on the full lattice curl-free fields are gradients by path independence, and the potential is constant on the connected exterior, which can be set to zero. The same characterization of local kernel directions follows by extension by zero. More generally the quotient by the actual curl kernel is enough for the variational bounds.

For any linear invariant source \(\ell\) one has \(\ell\perp K_0\). Its restriction \(\ell_i\) to the free links of a subpatch annihilates the kernel of $Q_{ii}$: extension by zero puts every such direction into $K_0$. Thus
$$
 \ell^*(Q+\mu^2 I)^{-1}\ell\to\ell^*Q^+\ell,
 \quad
 \ell_i^*(Q_{ii}+\mu^2 I)^{-1}\ell_i\to\ell_i^*Q_{ii}^+\ell_i .
$$
The second expression is the exact conditional variance of the linear observable when all exterior values are fixed. In quotient language it is conditioning on the quotient by the image of the local variation subspace. Changing a gauge representative changes neither the invariant source nor its conditional variance. Linear invariant sources supported in either exclusive region likewise give convergent joint covariances. It follows by $\mu\downarrow0$ that (F) bounds their Maxwell correlation with $\mu=0$, and that any positive lower patch gate bound for Proca which remains bounded below in this limit is valid on Maxwell linear invariant observables.

The Gaussian extension from linear to all square-integrable tests has a simple proof. Whiten the finite physical Gaussian space. Each conditional expectation on a linear observation subspace acts on first chaos as an orthogonal projection $P_i^{(1)}$ and on homogeneous chaos of degree $j\ge1$ as the symmetric tensor power \((P_i^{(1)})^{\otimes j}\), by the orthogonal decomposition into independent conditional coordinates and the Hermite polynomials. Since
$(P_i^{(1)})^{\otimes j}\preceq P_i^{(1)}\otimes I^{\otimes(j-1)}$, a lower bound on $\sum_i(I-P_i^{(1)})$ implies the same lower bound on each nonconstant chaos, hence on the full centered space. The same tensor-power argument gives Gaussian maximal correlation as the first-chaos value. This applies to the physical Maxwell quotient and to the Proca Gaussian. Bounded invariant tests form a subclass, and clipping gives the upper-test converse when needed.

For a fixed physical split box the lowest two terms in $D$ are of order $n^{-2}$ with a strictly positive limiting coefficient. Since $h/n\to w>0$, the exponent in (F) is bounded below by a positive number for sufficiently fine mesh, including for Maxwell. The finite split-tree argument of R552bi yields the claimed positive uniform box-gate lower bound. The massless limit uses genuine relative boundary conditions and the free base-site outgoing edges, rather than replacing them by unrestricted transverse modes.

## 4. Section 6, the massive calibrations and massless upper tests

### 4.1. Massive scalar and Proca

The proof of (F) supplies the vector spectral input missing in the Grok review. The massive vector lower bounds in R552star Section 6 use the weaker choice $2\cosh\kappa\ge2+\mu^2$, and the same twelve split factors as the scalar, now with separation (h). The numerical and tail inequalities for the stated $n$ ranges were checked independently in R552starr. I did not rerun them. No statement about the native gauge field follows from these Gaussian comparisons.

For positive scalar mass, the already reviewed hyperbolic partition bound (b2) has a finite positive mesh-limit for each fixed $m w>0$ and is independent of the size of the box family. The older R552bg certificate ratio is $O(r^{-2})$ directly from its explicit cosine and overlap expression, so some sufficiently large cube passes that certificate. It is unnecessary to assert that the recent optimized certificate family has been constructed at every (r). For the split product with dyadic cubes, $\kappa h\to m w$ as $n\to\infty$ for the lower choice of $\kappa=2\operatorname{arcsinh}(m/(2n))$; the printed physical overlap thresholds are asymptotic statements, with the exact finite-mesh product retained.

### 4.2. The all-mesh massless scalar upper envelope

For the massless scalar, let $N=rn+h+1$, $B=n+h+1$, as in the Dirichlet sine ratio of R552star Section 6. Its upper bound is
$$
 E_r(n,h)=\left(\frac{\sin(\pi/(2N))}{\sin(\pi/(2B))}\right)^2
          \left(1+\frac{2(r-1)h}{N}\right)^4 .
$$
Here is an analytic proof that its maximum for $h=\lfloor n/2\rfloor$, $n\ge2$, and $r\ge6$, is the value at $n=2$. At fixed $n$, the coverage factor increases with $h$, and so does the sine ratio. For the latter differentiate its logarithm in $h$. The function $x^2\cot x$ is increasing on $0<x\le\pi/6$, since its derivative has the sign of \(\sin(2x)-x\), positive there by the chord bound for sine. As $\pi/(2B)\ge\pi/(2N)$, the derivative of the log ratio is nonnegative. Thus replace $h$ by $n/2$ and allow real $n\ge2$.

Factor the sine ratio into $B/N$ times the corresponding sinc ratio. The logarithmic derivative of the squared rational ratio times the coverage factor in $t=1/n$ is
$$
 \frac2{1.5+t}+\frac4{2r-0.5+t}-\frac6{r+0.5+t}>0
 \quad(0<t\le1/2,\ r\ge6),
$$
because the first term is at least one and the magnitude of the last is less than one. This rational factor is decreasing in $n$. For $x>0$ here, the derivative $\cot x-1/x$ of log sinc is negative and decreasing; also $|(\pi/(2B))'|>|(\pi/(2N))'|$ as functions of $n$, since $a/(an+1)^2$ decreases in $a>1/n$. It follows that the log sinc ratio is decreasing in $n$ as well. Consequently $E_r(n,h)\le E_r(2,1)$ for every asserted $n$. The independent bounded $n=2$ values from R552starr then prove the four rounded upper bounds 0.740, 0.616, 0.519 and 0.183 at $r=6,7,8,16$ for all meshes considered.

### 4.3. The pinned Maxwell upper bound 0.41

The continuum lowest-mode sketch also has a lattice proof, even for the base-site convention. In this paragraph write $N=rn+h$ for the number of vertices per axis of the whole base-site box, and $B=n+h$ for that of one block. The full relative four-dimensional complex is defined as in Section 3. Its lowest coexact eigenvalue is now $\lambda_N=3[2-2\cos(\pi/(N+1))]$, by the same tensor decomposition with four coordinates. Put
$$
 \Phi_1(x_1,x')=\prod_{j=2}^{4}\sin(\pi(x_j+1)/(N+1)),\qquad
 \Phi_2=\Phi_3=\Phi_4=0 .
$$
The first component is constant on all $N+1$ normal edges, including the lower outward edge, and the transverse coordinates are the $N$ vertex sites. This is a full relative coexact eigenvector.

Use the linear source \(\ell\) obtained by restricting \(\Phi\) to the actual free base-site links. It is invariant because any actual curl-kernel field extends to a gradient in the full relative complex, orthogonal to \(\Phi\). Its actual variance is asymptotically at least $(1-o(1))\|\Phi\|^2/\lambda_N$. To prove this, replace each transverse sine factor in \(\Phi\) by \(\sin(\pi x_j/N)\), zero at $x_j=0$, obtaining \(\widetilde\Phi\). This changes the normalized vector by $o(1)$ in relative Euclidean norm and changes its transverse energy eigenvalue to $3[2-2\cos(\pi/N)]$, whose ratio to \(\lambda_N\) tends to one. Define a vertex potential supported at $x_1=0$, with value the product of the three modified transverse sine factors there, and zero at the other vertices. Subtract its full relative gradient from \(\widetilde\Phi\). This cancels every lower outward normal-1 edge; it introduces no lower outward edges in the other directions because the product vanishes at their first vertex layer. The resulting form is supported on the actual free base-site links. Its curl energy is unchanged, and pairing with the original full coexact source does not change on subtracting a gradient. The elementary dual variational inequality with a free real multiple of this trial gives the stated variance bound.

For each local block, extend the restriction of the source to the full relative complex of that block by its constant normal-1 values on the extra lower outward edges. This extended source is coexact because its normal profile is constant and all other components are zero. The actual conditional variance is at most its full-relative variational covariance, which in turn is at most \(\|\ell_{\mathrm{rel},i}\|^2/\lambda_B\) by the lowest coexact energy. Extending the source onto extra edges does not change its pairing with actual block-supported trial fields, which vanish on those edges.

Now sum these variances over blocks. The normal-coordinate norm ratio is $r(B+1)/(N+1)$. In each transverse direction the original sine squared has total mass $(N+1)/2$, each vertex has coverage at most two, and the excess coverage is supported on at most $(r-1)h$ vertices. The transverse norm ratio is at most $1+2(r-1)h/(N+1)$. Thus
$$
 \limsup_n g_r\le
 \left(\frac{1+w}{r+w}\right)^2
 \frac{r(1+w)}{r+w}
 \left(1+\frac{2(r-1)w}{r+w}\right)^3 .
$$
At $r=6,w=1/2$ this is $1971054/4826809<0.41$, the expression in R552star Section 6. Clipping the invariant linear source justifies the upper test for bounded functions. The proof is for the pinned noncompact Gaussian Maxwell law. It neither controls compact U(1) at finite inverse coupling nor proves convergence of its pinned gate; the latter would need a separate lattice weak-coupling estimate for the stated observables and projections. Any comparison using the Coulomb-phase masslessness theorem remains source-dependent.

## 5. Scope of the classification

Theorem 2.1(a) classifies **crossing-free** connected families as boxes. Part (b) gives a uniform positive lower bound for box gates; part (c) supplies only a limsup upper bound of $1/2$ for nonboxes. A positive limit inferior smaller than $1/2$ is consistent with (c). Therefore the heading and conclusion “mesh-stable families are exactly the boxes” are too strong if mesh stability denotes a positive lower bound independent of mesh. Replace this by the crossing-free classification, the positive lower bound for boxes, and the obstruction to nonbox gates approaching one even at large physical mass. The disconnected-component extension uses the same local conditional independence and minimum gate whenever the geometry separates the components beyond interaction range.

The exact full-cube Gram criterion of R552star is unaffected by this wording. The Gaussian split bound and the corner upper obstruction are conditional calibrations of candidate gates. The induced Wilson-law estimates, the rare-pin question, vanishing defects, and the separate infrared input (P) remain open. No physical mass-gap or compact-gauge convergence result is asserted.

**Evidence discipline:** all steps above are paper derivations. No GPU, solver, numerical experiment, or independent arithmetic replay was launched.
