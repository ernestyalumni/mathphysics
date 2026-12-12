# YM-R187 | A spectral count on the unconditioned Wilson cuts

## Result

There is a sufficient test for the six-percent strip bound involving only the ordinary law of four spatial slices in the lift of YM-R180. It uses the spectrum of the weighted Laplacian for that law on functions invariant under the simultaneous site rotations. It requires no bound on a likelihood moment, an initial entropy or the number of labels in a discretization of a slice.

More precisely, let \(m=2l\ge512\), \(t>0\), and take the spatial periods to be \(2m\). For each \(1\le n\le l-2\) let \(L_n\) be the nonnegative generator of the gradient form for the lifted four-slice marginal defined in Section 1. In a trace marked \({\rm inv},0\) retain only the simultaneous-invariant subspace orthogonal to constants. If some set \(I\) of at least \(m/4\) indices satisfies
\[
       \frac1{|I|}\sum_{n\in I}
            {\rm Tr}_{{\rm inv},0}\exp[-(m/(4t))L_n]\le\frac1{50},
                                                                         \tag{1}
\]
then \(K_m<\log(53/50)\). Section 5 gives a sufficient **finite** spectral count using the Wilson plaquette action to control the remaining tail. For any \(n\) this counts the spectrum of a compact, finite-dimensional configuration space, with multiplicities.

The argument controls all the singular values of conditional averaging at once by following the Gram determinants of finitely many source tests. A Poincaré coefficient alone only controls the largest of those singular values. YM-R184 illustrates why their number matters.

## Labels

**conjectured**. Analytic argument from a parallel Codex investigation using the exact Gaussian cut in YM-R180. The variational principle for eigenvalue sums, logarithmic majorization, oscillator spectrum and weighted Laplacian conjugation are classical tools. We include the comparison arguments for this setting. No measurement or formal replay. The Wilson spectral estimate in (1) is open.

## Evidence

### 1. Two unconditioned forms

Use normalized product Haar and the periodic fundamental \(SU(2)\) Wilson integral at coupling \(t\), with price per face \(1-\operatorname{Re}U_p\) in unit quaternions. Put \(V=(2m)^3\) and
\[
 K_m=2\log{\rm Tr}\,T^m-\log{\rm Tr}\,T^{2m}
\]
with the projected transfer \(T\) at this same spatial geometry. Let \(D_{\rm tem}\) denote its unprojected step. Use the separate lift for each \(n\), with central slice \(U\), opposite slice \(O\), and adjacent pairs \(X=(X_+,X_-)\), \(Y=(Y_+,Y_-)\) at respective distances \(n,n+1\) from \(U\). Its density against Haar is
\[
  \frac{\prod_{\sigma\in\{+,-\}}T^n(u,x_\sigma)
      D_{\rm tem}(x_\sigma,y_\sigma)T^{l-n-1}(y_\sigma,o)}
       {{\rm Tr}\,T^m}.
\]
In particular the marginal \(\eta_n\) of \(X,Y\) has density
\[
  w_n(x,y)=\frac{T^{2n}(x_+,x_-)
          D_{\rm tem}(x_+,y_+)D_{\rm tem}(x_-,y_-)
          T^{m-2n-2}(y_+,y_-)}
                {{\rm Tr}\,T^m}.                                      \tag{2}
\]
This is a smooth strictly positive density on \(N=12V\) copies of \(S^3\). In (1), \(L_n\) is the operator of the closed form
\(\int |\nabla F|^2\,d\eta_n\) with the unit round metric on each quaternion. The sign convention is \(L_n=-w_n^{-1}\operatorname{div}(w_n\nabla)\). One may use complex functions for spectral decompositions and real functions for covariance calculations.

Introduce the cut
\[
 Z=A X+B Y+G,\qquad A=\sqrt t\,e^s,\quad B=\sqrt t\,e^{-s},
 \quad s\in\mathbb R,\qquad G\sim\mathcal N(0,I_d),\quad d=24V ,
\]
with independent noise. Let \(\mu_{n,s}\) be its ordinary marginal, \(p\) its Lebesgue density. The cut generator \(L_{n,s}^{\rm cut}\) has form
\(\int|\nabla f|^2\,d\mu_{n,s}\) in the Euclidean metric. Neither form conditions on \(U\).

The group is a product of one copy of the spatial site gauge group for each arm. In one arm a site transformation acts on **both** old and new links by the same left and right multiplications. It acts on the corresponding blocks of \(G\) and \(Z\) by the same orthogonal maps. The two arms may be transformed independently. Invariance of the projected outer kernels and simultaneous invariance of each crossing imply invariance of \(\eta_n,\mu_{n,s}\), and of the observation law conditional on \(U=u\) with \(u\) fixed. In particular only the invariant part of the cut form will enter the argument.

Write \(0<\lambda_1(n,s)\le\lambda_2(n,s)\le\cdots\) for the cut eigenvalues on the centered invariant subspace, repeated by multiplicity. Here are details ensuring the spectral notation is legitimate. The cut is a Gaussian mixture with bounded signal \(\Theta=AX+BY\) at fixed \(m,t,s\). Its scores obey
\[
        \nabla\log p=-z+\mathbb E[\Theta\mid z],\qquad
        \Delta\log p=-d+\operatorname{tr}\operatorname{Cov}(\Theta\mid z).
\]
Conjugating by multiplication by \(\sqrt p\) turns the form on smooth compactly supported functions into the ordinary Dirichlet integral plus the potential
\[
        \tfrac14|\nabla\log p|^2+\tfrac12\Delta\log p
           \ge |z|^2/8-d/2-\tfrac14\sup|\Theta|^2 .
\]
This follows by expanding the gradient and integrating the cross term by parts. The lower bound controls the tails of the form unit ball after a constant shift, and local Rellich compactness gives compact resolvent. The kernel consists just of constants by strict positivity and connectedness. Restriction to invariants is by the commuting orthogonal projection given by group averaging. The eigenvalues are measurable in \(s\) by the min-max formula on a countable dense collection of smooth compactly supported tests averaged over the group, including the constant when taking the full invariant spectrum. One can take a countable collection dense in the first derivative norm on each compact set with expanding supports. At each fixed \(s\) cutoff and smoothing give a form core, and the Gram matrices on the tests are continuous on bounded \(s\)-intervals.

### 2. Determinant loss under conditional averaging

Let \(\nu\) denote the physical law of \(U\). For centered \(f\in L^2(\nu)\) put
\[
       Q_{n,s}f(z)=\mathbb E[f(U)\mid Z=z].
\]
This maps into the centered invariant subspace. Define \(Q_n\) using the physical pair at distances \(\pm n\) instead, including \(Q_{l-1}\) at the last pair. Each operator is a contraction. The source density relative to the product of marginals, minus one, is its centered integral kernel. On each fixed box those densities are bounded. Indeed for the physical pairs this follows from compactness and strict positivity. For the intermediate observations it follows by conditional averaging, since \(U\to X\to Z\to Y\to O\). Thus the operators are Hilbert–Schmidt, without any proposed uniform bound on that norm.

Fix \(k\) orthonormal centered real functions \(f_i\) on the source and write \(q_i=Q_{n,s}f_i\). The \(k\)-by-\(k\) Gram matrix \(\mathcal G(s)\) with entries \(\int q_i q_j\,d\mu_{n,s}\) satisfies
\[
                 \mathcal G'_{ij}(s)=
                   2\int\nabla q_i\cdot\nabla q_j\,d\mu_{n,s}.          \tag{3}
\]
To verify this, the density \(h(u,z)\) of \(U,Z\) against \(\nu\otimes\mu_{n,s}\) obeys the equation in YM-R180 Section 2. Integrate that equation against \(f_i\,d\nu\) to get
\[
   p(\partial_s q_i+v\cdot\nabla q_i)
       =-\operatorname{div}(p\nabla q_i),\qquad
   \partial_s p=-\operatorname{div}(pv),\qquad
   v(z)=\mathbb E[AX-BY\mid z].
\]
The transport terms cancel in the derivative of the Gram matrix. Integration by parts gives (3). At bounded \(s\), the Gaussian tails and bounds on the first derivatives of \(h\) from the bounded signals justify these operations for \(L^2\) tests by Cauchy. The limits at \(+\infty\) and \(-\infty\) are the Gram matrices for \(Q_n\) and \(Q_{n+1}\). This follows from the endpoint proof in YM-R180 Section 3, where bounded likelihood ratios turn convergence in mean into convergence in mean square. These limits concatenate through the common physical pairs. No common lift of an entire time interval is required.

Denote the eigenvalues of \(Q_{l-1}^*Q_{l-1}\) in decreasing order by \(\theta_i\). For \(k\) with \(\theta_k>0\), choose the \(f_i\) to be its first \(k\) eigenvectors. All earlier Gram matrices are positive definite, by (3) and the endpoint limits. With the columns of the current tests orthonormalized by \(\mathcal G^{-1/2}\), differentiation of the determinant gives
\[
 \frac{d}{ds}\log\det\mathcal G
    ={\rm Tr}\big(\mathcal G^{-1}\mathcal G'\big)
    \ge 2\sum_{i=1}^k\lambda_i(n,s).                                 \tag{4}
\]
Indeed the trace on the left is twice the sum of the energies of the \(k\) orthonormalized tests. Expansion in an eigenbasis weights the cut eigenvalues by diagonal entries of a rank \(k\) orthogonal projection. Those entries lie in \([0,1]\) and sum to \(k\). The smallest possible sum uses the first \(k\) eigenvalues.

Let \(W\) be any measurable portion of the cuts, with counting measure in \(n\) and Lebesgue measure in \(s\). Follow the cuts outward in decreasing \(s\). The initial Gram matrix is bounded by the identity, and all omitted losses in (4) are nonnegative. Thus
\[
              \sum_{i=1}^k\log\theta_i
                 \le -2\sum_{i=1}^k\int_W\lambda_i(n,s)\,ds .           \tag{5}
\]
Here and below the \(n\) summation is implicit in integration over \(W\). The argument uses a finite determinant before taking any infinite sum.

For decreasing lists \(x_i=\log\theta_i\), \(y_i=-2\int_W\lambda_i\), the partial sum inequalities give \(\sum_{i\le k}(x_i-c)_+\le\sum_{i\le k}(y_i-c)_+\) for every real \(c\). Each side is the maximum of the corresponding partial sums after subtracting \(c\) from each term, allowing the empty sum. Integrate against \(e^c\,dc\), using \(\int_{-\infty}^x(x-c)e^c\,dc=e^x\), then let \(k\) run through the positive spectrum. This proves
\[
 \chi^2\!\left(P_{U,X_{\rm last}}\,\middle\|\,P_U P_{X_{\rm last}}\right)
     =\sum_i\theta_i
     \le\sum_{i\ge1}\exp\!\left[-2\int_W\lambda_i(n,s)\,ds\right].      \tag{6}
\]
The equality is the squared Hilbert–Schmidt norm of the centered kernel. Zero eigenvalues require no logarithm. An infinite integral on the right is interpreted as a zero exponential.

When \(W\) has infinite measure, one can first truncate it to bounded \(s\) in (5) and pass to the limit for each finite \(k\). For \(\theta_k>0\) the determinant bounds the first \(k\) integrals by a finite sum. The initial upper bound on **each** singular value was one. This step avoids inserting a potentially large starting trace or information, even when many source labels have very small probabilities.

### 3. A cut heat trace criterion

The physical last pair separates \(U\) from \(O\). As in YM-R180, affinity for the opposite pair gives \(K_m\le2I(U;O)\). Therefore
\[
                 K_m\le2\log(1+\chi^2_{\rm last}) ,
\]
by processing and Jensen applied to the log likelihood under the joint law. An upper bound \(1/40\) on the right side of (6) suffices since \(2\log(1+1/40)\le1/20<\log(53/50)\).

For example, distribute probability on \(W\) with positive density \(b(n,s)\) relative to the stated measure. Jensen and nonnegativity give
\[
 \sum_i\exp\!\left[-2\int_W\lambda_i\right]
    \le \int_W b(n,s)\,
       {\rm Tr}_{{\rm inv},0}\exp[-(2/b(n,s))L_{n,s}^{\rm cut}]\,ds .  \tag{7}
\]
Taking a constant density on a set of measure \(m/4\) gives heat time \(m/2\). The sharper version (6) allows the least expensive directions to change along the path. It only needs the ordered energies at each cut.

### 4. Eliminate the Gaussian spectrum and keep the gauge projection

For \(0<\alpha<1\), pull a cut function back by
\[
                   f(z)\ \longmapsto\ F(x,y,g)=f(Ax+By+g)
\]
to the product of \(\eta_n\) and standard Gaussian measure. This is an isometry in \(L^2\), takes constants to constants and intertwines the simultaneous rotations. Pointwise gradient projection gives
\[
   |\nabla_{x,y}F|^2\le(A^2+B^2)|\nabla f|^2,\qquad
   |\nabla_g F|^2=|\nabla f|^2 .
\]
Consequently the product form with generator
\[
          \frac{\alpha}{A^2+B^2}L_n\otimes I
                         +(1-\alpha)I\otimes L_G
\]
has energy no greater than the original on the image. Here \(L_G=-\Delta+g\cdot\nabla\) is the standard Gaussian generator. The assertion extends from smooth tests by closure. By the dimension-preserving map of trial spaces and min-max, the invariant cut heat trace at time \(q>0\), **including** the constant, is bounded above by the total-invariant product heat trace.

Care is needed because invariance of the product does not require invariance in each factor separately. Put \(a=\alpha q/(A^2+B^2)\), \(b_0=(1-\alpha)q\). For a group element \(g_0\), let \(R_{g_0},S_{g_0}\) be the induced unitaries on pair and Gaussian space. Group averaging gives the total-invariant product trace as
\[
   \int {\rm Tr}(R_{g_0}e^{-aL_n})\,
                  {\rm Tr}(S_{g_0}e^{-b_0 L_G})\,dg_0 .
\]
Both heat operators are trace class. Integration against probability Haar is justified by absolute trace norm bounds. The first twisted trace is nonnegative, since it integrates the scalar heat kernel of \(L_n\) at \((g_0^{-1}x,x)\) against \(\eta_n\). This smooth heat kernel on a compact manifold is nonnegative by the parabolic maximum principle. The second twisted trace is bounded in absolute value by the untwisted Gaussian trace \((1-e^{-b_0})^{-d}\), as seen from the tensor Hermite basis. We conclude
\[
  1+{\rm Tr}_{{\rm inv},0} e^{-q L_{n,s}^{\rm cut}}
     \le (1-e^{-b_0})^{-d}
                     \left(1+{\rm Tr}_{{\rm inv},0}e^{-aL_n}\right).   \tag{8}
\]
The subtraction of a single constant must be made **after** taking the product bound.

For (1) take \(W=I\times\mathbb R\), \(k=|I|\), \(\alpha=3/4\). Set
\[
    w(s)=\frac1{A^2+B^2}=\frac1{2t\cosh(2s)},\quad
    W_0=k\int_{\mathbb R}w(s)\,ds=\frac{\pi k}{4t},\quad
    b(n,s)=w(s)/W_0 .
\]
At \(q=2/b(n,s)\) in (7) the two heat times in (8) satisfy
\[
             a=\frac{3\pi k}{8t}\ge\frac{m}{4t},\qquad
             b_0\ge\frac{\pi k}{4}\ge\frac{m}{8}.
\]
For \(m\ge512\) the Gaussian factor is less than \(1.001\). Indeed \(d=192m^3\) and \(2d e^{-m/8}\) decreases on that range. At 512 it is less than \(2^{-27}\) using \(e>2\), and the log of the factor is bounded by \(2d e^{-m/8}\). Hence (1), (7) and (8) give
\[
                 \chi^2_{\rm last}\le 1.001(1+1/50)-1<1/40 .
\]
This proves the stated implication. The pair law is exactly (2). A law with two independently projected crossings in its place would require a new argument.

### 5. A finite count with a Wilson tail estimate

Here is one way to avoid a hypothesis on infinitely many eigenvalues. Use the product Laplacian \(\Delta\) on the \(N\) spheres. The particular Wilson density (2) satisfies
\[
                              \Delta\log w_n\ge-18tN .                \tag{9}
\]
To see this, keep all unobserved variables in the positive integral for (2), with temporal links fixed to identity on the two unprojected crossings. An observed spatial link enters four spatial and two temporal plaquettes. The two half-slice prices at each end of a step combine to full spatial weights in the product. The periods here keep a plaquette from using the same observed link twice. With the others fixed, each occurrence contributes \(t\) times a linear function of the unit quaternion, up to a constant. Its absolute variable part is bounded by \(t\), and the round Laplacian of a linear function on \(S^3\) is minus three times that function. The Laplacian of the log integral is the conditional mean of the log-integrand Laplacian plus a nonnegative sum of conditional gradient variances. This proves (9).

Conjugate by \(\sqrt{w_n}\) as in Section 1. Compared with the ordinary nonnegative product Laplacian against Haar, the potential is bounded below by \(-9tN\). Put \(v=(1+t)^{-1}\). The full trace, including constants and all gauge sectors, therefore obeys
\[
 \begin{aligned}
      {\rm Tr}\,e^{-v L_n}
       &\le e^{9tNv}
           \left(\sum_{j\ge0}(j+1)^2 e^{-v j(j+2)}\right)^N
        \le e^{B_*},\\
                 B_*&=N(10+\tfrac32\log(1+t)).
 \end{aligned}                                                        \tag{10}
\]
The one-sphere eigenvalues \(j(j+2)\) and multiplicities \((j+1)^2\) are those of restrictions of homogeneous harmonic polynomials in four variables. For the last estimate write \(r=j+1\). Using \(r^2 e^{-v r^2/2}\le 2/(ev)\) and bounding the remaining decreasing Gaussian sum by its integral from zero gives at most \(\sqrt{2\pi}\,v^{-3/2}<e v^{-3/2}\).

Write \(\tau=m/(4t)\), and for the positive invariant eigenvalues \(\xi_i(n)\) of \(L_n\) define
\[
   \mathcal N(u)=\frac1k\sum_{n\in I}
               \#\{i:\tau\xi_i(n)\le u\},\qquad
   U_*=2(B_*+\log100).
\]
The contribution to the mean in (1) from \(\tau\xi_i(n)>U_*\) is at most \(e^{B_*-U_*/2}=1/100\) by (10), since \(v/\tau\le4/m<1/2\). The low part is exactly
\[
                e^{-U_*}\mathcal N(U_*)+
                    \int_0^{U_*}e^{-u}\mathcal N(u)\,du .            \tag{11}
\]
Thus an upper bound \(1/100\) on (11) suffices. This is a finite spectral input with a potentially very large cutoff. No computational efficiency is implied.

For example, it suffices that on this range \(\mathcal N(u)=0\) for \(u<g\), and
\(\mathcal N(u)\le C e^{u/2}\) for \(u\ge g\), where \(C\ge1\), \(g\ge2\log(200C)\). Extending the truncated count constantly above \(U_*\) bounds (11) by \(2C e^{-g/2}\) when \(g\le U_*\). The case \(g>U_*\) has an empty low part. The first condition is a Poincaré bound on the invariant pair functions at each selected \(n\). Any polynomial upper bound \(C_0(1+u)^p\) with constants independent of the box can be used by taking \(C\ge C_0\sup_{u\ge0}(1+u)^p e^{-u/2}\). A polynomial in the number of sites in place of a uniform prefactor would require a correspondingly increasing gap in these units.

A version at the physical length scale is useful. Let \(m=LM\). Suppose there are positive constants \(g_0,C_0,b\), independent of \(L,M\), with \(C_0\ge1\). For arbitrarily large fixed integers \(L\) and arbitrarily fine applicable meshes at each such \(L\), assume on the selected indices that
\[
 \begin{split}
  &\xi_1(n)\ge g_0\,t/M ,\\
  &\frac1k\sum_{n\in I}\#\{i:(M/t)\xi_i(n)\le y\}
                   \le C_0 L^{b(1+y)}\,e^{b y}
              \quad(0\le y\le 4U_*/L).
 \end{split}                                                         \tag{12}
\]
Then \(g=g_0 L/4\) and \(C=C_0 L^b\) work as soon as \(L\ge8b(1+\log L)\) and \(g_0 L/4\ge2\log(200C_0 L^b)\). Such a fixed \(L\) exists under these quantifiers, so the conclusion follows on the indicated meshes. If only a particular \(L\) is available, the same implication holds whenever it meets those inequalities. This formulation permits the power of the physical length in the count to grow linearly with the energy. For instance, a model count with up to \(\lfloor c y\rfloor\) particles and a factor proportional to \(L^3\) per particle can absorb those volume factors by increasing \(b\). No particle decomposition is used in the proof. The gap in (12) is for the weighted gradient operator of a four-slice marginal. Its comparison to a Hamiltonian or a continuum gap has not been assumed.

### 6. Multiplicity checks and limitations

A uniform Poincaré estimate alone bounds the first cut eigenvalue from below. Repeating that same lower bound at every index in (6) would produce a divergent upper bound. The loss is material in the independent-channel controls of YM-R184, which have no gauge projection and therefore use the trivial group in this comparison.

For the independent Gaussian chains of that note, at \(t=1\) and inverse time scale \(\epsilon=c/M\), a coordinate of one old slice per spatial site gives orthogonal centered tests on the pair law. Each has unit energy and variance \(\coth(Lc/2)/(2\sinh(c/M))\) at \(m=LM\). The product law gives the same Rayleigh quotient on the full span. Thus at least \((2m)^3\) eigenvalues have \(\tau\xi_i\) bounded by a constant depending only on \(L,c\) as \(M\) grows. The corresponding compact rotor example at \(t\sim M/c\) gives the same obstruction by taking one Cartesian component of a Haar spin per site. The variance is \(1/4\), the squared gradient is at most one and \(\tau\) stays bounded for fixed \(L,c\). The heat trace cannot stay small even for an arbitrarily large fixed \(c\). These checks use the classical product laws and do not identify their generators with the Wilson one.

A small-probability class cannot invalidate the determinant estimate by having a large density ratio. For any finite set of orthonormal source tests, including normalized centered indicators supported mainly on rare classes, the initial Gram eigenvalues are at most one by conditional Jensen. The sum in (6) controls how many orthogonal directions can retain a given strength. It does not require a bound on how a basis or the source probabilities depend on the cutoff.

## Not done / not checked

GAP: neither (1) nor (12) has been proved for the physical Wilson coupling. The large-energy estimate (10) alone has an exponential dependence on the number of sites. It cannot rule out too many low invariant modes. The new input concerns the geometry of the unconditioned lifted pair law, including the two projected arms in (2). It is not supplied by small local plaquette prices or by a bound on one correlation. No physical strip seed or continuum mass gap has been established unconditionally.

## Resume here

Try to bound the number of orthogonal simultaneous-invariant functions on (2) below a given gradient energy. The target (11) permits averaging over the cut locations. Separate bounds on a first positive eigenvalue, the count up to a fixed multiple of it, and the growth of the count above that scale may be combined there.
