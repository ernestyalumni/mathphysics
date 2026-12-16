# YM-R537r. Audit of reflected residuals and chart maximal correlation

## Result

R537 at `2bd18dea` passes conditional on R535 with its period and retained-data clarifications.
The finite-cylinder TV argument and the reflected vector are valid at fixed transverse geometry.
The period inequality counts coarse time steps, and the trace-norm limit uses powers of the transfer on the interval complementary to the cylinder.
R538 at `c8838709` passes under its convex chart hypothesis.
The conditional score and weighted gradient proof give a centered \(L^2\) contraction independent of the sizes of the two link sets.
A rare-state example rules out transferring that bound by TV comparison alone.

## Labels

**Checked, conditional.** Same-family paper audit of the two proof mechanisms and their claim boundaries.
Inputs from R535, R516, and R501 retain their original status.

## Evidence

- `mathphysics@2bd18dea:docs/plans/yang-mills-mass-gap/notes/YM-R537-ordinary-reflected-residual.md`.
- `mathphysics@c8838709:docs/plans/yang-mills-mass-gap/notes/YM-R538-maximal-correlation-in-convex-fiber.md`.
- `mathphysics@4812f7db:docs/plans/yang-mills-mass-gap/notes/YM-R535-ordinary-conditional-forgetting.md`, Sections 1, 3, and 4 and prior audit `4d526c70`.
- `mathphysics@71156049:docs/plans/yang-mills-mass-gap/notes/YM-R501-local-flat-covariance.md`, Section 2 for the wall construction and weighted derivative estimate.

Read the pinned versions with `git show <pin>:<path>`.
The following arguments rederive the key estimates.

### 1. R537 finite cylinders and convergence of predictors

Use \(M\) coarse time steps on the circle.
With the two centers at \(0,2R\), \(M>4R\) gives at least \(2R\) on both arcs.
In fine time steps this reads \(M_{\rm fine}>8R\).
Keep the spatial observations on both window endpoint planes and the temporal observations in all internal slabs.

Write \(h_\infty=f-E[f\mid W]\) in the finite-period ordinary law.
The conditional mean is zero, and the conditional product of the two residuals is exactly the conditional covariance of the original marks.
Both residuals are bounded in absolute value by \(2\|f\|_\infty\).
Replacing the predictors one at a time costs at most \(2\|f\|_\infty\) times the sum of their \(L^1\) differences.
R535 (3)–(4) yields \(C\|f\|_\infty^2 e^{-b\beta n_R}\).
For large \(\beta\), \(2\lceil A\beta\rceil+1\le C_A\beta\) and
\(n_R\ge(R/(C_A\beta)-2)_+\).
This gives \(e^{-c(R-C_0\beta)_+}\) with constants uniform on R535's admissible sections.

Let \(T\) be the ordinary fixed-section transfer for one coarse step, normalized to top eigenvalue one.
Its continuous positive kernel is positivity improving.
It is compact and its square is trace class by the Hilbert–Schmidt property.
The largest eigenvalue is simple. With \(P_0\) its vacuum projection and \(\rho=\|T(1-P_0)\|<1\), for \(n\ge2\),
\[
     \|T^n-P_0\|_1\le \rho^{n-2}\operatorname{Tr}(|T|^2(1-P_0)).
\]
A bounded cylinder test \(B\) on a slab of length \(\ell\ge1\) inserts a kernel \(A_B\) bounded in absolute value by \(\|B\|_\infty T^\ell(x,y)\), including the spatial half weights at the ends.
For any slice vector \(v\), \(|A_Bv|\le\|B\|_\infty T^\ell|v|\), so \(\|A_B\|\le\|B\|_\infty\).
The cyclic expectation is \(\operatorname{Tr}(A_B T^{M-\ell})/\operatorname{Tr}(T^M)\).
The trace-norm bound proves convergence uniformly over \(\|B\|_\infty\le1\) for a fixed slab.
This gives TV convergence of the whole slab, including coarse observations that are functions of its fine links.
Endpoint-only tests can be embedded in a longer slab.

For the conditional-mean replacement, use the signed-measure convention
\(\|\eta\|_{\rm TV}=\sup_{\|b\|_\infty\le1}|\eta(b)|\).
For joint laws \(P,Q\) of \((f,W_{\rm window})\), let \(p_f,q_f\) be their \(f\)-weighted window marginals and \(p,q\) the window marginals.
For bounded Borel versions \(m_P,m_Q\) of the conditional means,
\[
    (m_P-m_Q)p=(p_f-q_f)-m_Q(p-q).
\]
Hence \(\int|m_P-m_Q|\,dp\le2\|f\|_\infty\|P-Q\|_{\rm TV}\).
Apply the cylinder result to the larger slab containing both windows.
The change in predictors is controlled by this \(L^1\) bound.
For the remaining change of law the product of residuals with the fixed vacuum prediction is a bounded cylinder test.
This argument gives the vacuum estimate using only finite-window conditional predictions.

### 2. R537 reflection, projection, and physical scale

Coarse gauge transformations of the retained links lift to fine transformations at their roots.
Reflection through the center of the mark reverses time orientation on the retained time links.
The ordinary vacuum and the real plane mark are invariant under these actions.
Choose a real bounded Borel prediction version and average it over the compact group of retained coarse gauge transformations and the center reflection.
The result equals the conditional prediction almost surely in the window marginal and has the required invariances.

After shifting the residual to center \(R\), the mark is supported on the closed positive half slab \([0,2R]\), and its reflected mark is the translate to center \(-R\).
These supports can share spatial variables at the reflecting plane, as appropriate for site reflection.
The expectation of the product is its squared Osterwalder–Schrader norm. Bounded measurable marks follow by finite-window \(L^2\) approximation.
The centered vector is \(T^Ru_f-v(F_R)\) and is vacuum orthogonal because \(E[F_R]=E[f]\).

The two-fine-step normalized transfer has spectrum at least \(e^{-2a\Lambda}\) on the physical energy band through \(\Lambda\).
Its inverse \(R\)-step power restricted to that subspace has norm at most \(e^{2a\Lambda R}\).
If \(R=\lceil C_0\beta+D\log(1/a)\rceil\) and \(a\beta\to0\), then \(aR\to0\).
With normalization \(|Z|\le C_Za^{-s}\) the squared error is bounded by a constant times \(a^{cD-2s}\).

The transverse condition is independent of the time-window and normalization estimates.
For a three-dimensional section of fixed positive physical widths, \(\log V=3\log(1/a)+O(1)\).
If \(\beta(a)=c_\beta\log(1/a)+o(\log(1/a))\), the condition requires \(\theta c_\beta\ge3\).
Strict inequality is sufficient for the size condition alone.
If \(\theta c_\beta<3\), admissible sections have vanishing physical transverse volume along that scaling.
The coarse prediction is time-local across the entire section. Spatial locality and coarse-sector spectral control remain separate inputs.

### 3. R538 dimension-independent smoothing and covariance

For \(m_f=E[f\mid A^c]\) and bounded \(f\), the directional derivative is
\(\partial_v m_f=-\operatorname{Cov}_{A\mid A^c}(f,\partial_v V)\).
The integration domain is independent of the exterior, and the conditional Poincaré constant is at most \((m\beta)^{-1}\) by compression of the Hessian floor.
For \(i\in A,j\notin A\),
\(e^{\alpha d(j,A)}\|\nabla^2_{ij}V\|
 \le C\beta e^{-(\alpha_0-\alpha)d(i,j)}\).
Uniform block Schur sums bound all directions \(v=W_Au\) for \(\|u\|=1\) at each fixed exterior.
Taking the supremum over \(u\) before integration gives
\[
        \|W_A\nabla m_f\|_2^2\le
         C\beta E[\operatorname{Var}(f\mid A^c)]
         \le C\beta\operatorname{Var} f .
\]
This order avoids a sum over individual exterior directions.
The differentiation statement for the bounded Wilson charts uses compactness, bounded \(f\), and smoothness of the potential.

For the finite-wall gradient comparison set \(D=\nabla^2 V\) and \(d_i=d(i,B)\).
The off-diagonal blocks of \(W_B^{-1}DW_B-D\) are bounded by
\(C\alpha\beta\,d(i,j)e^{-(\alpha_0-\alpha)d(i,j)}\) by
\(|e^{\alpha(d_j-d_i)}-1|\le\alpha d(i,j)e^{\alpha d(i,j)}\).
The polynomial ball bound gives row and column sums \(O(\alpha\beta)\).
Diagonal convex wall terms commute with the weights.
The derivative equation for \(W_B^{-1}J_tW_B\) gives contraction \(e^{-m\beta t/2}\) for small enough \(\alpha\).
In the gradient of the semigroup the adjoint transposes the weight orientation.
Time integration gives
\[
  |\operatorname{Cov}(h,v)|
     \le \frac{2}{m\beta}\|W_B^{-1}\nabla h\|_2\|W_B\nabla v\|_2 .
\]
First pass the wall limit on smooth bounded functions with bounded gradients by dominated convergence.
On each fixed product of Wilson balls the chart density and coordinate weights are bounded above and below by positive constants on the closure.
Smooth restrictions are dense in the corresponding Sobolev norm by inward dilation and mollification.
Uniform constants for this approximation are unnecessary because after the wall limit the inequality uses only chart norms.
On unbounded product charts with the stated extension and locality bounds, one can first intersect each chart with a large ball and then remove that truncation for bounded tests.

For \(h=m_f,v=m_g\), use \(d(i,A)+d(i,B)\ge d(A,B)\) and the score bounds.
The unsmoothed term is exactly
\[
   \operatorname{Cov}(f,g)-\operatorname{Cov}(m_f,m_g)
     =E[(m_f-E[m_f\mid B^c])(g-m_g)] .
\]
Conditional Poincaré bounds the first factor in \(L^2\) by
\((m\beta)^{-1/2}\|\nabla_B m_f\|_2\).
The second is at most \(\sqrt{\operatorname{Var}g}\).
On \(B\), the inverse weight provides \(e^{-\alpha d(A,B)}\).
If the \(A,B\) cross-Hessian vanishes, the potential splits between \(A,B\) conditional on the rest by connectedness of product charts, and the term vanishes.
Bounded truncation in \(L^2\) then gives (1) for all square-integrable marks.

In the two-state example, the pair law differs from the constant-zero pair law by at most \(2\eta\) in probability TV.
The Pearson correlation of the indicator is \(1-p_{10}-p_{01}=1-\epsilon/(1-\eta)\).
One can make the TV error arbitrarily small while the \(L^2\) correlation is arbitrarily close to one.
The bound on chart-complement probability alone therefore cannot remove the chart for arbitrary \(L^2\) observables.

## Not done / not checked

No different-family review, numerical measurement, or formal kernel check.
R537 remains a conditional statement about ordinary vectors on admissible sections.
R538 remains a maximal correlation bound under its product-chart curvature and extension hypotheses.
The ordinary coarse-sector spectrum, removal of the chart for arbitrary \(L^2\) marks, and control at increasing physical transverse volume remain open.
