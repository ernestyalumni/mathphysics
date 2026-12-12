# YM-R316 | The integrated error on a four-dimensional transverse slice

## Result

Let the discrete four-torus have integer lengths \(b\le N_i\le2b\), \(b\ge3\), and \(W\) sites. The edge variables at each site have a fixed number of real components. Use ordinary counting norms and Lebesgue volume on the slice. Let \(\mathscr V\) be a real, translation-invariant linear subspace of arrays of mean zero in each component, and let \(D\) be the ordinary scalar positive lattice Laplacian restricted to this subspace. It acts on components separately before restriction. Write \(q=\dim\mathscr V\), taking determinants on this subspace in its counting inner product, and
\[
         \mathcal B=\{v\in\mathscr V:\ \langle v,Dv\rangle\le e^2\},
                              \qquad e>0\ \text{fixed}.
\]
In particular this can be the transverse slice of YM-R162 (3).

Suppose \(S\) is smooth, translation invariant and is a sum of local terms, each using a bounded number of scalar coordinates, with a bounded number of terms per coordinate. Require uniformly bounded third and fourth derivatives of each local term along the segments from 0 to \(v\in\mathcal B\), in the **ambient** coordinates. On the slice let
\[
       S'(0)=0,\qquad Q=S''(0),\qquad
                S''(v)\succeq cD\quad(v\in\mathcal B),\qquad c>0.     \tag{1}
\]
Constants are uniform in the periods. The vanishing of \(S'(0)\) on the slice is automatic here since its gradient is invariant under translations and belongs to a mean-zero space. Put \(G=(2\pi/t)^{q/2}(\det Q)^{-1/2}\).

For fixed \(B<\infty,\ a>0\), and \(t\ge A W\) with \(A\) sufficiently large depending only on the indicated bounds and constants,
\[
 \boxed{\begin{aligned}
  \log\left[G^{-1}\int_{\mathcal B}
     e^{-t(S(v)-S(0))+B\|v\|_2^2}\,dv\right]
        &\le C W\log(2b)/t,\\
  \log\left[G^{-1}\int_{\mathcal B\cap\{\|v\|_2\le a\}}
     e^{-t(S(v)-S(0))-B\|v\|_2^2}\,dv\right]
        &\ge -C W/t .
 \end{aligned}}                                                       \tag{2}
\]
Take \(B\ge0\) without loss. The threshold \(A\) and the estimates may depend on \(e,a,B,c\), the incidence and derivative bounds, the number of components and the fixed aspect bound. For \(t\ge A W\log(2b)\) the displayed log errors are bounded. In particular an extra factor with log bounded in absolute value by \(B\|v\|_2^2\) is allowed. The two domains in (2) differ on purpose. No lower comparison uses the multiplicity of a chart outside the smaller set.

The estimate allows \(t\) as small as a sufficiently large constant times \(b^4\log(2b)\) with bounded absolute log error. The main gain comes from estimating the variance of the action error after integration. An estimate by the largest cubic error in the integration domain would be much worse.

## Labels

**conjectured**. Finite-dimensional paper argument. The method uses the Poincaré inequality for a uniformly convex potential with convex support, twice, and the summability of two powers of the inverse Laplacian up to a logarithm in four dimensions. No new measurement or formal verification.

## Evidence

### 1. Covariance and the two traces

The orthogonal projection onto \(\mathscr V\) commutes with translations and hence with the componentwise Laplacian. In centered Fourier representatives the nonzero scalar eigenvalues
\(4\sum_i\sin^2(\pi k_i/N_i)\) are at least \(c_1|k|^2/b^2\). Counting at most \(C(1+j)^3\) frequencies in the shell \(j\le |k|<j+1\) gives
\[
   \|D^{-1}\|_{\rm op}\le C b^2,\qquad
   {\rm Tr}\,D^{-1}\le C W,\qquad
   {\rm Tr}\,D^{-2}\le C W\log(2b).                                  \tag{3}
\]
The inverse is bounded above in quadratic forms by the whole mean-zero inverse when it is extended by zero on the orthogonal complement. Thus each ambient diagonal of the extended \(D^{-1}\) is at most \(C\), also by translation invariance.

We use the following variance inequality. For density proportional to \(e^{-U}\) on \(\mathcal B\) and \(U''\succeq c_2 t D\) on the slice,
\[
              {\rm Var}\,f
               \le (c_2t)^{-1}\mathbb E
                      \langle\nabla f,D^{-1}\nabla f\rangle .         \tag{4}
\]
Gradients are orthogonal gradients on the slice. To recall the proof, change variables by \(D^{1/2}\) to obtain a ball with Euclidean Hessian bounded below by \(c_2 t I\). In these coordinates use the first nonconstant Neumann eigenfunction of the weighted Laplacian \(\mathcal A=\Delta-\nabla U\cdot\nabla\). Smooth positive density on a bounded smooth ball gives attainment in the mean-zero Rayleigh problem by compact embedding, with the Neumann equation by variation and elliptic regularity. For this function \(f\),
\[
 \mathcal A|\nabla f|^2/2
       =\langle\nabla f,\nabla\mathcal A f\rangle+
               \|\nabla^2 f\|_{\rm HS}^2+ U''[\nabla f,\nabla f].
\]
The integral of the left side is nonpositive, since on a sphere the outward derivative is minus the squared tangential gradient divided by the radius after the factor one half. This follows by differentiating the Neumann condition tangentially. In one dimension the boundary term is zero. The eigenvalue of \(-\mathcal A\) is therefore at least \(c_2t\), giving (4) by the Rayleigh inequality. Dimension zero in (2) is immediate.

### 2. Interpolation of a local remainder

Set \(F(v)=S(v)-S(0)-\langle v,Qv\rangle/2\), and integrate on \(\mathcal B\) with potentials
\[
      U_s(v)=\tfrac t2\langle v,Qv\rangle
                  +s\,t F(v)-B\|v\|_2^2,\qquad 0\le s\le1 .
\]
By (1) the first two terms have Hessian at least \(ctD\). The third costs \(2B I\), which is at most \(ctD/2\) by (3) after increasing \(A\). Let \(\mathbb E_s\) refer to the normalized integral for \(U_s\). Every one of these laws is translation invariant. Both \(\mathbb E_s v\) and \(\mathbb E_s\nabla F(v)\) belong to \(\mathscr V\) and are fixed by all translations. Thus both are zero. The second assertion is important even though the remainder starts at third order. For each ambient scalar coordinate \(\alpha\), (4) and the diagonal bound give
\[
                         \mathbb E_s v_\alpha^2\le C/t .             \tag{5}
\]

Put \(H=F''(v)\) on the slice. The bounded third derivatives give
\[
                         \mathbb E_s H^2\preceq C I/t.              \tag{6}
\]
Indeed \(H\) is the compression of the sum of all local Hessian differences from zero. Each ambient term applied to \(u\) has norm at most a constant times the product of the restrictions' norms \(|v|_{\rm loc}|u|_{\rm loc}\) to that term's coordinates. In the sum a coordinate is used only a bounded number of times. Square, sum over the terms, take expectation using (5), and then project the result onto the slice, which can only decrease the squared norm. This proves (6) for every deterministic \(u\) in the slice.

Apply (4) to \(F\), and then to the scalar components of \(D^{-1/2}\nabla F\), whose means vanish. This yields
\[
 \begin{aligned}
 {\rm Var}_s F
  &\le \frac C t\mathbb E_s\|D^{-1/2}\nabla F\|^2\\
  &\le \frac C {t^2}\mathbb E_s{\rm Tr}\,(D^{-1}H D^{-1} H)\\
  &\le \frac C {t^2}{\rm Tr}\,(D^{-2}\mathbb E_s H^2)
   \le \frac{C W\log(2b)}{t^3}.                                    \tag{7}
 \end{aligned}
\]
For the third line diagonalize \(D^{-1}\) with eigenvalues \(r_i\). Its preceding trace is \(\sum_{ij}r_i r_j |H_{ij}|^2\). Use \(2r_i r_j\le r_i^2+r_j^2\) and symmetry of \(H\). Commutation of \(H\) with the Laplacian has not been used.

### 3. Start and end of the interpolation

For the full Gaussian with precision \(tQ-2B I\), the log of the ratio of its integral to \(G\) is bounded between zero and \(C W/t\). This follows by applying \(-\log(1-x)\le2x\) to the eigenvalues \(x\) of \(2B Q^{-1}/t\), at most one half by (1), (3). For either this Gaussian or the one of precision \(tQ\), the expected squared \(D\)-norm is at most \(Cq/t\). The expected squared Euclidean norm is at most \(C W/t\) by (3), and each ambient fourth moment is three times the squared variance, at most \(C/t^2\) by the diagonal bound. Thus either symmetric domain in (2) has probability at least \(1-CW/t\ge1/2\) under either Gaussian. The even fourth moments stay bounded by twice their unrestricted upper bounds on conditioning on these domains.

For either Gaussian and either restriction the cubic Taylor polynomial of \(F\) has mean zero by central symmetry. The sum of the fourth-order remainders is bounded absolutely by \(C\sum_\alpha |v_\alpha|^4\) by bounded incidence, including mixed products within each finite local term. The restricted mean of \(F\) is therefore \(O(W/t^2)\). In particular this applies to \(\mathbb E_0 F\) for the interpolation above.

Let \(L(s)=\log\int_{\mathcal B}\exp(-U_s)\). The integrals are over one compact domain. Differentiation gives \(L'(0)=-t\mathbb E_0 F\) and \(L''(s)=t^2{\rm Var}_s F\). Thus (7) and Taylor's formula give
\[
             L(1)-\log G\le C W/t+C W\log(2b)/t .
\]
For the lower bound condition the Gaussian of precision \(tQ\) on \(\mathcal B\cap\{\|v\|_2\le a\}\). The log of its probability is at least \(-C W/t\). Apply Jensen to the exponential with exponent \(-tF-B\|v\|_2^2\) in this conditional Gaussian and use the preceding moment estimates. This proves the second line of (2).

## Not done / not checked

GAP: application to the ordinary Wilson partition requires a uniform chart, its actual measure and a proof of (1). Every interpolated potential here is confined to a convex domain on one linear slice. Nothing is asserted about global convexity, log-Sobolev constants of the physical law, an action insertion or a mass gap.

## Resume here

Check the covariance estimate first at a fixed background constant link field using the ordinary flat slice, with no position-dependent redefinition of the transverse variables. For any other constraint verify translation invariance again before using the second line of (7).
