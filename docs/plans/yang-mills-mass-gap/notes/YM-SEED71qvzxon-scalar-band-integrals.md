# YM-SEED71qvzxon. Scalar errors for the multiband Wilson pressure

## Result

Use the SU(2) Wilson product chart and formal coefficients in SEED71qvzxom (OM). Put \(t=\beta\to\infty,\ \lambda=t^{-1/2},\ L=\log t\). Take \(A=t^{\alpha+o(1)}\) integer, fixed \(\alpha>0\), \(d=A^{-1}\), four periods \(A/L^M\le N_i\le A\) for fixed M, and \(W=\prod N_i\). Increasing M by one allows interchanging L and \(\log A\) in bounds. Keep the actual angle a in OM (1) fixed. In particular \(|a|\lesssim_L d\), with fixed powers of L allowed by a logarithmic subscript.

Partition the ordinary mean-zero co-closed slice \(\mathscr V\) by nested rectangular cutoffs from 8 to d in maximum chord frequency. Use boundedly many bands \(I=[q,s)\), \(s/q\le C\lambda^{-\Delta}\), with fixed \(0<\Delta<1/10\). Equal log intervals in sufficient fixed number work. Use the product domain
\[
 v=\lambda X,\qquad X=\sum_I X_I,\qquad
                    \|X_I\|_\infty<s L^P ,                          \tag{1}
\]
with fixed \(P>4M+10\), which can be increased. Write
\[
 \mathcal I_a=\int\exp[-\lambda^{-2} S_a(\lambda X)+j_a(\lambda X)]\,dX
\]
in counting-orthonormal real coordinates. S sums \(1-\operatorname{Re}U_f\) and j uses the full pinned chart differential in round volume and ordinary twelve-dimensional angle measure. There is no Taylor expansion in \(a/\lambda\).

For an integer \(N\ge1\) denoting the fixed grade limit the claim is
\[
 \boxed{\begin{split}
 -\log\mathcal I_a
    ={}&\lambda^{-2}S_a(0)-\tfrac92(W-1)\log(2\pi)
       +\sum_{j\ge1,\ 2j-2\le N}\lambda^{2j-2} F_j(N_\bullet,a)\\
       &+O_L\big(W\lambda^{(1-5\Delta)(N+1)-2}\big).
 \end{split}}                                                       \tag{2}
\]
The error is uniform in a, and is \(o(1)\) for \((1-5\Delta)(N+1)>8\alpha+2\). All constants can depend on the fixed parameters. The proof propagates a uniform scalar log error through positive integrals.

**Conjectured** subject to the paper **Source-claims** in OM (2)–(3), the polynomial Gaussian identities of SEED71qvzxog §3 (OG), and the convex-domain argument of SEED71qvzxna §1. The local differential uses SEED71qvzxmj. This is an unselected chart integral. Coverage, injectivity, angle integration and Perron normalization require separate arguments.

**Evidence.**

~~~sh
git ls-tree -r --name-only 0552cc52f docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(mj|na|og|om)-'
~~~

## 1. The actual log weight at the initial cutoff

Consider the analytic line \(v=z X\) for fixed X in (1), \(|z|\le\lambda^{2\Delta}\). Use the Jacobian in invariant real frames, then continue the matrix analytically. The change from pinned to mean-zero site velocities is a triangular change including simultaneous conjugation of v and a, with determinant independent of z by SEED71qvzxol (OL) §1. Normalize the mean-zero site variable by \(\|\partial\xi\|_2\), \((\partial\xi)_{x,i}=\xi_x-\xi_{x+i}\), and the angular velocities by \(\sqrt W\). Divide the output rows by the right-trivialized exponential differential of v, locally invertible since \(\|X\|_\infty=O_L(1)\). Eliminate the now identical transverse columns. This leaves the projection of the other columns onto gradients and constants.

At zero the site symbol in direction i is \(I-e^{\mathrm i p_i}R_i\), \(R_i=\operatorname{Ad}(e^{a_i})\). Its gradient projection is uniformly invertible in those metrics by OM §1. The constant angular columns are separately invertible there. With \(E=v_{x,i}\) and \(\Lambda_E=(\operatorname{ad} E/2)\coth(\operatorname{ad} E/2)\), value I at zero, the divided site column is
\[
       \Lambda_E(\xi_x-R_i\xi_{x+i})
                          -[E,\xi_x+R_i\xi_{x+i}]/2 .
\]
This follows by applying the inverse exponential differential to \(\xi_x-e^{\operatorname{ad} E}R_i\xi_{x+i}\). Since \(\Lambda_E-I=O(|E|^2)\), \(|R_i-I|\lesssim_L d\) and \(\|\xi\|_2\le C d^{-1}\|\partial\xi\|_2\), all changes except the term \(-[E,\xi_x+\xi_{x+i}]/2\) cost \(O_L(|z|)\) in operator norm. The angular changes satisfy the same estimate by locality.

For the remaining term use each \(X_I\) separately, paired against \(\partial\psi\). When both site inputs have maximum chord frequency below \(q/3\) the pairing vanishes by support. On the higher range either site input costs at most \(C/q\) times its gradient norm. If \(\xi\) is high this suffices directly. When \(\psi\) is high move the difference to \(\xi\). The divergence of the bracket with \(X_I\) in place of E reduces by \(\partial^*X_I=0\) to the sum over i of
\[
 [(X_I)_{x,i},\xi_{x+i}-\xi_x]
       -[(X_I)_{x-i,i},\xi_{x-i}-\xi_x].
\]
Testing the output against constants forces \(\xi\) high. This proves the projected operator change is
\[
  O_L\left(|z|\left(1+\sum_I s/q\right)\right)=O_L(\lambda^\Delta).
\]
The estimates hold for complex z by taking absolute values. Thus the determinant is nonzero here. The change of log Jacobian has an analytic branch bounded by \(CW\) by the local factors and the trace series of the relative change.

At \(z=\lambda\), Cauchy's bound on the log Jacobian tail beyond degree N costs \(O(W\lambda^{(1-2\Delta)(N+1)})\). The action is analytic with magnitude \(O(W)\) on that disk. Take degree \(N+2\) before multiplying by \(\lambda^{-2}\). This gives the required initial uniform approximation. There is no bare linear term on the slice by translation.

## 2. What has to be integrated

Let \(P_s\) be the formal negative log integral through grade N with the arguments below s held fixed. Keep all scalar terms including the normalization for the integrated X variables. A coefficient at order j with p fields has grade
\[
                          n=2j+p-2,                                \tag{3}
\]
where the bare order is \(j=0\). Keep the classical constant and quadratic term exactly. Translation excludes linear terms on the remaining space. There is no quadratic cross between disjoint bands, so the stationary elimination at bare order leaves the low restriction of \(Q_a\). For \(I=[q,s)\), \(Y=X_I\) and x the sum of still lower fields write
\[
         P_s(x+Y)=P_s(x)+\tfrac12\langle Y,Q_aY\rangle+f(x,Y).      \tag{4}
\]
Every term of f has \(n\ge1,\ p\le n+2\), and at least one Y factor.

If two log weights differ by at most E pointwise, their log integrals with any common positive base measure differ by at most E, whenever those integrals are finite and positive. Thus an earlier uniform error passes to the next step once, unchanged. We need only compare the integral using (4) with \(P_q\). In particular we never differentiate a previous scalar error.

A dyadic part of a free scaled field at floored radius u has maximum at most \(C_L\lambda^{-\Delta}u\), by (1) on its own band and the first norms of the localizers. The same bound holds in fixed moments after any fixed number of Gaussian Mehler interpolations on I. Indeed \(Q_a\succeq cD\) gives variance at a coordinate on that shell at most \(C L^{4M}u^2\) by the grid count. Apply a union bound over \(O(W)\) coordinates. Sharp restrictions at band edges cost at most powers of L as in OM §4.

For a vertex of f with e slots held open in I and the other \(p-e\) slots evaluated on those fields, OM (3) gives the bound
\[
                C_L \lambda^n s^4 q^{-e}
                             \lambda^{-\Delta(p-e)}.                \tag{5}
\]
This bounds the absolute sum over open locations with one open location fixed. With no open slot multiply by W. Indeed each free field at u pays the corresponding \(1/(\ell\vee u)\) and leaves at worst \(C_L\lambda^{-\Delta}\). Each open transverse end costs \(C_L/q\). Use \(\ell^4\le s^4\) and sum the fixed number of dyadic indices at logarithmic cost. The bounding kernels can be taken deterministic times products of free maximum norms, so the estimate holds jointly in fixed moments as well.

## 3. Interpolation on the actual domain

At each fixed x satisfying the remaining cutoffs, interpolate the band law by the potential
\[
                \tfrac12\langle Y,Q_aY\rangle+u f(x,Y),
                 \qquad 0\le u\le1 .
\]
Write \(G=(Q_a|_I)^{-1}\), extended by zero, and let \(\gamma\) denote the unconstrained Gaussian on I with this covariance. From the sharp annular estimate of OM §4, the absolute row sum of G is at most \(C_L q^{-2}\). For (5) with one and two open ends we obtain on the product domain
\[
 \|\nabla_I f\|_\infty\lesssim_L s^3\lambda^{1-3\Delta},\qquad
 \|f_{II}''\|_{\rm op}\lesssim_L s^2\lambda^{1-3\Delta}.              \tag{6}
\]
For example \(q^{-e}\le C s^{-e}\lambda^{-e\Delta}\) and \(n-p\Delta\ge(1-\Delta)n-2\Delta\). Use Schur's inequality for the two ends. The Hessian error is \(o(q^2)\), so the interpolated density has curvature bounded below by \(cD\) on the convex band domain.

For completeness, along u temporarily suppose \(\|E_uY\|_\infty\le q\). This holds initially by symmetry. The centered sub-Gaussian coordinate bound from convexity, unchanged under linear tilts of the potential, has variance proxy \(C L^{4M}s^2\). It follows by integrating the variance bound under the tilts. A union over coordinates shows that half-cutoff failure is smaller than every inverse power of t. Integrate the score against a smooth product cutoff equal to one inside that smaller domain and zero before the boundary. Each derivative cost, number of coordinates and fixed-order polynomial moment is bounded by a power of t, so the boundary terms are negligible to arbitrary polynomial order. This gives
\[
 \|E_uY\|_\infty\le \|G u E_u\nabla_I f\|_\infty+O(t^{-J})
              \lesssim_L q^{-2}s^3\lambda^{1-3\Delta}+O(t^{-J})=o(q)
\]
with J chosen large, since \(1-6\Delta>0\). Continuity closes the temporary bound throughout. In these arguments a cutoff on Euclidean link norms can be taken smooth as a function of their squares. Zero-dimensional bands require no estimates.

The change in the negative log integral from u zero to one is \(\int_0^1 E_u f\,du\). At zero the restricted Gaussian normalization differs in log from the unconstrained one by less than any power of \(t^{-1}\). It remains to evaluate that scalar mean, uniformly over the lower arguments.

## 4. A finite expansion of the scalar mean

For a polynomial H on I use the inverse \(\mathcal R\) of the nonnegative Gaussian Ornstein–Uhlenbeck operator with drift Y and diffusion G, applied to its centered part. In particular
\[
 \mathcal R H(Y)=\int_0^\infty
     \left[E_\gamma H(e^{-w}Y+\sqrt{1-e^{-2w}}\,Y')-E_\gamma H\right]\,dw ,
\]
with \(Y'\) a fresh Gaussian. Integration by parts in the interpolated domain gives for any fixed J
\[
          E_u H=E_\gamma H-
                uE_u[\nabla_I\mathcal R H\cdot G\nabla_I f]+O(t^{-J}).
                                                                    \tag{7}
\]
The cutoff proof in §3 applies to each polynomial below. All dimensions and inverse symbol bounds grow at most polynomially at fixed orders. The identity is the mean part of OG §3.

Start (7) on each term of f. Continue the second term on the right until the total positive grade first exceeds N. Keep the first terms through N exactly. Each new vertex has positive grade, so the process stops with at most \(N+1\) vertices. The scalar polynomial at a stop is a sum over trees with v vertices, \(v-1\) joining G edges, and free fields that may have undergone the Gaussian interpolations. Indeed each differentiation of the first factor selects a free Y slot at some existing vertex and joins it to a differentiated slot of the new f. Differentiating the Mehler formula contributes at least one factor \(e^{-w}\), integrable against dw. All Gaussian expectations inside the polynomials can be left as interpolated arguments before taking absolute values. Hölder and conditional Jensen suffice for their fixed joint moments. This step never takes an absolute bound on a disconnected product of extensive polynomials.

With vertex grades \(n_i\), arities \(p_i\), and incident edge counts \(e_i\), put \(n=\sum n_i\). Sum the tree from a root, paying one W for the root and the first norm of G for each edge. From (5) the bound is
\[
 \begin{split}
 C_L W s^{4v}q^{-4(v-1)}
            \lambda^{n-\Delta\sum(p_i-e_i)}
 &\le C_L W s^4\lambda^{n-\Delta[\sum(p_i-e_i)+4(v-1)]}\\
 &\le C_L W s^4\lambda^{(1-5\Delta)n}.                            \tag{8}
 \end{split}
\]
The \(4(v-1)\) inverse powers include both endpoints and the covariance of each edge. We used \(\sum e_i=2(v-1)\), \(\sum p_i\le n+2v\) and \(v\le n\). All powers of u are at most one. This bounds the entire stopped contribution since the number of formal terms depends only on the fixed orders apart from the logarithmic subdivisions.

To identify the retained polynomial, first fix the box, a, x, and the masks. Apply (7) as a formal identity to the Gaussian expectation with weight \(\exp(-u f)\), dividing by its own formal expectation. Gaussian integration by parts coefficientwise gives (7) exactly with no boundary. The stopped term has no grade at most N. The integral in u therefore gives precisely the formal negative log of the normalized Gaussian expectation through that grade. Adding the Gaussian normalization and \(P_s(x)\) gives \(P_q(x)\), since normalized Gaussian expansion and integration in disjoint bands agree coefficientwise. This identification is formal at fixed box. Estimate (8) supplies the uniform justification at the varying parameters.

The uniform comparison in §2 and the bounded number of bands add the errors in §1 and (8). At d all nonconstant modes have been integrated. The dimension is \(9(W-1)\) and the zero-field formal coefficients are those of OM. This proves (2).

**Not done.** Extending the logarithmic error to the full pressure requires a representation of the ordinary fields in these domains and an estimate of the angular integral. The argument treats a fixed power of t at a time. No claim of uniformity when the order grows with t, physical smallness, or continuum mass gap is made.
