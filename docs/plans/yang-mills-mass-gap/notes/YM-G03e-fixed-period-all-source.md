# YM-G03e. The weak law of all original-frame plaquette marks at fixed periods

**Conjectured**, conditional on the center localization of YM-R83d at `0df688ba4f05045d6760d26dbb9b3818a1d6a4a7` and the joint local-field limit in the preceding G03e note. **Reproduced** for the conditional projections, exact small-cube Hessian coefficients and the cubic-volume free integral below.

Give a fixed finite periodic four-dimensional lattice all extents at least two. For a real color vector $b_p$ at each positively oriented face, insert $\exp(i b_p\cdot\sigma/\sqrt\beta)$ on the right of its holonomy in the Wilson action. Use the original base frames. With the periods held fixed and $W$ sites, the normalized marked partition converges to
$$
 \lim_{\beta\to\infty}\frac{Z_\beta(b/\sqrt\beta)}{Z_\beta(0)}
 =\mathbb E_{s,n,R}\exp[-\tfrac12\|(I-\Sigma_{s,n})Rb\|^2].
$$
The sign convention for all right marks can be reversed without changing the expression. The expectation uses the rank-one critical directions $(s,n)\in S^3\times S^2$ and independent Haar vertex rotations $R_v\in SO(3)$, with $(Rb)_p=R_v b_p$ at each base $v$. This is a mixture of Gaussian characteristic functions. It describes finite arrays of arbitrary fixed amplitudes $b_p$ at the scale $\beta^{-1/2}$. The tilted ensemble, a growing physical trajectory and the nonperturbative spectrum are different questions.

## 1. Conditional projection and source limit

Let $P$ be the finite real curl projection with the harmonic mode omitted and $J:\mathbb R^6\to\mathbb R^{6W}$ the isometry which repeats a face-type vector at every site divided by $\sqrt W$. On two-forms let $Q(s)=\varepsilon_s\iota_s$; its entries are precisely $b_{ij}(s)\cdot b_{kl}(s)$ from the preceding local-field note, with $b_{ij}(s)=s_i e_j-s_j e_i$. The identity $\iota_s\varepsilon_s+\varepsilon_s\iota_s=I$ and $|s|=1$ show $Q(s)$ is a rank-three orthogonal projection. Conditionally on the angular directions, the complete three-color face field in the anchored gauge has covariance
$$
 \Sigma_{s,n}=P\otimes I_3 + [JQ(s)J^*]\otimes(I_3-nn^T).
$$
The first summand annihilates constant face fields; hence these are orthogonal projections with mutually orthogonal ranges. Their ranks are $9(W-1)$ and 6. This law comes from the original isotropic measure: the ordinary stationary transverse Gaussian is independent of the two angular normal Gaussian rows, and cross product by $n$ is an isometry on their color plane. There is no determinant from a translation-breaking marked Hessian. All marks will be inserted as bounded-in-moment tests of this unmarked law.

In the R83d chart the anchored vertex gauges carry Haar product independently of the constant and transverse section coordinates, by gauge invariance of Haar link measure. One vertex is set to identity; inserting an auxiliary common Haar rotation acting on the entire color section leaves its law invariant and supplies independent Haar vertex rotations at all sites. This is common rotation of the whole joint field, so marks at a common base retain the same frame. The assertion also follows by averaging over vertex gauge transformations directly in the invariant Wilson measure before using its center chart.

At a face let $x=\tau(U_p)$ and $u=\operatorname{Im}U_p$. For $b\ne0$ the marked action shift is
$$
 \beta x[\cos(|b|/\sqrt\beta)-1]\ \pm\ \beta (u\cdot\widehat b)\sin(|b|/\sqrt\beta).
$$
Its terms tend to $-|b|^2/2$ and the corresponding rotated linear Gaussian test from the preceding note. The joint limit of $\sqrt\beta u$ is the same as that of the rescaled logarithms. For bounded complex scalar multipliers on any finite list of real marks the absolute integrand is bounded by $\exp(C+ c\beta S)$ for any fixed $c>0$, with $C$ depending on the fixed marks, period and multiplier compact set. Indeed $|u|^2\le2(1-x)$, and Young's inequality controls the linear term. Choose $c$ small enough that a fixed higher moment is bounded by the R83d common-coupling ratio. This justifies taking expectations and, by local boundedness of the analytic functions (or the same moment estimates on derivatives), every fixed source derivative at the origin. Averaging the Gaussian exponential conditionally yields $\exp[-(\|Rb\|^2-\langle Rb,\Sigma_{s,n}Rb\rangle)/2]$. The projection identity gives the claimed squared norm.

## 2. Both cubic original-frame Hessian coefficients

Distinct original bases have zero quadratic cross term because of their independent rotations. At one vertex the harmonic contribution to the mean covariance is $(1/3W)I$ since $\mathbb E_s Q(s)=I/2$ and $\mathbb E_n(I-nn^T)=2I_3/3$. The nonzero-mode term at the same vertex is $P(0)\otimes I_3$, so the limiting negative original Hessian divided by $\beta$ is $[(1-1/(3W))I-P(0)]\otimes I_3$ in the forward-face basis.

On an isotropic cube define $h_j(k)=4\sin^2(\pi k_j/L)$ and
$$
 a=\tfrac12+\frac1{6W},\qquad
 t=\frac1{4W}\sum_{k\ne0}\frac{h_1(k)h_2(k)}{\sum_jh_j(k)} .
$$
For the forward difference $z_j=e^{2\pi i k_j/L}-1$, the real same-site mean of $z_i\bar z_j/|z|^2$ is $(1-1/W)/4$ on the diagonal and $t$ off diagonal. Independently reflecting each momentum coordinate eliminates its odd sine terms and leaves the product $h_i h_j/4$ for distinct indices. With $\mathbf1=(1,1,1,1)$, exterior multiplication on two-forms therefore gives
$$
 P(0)=2[(1-1/W)/4-t]I+t\varepsilon_{\mathbf1}\iota_{\mathbf1}.
$$
The latter exterior product is four times the projection onto $\mathbf1\wedge\mathbf1^\perp$. In each fixed color the curvature eigenvalues are $a-2t$ on that three-dimensional subspace and $a+2t$ on its three-dimensional orthogonal complement. The bounds $1/16\le t\le1/8$ follow from $\sum h\le16$, independence of distinct uniformly sampled momentum indices with $\mathbb E h_i=2$, and $\sum_{i<j}h_ih_j\le3(\sum_i h_i)^2/8$. The separated values sharpen the trace-only fixed-cube coefficient. In a subsequent cubic-volume limit the integral for $t$ is approximately 0.107781313540 and the eigenvalues approach 0.284437372920 and 0.715562627080. Each of these limits takes $\beta\to\infty$ on a fixed torus **before** the side increases. This derivation gives no convergence rate uniform over a physical trajectory.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 periodic_source.py` in the G03e evidence directory. It constructs the full conditional field projection on $2^4$, checks its rank 141, complementary rank 147 and ten rotated-test norm identities, and finds the cubic Hessian eigenvalues $1/3,11/16$. It computes the $L=3,4$ mixed entries with exact rational sums. For the infinite-volume integral it integrates the last momentum analytically and compares two three-dimensional Gauss quadratures.
