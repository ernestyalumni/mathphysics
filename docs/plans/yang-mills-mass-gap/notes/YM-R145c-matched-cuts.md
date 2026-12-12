# YM-R145c | Two-layer paths that preserve selected boundary moments

## Result

A finite set of cut observables can be held at their physical one-torus means throughout the path of YM-R145. A unique smooth choice of exponential weights achieves this after redundant statistics are removed.
The squared angular speed in (4) is a connected correlation after ordinary least-squares subtraction. This is a test of population expectations on tilted tori. The original period-\(m\) marginal fixes the desired means, but does not supply the modified laws or their correlations.
In an artificial positive transfer family with \(m+1\) spin states, \(K_m\sim8/m\) yet every orthogonal rotation of the original linear path has length bounded away from zero.
Matching just one additive statistic there gives length \(O(m^{-1/2})\). This comparison of paths has no demonstrated counterpart on the physical Wilson regulators.

## Labels

**conjectured** for the paper proof and its separate finite-spin example in `ledger/evidence/YM-R145c/spins.md`. The example has variable state space and no spatial plaquette interactions. Only the general criterion in §§1–4 below applies to Wilson tori.

## Evidence

### 1. Modify the path between its two endpoints

Use even \(m\ge2\) and nonnegative even gaps \(a+b=m-2\) in `notes/YM-R145-layer-angle.md` and `notes/YM-R145b-cut-rotations.md`. The spatial side is \(2m\). All couplings are \(\beta\ge0\) except that two marked electric layers have strength \(s\beta\). On the spatial product Haar space use the kernel
\[
           X_s=T^{a/2}T_s T^{b/2},
\]
where \(T_s\) is one marked step and \(T=T_1\). The corresponding two arcs from spatial cut \(x\) to spatial cut \(y\) have weights \(M_{i,s}\) for \(i=1,2\) with one marked layer each. The full weight is \(M_{1,s}M_{2,s}\), and the two factors integrate separately to \(X_s(x,y)\) for given cuts. Each arc includes both incident spatial half weights and its own temporal links, also for \(m=2\).

Choose a finite vector of bounded continuous real functions
\[
       f(x,y)=u(x)+v(y)
\]
and let \(b_*=\mathbb E_{1,1} f\) on the ordinary period-\(m\) torus. These may be gauge-invariant sums of local observables. Discard scalar linear combinations constant on the cut product. Equivalently project onto a basis independent modulo constants, using the same combinations in \(b_*\). Write \(\mathbb P_{s,\theta}\) for the normalized measure obtained by multiplying the two-arc weight by \(\exp(2\theta^\top f)\). Define
\[
  \mathbb E_{s,\theta(s)} f=b_*,\qquad
  W_s(x,y)=e^{\theta(s)^\top f(x,y)}X_s(x,y),\qquad
  N_s=W_s/\|W_s\|_2 .                                             \tag{1}
\]
The first equation determines a unique vector at every \(s\), as proved below. The factor of two in the probability tilt is necessary since \(N_s^2\) pointwise gives the joint cut density. At \(s=1\), \(\theta(1)=0\). At \(s=0\), \(X_0\) has rank one and \(e^{\theta(0)^\top f}\) factors into a function of each cut, so \(W_0\) is still rank one. General joint tilts could destroy this property.

### 2. Existence on the entire interval

Let \(\mu_s\) be the probability law of \(x,y\) with density \(X_s^2/\|X_s\|_2^2\) relative to product spatial Haar. The density is continuous and strictly positive on the compact product including \(s\in[0,1]\). Consider
\[
     A_s(\theta)=\tfrac12\log\int e^{2\theta^\top(f-b_*)}\,d\mu_s .
\]
Its gradient is \(\mathbb E_{s,\theta} f-b_*\) and its Hessian twice the covariance matrix of \(f\) under this expectation. The latter is positive definite since the law has full support and constants have been removed.

For each unit vector \(u_0\), the function \(u_0^\top(f-b_*)\) has mean zero under \(\mu_1\) and is nonconstant. It is strictly positive on some nonempty open set. By continuity it has a positive lower bound on a smaller open set for every direction in a neighborhood of \(u_0\). Cover the unit sphere by finitely many such neighborhoods. There are constants \(\delta,\eta>0\) such that every direction exceeds \(\delta\) on a set of \(\mu_s\)-probability at least \(\eta\), uniformly in \(s\), by the compact lower density bound. Thus \(A_s(\theta)\ge\delta\|\theta\|+\frac12\log\eta\). Strict convexity and coercivity give the unique minimizer. The invertible Hessian gives smooth dependence on \(s\) by the implicit function theorem. The bounded finite-volume weights also extend across the two endpoints for local differentiation. For an empty feature list simply take the unmodified path.

At fixed geometry and coupling the estimate and \(A_s(0)=0\) give \(\|\theta(s)\|\le-\log\eta/(2\delta)\) uniformly in \(s\). Compactness and positive definiteness of the covariance similarly control its condition number on this interval for a fixed nonempty list. The argument gives no cutoff- or volume-uniform bound on the fitted parameters or the inverse covariance.

### 3. Compute the corrected speed from observations

In this section every moment is under \(\mathbb P_{s,\theta(s)}\). Let \(H_i\) be the sum of electric plaquette prices at the marked layer of arc \(i\), and \(J_i=-\beta H_i\). Define
\[
    G=\operatorname{Cov}(f,f),\qquad
    d=\operatorname{Cov}(f,J_1)=\operatorname{Cov}(f,J_2),\qquad
    g=\operatorname{Cov}(J_1,J_2).                                   \tag{2}
\]
The equality follows by reversal of the second arc with identical conditional laws for the marked-layer sums given \(x,y\). The derivative of the log of the unnormalized weight is \(J_1+J_2+2\theta'{}^\top f\). Differentiating the moment constraint in the moving law gives \(0=\operatorname{Cov}(f,J_1+J_2)+2G\theta'=2d+2G\theta'\), hence
\[
                         \theta'=-G^{-1}d .                         \tag{3}
\]
The arcs are independent given \(x,y\), even after tilting. The log derivative of \(W_s\) is the conditional mean of \(J_i+\theta'{}^\top f\). The derivative of \(\log\|W_s\|_2\) subtracts its unconditional mean. It follows by squaring and using the two conditional copies that
\[
 \begin{split}
       \|N_s'\|_2^2
          &=\operatorname{Cov}(J_1+\theta'{}^\top f,J_2+\theta'{}^\top f)\\
          &=g-d^\top G^{-1}d\\
          &=\min_c\operatorname{Cov}(J_1+c^\top f,J_2+c^\top f)\ge0 .
 \end{split}                                                       \tag{4}
\]
This removes the additive changes visible to the chosen statistics **in the tilted law**. Computing the same minimum in the original untilted law at every parameter would generally use the wrong path. Adding statistics can change the entire law, so no monotonicity under enlargement of the tilted list is claimed.

In practice an exact moment-matching solution need not be an input. For any specified continuously differentiable \(\widetilde\theta(s)\) with \(\widetilde\theta(1)=0\), the first line of (4) with that path and its own law is still the squared speed. Its derivative must be the actual \(\widetilde\theta'\). The minimum on the final line need not apply. The physical period-\(m\) law supplies \(b_*\). Computing the matching parameters and \(G,d,g\) also needs the family of modified expectations, or an equivalent evaluation of them. No observable input is \(Z_{2m}/Z_m^2\) or \(K_m\). A fit from an uncontrolled finite sample does not certify the population moments. No efficiency, root-finding accuracy or sampling error guarantee is provided.

### 4. The criterion and optional cut rotations

Since \(N_1=T^{m/2}/\sqrt{Z_m}\) and \(N_0\) has rank one, the angle argument of YM-R145 gives
\[
             \int_0^1\sqrt{g-d^\top G^{-1}d}\,ds
                \le\arccos(e^{-q/4})\quad\Longrightarrow\quad
             2\log Z_m-\log Z_{2m}\le q .                            \tag{5}
\]
Indeed the absolute inner product of the endpoints is at most the largest singular value of \(N_1\). Its fourth power is bounded by \(Z_{2m}/Z_m^2\) at the same spatial side and coupling. The length controls the angle as in YM-R145 §3.

The skew-adjoint corrections of YM-R145b are also permissible along this fixed tilted curve. In that construction use \(e^{\theta^\top f}M_{i,s}\) as the weight of each arc in every replacement ratio, and \(J_i+\theta'{}^\top f\) as the uncorrected force. The same conditional-mean computation gives the Gram matrix of \(N_s'\) and the trial tangents \(L_jN_s+N_sR_j^*\). Minimizing over those skew trials can only decrease (4) for this fixed curve. Unlike orthogonal rotations alone, a nonzero tilt can change the **intermediate singular values**. The artificial example makes this distinction quantitative.

For the YM-R56 application take a fixed positive integer physical \(L\), \(m=L\) times the mesh denominator, and a frequent set of regulators with nonnegative bare coupling, even \(m\), and (5) at \(q=1/45\). The original order has period index outside and mesh index inside. Couplings in the final ratio are the regulator's own. The ordinary box uses the isotropic action, so all axes give the same short cost after relabeling. The original period and continuum attachment requirements are unchanged.

### 5. Sources

The conventions and conditional-mean identities were inspected from the plan folder with

```sh
sed -n '16,82p' notes/YM-R145-layer-angle.md
sed -n '18,107p' notes/YM-R145b-cut-rotations.md
sed -n '1,24p' notes/YM-R56-original-wilson-seed-to-band.md
```

The appendix is a paper comparison. No numerical data or computer evaluation is used.

## Not done / not checked

**GAP:** There is no proof of a cutoff-uniform small residual in (4), or of a workable family of tilts on the four-dimensional trajectory. Matching all cut statistics simultaneously is unnecessary here and was not proved. The synthetic obstruction and its removal are specific to a varying finite-state family.

## Resume here

For a local Wilson trial, start with the sum of magnetic plaquette prices at each cut and examine whether their two scalar means can be matched without a large change to the distribution at the intervening marked layers. A bound on the tilted covariance, including its scale in the mesh denominator, is still required.
