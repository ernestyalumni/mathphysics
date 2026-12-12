# YM-R227 | From an averaged log heat diagonal to an absolute strip bound

## Result

Consider **one unconditioned periodic Wilson field**. For its gauge-invariant Dirichlet heat kernel \(k_\theta\) relative to the actual probability law \(\mu\), put
\[
             H(\theta)=\int \log k_\theta(U,U)\,d\mu(U).
\]
The average comes after the logarithm. This quantity can be much smaller than the logarithm of the heat trace. The heat is on configurations of the whole four-dimensional ring.

Let \(I_u\) be the mutual information between the spatial slice at zero and the pair of slices at distance \(u\). At the opposite time use just the single slice. For \(1\le u<v\le m/2\), \(d=v-u\), \(0<q<1\), and coupling \(t>0\), we obtain
\[
  \boxed{\displaystyle
      I_v\le qI_u+2(1-q)H\left(\frac{q^2d^2}{2tQ_*}\right),
      \qquad Q_*=\frac{4\sqrt{28}}{\pi}.}                         \tag{1}
\]
The estimate keeps the mean law of the input ensemble fixed during optimization. That is how the average in \(H\) can be taken with respect to \(\mu\).

At \(m=LM\) a sufficient input for a first six-percent strip bound is
\[
         H(\theta)\le A\left(\frac{m}{\sqrt{t\theta}}\right)^4
                           \phi(t\theta/M^2),                       \tag{2}
\]
with \(\phi\) bounded, nonnegative and tending to zero at infinity. Only \(O(1+\log\log m)\) specified heat times between constant multiples of \(m^2/(t\log^2 m)\) and \(m^2/t\) are needed. Section 5 gives the finite weighted sum and the order of the limits. This test needs neither a separate reference estimate at a shorter physical length nor a separate Poincaré estimate. Establishing it in the physical regime is open.

## Labels

**conjectured**. Paper proof using the Gaussian crossing and relative Fisher estimate of YM-R216, restated where used. The ensemble step is related to YM-R226. The entropy-energy estimate belongs to the Gibbs and Golden–Thompson approach. See R. L. Frank and E. H. Lieb, *Entropy and the uncertainty principle*, arXiv:1109.1209, Lemmas 3.1 and 3.2, and M. Rumin, *An entropic uncertainty principle for positive operator valued measures*, arXiv:1109.5889, Section 4.4, in particular the homogeneous setting in Corollary 4.6. We give a direct heat-kernel argument for the spatially varying diagonal used below. We make no priority claim. No measurement or formal check.

## Evidence

### 1. Operators and fields

Use \(SU(2)\) with normalized Haar, round unit quaternion metrics and plaquette factors \(e^{-t(1-\operatorname{ReTr} U_p/2)}\). Let \(m=2l\ge8\) be the time period, the other periods \(2m\), and the spatial volume \(V=(2m)^3\). Write \(C_0=X\), \(C_l=Y\) for the opposite spatial fields and \(C_j\), \(0<j<l\), for the pair at \(j,-j\). Integrating the temporal links gives the Markov chain in this order. The probabilities and the mutual informations \(I_j=I(X;C_j)\), \(1\le j\le l\), use the original periodic law \(\mu\). All logarithms in entropies are natural.

The nonnegative operator \(\mathcal L\) is given by
\[
        \mathcal E(f)=\langle f,\mathcal L f\rangle
                         =\int |df|^2d\mu
\]
on the invariant space, with derivatives on all the original links including temporal links. Equivalently restrict the weighted Laplacian on the compact product to functions invariant under all site gauges. Smooth positive density and compactness give the usual smooth kernel of the full heat at positive times. For instance the conjugated full operator is a product Laplacian plus a smooth bounded potential at each fixed volume. The gauge average is an orthogonal projection commuting with the heat. Applying it at one end gives our nonnegative symmetric kernel \(k_\theta\), with the semigroup law at positive times and integral one. It is invariant separately in its two arguments. In particular \(k_\theta(U,U)=\int k_{\theta/2}(U,W)^2d\mu(W)\ge1\), and
\[
        0\le H(\theta)\le
                \log\operatorname{Tr}_{\rm inv}e^{-\theta\mathcal L}.
\]
Continuity at every positive heat time follows from the smooth kernel. The transfer in Section 5 is a different operator, acting on a single three-dimensional field.

### 2. Heat and a family of densities

Let \(\pi_i>0\), \(\sum_{i=1}^n\pi_i=1\). Write \(\nu_i=h_i\mu\), where each \(h_i\) is a smooth positive invariant probability density. Require the **pointwise mean constraint**
\[
          \sum_i\pi_i h_i=1 .
\]
With \(\bar D=\sum_i\pi_i D(\nu_i\Vert\mu)\) and
\(\bar E=\sum_i\pi_i\mathcal E(\sqrt{h_i})\), we have
\[
                    \bar D\le\theta\bar E+H(\theta)
                    \qquad (\theta>0).                            \tag{3}
\]

Indeed fix any smooth normalized invariant real \(f\), \(\int f^2d\mu=1\), and a smooth real invariant multiplication function \(F\). For a positive integer \(N\), on the invariant space use
\[
            A_N=e^{F/(2N)}e^{-\theta\mathcal L/N}e^{F/(2N)} .
\]
Spectral positivity, Jensen and the kernel trace give
\[
  \langle f,A_N f\rangle^N
     \le\operatorname{Tr}_{\rm inv} A_N^N
     \le\int e^{F(U)}k_\theta(U,U)d\mu(U).
\]
For the second inequality the trace integral is cyclic in \(N\) variables \(U_a\), with measure \(\prod_a d\mu(U_a)\) and nonnegative weight \(\prod_a k_{\theta/N}(U_a,U_{a+1})\), \(U_{N+1}=U_1\). Replace \(\exp(N^{-1}\sum_a F(U_a))\) by \(N^{-1}\sum_a e^{F(U_a)}\) and integrate by the semigroup law. These traces can also be computed after extending the operators by zero off the invariant space. Multiplication by invariant functions preserves both subspaces.

By expansion on the fixed \(f\), \(\langle f,A_N f\rangle=1+N^{-1}(\int f^2F\,d\mu-\theta\mathcal E(f))+o(1/N)\). This follows by the first-order expansion of the bounded multiplier and the generator derivative of heat. Pass to the limit and use \(f=\sqrt{h_i}\), \(F=\log(h_i/k_\theta(\cdot,\cdot)_{\rm diag})\), where the denominator at \(U\) is \(k_\theta(U,U)\). The right side is one. Thus
\[
      D(\nu_i\Vert\mu)\le
            \theta\mathcal E(\sqrt{h_i})
                 +\int h_i(U)\log k_\theta(U,U)\,d\mu(U).
\]
Averaging proves (3). No uniform bound on any \(h_i\) independent of \(n,t,m\) was used.

### 3. Maximization at fixed mean

Fix \(u,v\) as in (1). For each cut \(j=u,\ldots,v-1\) and real \(s\) use the observation
\[
          Z_{j,s}=\sqrt t\,e^s x_j+\sqrt t\,e^{-s}y_j+G .
\]
Here \(x_j\) lists the spatial links at the old ends of the two time steps out of \(C_j\), \(y_j\) the new ones transported back by the crossing temporal links, and \(G\) is a standard Gaussian on the real quaternion list. At the merging step list the final spatial links twice with their respective transports. The coupling across the cut is proportional to \(e^{t x_j\cdot y_j}\). The Gaussian likelihood cancels this factor exactly, so the banks through \(C_j\) and starting with the crossing temporal links are conditionally independent given the observation under \(\mu\).

Take a bounded compactly supported probability density \(w\) on \(\mathbb R\), and put
\[
  \begin{split}
     Q_w&=\int w(s)^2 (2e^{2s}+14e^{-2s})\,ds,\\
     \Phi(\nu)&=\sum_{j=u}^{v-1}\int
                        w(s)D(\nu_{Z_{j,s}}\Vert\mu_{Z_{j,s}})\,ds .
  \end{split}
\]
Thus \(\Phi(\nu)\le d D(\nu\Vert\mu)\). Let \(F_\nu\) be the sum over \(j\) and integral against \(w\) of the expectation over \(G\) of the log output likelihood \( \log (d\nu_{Z_{j,s}}/d\mu_{Z_{j,s}})(Z_{j,s})\), as a function of the field. For an invariant input it is smooth and invariant. We use precisely the following consequences of YM-R216 Sections 2–4, which precede the logarithmic Sobolev step.
\[
     \Phi(\zeta)\ge\int F_\nu\,d\zeta,\qquad
     \Phi(\nu)=\int F_\nu\,d\nu,\qquad
     \int |dF_\nu|^2d\nu\le 4tQ_w D(\nu\Vert\mu).                   \tag{4}
\]
The first difference is a sum of output divergences to \(\nu\)'s outputs. The derivative estimate charges the integrated squared Gaussian scores to the two directional conditional divergence sums. Each costs at most \(D(\nu\Vert\mu)\), with a factor two for adding the scores. The occurrences of each spatial link and the six transports at each temporal link give the displayed weight in \(Q_w\). In particular the inputs in (4) need not obey a Markov property.

For fixed \(\pi\) and \(\alpha>0\), maximize
\[
          \sum_i\pi_i\Phi(\nu_i)-\alpha\bar D                      \tag{5}
\]
over invariant probabilities with \(\sum_i\pi_i\nu_i=\mu\). All competitors have densities bounded by \(1/\pi_i\) for the corresponding index, and their entropies are finite. This is a weakly compact set, containing the constant ensemble \(\nu_i=\mu\). Entropy is lower semicontinuous. For the observations all shifts on the weight support are uniformly bounded at fixed field size, giving integrable common Gaussian tail bounds with at most linear growth of log ratios. Weak convergence gives pointwise convergence of the densities, so \(\Phi\) is continuous. A maximum exists.

At a maximizing family set \(F_i=F_{\nu_i}\). By (4) the same family maximizes (5) with \(\Phi(\zeta_i)\) replaced by \(\int F_i\,d\zeta_i\). For constants \(a_i\) define
\[
   R(U)=\sum_i\pi_i e^{F_i(U)/\alpha+a_i},\qquad
   h_i(U)=e^{F_i(U)/\alpha+a_i}/R(U).
                                                                    \tag{6}
\]
Choose \(a\) minimizing \(\int\log R\,d\mu-\sum_i\pi_i a_i\). This is invariant under common shifts. On \(\sum_i\pi_i a_i=0\) it is bounded below by \(\max_i a_i\) minus a fixed constant, hence coercive for finite \(n\) with positive \(\pi_i\). The minimizer on this hyperplane is also a global minimizer. Differentiation gives \(\int h_i d\mu=1\) for each \(i\). The densities in (6) are feasible, smooth and positive. The deficit of any feasible competitor in the linearized problem is exactly \(\alpha\sum_i\pi_i D(\zeta_i\Vert h_i\mu)\). Indeed the terms with \(a_i\) cancel by normalization, and the term with \(\log R\) cancels by the fixed mean. This proves (6) at our original maximizer.

The derivative of \(\log R\) subtracts the weighted mean of the derivatives of \(F_i/\alpha\). Pointwise,
\[
 \begin{split}
      4\alpha^2\sum_i\pi_i |d\sqrt{h_i}|^2
        &=\sum_i\pi_i h_i |dF_i|^2-
                          \left|\sum_i\pi_i h_i dF_i\right|^2 .
 \end{split}
\]
Thus (4) gives \(\bar E\le tQ_w\bar D/\alpha^2\). Take \(\theta=\alpha^2/(2tQ_w)\) in (3) to get \(\bar D\le2H(\theta)\) **at the maximizer**. For \(\alpha=qd<d\) the maximum in (5) is at most \((d-\alpha)\bar D\), by projection of each input to the observations. Consequently for every admissible family with the indicated mean,
\[
       \sum_i\pi_i\Phi(\nu_i)
          \le qd\,\bar D+2d(1-q)H(q^2d^2/(2tQ_w)).                 \tag{7}
\]
There is no need to bound the individual entropies of the maximizing family uniformly over all label partitions.

### 4. Actual labels and restart

First use a finite measurable partition of \(X\), with label \(A\) and probabilities \(\pi_i>0\). Set \(h_i(C_u)\) equal to the likelihood of \(C_u\) given \(A=i\), relative to its true marginal. Use the continuous likelihoods computed by integrating the strictly positive joint density over the label cell and dividing by its probability and by the marginal density of \(C_u\). The full laws \(h_i(C_u)\mu\) are a feasible family. Only invariance, normalization, finite entropy and the mean constraint are needed for (7). Smoothness in (3) is used at (6). Site rotations at \(C_u\) fix \(X\) for \(u\ge1\), giving invariance, and the weighted mean is exactly \(\mu\). These laws give the true conditional marginals on all later layers by the level chain. They need not give the true conditional law of the original field before layer \(u\).

At every cut the likelihood is measurable on the left bank. Conditional independence therefore leaves the reference observation-to-right-bank channel unchanged. Each observation divergence is at least the divergence at \(C_v\). The left side of (7) is at least \(d I(A;C_v)\) and \(\bar D=I(A;C_u)\) on its right. Use \(w\) proportional to \((2e^{2s}+14e^{-2s})^{-1}\) on increasing symmetric finite intervals, zero outside. Then \(Q_w\to(\int_{\mathbb R}(2e^{2s}+14e^{-2s})^{-1}ds)^{-1}=Q_*\). Pass by continuity of \(H\).

Take partitions of \(X\) with mesh tending to zero and omit null cells. The joint-to-product ratios on \(X,C_j\), \(1\le j\le l\), are continuous and bounded above and away from zero at fixed \(m,t\) by the positive smooth compact-field density. Averaging a ratio over each \(X\)-cell with its marginal converges uniformly on those cells to the unaveraged ratio. This gives convergence of the mutual informations, proving (1). The same argument at any later \(u\) retains the original distribution of labels. No particular maximizing law must persist to the next step.

### 5. A finite volume test without a separate reference

Write \(T\) for the Wilson transfer with site projection at these spatial periods, \(\lambda_0\) for its top eigenvalue, \(S_j=\operatorname{Tr}(T/\lambda_0)^j\) and \(K_m=2\log S_m-\log S_{2m}\). The strip target here is \(e^{K_m}=S_m^2/S_{2m}=Z_t(m,2m,2m,2m)^2/Z_t(2m,2m,2m,2m)<53/50\). The kernel and its positive integer powers are pointwise nonnegative by the Wilson factors and Haar integration, as required when taking the square root of the joint density. The transfer is positive semidefinite by the exponential series of the real quaternion product and the commuting site projection. We use
\[
                 K_m\le2I_l,\qquad I_1\le12tV .                    \tag{8}
\]
For the first inequality the joint density at opposite times is \(T^l(x,y)^2/\operatorname{Tr}T^m\) relative to slice Haar. The affinity with the product of marginals is bounded below by \(e^{-I_l/2}\) by Jensen and above by \(S_m^{-1/2}\) by the operator norm acting on the square roots of the marginals. Now \(S_{2m}\ge1\). For the second inequality delete the \(6V\) kinetic plaquettes across the two time steps incident to zero. This makes \(X\) independent of \(C_1\). Restoring them multiplies the law by a weight in \([e^{-12tV},1]\) before normalization. The full divergence to the deleted law is at most \(12tV\) and dominates \(I_1\).

The following concrete list leaves room for integer rounding. Set
\[
   q=1/64,\quad J=\lceil\log_2\log_2 m\rceil,\quad N=2^J,\quad
   d_j=\left\lfloor\frac{m}{8\cdot 2^j}\right\rfloor,\quad
   \theta_j=\frac{q^2d_j^2}{2tQ_*},\qquad 0\le j\le J .
\]
Assume \(m\ge16N\), as holds eventually. Use \(N\) steps of length \(d_J\) starting at 1, then one step each of length \(d_{J-1},\ldots,d_0\). The last layer reached is at most \(1+m/8+(m/4)(1-1/N)\le3m/8\le l\), using \(m\ge16N\). Information cannot increase on any remaining segment. Iterating (1) and applying (8) gives
\[
       \boxed{\displaystyle
       K_m\le 24tV q^{N+J}
           +4(1-q)\sum_{j=0}^{J-1}q^j H(\theta_j)
           +4q^J(1-q^N)H(\theta_J).}                              \tag{9}
\]
Thus a strict upper bound of \(1/20\) on this expression suffices since \(1/20<\log(53/50)\). This test needs no simultaneous inequalities on a set of shorter tori. For a different finite list use (1) at each step and sum the resulting geometric weights with the corresponding initial term.

Here are explicit sufficient quantifiers for (2). Suppose there are common \(A<\infty\), \(a>0\) and bounded nonnegative \(\phi(y)\to0\) as \(y\to\infty\). For arbitrarily large **fixed** integers \(L\), suppose arbitrarily fine hits \(M\to\infty\) exist with \(m=LM\) even, \(t\sim a\log M\), satisfying (2) at every \(\theta_j\) of this one ring. Precisely, each such \(L\) may have its own sequence \(M_k\to\infty,\ t_k/\log M_k\to a\), with all the bounds simultaneous at each hit. A common bounded nonincreasing envelope for \(\phi\) is obtained by taking the supremum over larger arguments. Then at some one fixed \(L\), arbitrarily fine hits satisfy \(K_m<1/20\).

Indeed \(N\ge\log_2 m\), so \(q^N\le m^{-6}\) and the first term tends to zero at each fixed \(L\). Since \(m/(16\cdot 2^j)\le d_j\le m/(8\cdot 2^j)\), with \(c=q^2/(512Q_*)\) we have
\[
           c\,4^{-j}m^2\le t\theta_j\le4c\,4^{-j}m^2 .
\]
In particular \(N<2\log_2 m\) gives \(\theta_J>c m^2/(4t\log_2^2m)\). The remaining terms in (9) together are at most
\[
             4Ac^{-2}\sum_{j\ge0}4^{-j}\,
                              \sup_{y\ge c4^{-j}L^2}\phi(y).
\]
This tends to zero by dominated convergence as \(L\) increases. The constants in this particular envelope are expensive. With \(Q_*\) about \(6.74\), \(c\) is about \(7.1\cdot10^{-8}\), and \(4Ac^{-2}\) is about \(8.0\cdot10^{14}A\). This comes from a sufficient asymptotic estimate. The finite expression (9) uses the actual heat values. Fix one such \(L\) with room for the initial term to vanish along its own sequence. This proof also works with (2) replaced by any uniform control making the weighted sum sufficiently small. A power or exponential decrease of \(\phi\) was not needed.

### 6. Scope and a localized alternative

The proof uses (3) only at the smooth families (6). Each maximizing density depends on the fields in the stretch from \(C_u\) to \(C_v\), including its crossing temporal links. One can therefore replace \(\mathcal L\) in that step by the generator of the marginal on this entire stretch with the inherited product metrics and all site gauges. Indeed these densities have the same mean, normalization, entropy and energy in that marginal, which has a smooth positive density. The heat argument in Section 2 then applies with its own diagonal. The output estimate (4) continues to use the original crossing on the full ring. If making this choice in (9), use the actual marginal at each step, or a common upper bound for all steps using a given distance. No ordering between the marginal and full log diagonals is assumed.

The control in (2) is quantitative. Even at the longest time the logarithm of the diagonal still has to be small on average. Ordinary covariance decay by itself supplies no such bound. The factor involving \(m^4\) counts four-dimensional volume, and the kernel is relative to the probability \(\mu\). Using Haar density at the diagonal without converting would change the entropy term. The entire argument concerns an equilibrium heat operator and the original Euclidean transfer. Heat time and physical separation have different meanings.

## Not done / not checked

GAP: (2) and the finite budget in (9) have not been proved for Wilson fields at running coupling. Neither finiteness of the heat kernel at fixed volume nor an upper bound at a single time with unspecified constants establishes this budget. No continuum theory, continuum uniqueness or physical mass gap follows here.

## Resume here

Compare the averaged return density to heat on a band of fields, where both the optimizer and its gradients live. A useful estimate must allow growing dimension while charging any slowly mixing sector by its probability and log likelihood. The separate tasks YM-R228 and YM-R229 consider calibrations and substitutions.
