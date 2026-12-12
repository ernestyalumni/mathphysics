# YM-R141 | Extensive singleton translation costs for the defining SU(2) action

This appendix proves (10) of `notes/YM-R141-signed-shear.md`. It uses (1), (3) and (4) there. All claims here have paper status.

## 1. Retain just one translation

Fix \(N=N_T\) and view the ring \(\mathbb Z/N\) with three singleton directions. Remove two of the three translations appearing in \(Y_T\), retaining one nonzero shift \(s\bmod N\). Denote the resulting integral by \(Z_s\). Equation (4) gives \(Y_T\le Z_s\le F_T\). Use the shifted singleton as time of length one. Its transverse graph has the ring edges and two different loop labels at every site. The same transfer kernel \(A\) enters
\[
              Z_s=\int A(X,\tau_s X)dX,\qquad F_T=\int A(X,X)dX.
\]
Here \(\tau_s\) translates the entire spatial configuration, including the ring edges. Fix one of the two loop directions. For its matrix \(U_x\) at site \(x\), write \(u_x(X)=\Re\operatorname{Tr} U_x/2\).

In the unit quaternion representation a matrix is \((u,\mathbf v)\in S^3\), and \(\Re\operatorname{Tr}(U U'^*)/2=uu'+\mathbf v\cdot\mathbf v'\). Gauge transformations act by conjugation at each loop. The scalar \(u_x\) is invariant, and the same transformation on both arguments preserves their imaginary inner product. Consequently the ungauged kernel of (3) factors into
\[
                  \exp\!\left(\beta\sum_x u_x(X)u_x(Y)\right)
\]
times a positive semidefinite kernel, by retaining the exponential of the imaginary inner product and all other factors including the endpoint weights. The remaining kernel is invariant under simultaneous gauge transformations. The displayed factor survives one-sided gauge averaging unchanged, and averaging the remaining kernel gives a positive semidefinite kernel \(A_*\) by the double-average argument of §2 in the main note. It is strictly positive pointwise and translation invariant. Kernel Cauchy applied to \(A_*\) gives
\[
 \frac{A(X,\tau_s X)}{A(X,X)}
  \le \exp\!\left(-\frac\beta2
              \sum_x\big(u_x(X)-u_{x+s}(X)\big)^2\right).           \tag{S1}
\]
Here the difference of the scalar products is half the negative squared norm because translation permutes the sites.

## 2. A uniform conditional estimate

The probability measure \(A(X,X)dX/F_T\) is the spatial marginal of the ordinary Wilson field on the ring with all three singleton directions unshifted. **Restore the time links** before conditioning. Choose an independent set \(I\) of sites for the graph of differences \(\pm1,\pm s\) on the ring, of size at least \(N/5\). A greedy choice deletes at most five sites at each step, including the chosen one. Condition on every link except the chosen loop \(U_x\) for \(x\in I\). No plaquette involves two distinct remaining variables. The other direction in a plane with that loop has displacement \(0\) or \(1\), so the second such loop in the plaquette is at the same site or a ring neighbor. The conditional law therefore factors across \(I\), and \(u_{x+s}\) is fixed for every \(x\in I\).

Take one such variable \(U\). Use coordinates
\[
     U=\cos\theta+\mathbf n\sin\theta,\qquad
     \mathbf n\in S^2,\quad \theta\in\mathbb R/(2\pi\mathbb Z).
\]
Uniform surface measure on \(S^2\) times a density proportional to \(\sin^2\theta\) gives Haar on \(S^3\) after this map. The doubled range of \(\theta\) covers the sphere twice off the two poles. For each fixed \(\mathbf n\), the conditional angular density is proportional to \(e^{f(\theta)}\sin^2\theta\) with \(f=-\beta\mathcal S\) for the conditional configuration. We have
\[
                         |f''|\le12\beta .                          \tag{S2}
\]
There are six occurrences of \(U\) or \(U^{-1}\), counting multiplicity. In the plane of the loop with the ring direction the two distinct words based at \(x\) and \(x-1\) each contain it once. In the plane with the second spatial loop both occurrences are in the word at \(x\). In the plane with the restored time direction both occurrences are again in a single word at \(x\), distinct from the preceding word. These are separate plane labels even though both displacements vanish. A word with \(d_p\le2\) occurrences has second derivative of quaternion norm at most \(d_p^2\), by the product rule and unit norm of each differentiated factor through order two. The price is one minus the quaternion scalar component because it uses the real trace **divided by two**. Its second derivative has the same bound, and \(\sum_p d_p^2=1+1+4+4=10\le12\).

Set \(r=(1+6\beta)^{-1/2}\). For every \(\theta\) choose a sign \(\sigma\) with \(\sigma f'(\theta)\ge0\). Then \(f(\theta+\sigma t)\ge f(\theta)-1\) for \(0\le t\le r\), by (S2). For either sign,
\[
 \int_0^r\sin^2(\theta+\sigma t)\,dt
       \ge (r-\sin r)/2\ge19r^3/240\ge r^3/14.
\]
For the last inequality use \(\sin r\le r-r^3/6+r^5/120\), \(0<r\le1\). If \(|\sin\theta|\ge2r\), the same integral is at least \(r\sin^2\theta/4\) by the Lipschitz bound for sine. Combining the two regimes gives a lower bound \(r^2|\sin\theta|/28\) for all \(\theta\). Hence the normalizing integral of \(e^f\sin^2\theta\) over the full circle is at least
\[
                        e^{f(\theta)-1}r^2|\sin\theta|/28.
\]
At any interior value \(u=\cos\theta\), the Jacobian for the density in \(u\) cancels one power of \(|\sin\theta|\) in the numerator. The two preimages together give a density at most \(56\,\mathrm e(1+6\beta)\). There are no atoms at the endpoints. This bound is uniform in \(\mathbf n\), hence also valid after mixing the conditional laws of that direction.

Define \(\delta=[224\,\mathrm e(1+6\beta)]^{-1}\). For every fixed real \(a\),
\[
 \mathbb P(|u-a|\le\delta\mid\text{other links})\le\tfrac12,\qquad
 \mathbb E(e^{-\beta(u-a)^2/2}\mid\text{other links})
       \le1-\tfrac12(1-e^{-\beta\delta^2/2})
       \le e^{-\beta\delta^2/8}.                                   \tag{S3}
\]
The window probability follows from \(2\delta\,56\,\mathrm e(1+6\beta)=1/2\). For the last step use \(0\le z=\beta\delta^2/2\le1\), \(1-e^{-z}\ge z/2\) and \(1-z/4\le e^{-z/4}\).

## 3. Product over the selected sites

In (S1) retain only the factors indexed by \(I\), which increases the upper bound. Average the result against the diagonal probability measure, using its restored ordinary field, conditional independence and (S3) at \(a=u_{x+s}\). This yields
\[
       S_T=\frac{Y_T}{F_T}\le\frac{Z_s}{F_T}
           \le e^{-|I|\beta\delta^2/8}
           \le\exp\!\left(-\frac{N_T\beta}
                          {40(224\,\mathrm e)^2(1+6\beta)^2}\right).
\]
This proves (10) for any one retained nonzero singleton shift on the ring. It bounds individual log ratios from below. It gives no lower bound for their difference at two lengths.
