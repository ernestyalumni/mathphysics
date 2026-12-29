# YM-SEED71qvzxnt. Joint determinant bounds and the nonconstant coordinate

## Statement

Keep the three frequency bands, unitary Fourier transform, counting norms and actual fixed-angle, fixed-z conditional laws in the note on the direct determinant Hessian, abbreviated NR. Assume
\[
 \lambda=t^{-1/2},\quad L=\log t,\quad d=b^{-1}\asymp\lambda^{2+\sigma},
 \quad \theta=d/\lambda,\quad R=\lambda^\zeta,\quad r=\lambda^{1+c},
 \qquad 0\le\sigma<c<\zeta<3/4 .
\]
The intended choices include \(c=\sigma+\tau,\ \zeta=\sigma+3\tau\). Write \(v=\lambda(x+y),\ x=z+m\). Here z is soft, m middle and y high. Write \(E_H\) for the y integral given x and E for the subsequent m integral. Use the full log Jacobian of MJ (3), including its twelve constant columns, and v derivatives at the indicated inputs. Use \(j'_{\le l}\), \(j''_{\le l}\) for the Taylor polynomials of these derivatives, taking v of weight one and the uniform angle a of weight two at the joint origin. Counting powers is done before multiplying the derivative by its outside scaling factor. The same estimates hold if instead taking ordinary total degree in \((v,a)\).

**Conjectured**, conditional on the paper **Source-claims** listed below. Under the inputs below we have in every fixed joint probability moment
\[
       \|j''_a(v)-j''_{\le2}\|_{\rm op}\lesssim_L\lambda^3,\qquad
       \|j'_a(v)-j'_{\le3}\|_\infty\lesssim_L\lambda^4 .              \tag{1}
\]
Moreover let \(\mathcal P\) be any deterministic linear output map annihilating every spatially constant link tuple and having maximum-norm operator cost at most \(O_L(1)\). This includes projecting to the ordinary nonzero modes in a rectangular low or middle band and onto transverse columns. Then
\[
  \boxed{\quad\|\mathcal P E E_H[\lambda (j'_a(v)-j'_{\le3})]\|_\infty
                \lesssim_L \lambda^5 R+\lambda^6/R.\quad}            \tag{2}
\]
With the stronger individual B bound below the second term can be removed. At \(\zeta=\sigma+3\tau,\ c=\sigma+\tau\) the ratios of \(\lambda^5 R,\lambda^6/R\) to \(\theta r^2\) have respective powers \(2-2\sigma+\tau,\ 3-4\sigma-5\tau\) of \(\lambda\). Both are positive. In particular \(3-4\sigma-5\tau=3-\zeta-\sigma-2c>0\) under the displayed assumptions.

### Inputs

All boxes have \(b\le N_i\le2b\). Use the angle and product cutoffs of NP, \(|a|\lesssim d,\ \|z\|_\infty\lesssim\theta,\ \|m\|_\infty\lesssim_L R\). At a fixed z we may use the preliminary mean \(\|Em\|_\infty\lesssim\theta\). We require the centered conditional linear tails in the D metric at the two levels as in NM §3, and
\[
  \|E_H y\|_\infty\lesssim_L R,\qquad
  \sup_i\|B_i\|_{L^2(H)}\lesssim_L\lambda/R,\quad
      B=G(\nabla_y V-Dy),\quad G=P_H D^{-1}.                       \tag{3}
\]
We use high integration by parts against fixed-degree polynomials with superpolynomially small boundary errors as in NP §1. The stronger input \(\sup_i\|B_i\|_{L^2(H)}\lesssim_L\lambda\) gives both parts of (3) since \(E_H y=-E_H B\) to the same boundary accuracy. We do not take a random maximum in (3). These inputs are hypotheses at the enlarged exponents, not conclusions from NP in its earlier parameter range.

Use the same uniform complement inverse as NR, and its fixed-kernel estimates from MJ (3)–(4), R369 (7) and NA §4. They need \(\lambda\ll R,\ \lambda R\ll r\) and the stated chart thresholds. The high endpoint proof and all other parts of a middle mean continuation are separate.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only a7f786d8e "$N" | grep -E '/YM-(R(369|373|375)-|SEED71qvzx(mj|n[akmpqr])-)'
~~~

### 1. What the earlier two-sided estimate gives here

Write \(P\) for the projection onto gradients and constants, \(M=I+\Delta\) for the complement matrix on P and \(N=M^{-1}\). Each fixed kernel \(K=KP\) of MJ has order at worst minus one, with the appropriate value at zero. Using the dyadic shells \(\Pi_s\) of NR starting at scale d, NR (4)–(7) give
\[
 \begin{split}
 \|v_q\|_\infty&\lesssim_L\lambda q+d,\\
 \|\Delta\Pi_s\|+\|\Pi_s\Delta\|&\lesssim_L\lambda+d/s,\\
 \sup_i\|\Delta^2Pe_i\|_2+\sup_{K,j}\|e_j^*K\Delta^2\|_2
     &\lesssim_L\lambda^2,\\
 \|\Delta^2 H'\|_{\rm HS}+\|H'\Delta^2\|_{\rm HS}
      +\|\Delta H'\Delta\|_{\rm HS}&\lesssim_L\lambda^2 .             \tag{4}
 \end{split}
\]
Here \(H'=P\,{\rm diag}(h')K\), \(\|h'\|_2\le C\). These estimates allow any fixed joint moment, including the supremum over the indicated coefficient lists. The proof in NR uses only \(d\lesssim\lambda^2\), centered tails, the indicated middle and high means, and the deterministic kernel estimates. In particular it does not use the smaller exponent cutoff in the bound for B of that note. A sharp field projection of the high mean costs logarithms and is at most \(O_L(q)\) on the high shells. No bound \(\theta\lesssim r\) is used.

For the first inequality of (1) repeat NR §§2–3 through the unsigned cubic. Terms with at least four deltas in the resolvent expansion cost \(O_L(\lambda^4)\) by (4). Short cycles of degree at least three cost \(O_L(\lambda^3)\), including a mixed \(a v\) term of size \(O_L(d\lambda)\). At five inverse-order lines the largest linear field scale q forces some kernel to be at scale at least \(c_0 q\), giving the bound
\[
         C_L(\lambda q+d)^3/q\lesssim_L\lambda^3 .
\]
Take \(q=d\) if all deltas are angular. Use \(q\gtrsim d\) so \(d^3/q\lesssim d^2\). This is an unscaled bound on the random Hessian. It does not require the signed argument in NR §4.

For the second inequality of (1) use
\[
         N=I-\Delta+\Delta^2-\Delta^3+\Delta^2 N\Delta^2
\]
in the derivative trace \({\rm Tr}(N M_i)\) for a coordinate i. The marked matrix is a bounded finite sum of \(P e_l e_j^*K\) with bounded coefficients. The last term costs \(O_L(\lambda^4)\) by (4). In the first four terms the cycles have at most four lines, so the rooted estimate NR (8) bounds the ordinary Taylor remainders by \(O_L(\lambda^4)\). The local link determinant has the same bound. Higher weighted terms of degree at most three cost \(O_L(\lambda^4)\) since \(d\lesssim\lambda^2\).

### 2. An extra inverse power on one coordinate column

We claim in fixed moments that
\[
     \sup_i\|\Pi_s\Delta P e_i\|_2\lesssim_L\lambda s^2+ds,
       \qquad \sup_i\|\Delta^3 P e_i\|_2\lesssim_L\lambda^3 .        \tag{5}
\]
First consider \(P\,{\rm ad}(v_q) B_0P\). If \(q\ll s\) in the sense of a sufficiently small constant ratio, the input to \(B_0P\) must have radius comparable to s. If \(q\gg s\) it must be comparable to q. In both cases restrict the input kernel smoothly at \(u=\max(q,s)\), giving column first norm \(O(1/u)\). Use the column second norm \(Cs^2\) of \(\Pi_s P\) after the diagonal of size \(O_L(\lambda q+d)\). If \(q\asymp s\), the input may have any scale up to \(C s\). On these frequencies the column second norm of \(B_0P\) is \(O(s)\) by the normalized inverse-square count. This gives the same first inequality of (5).

For the order-zero term \(P(C-I)P\) use first norm \(O_L(1)\) for the right projection, the \(O_L(\lambda^2)\) multiplier and the \(Cs^2\) column bound. Pure angular terms have constant coefficients and cost \(O(ds)\) by the restricted inverse-square count. In the other angular terms the nonconstant multiplier is \(O_L(\lambda d)\), so even the full first norm \(O_L(1/d)\) of the kernel is sufficient. This proves the first part of (5).

Fix i and let \(Y=\Delta P e_i\) for this paragraph. The order-zero projection P has kernel bounded by \(C(1+{\rm dist})^{-4}\) and K by \(C(1+{\rm dist})^{-3}\), including the constant pieces. These follow from smooth dyadic summation as in MJ §2. Thus
\[
               |Y_j|\lesssim_L\lambda(1+{\rm dist}(j,i))^{-3}
\]
with one common random factor bounded in fixed moments after removing logarithms. This follows by absolute convolution after taking the supremum of the diagonal coefficients. At separation D, where the inverse-order kernel has distance at least \(D/2\) use the first norm of P. In the remaining region use \(O((1+D)^{-4})\) on P and the first norm \(O(1+D)\) of the other kernel on the ball.

Split Y at distance \(1/s\) about i. Its near part has first norm \(O_L(\lambda/s)\) and the far part has second norm \(O_L(\lambda s)\). The split need not preserve P. We extend \(\Delta\) by zero off P, so \(\Delta e_j=\Delta P e_j\). Apply the column bound of (5) to the near part and the operator bound of (4) to the far part. This gives
\[
    \|\Pi_s\Delta^2 P e_i\|_2
      \lesssim_L(\lambda s^2+ds)\lambda/s
                      +(\lambda+d/s)\lambda s
      \lesssim_L\lambda^2s+\lambda d .
\]
Insert \(\sum_s\Pi_s=I\) before the final delta. Each term costs \(O_L((\lambda+d/s)(\lambda^2s+\lambda d))=O_L(\lambda^3)\) since \(s\gtrsim d\) and \(d\lesssim\lambda^2\). Summing proves (5). The proof has used spatial decay on just one column, not on the inverse N.

### 3. Deterministic Taylor extraction in joint moments

In the single gradient trace use the exact expansion
\[
              N=I-\Delta+\Delta^2-\Delta^3+\Delta^4
                                      -\Delta^2 N\Delta^3.
\]
The last term costs \(O_L(\lambda^5)\) in each coordinate by (4) and (5), uniformly before taking moments. All shorter terms through three deltas have rooted sums with at most four kernels and can now be expanded through ordinary degree four with \(O_L(\lambda^5)\) error. This applies also to the local determinant. A five-kernel term with at least one order-zero factor has the same bound by NR (8). Its four deltas have no constant terms.

If all five kernels have inverse order one, use the spherical or rectangular smooth shell decomposition of the kernels and the sharp field bands as in NR §3. For any assignment the absolute rooted cost is at most \(C_L/\max_i s_i\), where \(s_i\) are the kernel scales. Before taking absolute values, a singleton field vertex \(v_q\) requires at least one incident kernel at radius \(\gtrsim q\). Thus we can use \(C_L/q\) at the largest linear inserted scale q, or \(C_L/d\) if none. With at least one angular delta the cost is at most
\[
                C_L d(\lambda q+d)^3/q\lesssim_L\lambda^5.
\]
If there are four linear v deltas the changed mark coefficient costs an extra \(\lambda\) up to logarithms, so the discarded cost is \(O_L(\lambda(\lambda q+d)^4/q)=O_L(\lambda^5)\). In these two inequalities use \(d^4/q\lesssim d^3\lesssim\lambda^6\) at the lower endpoint. Hence it remains to test the pure quartic with its mark coefficient at the origin.

To summarize, the terms outside weighted degree three are, up to a joint \(O_L(\lambda^5)\) error, local or rooted tensors on
\[
                    v^4,\qquad a v^2,\qquad a^2 .                  \tag{6}
\]
The five-line restriction is needed only in the first case. Terms \(a v^3\) and higher ordinary mixed monomials in the fourth degree cost \(O_L(\lambda^5)\) for the short cycles. For an ordinary degree-three truncation only \(v^4\) remains at this accuracy. These lists describe types, including all component contractions, rather than scalar products.

### 4. Projection kills the matching Gaussian constant

At fixed x write \(v=\lambda(x+y)\). The high reference \(\gamma=N(0,G)\) is translation invariant. The expectation of (6) at \(v=\lambda Y\), \(Y\sim\gamma\), is a spatially constant output array for each fixed a. This is true of the full tensors, since the link directions, the true constant columns, the uniform tuple a and every kernel in the expansion are translation equivariant. It also holds for each translation-invariant band selection. Apply \(\mathcal P\) to kill these constants exactly. The actual law need not be translation invariant at fixed x.

First handle terms containing x before expectation. In the short cycles each x costs \(O_L(R)\) before scaling, so the total cost in (6) is \(O_L(\lambda^4R)\). In the five-line term with at least one low input use (4). At maximum field scale \(q\lesssim R\), the estimate is
\[
     C_L(\lambda q+d)^4/q\lesssim_L\lambda^4 R^3+d^3
                                                 \lesssim_L\lambda^4R .
\]
At \(q\gtrsim R\) use the low amplitude \(O_L(\lambda R)\) on at least one entry and \(O_L(\lambda q)\) on the other three. This again fits the stated cost.

Now take the pure high quartic and subtract the Gaussian value. Write \(Y_i\) for any projected entries of y on respective shells \(q_i\), with \(q=\max_i q_i\), and \(G_{ij}\) for the corresponding projected covariances. The projections have logarithmic first norms, hence the projected entries of B satisfy (3) with the same power bound. Use \(b_1=\lambda/R\), or \(b_1=\lambda\) under the stronger input. The actual entries have fixed moment norms \(O_L(q_i)\), and \(|G_{ij}|\lesssim q_i q_j\). By high integration by parts,
\[
 \begin{split}
     E_H Y_iY_j-G_{ij}&=-E_H B_iY_j,\\
 E_H Y_1Y_2Y_3Y_4 - E_\gamma Y_1Y_2Y_3Y_4
   &=-\sum_{j=2}^4 G_{1j}\, E_H B_{k(j)}Y_{l(j)}
                   -E_H B_1Y_2Y_3Y_4 .
 \end{split}                                                       \tag{7}
\]
Here \(k(j),l(j)\) are the two remaining indices, and we suppress negligible boundary terms. These are uncentered products. Each estimate uses only an individual second moment of B by Cauchy against the other fixed moment bounds. Thus the errors cost \(O_L(b_1 q)\) and \(O_L(b_1 q^3)\) uniformly in the chosen positions. The same second-moment estimate applies to the \(a v^2\) terms with no low entries.

The worst rooted loss is \(C_L/q\) in the quartic. After summation the actual-minus-Gaussian error is \(O_L(\lambda^4 b_1)\), including the angular terms since \(d\lambda^2\lesssim\lambda^4\). Projection was used only on the Gaussian constant.
The band restrictions in (7) are placed before taking the rooted estimate, so no illegitimate maximum norm on B occurs. Averaging the bounds at the actual middle marginal and using \(\mathcal P\) gives
\[
       \|\mathcal P E E_H[\lambda (j'_a(v)-j'_{\le3})]\|_\infty
             \lesssim_L\lambda^6+\lambda^5 R+\lambda^5 b_1 .
\]
This proves (2) and the stated improvement.

## Scope

Equation (1) controls joint moments and (2) a projected mean. Neither is a uniform estimate at arbitrary fixed middle configurations after dropping their conditional probability weights. Equation (2) concerns a direct coordinate derivative. It does not include a covariance with another score or assert a centered field at fixed low input.

**GAP.** Extending the width range of the original-law thermal bound requires the separate high and middle conditional inputs and the rest of the expansion.
