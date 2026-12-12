# YM-R180 | A continuous Gaussian cut through the physical Wilson ring

## Result

One can move the whole cut in YM-R173 continuously using one Gaussian observation of each of its \(6V\) pairs of spatial links on adjacent slices. For the joint law with time zero, the loss of any smooth convex information divergence is exactly an integral of squared gradients. In particular the information loss in nats equals integrated relative Fisher information, with coefficient one in the log tilt parameter. There is no \(\cosh^2 t\) prefactor as in YM-R173 (6). The bare parameter still affects the law and the observed gradients. This gives a criterion involving only the unconditioned observed law and the posterior of time zero. A size-dependent Fisher bound sufficient to make this criterion useful is still open.

## Labels

**conjectured**. Paper calculation with a parallel Codex investigation. The Gaussian decoupling, Brownian interpolation and information identities have established antecedents, discussed in section 5. We apply them to the two physical endpoint marginals of an exact Wilson lift. No numerical measurements.

## Evidence

### 1. The cut and the two physical endpoints

Use the isotropic four-dimensional fundamental \(SU(2)\) Wilson integral with product probability Haar. Time has even period \(m=2l\ge8\). The spatial periods are \(2m\) and \(V=(2m)^3\). The physical transfer \(T\) at \(t>0\) is the unprojected positive kernel \(D\) composed with site gauge projection, so \(TD=DT=T^2\). Let \(Z_j=\operatorname{Tr}T^j\) at those spatial periods and \(K_m=\log(Z_m^2/Z_{2m})\). Six means \(K_m\le\log(53/50)\). At \(t=0\) the physical law is product Haar and the cost and all the informations below are zero. We use \(t>0\) to parametrize the interpolation.

For each \(1\le n\le l-2\) separately take the lift with \(U\) the time-zero spatial field, \(O\) the opposite field and \(X=(X_+,X_-),Y=(Y_+,Y_-)\) the two pairs of spatial fields at distances \(n,n+1\). Its density is
\[
 \frac1{Z_m}\prod_{\epsilon\in\{+,-\}}
    T^n(U,X_\epsilon)D(X_\epsilon,Y_\epsilon)
                             T^{l-n-1}(Y_\epsilon,O).             \tag{1}
\]
Both operators are positive semidefinite with symmetric continuous strictly positive kernels, by YM-R172 section 1. Integrating either pair recovers the physical joint law of \(U,O\) with the other pair by \(TD=DT=T^2\). We keep \(X,Y\) as real vectors of \(6V\) unit quaternions in \(\mathbb R^{24V}\). Absorbing the spatial weights and the constant price into separate factors gives the form
\[
             a(u,x)\,e^{t x\cdot y}\,b(y,o).
\]
All variables here take values on compact sets with positive continuous densities. Nothing asserts that the joint law of both pairs is unchanged.

For \(s\in\mathbb R\), put \(A=\sqrt t\,e^s\), \(B=\sqrt t\,e^{-s}\), and introduce
\[
                 Z=Z(s)=A X+B Y+G
\]
where \(G\) is independent standard real Gaussian noise in dimension \(24V\). The vector \(Z(s)\) is distinct from the scalar partitions \(Z_j\). Multiplying (1) by the conditional Gaussian density cancels \(t x\cdot y\) exactly since \(AB=t\). At any given observed \(z\), the two sides have independent conditional laws proportional to
\[
      a(u,x)e^{A z\cdot x-A^2|x|^2/2},\qquad
      b(y,o)e^{B z\cdot y-B^2|y|^2/2}.                            \tag{2}
\]
This gives the chain \(U\to X\to Z\to Y\to O\). Moving **from \(+\infty\) to \(-\infty\)** goes outward from the old cut to the next cut.

The two site gauge groups for the two arms act simultaneously on the corresponding old and new spatial fields, by independent site rotations in each arm. The outer \(T\) kernels are independently invariant at each endpoint and \(D\) is simultaneously invariant. The real action on each quaternion is orthogonal and carries the Gaussian observation law equivariantly. Consequently densities of \(Z\) and of \(Z\) conditional on \(U=u\) are invariant under this action on \(Z\). Gradients of their likelihood ratio are perpendicular to the orbit directions. This does not identify independently rotating the old and new ends of one crossing as a symmetry.

### 2. Exact information derivative

Let \(\nu\) be the marginal of \(U\). Write \(p_s(z)\) for the density of \(Z\), \(p_s^u(z)\) for its density at \(U=u\), \(h_s(u,z)=p_s^u(z)/p_s(z)\). For any \(C^2\) convex \(\Phi:(0,\infty)\to\mathbb R\) with \(\Phi(1)=0\), set
\[
  H_n^\Phi(s)=\int \Phi(h_s)\,d\nu\,p_s\,dz,\qquad
  E_n^\Phi(s)=\int \Phi''(h_s)|\nabla_z h_s|^2\,d\nu\,p_s\,dz .
\]
Then
\[
                       \frac{d}{ds}H_n^\Phi(s)=E_n^\Phi(s).       \tag{3}
\]
For each \(n\), \(h_s\) is between positive finite constants uniformly in \(u,z,s\). Indeed it is the conditional mean given \(Z=z\) of \(h_X(u,X)\), the continuous positive density of the \(U,X\) joint law relative to its product of marginals. This follows from the chain and compactness. We allow these constants to depend on the box and coupling.

For the proof write \(v=\mathbb E[AX-BY\mid Z=z]\), with \(v^u\) the analogous conditional mean given \(U=u\) as well. Differentiating the translated Gaussian density gives
\[
 \partial_s p_s=-\operatorname{div}(p_s v),\quad
 \partial_s p_s^u=-\operatorname{div}(p_s^u v^u),\quad
 \nabla\log p_s=-z+\mathbb E[AX+BY\mid Z=z].
\]
Use the analogous score for \(p_s^u\). By (2) the conditional expectation of \(Y\) given \(Z\) is unchanged when also conditioning on \(U\). Hence
\[
 v^u-v=A(\mathbb E[X\mid Z=z,U=u]-\mathbb E[X\mid Z=z])
             =\nabla\log h_s.
\]
It follows that \(p_s(\partial_s h_s+v\cdot\nabla h_s)
=-\operatorname{div}(p_s\nabla h_s)\). Differentiate the integral for \(H_n^\Phi\). The common transport terms cancel and integration by parts gives (3). On bounded \(s\)-intervals the shifts and their speeds are bounded, the densities and their derivatives have Gaussian tails times polynomials, and \(h_s\) and its first \(z\)-derivatives are bounded by the score formula. These facts justify differentiation and the boundary limit, for example by a smooth cutoff on growing balls.

### 3. Physical endpoints and telescoping

Define \(H_n^\Phi\) without argument using \(h_X\) on the full physical cut \(X\), and \(H_{n+1}^\Phi\) using \(h_Y\). The limits are
\[
    H_n^\Phi(+\infty)=H_n^\Phi,\qquad
    H_n^\Phi(-\infty)=H_{n+1}^\Phi,\qquad
    \sum_{n=1}^{l-2}\int_{\mathbb R} E_n^\Phi(s)\,ds
                    =H_1^\Phi-H_{l-1}^\Phi .                     \tag{4}
\]
For \(s\to+\infty\), \(Z/A\to X\) almost surely in the coupling using one \(G\). Normalize each quaternion block of \(Z/A\) to unit length, defining any value at zero. The resulting estimator converges to \(X\). Plugging it into \(h_X\) has vanishing squared error under \(\nu\) times the observation experiment, by bounded convergence. The conditional mean \(h_s\) has no larger error.

At the other end use the exact conditional independence \(U\perp Y\mid Z\) from (2). With the **unconditional** joint law of \(Z,Y\) in (1) augmented by the Gaussian, for any fixed finite \(s\) and almost every \((u,y)\),
\[
 \int h_s(u,z)\,P(dz\mid Y=y)
  =\int\frac{p(u\mid z,y)}{p_U(u)}\,P(dz\mid Y=y)
  =\frac{p(u\mid y)}{p_U(u)}=h_Y(u,y).
\]
Here the posterior densities of \(U\) are relative to the same spatial Haar measure. The first equality uses the conditional chain and the second is disintegration. This statement would generally fail for an observation lacking that chain. To take \(s\to-\infty\), use
\[
 I(U;Z\mid Y)\le I(X;Z\mid Y)\le A^2(6V)/2
\]
by using \(N(BY,I)\) as comparison law in the conditional Gaussian channel and \(|X|^2=6V\). By the conditional chain the left side is the mean KL divergence of the posterior on \(U\) given \(Z\) from the posterior given \(Y\). Pinsker and Cauchy give convergence of \(h_s(u,Z)-h_Y(u,Y)\) to zero in \(L^1(d\nu\,dP_{Z,Y})\). Since \(\Phi\) is Lipschitz on the relevant compact likelihood range, both limits follow. Integrate (3) and concatenate the common physical endpoint values. The interiors of the individual lifts need not be coupled.

### 4. A criterion without a single-link loss

For \(\Phi(h)=h\log h\), let \(F_n(s)=I(U;Z(s))\) and
\[
  J_n(s)=\mathbb E|\nabla_z\log h_s(U,Z(s))|^2
     = A^2 \mathbb E|\mathbb E[X\mid U,Z(s)]-\mathbb E[X\mid Z(s)]|^2 .
\]
Use \(F_n\) without argument for \(I(U;X)\) in the physical ring. Equations (3)–(4) give
\[
   F_n'(s)=J_n(s),\qquad
   \int_{\mathbb R}J_n(s)\,ds=F_n-F_{n+1},\qquad
   K_m/2\le F_{n+1}\le F_n(s)\le F_n\le2K(n;m).                  \tag{5}
\]
The information comparisons use the chain, YM-R13 and the product majorant in YM-R173 (5). Here \(K(n;m)\) uses time \(n\) and spatial sides \(2m\). The Gaussian \(J_n(s)\) is distinct from the mask sum in YM-R173. For clarity, apply the positive semidefinite kernel Cauchy inequality to dominate the physical density
\(T^n(u,x_+)T^n(u,x_-)T^{m-2n}(x_+,x_-)/Z_m\) with the product obtained by replacing both \(T^n\) factors by the geometric means of their diagonal values. The product majorant has integral at most \((\operatorname{Tr}T^n)^2\|T\|^{m-2n}/Z_m\) by the operator norm inequality. The KL divergence to the normalized product bounds \(F_n\) by the logarithm of this upper bound, \(2\log S_n-\log S_m\) with \(S_j=Z_j/\|T\|^j\). Since \(1\le S_{2n}\le S_n\) and \(1\le S_m\), this is at most \(2K(n;m)\).

Give the window
\[
        \lceil m/4\rceil\le n\le l-2,\qquad -1\le s\le1
\]
counting measure times Lebesgue measure. The window is large enough for the required subset when \(m\ge12\). The implications below apply whenever the subset exists.

**One strip.** Suppose on a subset of this window of measure at least \(m/4\) one has
\[
             F_n(s)\le 1/40 + (m J_n(s)/96)^{3/4}.              \tag{6}
\]
The constants and exponent are a test, not assumptions on the action. If the final \(F_{l-1}\le1/40\), (5) already suffices. Otherwise follow the observation outward through successive \(n\)'s in decreasing \(s\). The information decreases. On the given subset the increase of \((F-1/40)^{-1/3}\) per unit of traversal is at least \(32/m\), by (5) and (6). All other parts contribute nonnegatively. Thus \(F_{l-1}\le1/40+1/512\) irrespective of the initial information. In particular \(K_m\le1/20+1/256<3/53<\log(53/50)\), giving Six.

Conversely, given Six at \(m_0\ge512\) at this same \(t\), take \(m=4800m_0\). Then \(n\ge1200m_0\) throughout this window. By YM-R165, YM-R170 and the calculation in YM-R173 section 5,
\[
           F_n(s)\le \frac{2\cdot7^3}{1699/100}\,(1/400)^2
                      <1/40 .                                    \tag{7}
\]
The window has measure at least \(m/4\) for this \(m\). This converse uses small information alone. It supplies no positive lower bound for \(J_n(s)\). Thus the frequent test (6) at some fixed positive integer length multiplier with even \(m\) is equivalent to frequent Six at some fixed positive integer multiplier, on any schedule of nonnegative parameters with mesh denominators tending to infinity. The forward implication retains the same multiplier, while the converse multiplies it by 4800 at the same parameter and uses \(m_0\ge512\) eventually. At zero one may use an independent Gaussian with \(J=F=0\).

**A linear test over many sizes.** At every even width \(w\ge80\) in the descending sequence starting with \(w=m\) and replacing \(w\) by \(u=2\lfloor w/8\rfloor\), use that width's own spatial periods \(2w\) at the original common \(t\). Suppose on a subset of the corresponding window of measure at least \(w/4\),
\[
                      F_n(s)\le1/160 + (w/36) J_n(s).
\]
An integrated log bound on \(F-1/160\) whenever positive gives a decrease factor at most \(e^{-9}\) on the positive part, including the case when the final value is zero. The initial information at the first width-\(w\) cut of the window is at most \(2(2w/u-1)^3 K_u\) by (5) and YM-R165. Since \(w/5\le u\le w/4\),
\[
        K_w\le1/80+4\cdot9^3 e^{-9}K_u\le1/80+K_u/2.
\]
Here \(e^9>2\cdot4\cdot9^3\) follows from \(e>2.7\). Iterate until the first width \(v<80\). With \(d\) steps, \(5^d>m/80\) and \(K_v\le24t(2v)^3 v\) by the uniform pointwise bound on the total action. Hence \(K_m\le1/40+(24\cdot160^3\cdot80)t2^{-d}\), sufficient on logarithmic trajectories. This second route needs the whole stated sequence of widths at the **same bare parameter**. Requiring the linear inequality only on the last few large strips would leave the starting information uncontrolled.

A logarithmic Sobolev estimate on the observed marginal with
\(\operatorname{Ent}_{p_s}(g^2)\le 2C\int|\nabla g|^2p_s\)
would give \(F_n(s)\le C J_n(s)/2\) by taking \(g=\sqrt{h_s(u,\cdot)}\) and averaging over \(u\). Only these invariant functions are used. For the linear test \(C\le w/18\) would suffice on the required set. Such scale dependence is an additional hypothesis.

### 5. Antecedents and an independent calculation of the coefficient

The Gaussian replacement of an interaction is a Hubbard–Stratonovich calculation. For auxiliary fields in the Wilson theory see H. Vairinhos and P. de Forcrand, JHEP 12 (2014) 038, arXiv:1409.8442, equations (7)–(18). Equivalently let \(\theta=e^{2s}/(1+e^{2s})\). The rescaled observation
\[
 \sqrt{\theta(1-\theta)/t}\, Z(s)
    =\theta X+(1-\theta)Y+\sqrt{\theta(1-\theta)/t}\,G
\]
has the one-point law of a Brownian bridge along each crossing. A related lattice construction for fixed-norm vector spins is given by J. Aru, C. Garban and A. Sepúlveda, Communications in Mathematical Physics 406 (2025), article 37, arXiv:2212.06767, Proposition 2.3 and Definition 6.1. Here the continuous observation includes its radius.

For the KL case one can also apply D. Guo, S. Shamai and S. Verdú, IEEE Transactions on Information Theory 51 (2005), 1261–1282, Theorem 2, arXiv:cs/0412108. Take \(r=A^2\), \(Q=A Z=tY+rX+\sqrt r\,G\). Since \(U\to Q\to Y\),
\(I(U;Q)=I(U;Y)+I(U;Q\mid Y)\). The latter conditional information is the difference between \(I(X;Q\mid Y)\) and \(I(X;Q\mid U,Y)\). With \(Y\) known, these use an ordinary vector Gaussian observation of \(X\). Conditional vector I–MMSE gives a derivative in \(r\) equal to half the mean square difference of the two posterior means of \(X\). By (2), \(Y\) drops out of both posterior means given \(Q\). Multiplying by \(dr/ds=2r\) gives exactly \(J_n(s)\). No claim of novelty for the Gaussian channel identity is intended.

## Not done / not checked

GAP: (3) is an identity. It does not lower bound the gradients in terms of the information. Neither (6) nor the linear test has been established on the actual Wilson schedule. There is no unconditional physical seed or mass-gap proof.

## Resume here

Use (3) for a bounded divergence that detects the failure of Six. A bounded total change could allow a linear test on a single strip without a logarithm of the initial volume. Separate estimates for the unconditioned observation and those for a mixed observation law.
