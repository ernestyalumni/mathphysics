# YM-SEED47. A finite signed test of the whole intermediate heat bracket

## Result

For the original Wilson law, integrate the polarized heat bracket against the **fixed** endpoint direction at the left end of the time interval. The terms from changing the allocation integrate to a boundary subtraction. This gives a total upper bound using positive quadrature weights at finitely many heat times. For absolute quadrature error \(\eta\), the number of time nodes is
\[
          O\big(J(\sqrt m\, q^{3/2}+q^2)\big),\quad
   J=\lceil\log_2(U/\tau)\rceil,\qquad q=O(\log(2NJm/\eta)).
\]
Here m counts separator links, N counts endpoint position pairs, and \(0<\tau<U\) are the paid limits from SEED46. The estimate keeps the actual test and the original joint prefix law. It does not bound the retained node sum at the needed numerical size.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED44–46b. The PI supplied the polarized heat derivative. Author-side readers checked the boundary signs, time-score constants and quadrature. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED44-reveals SEED45b-heat-separator SEED45c-finite-separator SEED46-heat-tail SEED46b-curvature
do
    git show dd33b3536:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The integrated signs

Use the ordinary periodic pure SU(2) field of SEED46 with sides \(4s,8s,8s,8s,\ s\ge8,\ \beta\ge1\). The endpoints are \(X=S_0,Y=S_s\). Use product heat of generator \(\Delta/2\) on the m links of \(Z=S_{\lfloor s/4\rfloor}\). At each pair of prefixes H,K, take \(p,a,b\) exactly as in SEED46 (2). The density p of the noisy reading \(T_u=z\) includes both prefixes. The two separate densities a,b of W,V given \(H,K,z\) use the same posterior. Let
\[
   R_u(w,v)=\int p a b\,dz,\qquad
   \mathcal K_u=-\dot R_u=\int p\nabla a\cdot\nabla b\,dz .
\]
Derivatives in the next display are on the product of unit three-spheres of z. Then
\[
 \dot{\mathcal K}_u
 =\int p\,[2\nabla^2\log p(\nabla a,\nabla b)-
             \nabla^2a:\nabla^2b-2\nabla a\cdot\nabla b]\,dz .      \tag{1}
\]
Indeed write \(g=\nabla a\cdot\nabla b\). In the derivative, the two conditional drifts contribute
\(\nabla\log p\cdot\nabla g+2\nabla^2\log p(\nabla a,\nabla b)\).
Using the polarized Bochner identity and Ricci \(2I\), the remaining terms after integration by parts are \(\Delta g-\nabla^2a:\nabla^2b-2g\). The integral of \(\Delta g+\nabla\log p\cdot\nabla g\) against p vanishes.

Use \(\Sigma\) for summation over all N chord pairs and integration over the true joint prefixes. Keep \(L,Z_2,\lambda=2/25\) of SEED44b (1), and set
\[
 B(u)=\Sigma R_u Z_2,\quad B_\infty=\Sigma\mathsf QZ_2,\quad
 S_\theta(u)=\Sigma\mathcal K_u(L-\lambda\theta Z_2).
\]
The notation for a density acting on a function includes integration over \(dw\,dv\). Use \(0<\tau<U,\ U\ge2,\ h=\theta(\tau)=1/2,\ \omega=\theta(U)\in(0,h)\) as in SEED46. Define
\[
 T=L-\lambda h Z_2,\qquad
 A(u)=\Sigma\ddot R_u T=-\Sigma\dot{\mathcal K}_u T.
\]
In particular the sign of each term in (1) reverses in A. With \(d=U-\tau\), the exact finite-range cost in SEED46 (4) is
\[
 \boxed{J_{\tau,U}=d S_h(U)-\lambda(h-\omega)B(U)
                              +\int_\tau^U(u-\tau) A(u)\,du .}      \tag{2}
\]
To see this, \(B'=-\Sigma\mathcal K_u Z_2\) implies
\(S_{\theta(u)}+\lambda\theta'B=S_h+\lambda[(\theta-h)B]'\).
The derivative integrates to the boundary term and \(S_h'=-A\). This accounts for both product derivatives that would arise on differentiating the allocated integrand. No assumption on the sign of the marginal log Hessian enters.

Take
\[
 C_U=\begin{cases}
       14^3\,8^4,&2\le U<20,\\
       \min\{14^3\,8^4,2^{16}/\beta\},&U\ge20 ,
     \end{cases}
 \quad
 G_U=C_U^4 m^2 e^{-24U}\min\{N,290+207360 I(X;Z)\}.
\]
One can use \(I(X;Z)\le21N_X\) here. By SEED46 §§3–4 and SEED46b (7) we have \(\Gamma(U)\le G_U\), and (3) of SEED46 bounds \(S_h(U)^2\le3 B(U)G_U\). Thus
\[
           d S_h(U)-\lambda(h-\omega)B(U)
                 \le\frac{3d^2 G_U}{4\lambda(h-\omega)}.            \tag{3}
\]
The contribution after U including its allocation costs at most \(G_U/(192\lambda\omega)\). Both can be made small using \(U=O(1+\log m+\log(1/\eta))\) for fixed \(\omega\) and \(\tau\le1\). The exact term in (2) remains usable.

### 2. Time scores of the heat channel

We give a derivative bound for any raw separator law at these pins, with all conditioning events before heat fixed independently of the time parameter. For the product heat kernel \(k_u\) on m links, the gradient score in an invariant orthonormal frame, under its own kernel, satisfies
\[
 E\exp\langle v,\nabla\log k_u\rangle
                            \le e^{|v|^2/(2u)} .                   \tag{4}
\]
Here and below a reversal of every score component has the same bound. For a proof take a positive smooth function f and the heat semigroup \(P_u\). Interpolation of \(x\log x\) gives
\[
 P_u(f\log f)-P_u f\log P_u f
     =\frac12\int_0^u P_{u-r}
             \left(\frac{|\nabla P_r f|^2}{P_r f}\right)\,dr
     \ge\frac u2\frac{|\nabla P_u f|^2}{P_u f}.
\]
The last step uses commutation of any fixed invariant frame with heat and weighted Cauchy–Schwarz. At identity normalize \(P_u f=1\). Differentiating the convolution there gives the tilted mean of the kernel score up to sign and choice of invariant frame. Both left and right versions follow by the central kernel. Apply the inequality to f proportional to the exponential of the linear score and complete the square in this mean. This proves (4) without dimension dependence.

Split the heat increment into two independent increments of time \(u/2\). Its time score is the conditional mean of **half the dot product** of two independent frame scores given the product of the increments. Indeed apply \(\Delta/2\) to the first factor in
\(\int k_{u/2}(x) k_{u/2}(x^{-1}z)\,dx\).
Integrating by parts in \(x\exp(tE_i)\) changes the derivative of the second argument to the negative derivative along \(\exp(tE_i)x^{-1}z\). This cancels the integration sign. Applying (4) conditionally on the first score and then integrating a standard Gaussian to linearize its squared norm gives
\[
       E\exp(\xi\,\partial_u\log k_u)
                     \le(1-\xi^2/u^2)^{-3m/2},\qquad |\xi|<u .      \tag{5}
\]
In detail the first bound on the dot product is \(E e^{\xi^2|V|^2/(4u)}\) for first score V. Write the exponential as \(E_G e^{\xi G\cdot V/\sqrt{2u}}\); the second application of (4) gives (5).

For \(x>0\) the two-sided tail above \((\sqrt{6mx}+x)/u\) is at most \(2e^{-x}\). Use \(-\log(1-y^2)\le y^2/(1-|y|)\) and take \(|\xi|/u=\sqrt{2x/(3m)}/(1+\sqrt{2x/(3m)})\). Thus for every real \(p\ge1\),
\[
       \|\partial_u\log k_u\|_{L^p(k_u)}
                    \le 8(\sqrt{mp}+p)/u .                         \tag{6}
\]
For example integrate the tail at integer \(r=\lceil p\rceil\) using twice the corresponding moment bound for \(\sqrt{6m E}+E\) with E unit exponential. Use \(\|E\|_r\le r,\ \|\sqrt E\|_r\le\sqrt r\) and \(r\le2p\).

If g is any mixture of translates of \(k_u\) with fixed mixing law, then for each \(j\ge1\)
\[
  \left\|\frac{\partial_u^j g}{j!\,g}\right\|_{L^p(g)}
               \le\left[\frac{8\mathrm e(\sqrt{mp}+p)}{u}\right]^j .
                                                                    \tag{7}
\]
Split time into j intervals of length \(u/j\) and apply the heat generator once on each factor. These are derivatives with respect to each factor's own duration. Commutation of the generator through convolution yields the full j-th derivative without a power of \(1/j\). Dividing by g gives a conditional mean of the product of the j time scores. Use Jensen, independence of the increments, (6), and \(j!\ge(j/\mathrm e)^j\). A joint density with additional unheated arguments works by conditioning on those arguments and then averaging.

### 3. One normalized signed quantity

At fixed H,K put \(f=pa,\ g=pb\). Now p is a density again. For each of \(j=f,g,p\) let \(s_j=\dot j/j,\ t_j=\ddot j/j\). Then (1) with its test has a second expression
\[
 A(u)=\Sigma\int p a b\, T\,\mathcal D\,dz\,dw\,dv,\qquad
 \mathcal D=t_f+t_g-t_p+2(s_f-s_p)(s_g-s_p).                       \tag{8}
\]
This follows by differentiating \(fg/p\) twice. The three marginals of the probability \(pab\) on \((z,w),(z,v),z\) are exactly \(f,g,p\). In particular the p in the denominator is the common posterior averaged at **both** prefixes. The functions \(a,b\) still use independent endpoint draws at this z. Replacing them by a joint draw conditional on a noisy separator would change (8).

For any integer \(l\ge1\),
\[
 \left\|\partial_u^l R_u/l!\right\|_1
                     \le [24\mathrm e(\sqrt{ml}+l)/u]^l .          \tag{9}
\]
To prove this, use the coefficient of order l in the product of the normalized expansions of f and g times the reciprocal normalized expansion of p. Only the finite jet through order l is used. It is legitimate since at positive time the densities are smooth and p is strictly positive on the compact product. The absolute term count is at most the coefficient of \(x^l\) in
\((1-x)^{-2}/(1-x/(1-x))\), namely \(2^{l+1}-1\le3^l\). For a term containing factors of positive orders \(j_i\) summing to l, integrate against \(pab\) with Hölder exponents \(l/j_i\). Each factor is controlled by (7) in the correct marginal. This gives the right side after summing. The growth of this estimate with l need not imply convergence of an infinite Taylor series.

### 4. A finite signed inequality

Take \(0<\eta<1\), \(J=\lceil\log_2(U/\tau)\rceil\). For an integer \(q\ge1\) put \(C_q=24\mathrm e(\sqrt{m(q+2)}+q+2)\). Choose q so that
\[
              15 NJ(q+1)(q+2) C_q^2\,2^{-q}\le\eta .               \tag{10}
\]
Partition \([\tau,U]\) into the J intervals with left endpoints \(b=2^i\tau,\ 0\le i<J\), ending at \(\min(2b,U)\). Divide each into \(\lceil C_q\rceil\) equal cells. On each cell use the ordinary positive Gauss–Legendre rule with \(\lceil(q+1)/2\rceil\) nodes and weights for Lebesgue measure. Denote the combined nodes and weights by \(u_i,w_i\) and put
\[
                    \mathcal A=\sum_i w_i(u_i-\tau) A(u_i).
\]
Then
\[
              \left|\mathcal A-\int_\tau^U(u-\tau)A(u)\,du\right|
                            \le\eta .                               \tag{11}
\]
Indeed by (9) and \(|T|\le9/2\), Taylor expansion of A at the cell midpoint through degree \(q-1\) has remainder bounded throughout the cell by
\(5N(q+1)(q+2)(C_q/b)^2\,2^{-q}\).
The distance is at most \(b/(2C_q)\) and the time is at least b. The rule integrates the polynomial times \(u-\tau\) exactly. By positivity the total error for each dyadic interval costs at most twice that bound times
\(\int_b^{2b}(u-\tau)\,du\le3b^2/2\). This proves (11). The least acceptable q is \(O(\log(2NJm/\eta))\) since the factors other than \(2^{-q}\) grow only polynomially in q. This yields the stated node count.

Combining (2), (3), (11) and SEED46 (4), one sufficient first-mask inequality is
\[
 \boxed{\frac{283}{220}\Delta_n+\frac{64}{55}
  \left[
     42(135/2)m\beta^2\tau^2-\lambda B_\infty+
     \mathcal A+\eta+
     G_U\left(\frac{3d^2}{4\lambda(h-\omega)}+
                               \frac1{192\lambda\omega}\right)
  \right]\le p_n(2\epsilon-\epsilon^2).}                            \tag{12}
\]
Here \(p_n=(1-1/n)^n,\ \epsilon=1/150000\) and \(\Delta_n\) is the hit clipping error in SEED42b. For example set \(\omega=1/4,\ \eta=10^{-7}\), take \(\tau=\sqrt{\eta/(2835m)}/\beta\) and increase U until the last term inside the bracket is at most \(\eta\). Then \(\Delta_n\le10^{-6}\) and \(\mathcal A-\lambda B_\infty\le10^{-6}\) suffice. The latter is a **remaining signed input**. A proof may also use the exact terminal value of (2). No inequality here discards one term of the Hessian bracket in isolation.

## Not done / not checked

**GAP:** The estimates control time quadrature and the two omitted intervals. They do not make the signed node values small. The number of histories, conditional integrals and cost of producing their values are outside the node bound. At fixed physical width take \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the issued outer index and then the same outer returns. No later-mask or continuum claim is made.

## Resume here

In (8) each time derivative can use an independent heat bridge conditioned on its own unheated readings. Seek a signed estimate of the combined conditional terms using the Wilson dependence of the arms on the middle. Control examples should keep all three skin marginals and the actual hit-test formula so that changes in the opposite-arm dependence can be identified.
