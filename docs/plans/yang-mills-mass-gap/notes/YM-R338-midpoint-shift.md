# YM-R338 | A midpoint Gaussian shift for Wilson rectangles of arbitrary width

## Result

Consider the ordinary periodic fundamental \(SU(2)\) Wilson law in four dimensions with arbitrary positive integer periods, probability Haar on every positive link and price \(1-\operatorname{Re}U_p=|U_p-1|^2/2\) per elementary face. Use unit quaternions and the standard positively based list of cells even for periods one and two. Let \(t>0\) be the common coupling.

Fix a straight coordinate rectangle on the periodic lift. Each side has positive integer length at most its own period, with equality allowed. Write \(r\le\ell\) for the two lengths, in increasing order, and \(d=|U_{\partial\mathcal R}-1|\) for the boundary chord. We propose absolute constants \(c,C>0\) such that
\[
 \boxed{\displaystyle
       \Pr_t\{d>u\}\le C(1+t)^3
                   \exp\!\left(-\,\frac{c t u^2}{r\ell}\right)
             \qquad(u\ge0).}                                      \tag{1}
\]
In particular \(\|\sqrt t\,d\|_q\le C\sqrt{r\ell(\log(2+t)+q)}\) for every \(q\ge1\). On a deterministic list of \(m\ge1\) such rectangles in one box, with failure probability at most \(\delta\in(0,1)\), all satisfy
\[
              d_i\le C\sqrt{\frac{r_i\ell_i}{t}
                               \log\frac{C m(1+t)^3}{\delta}} .    \tag{2}
\]
The estimate is for the original law at the original coupling. The exponent uses the area. There is a logarithmic loss in the moment consequence. In particular (1) alone does not give a second moment bounded by a constant times area divided by \(t\).

## Labels

**conjectured**. Paper argument using the temporal gauge, partial projection comparison and width-one tail of YM-R330. Fourier positivity in the proof of that input is used only for straight strips. The new midpoint construction acts on an ambient Gaussian factorization for the product of several links. No simulation, formal replay or physical gap assertion.

## Evidence

### 1. The long direction and the transverse path

Choose the longer side as time, of period \(n\ge\ell\). By translation, changing the starting point on the boundary and reversing it when necessary, use positive directions starting at time zero. These choices preserve the chord. Let \(\mathcal X\) be the configurations of the \(E\) positive links on the transverse three-torus. Use transverse probability Haar \(dX\), the embedding into \(\mathbb R^{4E}\), and magnetic price \(M(X)\) equal to the sum over transverse elementary faces. The action of a transverse site field is
\[
                  (g\cdot X)_{uv}=g_u X_{uv}g_v^{-1}.
\]
List the \(r\) consecutive positive transverse links of the short side as \(e_1,\ldots,e_r\), starting at \(x\) and ending at \(y\). The links are distinct even when \(x=y\). Define the ordered product \(H(X)=X_{e_1}\cdots X_{e_r}\).

As in YM-R330 Section 1, integrate in the coordinates \(Y_j=P_j\cdot X_j\) for \(0\le j<n\), \(P_0=1,\ P_{j+1}=P_j G_j\), with \(G_j\) the original forward time links and \(X_j\) the spatial layers. Set \(Q=P_n,\ Y_n=Q\cdot Y_0\). The intermediate \(P_j\)'s disappear and integrate to one by Haar invariance. The cyclic density on \(Y_0,\ldots,Y_{n-1},Q\) with respect to product probability Haar is proportional to
\[
 \prod_{j=0}^{n-1}K(Y_j,Y_{j+1}),\qquad
 K(X,Y)=e^{-t(M(X)+M(Y))/2-t\|X-Y\|^2/2}.
\]
The closing transport \(Q\) is integrated, with a generally nonconstant posterior density. The observable satisfies
\[
                        d=|H(Y_0)-H(Y_\ell)|.                       \tag{3}
\]
Indeed the long sides multiply to the temporal transports at the two endpoints. Left and right unit multiplications preserve the norm. The formula also holds at \(\ell=n\), with the full \(Q\) on the last path.

More generally for each crossing \(j\), take \(X=Y_j,\ Y=Y_{j+1}\). For any consecutive subinterval \(I\subset\{1,\ldots,r\}\), in path order, the quantity
\[
                 \left|\prod_{i\in I}X_{e_i}
                          -\prod_{i\in I}Y_{e_i}\right|             \tag{4}
\]
is the chord of a width-one rectangle of spatial length \(|I|\) and time length one. This is true also for \(j=n-1\), since \(P_{j+1}=P_jG_j\) still holds at the closing crossing. These are ordinary Wilson observables to which YM-R330 applies with the long direction chosen along the spatial path.

### 2. Unitary changes in the Gaussian midpoint

Fix one real component of a quaternion, allowing either overall sign. On the ambient space set
\[
 p(z)=\frac{2z}{1+|z|^2}\quad(z\in\mathbb R^4),\qquad
 f(Z)=\text{the chosen signed component of }
                              \prod_{i=1}^r p(Z_{e_i}).
\]
On \(\mathcal X\) this gives the component of \(H\). The smooth extension satisfies \(|p|\le1\), with globally bounded derivatives through order three. Each differentiated rational function is bounded on the unit ball and decays at infinity by comparing the numerator and denominator degrees. In particular
\[
        \|\nabla f\|^2\le C r,\qquad
                \|f''\|_{\rm op}\le\|f''\|_{\rm HS}\le C r.         \tag{5}
\]
Each of the \(r\) gradient blocks and \(r^2\) Hessian blocks has bounded norm by the product rule. All other entries vanish. The constants here are independent of \(E\).

On \(\mathscr H=L^2(\mathcal X,dX)\) factor \(K=F^*F\), where \(F\) maps into \(L^2(\mathbb R^{4E},dZ)\) with kernel
\[
         F(Z,X)=(2t/\pi)^E\,
                 e^{-t\|X-Z\|^2-tM(X)/2} .
\]
In fact \(F\) is Hilbert–Schmidt, and the product \(F(Z,X)F(Z,Y)\) integrates to \(K(X,Y)\) by completing the square. Dividing that product by \(K(X,Y)\) gives precisely the law of
\[
                Z=(X+Y)/2+G/(2\sqrt t),\qquad G\sim N(0,I).
\]
Define a real observable of a crossing by
\[
             B(X,Y)=\mathbb E_G\langle\nabla f(Z),X-Y\rangle .
                                                                    \tag{6}
\]

Let \(s\in\mathbb R,\ |s|r/t\le c_1\) with \(c_1>0\) sufficiently small and put \(h=s/(2t)\). Consider the two maps on the ambient space
\[
 T_\pm(Z)=Z\pm h\nabla f(Z),\qquad
       (A_\pm g)(Z)=\sqrt{\det(I\pm h f''(Z))}\ g(T_\pm Z).
\]
Since \(|h|\|f''\|_{\rm op}\le1/2\), each map has everywhere positive Jacobian and is a global diffeomorphism. For any target \(V\), the inverse equation \(Z=V\mp h\nabla f(Z)\) has a unique solution by contraction, and smoothness follows from the inverse function theorem. The operators \(A_\pm\) are unitary by change of variables. Set
\[
                      K_s=(A_+F)^*(A_-F).
\]
This is a trace-class operator with a strictly positive scalar kernel given by integrating the product of the two real transformed factors. The two factors need not coincide. At a fixed midpoint the ratio of that product to the original product is
\[
 \sqrt{\det(I-h^2 f''(Z)^2)}
 \exp\!\left(s\langle\nabla f(Z),X-Y\rangle
                            -\frac{s^2}{2t}\|\nabla f(Z)\|^2\right).
\]
For the sign, the shift in the \(X\) factor is \(+h\nabla f\) inside \(Z\), while in the \(Y\) factor it is \(-h\nabla f\). Their exponent changes add to \(2th\langle\nabla f,X-Y\rangle-2th^2\|\nabla f\|^2\). The square roots of the two Jacobians cancel the term linear in \(h\) in their log. Their product is at least \(\exp(-h^2\|f''(Z)\|_{\rm HS}^2)\), using \(\log(1-u)\ge-2u\) for \(0\le u\le1/4\). For \(r\le t\), (5) and Jensen's inequality now give the pointwise lower bound
\[
      K_s(X,Y)\ \ge\ K(X,Y)\exp\big(s B(X,Y)-C_2 s^2 r/t\big).
                                                                    \tag{7}
\]
Indeed the extra Jacobian cost \(C s^2 r^2/t^2\) is bounded by \(C s^2 r/t\). Both signs of \(s\) give the same inequality direction. We will only use (7) when \(r\le t\).

### 3. A trace upper bound for the shifted integral

Let \(P\) average the full transverse site action on \(\mathscr H\), and \(P_*\) average just the rotations outside \(J=\{x,y\}\), the set of distinct endpoints of the path. They are orthogonal projections with \(PP_*=P_*P=P\). The function \(f\) on ambient arrays is invariant under rotations outside \(J\). Indeed \(p\) commutes with every orthogonal rotation of its argument, and the internal left and right factors cancel along the path. This remains true when there is only one endpoint. Since the site action is orthogonal on the ambient space, \(\nabla f\) transforms equivariantly and the determinants of \(DT_\pm\) are invariant. The Gaussian factor intertwines the site actions by the simultaneous invariance of \(F(Z,X)\). Consequently \(K_s\) commutes with \(P_*\), and \(K\) commutes with both projections.

Use bars for restrictions to \(\mathscr H_*=P_*\mathscr H\). For \(F_*=F|_{\mathscr H_*}\) the polar decomposition \(F_*=\mathcal U\overline K^{1/2}\) gives
\[
       \overline K_s=\overline K^{1/2}\mathcal U^*
                   A_+^*A_-\mathcal U\overline K^{1/2}.
\]
The middle operator has norm at most one, with no need for an inverse at zero spectrum. The cyclic integral with the first \(\ell\) crossings replaced by \(K_s\) is
\[
        Z(s)={\rm Tr}(K_s^\ell K^{n-\ell}P)
             ={\rm Tr}_{\mathscr H_*}
                     (\overline K_s^\ell\overline K^{n-\ell}\overline P).
\]
The final projection averages \(Q\) even when the last crossing is shifted. For \(n\ge2\) the kernel trace follows by the Hilbert–Schmidt product identity, with bounded continuous kernels on the compact layer space. Their continuity follows by dominated convergence in the factor integrals, since \(\nabla f\) is bounded at each finite \(r\). For \(n=1\) use the two Hilbert–Schmidt factors \((A_+F)^*\) and \(A_-F P\) directly. The restriction equality holds since \(P\) annihilates the complementary subspace.

All scalar factors are positive, so \(Z(s)\) equals the absolute value of the trace just displayed. Schatten Hölder applied to the \(2n\) square roots with norm-one or contractive intervening factors yields
\[
          0< Z(s)\le{\rm Tr}_{\mathscr H_*}\overline K^n
              ={\rm Tr}(K^nP_*)\le C_3(1+t)^3 Z(0).               \tag{8}
\]
For the last comparison use YM-R330 (9)–(10) in the **unshifted** integral. At most two site rotations in the last crossing are fixed at identity. Given the other variables, the log of the integrand as a function of one such rotation has second derivative at most \(24t\) in absolute value on a unit-speed great circle. There are at most six edge incidences, and a loop at that site may involve both a factor and its inverse. On a ball of radius \((1+12t)^{-1/2}\) around a maximum the integrand is at least \(e^{-1}\) times its maximum. The Haar ball volume is at least \(c(1+t)^{-3/2}\). For two distinct sites write \(I(q_x,q_y)\) for the integrand at fixed remaining variables and \(D=C_1(1+t)^{3/2}\) for the one-site cost in YM-R330. First \(I(1,1)\le D\int I(q_x,1)\,dq_x\). For every \(q_x\) separately use \(I(q_x,1)\le D\int I(q_x,q_y)\,dq_y\), so \(C_3\) may be taken as \(C_1^2\) with \(C_1\ge1\). For coincident sites restore one integral. This proves (8) including \(x=y\).

Multiply the pointwise lower bounds (7) in the cyclic integral and then use (8). Writing \(\mathbb E\) for the original periodic probability in the temporal coordinates, we have
\[
 \boxed{\displaystyle
 \mathbb E\exp\!\left(s\sum_{j=0}^{\ell-1}B(Y_j,Y_{j+1})\right)
       \le C_3(1+t)^3\exp(C_2\ell r s^2/t)
       \quad(r\le t,\ |s|r/t\le c_1).}                             \tag{9}
\]
This step uses the pointwise lower bound before taking the trace. It does not require positivity in the operator order for the shifted kernel.

### 4. Deterministic comparison with the path product

For one pair \(X,Y\), abbreviate \(X_i=X_{e_i},\ Y_i=Y_{e_i}\), and put
\[
 A_i=(X_i+Y_i)/2,\qquad D_i=X_i-Y_i,\qquad
   D_*=\sum_{i=1}^r |D_i|,\qquad
   \Delta=\max_{I}\left|\prod_{i\in I}X_i-\prod_{i\in I}Y_i\right|,
\]
where \(I\) ranges over consecutive subintervals. In particular \(\Delta\le2\). Whenever \(D_*\le1\), we claim
\[
 \big|B(X,Y)-(f(X)-f(Y))\big|
        \le C D_*\left(\Delta^2+\sum_i|D_i|^2+\frac rt\right).       \tag{10}
\]
Two ingredients are needed.

**The ordered product.** For an interval \(I\), denote by \(C_I\) the difference of its two quaternion products, by \(M_I\) their average and by \(A_I\) the ordered product of the \(A_i\) there. For the empty interval these are \(0,1,1\), respectively. Define
\[
                 L_I=\sum_{j\in I} A_{I_{<j}}D_j A_{I_{>j}}
\]
using the prefix and suffix in \(I\). On appending one index \(j\) to an adjacent prefix \(I'\), the product identities are
\[
 C_{I'j}=C_{I'}A_j+M_{I'}D_j,\qquad
 M_{I'j}=M_{I'}A_j+\tfrac14 C_{I'}D_j.
\]
Iterate the first, then insert the second in \(M_{I'}-A_{I'}\). With all factors in their original order this gives
\[
                C_I-L_I=\tfrac14\sum_{j\in I}
                                        C_{I_{<j}}D_j L_{I_{>j}}.
                                                                    \tag{11}
\]
For example, in the double sum with \(j<k\) the middle factors are \(D_j A_{\{j+1,\ldots,k-1\}}D_k\). Summing over \(k>j\) supplies \(L_{I_{>j}}\). Thus with \(L_{\max}=\max_I |L_I|\),
\[
 L_{\max}\le\Delta+\tfrac14\Delta D_* L_{\max},
 \qquad L_{\max}\le2\Delta,\qquad |C_I-L_I|\le\tfrac12 D_*\Delta^2 .
\]
This uses all subintervals and \(D_*\le1\). A bound just by the cube of the total variation \(D_*\) would lose a power of the shorter side in the application.

**The smooth midpoint.** For each \(i\), \(A_i\cdot D_i=0\) and \(|A_i|^2=1-|D_i|^2/4\). Hence
\[
     p(A_i)=c_i A_i,\qquad Dp(A_i)[D_i]=c_i D_i,\qquad
                            c_i=(1-|D_i|^2/8)^{-1}.
\]
The derivative of the product at the deterministic midpoint in direction \(X-Y\) is \((\prod_i c_i)L_{\{1,\ldots,r\}}\), before taking the chosen component. Since \(D_*\le1\), the product of the \(c_i\)'s differs from one by at most \(C\sum_i|D_i|^2\), and \(|L_{\{1,\ldots,r\}}|\le D_*\).

The random midpoint in (6) has independent Gaussian perturbations on the distinct path links. By bounded second and third derivatives of \(p\) and centering,
\[
 \left|\mathbb E_G p(Z_{e_i})-p(A_i)\right|\le C/t,\qquad
 \left|\mathbb E_G Dp(Z_{e_i})[D_i]-Dp(A_i)[D_i]\right|
                                             \le C |D_i|/t .
\]
These estimates use four real coordinates per link. For a differentiated product the expectation factors in path order by independence, since multiplication is bilinear. Every undifferentiated expected factor has norm at most one and a differentiated one has norm at most \(C|D_i|\). Telescoping the difference of the products for a derivative at position \(i\) thus costs at most \(C r |D_i|/t\). Sum over \(i\) and use (11). This proves (10), including every choice of sign of the component.

### 5. The joint event and the crossing sum

Fix a desired failure probability \(0<\delta<1\) and put
\[
                T=\log\frac{C_4(1+t)^3}{\delta},\qquad
                           \rho=\sqrt{\frac{r\ell T}{t}} ,
\]
with an absolute \(C_4\) sufficiently large that \(T\ge1\). If \(\rho\) exceeds a sufficiently small fixed \(\rho_0>0\), the conclusion \(d\le C\rho\) follows from \(d\le2\) by taking \(C\ge2/\rho_0\). We can therefore suppose \(\rho\le\rho_0\le1\). This implies \(r\le t,\ r\ell\le t,\ r^2 T/t\le\rho^2\), using \(r\le\ell\).

Apply YM-R330 (3) to the list (4) for every \(j<\ell\) and every subinterval, including each length-one edge. The list has \(\ell r(r+1)/2\le\ell r^2\le t^2\) entries using \(r\ell\le t\) and \(r\le t\). In each application of the strip estimate the spatial run is the long axis and the time edge is the unit width. Thus the logarithm in that estimate at failure probability \(\delta/2\) is at most \(C T\), with constant independent of all periods. With failure at most \(\delta/2\), on every crossing under consideration,
\[
 \Delta\le C_5\sqrt{r T/t},\qquad
    \max_i |D_i|\le C_5\sqrt{T/t},\qquad
            D_*\le C_5 r\sqrt{T/t}\le C_5\rho .
\]
Choose \(\rho_0\le1/C_5\). On this joint event, (10) gives the uniform bound \(C r^2(T/t)^{3/2}\) per crossing. Since \(f(Y_j)-f(Y_{j+1})\) telescopes, we get
\[
 \left|\sum_{j<\ell}B(Y_j,Y_{j+1})
                         -(f(Y_0)-f(Y_\ell))\right|
       \le C\ell r^2(T/t)^{3/2}
       =C\rho^3\sqrt{r/\ell}\le C\rho .                            \tag{12}
\]
Only the width-one event concerns observed fields. The exponential bound (9) was taken without restricting to that event.

Set \(s=\sqrt{tT/(r\ell)}\). The condition for (9) holds after decreasing \(\rho_0\) to at most \(c_1\), because \(sr/t=\rho/\ell\). For each of the eight signed coordinates of the product use (9) with this positive \(s\). Since \(s\rho=T\) and \(\ell r s^2/t=T\),
\[
 \Pr\!\left\{\sum_{j<\ell}B(Y_j,Y_{j+1})>C_6\rho\right\}
             \le C_3(1+t)^3 e^{-(C_6-C_2)T}\le\delta/16
\]
for \(C_6\ge C_2+1,\ C_4\ge16 C_3\). The signed observables can be defined separately before taking this union. Equivalently one can replace \(s\) by its negative for the opposite component in (9). Intersecting all these events with (12) and using the four real coordinates in (3) yields
\[
                  \Pr_t\{d>C_7\rho\}\le\delta .
\]
Take \(C_4\ge\max(e,16 C_3)\) first. This fixes a uniform \(C_5\) and permits the choice of \(\rho_0\). If the deterministic error in (12) is bounded by \(\kappa'\rho\), take \(C_7\ge 2(C_6+\kappa')\) to combine the four coordinate bounds. In the case \(\rho>\rho_0\) enlarge \(C_7\) as above.

For any \(u\ge0\) substitute \(\delta=C_4(1+t)^3\exp(-t u^2/(C_7^2 r\ell))\) whenever this is less than one, using the trivial probability bound otherwise. This proves (1). A union bound gives (2). For the moment statement, the positive part of \(ctd^2/(r\ell)-\log(C(1+t)^3)\) has tail bounded by \(e^{-z}\) at level \(z>0\). Its square root has \(q\)-th norm at most \(C'\sqrt q\) by integration.

## Not done / not checked

GAP: The partial projection and Gaussian shift comparisons need independent review, especially the use of the closing crossing, the product of the two Jacobians and the ordered remainder (11). The argument uses a single path with distinct edges and the original periodic measure. It does not supply the same estimate after conditioning on an exterior or modifying the joins. A gauge with small links on a larger box, a pressure formula and a physical mass gap are separate questions.

## Resume here

Check (7) for both signs against the exact Gaussian factorization. Verify that the subgroup outside the endpoints fixes the ambient product even when a handle closes. Check (11) before using the width-one bound on the entire list in (12). For a dyadic gauge, (2) allows all coordinate rectangles at once when their count grows polynomially in \(t\).
