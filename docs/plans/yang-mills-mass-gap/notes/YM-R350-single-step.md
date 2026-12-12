# YM-R350 | Fifth moments of periodic rectangle chords without a logarithmic loss

## Result

Take the ordinary fundamental \(SU(2)\) Wilson law with probability Haar, unit quaternions, elementary price \(1-\operatorname{Re}U_p\) and coupling \(t\) on a four-dimensional periodic lattice with integer periods \(b\le N_i\le2b\). Assume \(b_*\le b\le\sqrt t\), with sufficiently large fixed \(b_*\), and \(t\) sufficiently large. For a fixed straight rectangle on the periodic lift, with integer side lengths \(r,\ell\ge1\) up to their respective periods, put \(R=\max(r,\ell)\). We propose the uniform estimate
\[
         \boxed{\displaystyle
        \big\||U_{\partial\mathcal R}-1|\big\|_{L^5(\Pr_t)}
                        \le C\,\frac{R^{29/30}}{\sqrt t}.}          \tag{1}
\]
Both sides may wrap. This is a moment estimate under the original periodic law at deterministic positions. It does not give a maximum over the lattice at the single-rectangle cost.

The two ingredients are a shift of just one crossing without deleting any endpoint rotations, and a doubling estimate for time increments of an equivariant observable. Smearing the transverse path as in YM-R347 then gives the strict exponent gain below one. This gain permits summation in a normalized fifth norm.

## Labels

**conjectured**. Paper argument using the Gaussian midpoint factorization and ordered product estimates of YM-R338, the path family of YM-R347 and the width-one tail of YM-R330. The cyclic trace with one marked factor and the conditional doubling argument are given below. No numerical or formal verification or physical mass-gap conclusion.

## Evidence

### 1. Setting and one marked crossing

Call one axis time, with period \(n\). On the transverse link space \(\mathcal X\) use product probability Haar \(dX\), magnetic action \(M\) equal to the sum over transverse faces, and the simultaneous site action \((g\cdot X)_{uv}=g_u X_{uv}g_v^{-1}\). Let \(P\) be its orthogonal averaging projection on \(L^2(\mathcal X,dX)\). With \(E\) positive transverse links and ambient space \(\mathbb R^{4E}\), put
\[
 \begin{aligned}
  K(X,Y)&=\exp[-t(M(X)+M(Y))/2-t\|X-Y\|^2/2],\\
  F(Z,X)&=(2t/\pi)^E \exp[-t\|X-Z\|^2-t M(X)/2].
 \end{aligned}
\]
Thus \(K=F^*F\) using Lebesgue measure for the intermediate \(Z\). This positive trace-class operator commutes with \(P\). Trivialize the first \(n-1\) temporal crossings as in YM-R338 Section 1. The law of \(Y_0,\ldots,Y_{n-1},Q\) has cyclic density proportional to \(\prod_{j=0}^{n-1}K(Y_j,Y_{j+1})\), where \(Y_n=Q\cdot Y_0\) and \(Q\) is a transverse site field integrated with probability Haar. The normalization is \(Z_0={\rm Tr}(K^nP)>0\). In general the closing rotation is correlated with the fields.

Let \(f\) be a smooth real function of the ambient array with
\[
             \sup\|\nabla f\|^2\le A_1,\qquad
                          \sup\|f''\|_{\rm HS}\le A_2 .
\]
For \(G\) a standard real Gaussian array, put
\[
 B_f(X,Y)=\mathbb E_G\langle\nabla f((X+Y)/2+G/(2\sqrt t)),X-Y\rangle.
\]
Then for any crossing \(0\le j<n\),
\[
 \boxed{\displaystyle
   \mathbb E_t e^{s B_f(Y_j,Y_{j+1})}
      \le \exp\!\left(C s^2(A_1/t+A_2^2/t^2)\right)
                                  \qquad(|s|A_2/t\le1).}           \tag{2}
\]
No invariance of \(f\) is required in (2).

Indeed use the two unitary changes of the midpoint space in YM-R338 Section 2 with maps \(Z\mapsto Z\pm h\nabla f(Z)\), \(h=s/(2t)\), including the positive square roots of their Jacobians. These are global diffeomorphisms because \(|h|\sup\|f''\|_{\rm op}\le1/2\). Write the corresponding unitary operators as \(A_\pm\), and \(K_s=(A_+F)^*(A_-F)\). The argument of YM-R338 (7) gives the pointwise lower bound
\[
 K_s(X,Y)\ge K(X,Y)
           \exp\!\left(s B_f(X,Y)-C s^2(A_1/t+A_2^2/t^2)\right).
\]
In fact the exponent shift at a fixed midpoint is \(s\langle\nabla f,X-Y\rangle-s^2\|\nabla f\|^2/(2t)\), and the Jacobian product is \(\sqrt{\det(I-h^2(f'')^2)}\ge e^{-h^2 A_2^2}\). Jensen gives the displayed bound for either sign. The shifted kernel is pointwise positive.

On the full Hilbert space, polar decomposition of \(F\) gives \(K_s=K^{1/2} C_s K^{1/2}\) with \(\|C_s\|_{\rm op}\le1\). For just one marked crossing the new cyclic integral is
\[
 \begin{aligned}
 Z_s(j)&={\rm Tr}(K^j K_s K^{n-1-j} P)
        ={\rm Tr}(K_s K^{n-1}P)\\
       &={\rm Tr}(C_s K^n P)\le {\rm Tr}(K^nP)=Z_0 .              \tag{3}
 \end{aligned}
\]
Use cyclicity and \([K,P]=0\). The operator \(K^nP\) is positive, so the absolute trace with a contraction is bounded by its trace. All displayed products with two square roots are trace class by the Hilbert–Schmidt product bound. For \(j=n-1\), the shifted kernel occurs as \(K_sP\), evaluated by integrating \(K_s(Y_{n-1},Q\cdot Y_0)\) over \(Q\). This is exactly the marked scalar crossing, including when \(s<0\). The other powers can be cycled past the trace without commuting \(K_s\) with \(P\). The kernel trace formulas follow by the Hilbert–Schmidt product identity, using the two factors \(A_\pm F\) directly if there is only one crossing. Multiplying the scalar lower bound by the other positive factors and using (3) proves (2). The argument does not move several marked factors through the same projection.

In particular, if \(\sigma^2=A_1/t+A_2^2/t^2>0\), then at \(|s|=\sigma^{-1}\) the condition in (2) holds. The two exponential moments imply
\[
                         \|B_f(Y_j,Y_{j+1})\|_5\le C\sigma .        \tag{4}
\]
For \(\sigma=0\) this is immediate. In this note norms of random vectors use the Euclidean length before taking the indicated probability norm.

### 2. Endpoint differences for one crossing

First take a straight transverse path of \(r\) distinct positive links, up to and including a full period. Write \(H\) for its ordered quaternion product. We also need a second observable for \(r\) strictly less than its period. Fix \(R\) with \(r\le R\le2b\), let \(D=\lceil R^{1/3}\rceil\), and form \(\overline H=D^{-2}\sum_{u,v=1}^D H_{uv}\) using the paths of YM-R347 Section 1. These go out in the two remaining transverse directions by \(u,v\), follow the \(r\) parallel links and return by the reversed connectors. For large \(b_*\) both offset lengths are strictly below the remaining periods. The distinct endpoints ensure no underlying positive link is repeated within any one such path.

For these observables we claim the following bounds. Only the case \(j=0\) will be needed in Section 3.
\[
 \begin{aligned}
 \|H(Y_j)-H(Y_{j+1})\|_5&\le C\sqrt{r/t},\\
 \|\overline H(Y_j)-\overline H(Y_{j+1})\|_5
                                      &\le C R^{1/6}/\sqrt t .     \tag{5}
 \end{aligned}
\]
For a signed scalar component extend each positive link by \(p(z)=2z/(1+|z|^2)\), each reversed link by the quaternion conjugate of \(p(z)\). This is the smooth extension in YM-R338 and YM-R347. For the first case (2) holds with \(A_1=C r,\ A_2=C r\). For the second take \(A_1=C R^{1/3},\ A_2=C R\) by YM-R347 (6), since the long runs are disjoint and the connectors cost \(O(D)\) by convexity. These estimates require only \(R\le2b\) and the nonrepetition conditions. Since \(R^{5/3}\le C t\), (4) gives the orders in (5) for the respective \(B_f\).

At the closing crossing and for reversed runs the chord comparison uses the same original law, with the closing transport retained and with simultaneous quaternion inversion preserving length. We detail the error from replacing \(B_f\) by \(f(X)-f(Y)\) for \(X=Y_j,\ Y=Y_{j+1}\), at the present larger sizes. Put \(s_0=\sqrt{(\log t)/t}\). By YM-R330 (3) for the deterministic list of all width-one rectangles, except on an event of probability at most \(t^{-50}\), every straight subpath difference in this crossing has length at most \(C\sqrt q\,s_0\) when the subpath contains \(q\) links. Indeed that difference is a width-one chord even at the closing crossing. The list size is polynomial in \(t\). Use \(R=r\) in this paragraph for the straight case. For each single path in either construction, of length \(m\le C R\), write \(X_i,Y_i\) for its oriented link entries, and put
\[
 D_i=X_i-Y_i,\quad D_*=\sum_i|D_i|,\quad
              \Delta=\max_I \left|\prod_{i\in I}X_i-\prod_{i\in I}Y_i\right|
\]
over consecutive subintervals. Each subinterval consists of at most five straight pieces. The triangle inequality and the unit face bounds give
\[
 \Delta\le C\sqrt R\,s_0,\qquad D_*\le C R s_0,\qquad
                          \sum_i |D_i|^2\le C R s_0^2 .
\]
Although \(D_*\) need not be at most one, we have \(\Delta D_*=O(R^{3/2}s_0^2)=o(1)\) and \(\sum_i|D_i|^2=o(1)\) uniformly for \(R\le2\sqrt t\). Choose \(t\) large enough in terms of the YM-R330 constants that \(\Delta D_*\le2\) and \(\sum_i|D_i|^2\le1\). These are the two small quantities needed in YM-R338 Section 4.

Explicitly, set \(A_i=(X_i+Y_i)/2\), \(C_I=\prod_I X_i-\prod_I Y_i\) and \(L_I=\sum_{j\in I}A_{I_{<j}}D_j A_{I_{>j}}\) where \(A_J\) denotes the ordered product on \(J\). Identity (11) of that note is
\[
             C_I-L_I=\tfrac14\sum_{j\in I} C_{I_{<j}}D_j L_{I_{>j}}.
\]
It gives \(\max_I|L_I|\le\Delta/(1-\Delta D_*/4)\le2\Delta\), and the error is at most \(D_*\Delta^2/2\). The deterministic derivative of the smooth product at the midpoint is \(L_{\{1,\ldots,m\}}\prod_i(1-|D_i|^2/8)^{-1}\) since \(A_i\cdot D_i=0\). The product factor differs from one by at most \(C\sum_i|D_i|^2\). Finally the Gaussian midpoint changes each undifferentiated entry in expectation by at most \(C/t\) and each derivative in direction \(D_i\) by at most \(C|D_i|/t\) using bounded second and third derivatives of \(p\). The entries factor in expectation because the underlying links in that one path are distinct. Conjugation on a reversed edge is orthogonal and preserves the Gaussian law. Telescoping costs at most \(C m D_*/t\) in the derivative. With \(|L_I|\le D_*\) these bounds prove, for any component of that path,
\[
 |B_f(X,Y)-f(X)+f(Y)|\le
             C D_*\left(\Delta^2+\sum_i |D_i|^2+m/t\right)
                                         \le C R^2 s_0^3 .
\]
Linearity and the triangle inequality extend this to the averaged path without any assumption on independence between paths. In both cases \(R^2 s_0^3\le C R^{1/6}/\sqrt t\) since \(R^{11/6}(\log t)^{3/2}/t\to0\) uniformly for \(R\le2\sqrt t\). In the straight case \(r^{1/6}\le\sqrt r\). On the exceptional event the actual component difference is bounded by two, so its contribution to its fifth norm is at most \(2t^{-10}\). Explicitly, on the whole probability space, for \(\mathcal E\) the stated width-one event,
\[
   |f(X)-f(Y)|\le |B_f(X,Y)|+C R^2s_0^3+2{\bf1}_{\mathcal E^c}.
\]
Use (4) on the whole probability space and add these errors. Summing the four components gives (5).

### 3. Conditional doubling through a full period

Let \(H_*\) be a bounded vector observable on the transverse layer such that simultaneous site rotation preserves \(|H_*(X)-H_*(Y)|\). Both paths in (5) have this property by their common endpoint transformation, including conjugation if the endpoints coincide. Define
\[
                 d_p(h)=\|H_*(Y_0)-H_*(Y_h)\|_p,\qquad 0\le h\le n.
\]
An increment from \(j\) to \(j+h\le n\) has the same \(L^p\) norm as the one from zero to \(h\). To see this, trivialize the original time links starting at layer \(j\). The previous frame differs by one common site rotation on both endpoints of that increment, including \(j+h=n\). The rotated difference has the same length. Time translation of the original periodic law now gives the assertion.

Fix \(h\ge1,\ 2h\le n\), and abbreviate \(X=Y_0,\ B=Y_h,\ Z=Y_{2h}\). We claim that given \(B\) and a suitable additional variable, \(X,Z\) are identically distributed and independent. If \(m=n-2h>0\), the joint measure is proportional to
\[
               K^h(X,B)K^h(B,Z)(K^m P)(Z,X)\,dX\,dB\,dZ .
\]
The kernel \(K^mP\) has a factorization \(T^*T\) with a nonnegative scalar kernel for \(T\). For \(m=2j>0\) take \(T=K^j P\). For \(m=2j+1\) take \(T=F K^j P\), with the nonnegative Gaussian factor of Section 1, also for \(j=0\). These factorizations use \([P,K]=0\), \(P^2=P=P^*\) and symmetry of \(K\). Insert the intermediate variable \(V\) of this factorization, with Haar layer measure in the even case and Lebesgue measure on the ambient real link array in the odd case. The kernels are positive and the total mass is finite by the factorization and Tonelli, so the conditional densities exist almost everywhere. Given \(B,V\), each of \(X,Z\) has density proportional to \(K^h(B,\cdot)\,T(V,\cdot)\), and the conditional law is the product, by the displayed joint measure. The construction uses the actual tilted distribution of \(B,V\).

If \(m=0\), the remaining kernel is the Haar orbit transition \(P\), which may be singular. Before weighting by the two \(K^h\)'s the pair \((X,Z)\) has the law of \((V,Q\cdot V)\) for Haar layer \(V\) and independent Haar rotation \(Q\). Equivalently use \((Q_1\cdot V,Q_2\cdot V)\) with two independent Haar rotations independent of \(V\). This follows by the change of variables to \(X=Q_1\cdot V,\ Q=Q_2 Q_1^{-1}\) and invariance of Haar layer measure. Given \(B,V\), weighting by \(K^h(X,B)K^h(B,Z)\) again gives the product of two copies of the same weighted orbit law. Thus the conditional assertion includes \(2h=n\) with no invertibility or free-action requirement.

Here is the numerical inequality used on each conditional law. For independent identically distributed bounded vectors \(U,V'\) in a finite real Euclidean space and \(p\ge3\),
\[
      \mathbb E |U-V'|^p\le 2^{p-1}\mathbb E |U-a|^p
                          \qquad\text{for every deterministic }a.  \tag{6}
\]
Choose a minimizer \(c\) of the right-hand moment, which exists by continuity and coercivity. For \(\varphi(u)=|u|^{p-2}u\) we have \(\mathbb E\varphi(U-c)=0\). For any two vectors \(u,v\),
\[
 \begin{aligned}
 \langle\varphi(u)-\varphi(v),u-v\rangle
   &=\tfrac12(|u|^{p-2}+|v|^{p-2})|u-v|^2\\
   &\quad+\tfrac12(|u|^{p-2}-|v|^{p-2})(|u|^2-|v|^2)\\
   &\ge 2^{2-p}|u-v|^p .
 \end{aligned}
\]
Use convexity of \(s^{p-2}\) for \(s\ge0\) in the first term and nonnegativity of the second. Taking \(u=U-c,\ v=V'-c\) and expectations removes the cross terms by independence and the first-order condition. The result is \(2^{2-p}\mathbb E|U-V'|^p\le2\mathbb E|U-c|^p\), proving (6). This argument uses the real inner product on quaternion coordinates. It makes no order comparison of quaternions.

Apply (6) to the two conditional values \(H_*(X),H_*(Z)\) with \(a=H_*(B)\). The minimizer in the proof is chosen for each conditional law with \(B,V\) fixed. The inequality itself holds with every deterministic center on that law. Integration over the conditioning variables gives
\[
             d_p(2h)^p\le 2^{p-1}d_p(h)^p.
\]
The two increments may still be dependent in the original law. Iterating at powers of two and writing an arbitrary \(1\le h\le n\) as a sum of distinct powers of two gives
\[
               d_p(h)\le C_p h^{1-1/p} d_p(1).                    \tag{7}
\]
Indeed sum successive increments in the same temporal frame, use the triangle inequality in the probability norm and the equality of translated increment norms, then sum the geometric series in the powers \(2^{j(1-1/p)}\).

### 4. Combining the two directions

For the straight path, apply (7) at \(p=5\) to bound \(d_5(\ell)\) by \(C\ell^{4/5}d_5(1)\), then (5) at \(j=0\) to bound \(d_5(1)\) by \(C\sqrt{r/t}\). Thus for every \(1\le r\le N_{\rm path},\ 1\le\ell\le N_{\rm time}\), with no ordering,
\[
            \|d(r,\ell)\|_5\le C\sqrt r\,\ell^{4/5}/\sqrt t .       \tag{8}
\]
Here \(d(r,\ell)\) is the chord. The identity with the path difference follows from trivializing the \(\ell\)-axis, retaining the closing transport if it winds. Both sides can have full length.

For \(r\) strictly shorter than its period use the averaged path in (5) and (7) with \(R=\max(r,\ell)\). The resulting fifth norm of its endpoint difference is at most
\[
                   C R^{1/6}\ell^{4/5}/\sqrt t
                                  \le C R^{29/30}/\sqrt t .
\]
The price of replacing the straight path at either endpoint by the average is at most
\[
             C\sqrt r\, D^{4/5}/\sqrt t
                                     \le C' R^{23/30}/\sqrt t .
\]
For this, each offset path differs from the original by the sum of two chord bounds for the rectangles of sides \(r,u\) and \(r,v\), by moving first in one axis and then in the other. Use (8) with the common original run of length \(r<N_{\rm path}\) as path and those offset axes as time in the **same** original periodic probability. At the endpoint layers all common frame rotations cancel from the lengths. The triangle inequality for the average and then for the three differences proves (1) for these paths. For \(r\) equal to its period, split into two positive straight pieces of lengths \(\lfloor r/2\rfloor,\lceil r/2\rceil\) while retaining \(\ell\). Telescope the two products in the temporal frame. Each smaller rectangle has maximum side at most \(R\) and now has distinct transverse endpoints. This gives (1) also when both sides close.

## Not done / not checked

GAP: Independent checks of the one-factor comparison, the conditional distributions at \(2h=n\), and the estimate of the deterministic error on the enlarged range are needed. The moment bound does not give a small maximum over all placements without charging the size of the list. There is no control here of an arbitrary conditioned exterior or of a physical Wilson trace at large spatial volume.

## Resume here

Check (3) when the marked step is the closing one, the smallness of \(\Delta D_*\) in Section 2 and the sign-free vector inequality (6). For chart coverage, keep the dyadic estimates in normalized fifth norms before paying for any worst cell.
