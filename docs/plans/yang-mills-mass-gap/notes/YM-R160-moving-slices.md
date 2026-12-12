# YM-R160 | Removing the marginal response on one spatial slice

## Result

One can remove the change of the single-slice probability from an upper test on the Wilson action response. What remains is a derivative of a **ratio of four pinned half-strip integrals**, up to an additive function at each end. There is an exact formula using the mean of this derivative and an upper bound using its second moment. The mean version avoids a loss from rare endpoint combinations. The requisite bound on this remaining dependence is unknown.

## Labels

**conjectured** for these paper calculations, including the transport application of the finite transfer identities. No numerical or kernel claim. The basic transport and four-endpoint calculation originated in a parallel Codex analysis. YM-R13 on replica swap and YM-R28 on boundary covariance use the ratio itself. Here we vary the parameter while transporting both ends.

## Evidence

### 1. Transforming the half-strip kernel

Keep the finite-volume setting of YM-R155. Assume a connected compact matrix gauge group. Let \(b\ge512\) be divisible by four. The spatial slice \(\mathcal S\) is a finite product of copies of the group with probability Haar \(dx\). Set
\[
 A=A_t=T_t^{b/2}/\sqrt{Z_b(t)},\quad
 p(x,y)=A(x,y)^2,\qquad h(x)=\int p(x,y)\,dy .
\]
Use the positive semidefinite transfer of YM-R155. In fact \(4\mid b\) already makes \(A\) a nonnegative operator by the even power of the self-adjoint step. Here the square in \(p\) is **pointwise**. This is the joint density of the two opposite slices, \(h\) their common marginal. All kernels are real, symmetric and strictly positive as functions. At fixed volume they depend smoothly on the slice variables and the bare \(t\) by the finite integral formula. They are bounded away from zero on compact parameter intervals at fixed volume.

At a given parameter take any smooth spatial vector field \(v\) on \(\mathcal S\). Write \(\operatorname{div}\) relative to Haar and use the same field at both ends. The log-density derivatives are
\[
 Y(x,y)=\partial_t\log p+(v_x+v_y)\log p+
             \operatorname{div}v(x)+\operatorname{div}v(y),
 \qquad l(x)=\frac{\partial_t h+\operatorname{div}(hv)}{h}(x).
\]
In this notation \(v_x\) means differentiation along \(v(x)\). Integration over \(y\) gives \(\mathbb E_p[Y\mid x]=l(x)\). Both variables have mean zero.

If \(\Phi_s\) is the local flow of \(v\), change variables in \(A_{t+s}\) by \(\Phi_s\) at both arguments and include the square root of its Haar Jacobian at each. This is unitary conjugation, preserving all traces under consideration. The variation relative to the fixed frame is the commutator \([v+\tfrac12\operatorname{div}v,A]\) on smooth functions. Thus \(K_b'\) is independent of the trial field. At \(s=0\) the derivative of this kernel is \(\dot A_v=AY/2\) pointwise. Thus
\[
 \|\dot A_v\|_{\rm HS}^2=\tfrac14\mathbb E_pY^2,\qquad
 \langle A,\dot A_v\rangle_{\rm HS}=0 .
\]
Since \(P_4=\operatorname{Tr}A^4=e^{-K_b}\), differentiating along this path gives
\[
 |K_b'|\le 4\sqrt{e^{K_b/2}-1}\,\|\dot A_v\|_{\rm HS}.               \tag{1}
\]
Indeed subtract \(A\) from \(A^3/P_4\) in the pairing with \(\dot A_v\) and use YM-R155 (2). Consequently \(|(\Psi(K_b))'|\le\|\dot A_v\|_{\rm HS}\) for \(K_b>0\), with \(\Psi(z)=\arccos(e^{-z/4})\). The integral bound extends across zeros by using \(\Psi(K_b+\epsilon)\) first. At \(v=0\) the squared speed is one quarter of the variance of the conditional mean action at the two cuts, as in YM-R161. We use no asymptotic estimate from that packet.

### 2. Exactly removing the two additive parts

Let \(P\) be conditional expectation from one end to the other on \(L^2(h\,dx)\), so \(P f(x)=\int p(x,y) f(y)\,dy/h(x)\). It is self-adjoint, contractive by Jensen, and positive semidefinite. For bounded real \(f\), the quadratic form equals \(\operatorname{Tr}(M_f A M_f A)\) with \(M_f\) the multiplication operator on \(L^2(dx)\). This is nonnegative since \(A\ge0\) as an operator. For example factor it as the squared Hilbert–Schmidt norm of \(A^{1/2}M_f A^{1/2}\) using that \(A\) is trace class at these powers. Extend by density.

Therefore \(u=(I+P)^{-1}l\) exists with \(\|u\|\le\|l\|\). For
\(R(x,y)=Y(x,y)-u(x)-u(y)\), both conditional expectations of \(R\) vanish. In particular this is orthogonal projection off additive functions, and
\[
   \mathbb E_pY^2=2\langle l,(I+P)^{-1}l\rangle_h+\mathbb E_p R^2 .   \tag{2}
\]
The factor two follows by expanding the square of \(u(x)+u(y)\). At fixed parameter \(p,h\) are positive on compact sets and \(u=l-Pu\) has a smooth version. There are no integrability issues under the products used next.

Draw \((x,y),(z,w)\) independently from \(p\). All expectations of a four-variable expression below use \(p(x,y)p(z,w)\,dx\,dy\,dz\,dw\). Put
\[
 \Gamma=Y(x,y)+Y(z,w)-Y(x,w)-Y(z,y),\qquad
 \bar\Gamma(x,y)=\mathbb E[\Gamma\mid x,y].
\]
For the unnormalized half-strip kernel \(B=T_t^{b/2}\),
\[
 \Gamma=2(\partial_t+v_x+v_y+v_z+v_w)
             \log\frac{B(x,y) B(z,w)}{B(x,w) B(z,y)} .              \tag{3}
\]
The normalization and all divergence terms cancel. Since
\(\bar\Gamma=Y(x,y)-f(x)-f(y)\) with \(f(x)=\int Y(x,w)h(w)\,dw\), we have the exact formula
\[
 \mathbb E_p R^2=\inf_{q\in L^2(h)}
              \mathbb E_p[\bar\Gamma(x,y)-q(x)-q(y)]^2.              \tag{4}
\]
The minimizer is \(u-f\). Every trial \(q\) is an upper test. No inverse of an operator on a four-dimensional lattice occurs here.

Alternatively replace each \(Y\) by \(R\) in the four terms of \(\Gamma\). The two original terms are centered and independent. Each is orthogonal to each crossed term by conditioning on the shared endpoint. Thus \(\mathbb E\Gamma^2\ge2\mathbb E_pR^2\), giving
\[
 \|\dot A_v\|_{\rm HS}^2\le \tfrac12\|l\|_h^2+\tfrac18\mathbb E\Gamma^2.   \tag{5}
\]
This identity of orthogonal terms concerns two independent **pairs**, with dependence retained within each pair.

### 3. Existence of a transport on the slice

At fixed \(t\) solve \(\operatorname{div}(hv)=-\partial_t h\). Here is a construction avoiding a quantitative elliptic estimate. Write \(a=\partial_t h\) with Haar mean zero. For each \(g\in\mathcal S\) choose a piecewise smooth path \(g_s\) from one to \(g\) of uniformly bounded speed, measurably in \(g\). Such a choice at fixed volume follows by finitely many translated exponential charts with bounded logarithms, partitioned into Borel sets by the first covering chart. Take a fixed path to each center and then the translated exponential segment. Connectedness is used here.

Let \(X_{g,s}\) be the divergence-free field generating left multiplication by \(\exp(\tau g_s^{-1}g_s')\) at \(\tau=0\). The identity
\[
        \partial_s a(g_s x)
          =\operatorname{div}_x\big(a(g_s x)X_{g,s}(x)\big)
\]
follows by the chain rule and invariance of Haar. Integrate this field over \(0\le s\le1\) and over Haar \(g\). The divergence of the result is \(-a(x)\), since \(\int a(gx)\,dg=0\). Divide by \(h\) to obtain \(v\). At fixed volume the speed bound and compactness permit spatial differentiation under these integrals, and one can use the same paths for all parameters. This yields \(l=0\). Hence \(u=0,\ R=Y\), and the minimizing trial in (4) is \(-f\). This justifies using (4) without a resolvent in the exact transport case. There is **no** claim of a uniform norm bound or computational efficiency for this solution.

For such a choice, the following is a sufficient test at \(b=4LM\) with fixed positive integer \(L\) on frequent regulator pairs:
\[
 \frac12\int_0^\beta
       \|\bar\Gamma_t(x,y)-q_t(x)-q_t(y)\|_{L^2(p_t)}\,dt
                    \le \Psi(1/17).                                  \tag{6}
\]
Allow any measurable trial family with the indicated integrability. By (1), (2), (4) and \(K_b(0)=0\), this implies \(K_b(\beta)\le1/17\). As in YM-R154 §2, frequency means arbitrarily large returned periods each with arbitrarily fine hits, and a uniformly bounded physical length suffices for the six-percent conclusion at a possibly larger fixed integer length. One may instead use the integral of the square root of the right side of (5), for a trial field that leaves a marginal defect. At the optimal trial the left side of (6) is exactly the integral of \(\|Y\|_p/2\). The sufficient bound therefore controls the total variation of the angle along the path, which can cost more than its terminal change. The explicit transport here still needs single-slice statistics of the Wilson law.

### 4. Dependence on separated faces

For fixed endpoints \(x,y\), the pinned integral for \(B\) includes half of each end's spatial action. Denote the slab action by \(S_{\rm slab}\). For fixed endpoint tangent vectors \(\xi,\zeta\) in the two distinct variables,
\[
  \partial_\xi^x\partial_\zeta^y\log B(x,y)
   =t^2\operatorname{Cov}_{x,y}(
         \partial_\xi^x S_{\rm slab},\partial_\zeta^y S_{\rm slab}).
\]
There is no mixed derivative of the action itself because no face meets both ends. This is the finite pinned-force calculation of YM-R28. Integrating the mixed derivative along two curves from \(z\) to \(x\) and from \(w\) to \(y\) gives the log ratio in (3). To compute its material derivative move **both curves** by the same flow while varying \(t\), including the change of their tangent vectors. Differentiating at fixed endpoints alone would omit transport terms. Existence of the derivatives at fixed volume gives no uniform decay with the slab length.

### 5. Why the mean trial can help

Consider just the algebra of (2)–(5) on two states with uniform marginal and joint masses \((1-s)/2\) on each diagonal pair and \(s/2\) on each off-diagonal pair, \(0<s<1/2\). Use \(s\) as parameter and \(v=0\). The pointwise square root matrix is positive as an operator. There is no marginal defect. The score equals \(-1/(1-s)\) on the diagonal and \(1/s\) off it, so \(\mathbb E_pY^2=1/[s(1-s)]\). Two distinct diagonal pairs occur with probability \((1-s)^2/2\). Then \(\Gamma=-2/[s(1-s)]\), giving \(\mathbb E\Gamma^2\ge2/s^2\). Near zero the upper speed from (5) is not integrable, whereas the exact speed from (4) is. The original diagonal pairs can be common, although the corresponding off-diagonal pairs are rare in \(p\). Here \(\operatorname{Tr}A^4=(1+4s(1-s))/2\), so the divergence occurs near \(K=\log 2\). This symmetric example alone does not compare the tests at small \(K\). At exact independence with two conditionally centered arguments, the four entries of the cross difference of \(R\) are pairwise orthogonal, so \(\mathbb E\Gamma^2=4\mathbb E_p R^2\). This example only tests the algebra. It does not realize a Wilson family.

## Not done / not checked

GAP: there is no estimate of (6) for the required physical sequence. Even uniform control on each individual local force would leave the number of endpoint pairs to pay for, unless one proves cancellations or quantitative spatial decay. A single spatial slice still has volume proportional to \(b^3\). Existence of a smooth transport and an exact additive projection gives no bound on the dependence that survives them. A bound for typical matched endpoints alone cannot be substituted in (5). No numerical or continuum inference is drawn.

## Resume here

Try transports built from short-range conditional laws with an explicitly retained residual \(l\). For a four-endpoint argument first remove the additive part as in (4). Keep both the transport derivative and changes in the endpoints of the slab when bounding the remaining covariance.
