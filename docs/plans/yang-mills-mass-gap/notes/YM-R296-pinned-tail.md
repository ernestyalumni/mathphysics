# YM-R296 | Conditional information on one pinned arc

## Result

Use the ordinary fundamental \(SU(2)\) Wilson transfer \(T\) at fixed \(t>0\) on a spatial torus of sides \(2m\). Time has even period \(m=2r\ge4\), and \(V=(2m)^3\). Let \(X_j\) be the spatial slice at time \(j\), write \(U=X_0,\ Y=X_r\), and take all expectations in the actual ring of length \(m\). In particular the pin \(U\) has its equilibrium law. Write
\[
 Z_k={\rm Tr}\,T^k,\qquad S_k=Z_k/\lambda^k,\qquad
 \lambda=\|T\|_{\rm op},\qquad B_j=I(X_j:Y\mid U),\quad B_0=0 .
\]
All trace lengths use **the same spatial torus and coupling**. The pinned information in YM-R294 is \(B=B_{\lceil r/2\rceil}\). For integers \(0\le j<u<r\),
\[
 \boxed{\begin{aligned}
       B_u&\le\log(S_{m-2u}/S_m),\\
       0\le B_{j+1}-B_j&\le
                      \frac{\log(S_{m-2u}/S_m)}{u-j}.
 \end{aligned}}                                                     \tag{1}
\]
There is a single nonincreasing nonnegative sequence \(g_n\) whose spaced differences give all the increments exactly. The increments themselves need not be treated as decreasing. We derive the full budget including the discarded divergences. In particular over the first half of the pinned arc, \(0\le j<\lceil r/2\rceil\), for \(m\ge16\), each increment per spatial site costs at most \(C(1+\log(1+t))/m\). The full sum can be much larger than one increment.

A second test uses just one normalized transfer kernel,
\[
     F(x,y)=\frac{T^r(x,y)}{\sqrt{T^r(x,x)T^r(y,y)}},
         \qquad d=1-\mathbb E F(U,Y),\qquad Q=\mathbb E[1/F(U,Y)].
\]
For \(4\mid m\),
\[
 \boxed{\quad
   B\le\mathbb E[-\log F(U,Y)]
      \le\min\{\log Q,\ d[1+\log((Q-1)/d)]\},\qquad Q\le S_r/S_m .
        \quad}                                                      \tag{2}
\]
The expression with \(d=0\) means zero. For \(4\nmid m\) the same bounds hold for the split midpoint \(B_*\) of YM-R294. This is the quantity actually used in its proof, with \(B_*\le B\). The upper bound for \(B_*\) need not bound \(B\) in that case.

For the bounded row test in YM-R294 one can bypass the entropy moment in (2) altogether. Put \(G(x,y)=T^m(x,y)/\sqrt{T^m(x,x)T^m(y,y)}\). An elementary comparison for every even \(m\) is
\[
                1-\mathbb E G(U,Y)^2\le3(1-\mathbb E F(U,Y)^2).
                                                                    \tag{3}
\]
Section 5 gives the direct input to the stochastic return argument. Section 6 shows why a small bounded deficit in \(F\) alone need not bound the pinned **entropy** for general positive transfers.

## Labels

**conjectured**. Paper arguments for independent review. We use the ordinary Wilson transfer convention and the split midpoint from YM-R294. The inequalities also apply to strictly positive symmetric continuous transfer kernels of nonnegative spectrum on compact probability spaces with the stated traces. Only the transfer arguments extend this way. The Wilson pressure estimates use the specific law. For odd half length the split midpoint needs a nonnegative integral factorization whose auxiliary probability space may be noncompact. There are no measurements, formal checks or claims about a physical gap.

## Evidence

### 1. One-sided conditional information

Use probability Haar on spatial links, and write \(T^k(x,y)\) for the kernel of the operator power. The Wilson step includes the two magnetic half weights and integrates the intervening temporal links. It is symmetric, strictly positive as a kernel and positive semidefinite as an operator. The latter follows from the positive exponential tensor series for the electric kernel and the commuting site projection before conjugation by the magnetic half weights. The kernel already kills the orthogonal complement of site-invariant functions. Thus the ordinary integrated step and the projected step have the same power traces. In the finite ring,
\[
  \rho_k(dx)=\frac{D_k(x)}{Z_k}\,dx,\qquad D_k(x)=T^k(x,x),\qquad
  \mathbb P_m(X_0\in dx,X_j\in dy)
        =\frac{T^j(x,y)T^{m-j}(y,x)}{Z_m}\,dx\,dy
\]
for \(0<j<m\), with common marginal \(\rho_m\). Joint densities of distinct slices depend on each independent site orbit only. Hence passing to the separate site orbits in the conditional informations changes none of them. In particular the conditional orientations contain no extra information about the other slices. No spatial center sector has been removed.

Define, with \(X_m=X_0\),
\[
       L_n=\mathbb E_m\log T^n(X_0,X_n)\quad(1\le n\le m),
       \qquad a_n=L_n-L_{n+1},\qquad g_n=a_n+\log\lambda
                                         \quad(1\le n<m).
\]
Strict positivity and continuity on compact sets give finite logarithms. Given \(X_0=x,\ X_{n+1}=z\), the density of \(X_1=v\) for \(1\le n<m-1\) is
\(T(x,v)T^n(v,z)/T^{n+1}(x,z)\).
Given only \(X_0=x\) it is \(T(x,v)T^{m-1}(v,x)/D_m(x)\). Taking the expected log ratio gives
\[
         I(X_1:X_{n+1}\mid X_0)=a_n-a_{m-1}=g_n-g_{m-1}.
                                                                    \tag{4}
\]
This also holds with value zero at \(n=m-1\). The path is a Markov bridge when \(X_0\) is fixed. Conditional data processing makes the left side decreasing in \(n\), in the non-strict sense.

To check the absolute sign, take a positive top eigenfunction \(\phi\) of \(T\). One exists by compactness and the Rayleigh principle, since taking the modulus cannot lower the quadratic form and applying the strictly positive continuous kernel then gives a strictly positive continuous version. Write
\[
             P_*^j(x,v)=T^j(x,v)\phi(v)/(\lambda^j\phi(x)).
\]
These are probability densities. If \(P_j^{(m)}(x,\cdot)\) is the law of \(X_j\) given \(X_0=x\), then
\[
  D_j^*=\int D(P_j^{(m)}(x,\cdot)\Vert P_*^j(x,\cdot))\,d\rho_m(x)
       =L_{m-j}-L_m+j\log\lambda
       =\sum_{n=m-j}^{m-1}g_n .                                    \tag{5}
\]
The two expectations of \(\log\phi\) cancel by stationarity. In particular \(g_{m-1}=D_1^*\ge0\). This proves \(g_1\ge\cdots\ge g_{m-1}\ge0\).

For \(0\le j\le r-2\), the same path factorization gives
\[
 \begin{aligned}
    B_{j+1}-B_j
       &=I(X_{j+1}:Y\mid U,X_j)\\
       &=a_{r-j-1}-a_{m-j-1}=g_{r-j-1}-g_{m-j-1}\ge0 .
 \end{aligned}                                                     \tag{6}
\]
Indeed the first equality uses the Markov property with \(U\) given. For the second, the numerator transitions from \(X_j\) toward \(Y\) with \(r-j\) steps remaining, and the denominator transitions toward \(U\) with \(m-j\) steps remaining. Their immediate factors \(T(X_j,X_{j+1})\) cancel. At \(j=0\) the two conditioning variables \(U,X_j\) are the same. Hence
\[
 \begin{aligned}
       B_u&=L_{r-u}-L_r-L_{m-u}+L_m,\\
       B_u+D_u^*&=L_{r-u}-L_r+u\log\lambda
                        =\sum_{n=r-u}^{r-1}g_n .                    \tag{7}
 \end{aligned}
\]

### 2. Two exact pressure budgets

For \(0<u<r\) let \(P\) be the pair law of \((X_0,X_{r-u})\) in the ring of length \(m\). Let \(P'\) be its counterpart at the same separation in the ring of length \(m-2u\). Under \(P'\) the two arc lengths are equal. Direct division of the pair densities gives
\[
        D(P\Vert P')=L_{r+u}-L_{r-u}+\log(Z_{m-2u}/Z_m).
\]
Thus
\[
      \log(S_{m-2u}/S_m)
        =D(P\Vert P')+\sum_{n=r-u}^{r+u-1}g_n
        =D(P\Vert P')+B_u+D_u^*+\sum_{n=r}^{r+u-1}g_n .             \tag{8}
\]
This proves the first line of (1). For the second line, (6) is at most \(g_{r-j-1}\), and the \(u-j\) entries from \(r-u\) to \(r-j-1\) are each at least this large. Their sum is paid in (8).

As a check there is a conditional second moment with the same normalization. For \(x=U\) let \(p_x\) be the density of \((X_u,Y)=(v,y)\) given \(U=x\), and \(q_x\) the product \(P_*^u(x,v)\mathbb P_m(Y\in dy\mid U=x)/dy\). Then
\[
           \int d\rho_m(x)\iint\frac{p_x(v,y)^2}{q_x(v,y)}\,dv\,dy
                         = S_{m-2u}/S_m .                          \tag{9}
\]
Indeed \(p_x=T^u(x,v)T^{r-u}(v,y)T^r(y,x)/D_m(x)\), and \(Y\) has conditional density \(T^r(y,x)^2/D_m(x)\). After cancellation the integral is
\[
  \frac{\lambda^u}{Z_m}
    \iiint T^u(x,v)\frac{\phi(x)}{\phi(v)}T^{r-u}(v,y)^2\,dx\,dv\,dy .
\]
The \(x\) integral gives another \(\lambda^u\), leaving \(Z_{m-2u}\). Jensen therefore bounds \(B_u+D_u^*\) by the left side of (8).

For a separate one-sided interpretation, let
\[
       A_k=\sum_{n=k}^{m-1}(g_n-g_{m-1}),\qquad
       F_k(x,y)=\frac{T^k(x,y)}{\sqrt{D_k(x)D_k(y)}} .
\]
By (4), \(A_1\) is the sum of the single-step conditional informations on the opened ring. It is exactly the relative entropy of the law on \(X_0,\ldots,X_{m-1}\) against its first-order Markov approximation with initial law \(\rho_m\) and transition \(P_1^{(m)}\). The ring log density has mean \(m L_1-\log Z_m\). The Markov log density has mean \(L_m-\log Z_m+(m-1)(L_1+a_{m-1})\). Their difference is \(A_1\). For \(1\le k<m\) one has
\[
 \begin{aligned}
   \log(S_k/S_m)=A_k+(m-k)g_{m-1}
             &+D(\rho_m\Vert\rho_k)\\
             &+\mathbb E_m[-\log F_k(X_0,X_k)] .                   \tag{10}
 \end{aligned}
\]
Indeed \(A_k=L_k-L_m-(m-k)a_{m-1}\) and \(\mathbb E\log D_k(X_0)=L_m+\log(Z_k/Z_m)-D(\rho_m\Vert\rho_k)\). Each term in (10) is nonnegative since the kernel is positive semidefinite. In particular every term of (4) with \(n\ge k\) costs at most \(\log(S_k/S_m)/(n-k+1)\). Formula (8) gives the more direct control of the pinned arc.

### 3. What the budget gives at physical widths

Since \(S_k\) decreases to at least one, \(\log(S_{m-2u}/S_m)\le\log S_1\). In the shifted Wilson convention \(Z_1\le1\), and
\[
          -\log\lambda\le C V(1+\log(1+t)).
\]
In fact in \(\langle1,T1\rangle\) require each of the \(7V\) links in the two spatial layers and the joining temporal layer to be within chord distance \((1+t)^{-1/2}\) of identity. Each ball has Haar mass at least \(c(1+t)^{-3/2}\) by the three-dimensional round volume element. The face price \(1-\operatorname{ReTr}(U_f)/2\) equals \(|U_f-1|^2/2\), so the total scaled action there is at most \(48V\). Thus \(-V^{-1}\log\lambda\le48+7(\frac32\log(1+t)+\log c^{-1})\) by the Rayleigh principle.

For \(m\ge16\), \(0\le j<\lceil r/2\rceil\), choose \(u=\lfloor3r/4\rfloor\). Then \(u-j\ge r/8\), and (1) yields
\[
          \frac{B_{j+1}-B_j}{V}
                    \le \frac{16}{m}\,\frac{\log(S_{m-2u}/S_m)}{V}
                    \le C\,\frac{1+\log(1+t)}m .                    \tag{11}
\]
If only a finite ratio is wanted, for any \(k=m-2u\) one can use \(\log(S_k/S_m)\le\log S_k\le K_k\), where \(K_k=2\log Z_k-\log Z_{2k}\) on this torus. More tightly one can bound \(\log\lambda\le(\log Z_a)/a\) at any chosen \(a\ge1\) inside \(\log(S_k/S_m)=\log(Z_k/Z_m)+(m-k)\log\lambda\). This replacement adds exactly \((m-k)\log S_a/a\).

As an optional stronger input, YM-R165 (2), with its paper hypotheses, bounds \(K_k/V\) by \(C\log t/t^{1/16}\) for large \(t\) and \(k,m\ge\lfloor t^{1/48}\rfloor\). Thus for \(t\asymp\log M,\ m=LM\) with fixed \(L>0\), it makes (11) \(o(1/m)\). Even that improvement leaves \(O(V)\) possible total information across the whole first half of the arc. Neither the exact local formulas nor their per-site estimates supply the absolute smallness in YM-R294.

### 4. The normalized half-period row as a reference

Let \(C(x,v)\) be the nonnegative midpoint kernel of YM-R294 (4), so that \(CC^*=T^r\). In particular \(C=T^{r/2}\) for even \(r\). In the odd case \(r=2l+1\) use \(C=T^l R\), with the Gaussian factor \(RR^*=T\) there. The reference measure \(dv\) is then the Gaussian measure for the inserted variable. Write \(W\) for this midpoint. The conditional density \(p_{xy}\) of \(W\) given \(U=x,Y=y\), and the reference probability density \(q_x\) on \(W\), are
\[
       p_{xy}(v)=\frac{C(x,v)C(y,v)}{T^r(x,y)},\qquad
       q_x(v)=\frac{C(x,v)^2}{D_r(x)}.
\]
For even \(r\), \(q_x\) is the law at the midpoint of a ring of length \(r\) pinned at \(x\). In general \(F=F_r\) is its affinity kernel and
\[
               p_{xy}(v)=\frac{\sqrt{q_x(v)q_y(v)}}{F(x,y)} .
\]
Write \(\bar p_x\) for the actual prediction of \(W\) given \(U=x\) alone. Directly,
\[
  \tfrac12[D(p_{xy}\Vert q_x)+D(p_{xy}\Vert q_y)]=-\log F(x,y).
\]
The kernels here are positive. The identity also proves integrability of both terms, since each divergence is nonnegative and the sum of the negative parts of their log-density integrands is integrable by the bound on the negative part of \(z\log z\). By symmetry and the chain rule,
\[
 \boxed{\quad
   I(W:Y\mid U)+\int D(\bar p_x\Vert q_x)\,d\rho_m(x)
                         =\mathbb E[-\log F(U,Y)] .
 \quad}                                                             \tag{12}
\]
The first term is \(B_*=B\) for even \(r\). For odd \(r\) the midpoint precedes \(X_{\lceil r/2\rceil}\) on the pinned arc. Conditional data processing gives \(B_*\le B\), as in YM-R294. Conversely the lower estimate \(\mathbb E[-\log G]\le B_*\) in YM-R294 (6) concerns the **full-period** normalized row.

Since the joint density of \(U,Y\) is \(T^r(x,y)^2/Z_m\),
\[
          Q=\frac{\langle \sqrt{D_r},T^r\sqrt{D_r}\rangle}{Z_m}
                        \le \frac{\lambda^r Z_r}{Z_m}
                        =\frac{S_r}{S_m} .                         \tag{13}
\]
Jensen gives \(\mathbb E[-\log F]\le\log Q\). For the alternative use \(-F\log F\le1-F\) and Jensen with density \((1-F)/d\) if \(d>0\),
\[
    \mathbb E[-\log F]\le d+\mathbb E[(1-F)\log(1/F)]
                        \le d+d\log((Q-1)/d).
\]
If \(d=0\), \(F=1\) almost surely. This proves (2). Only the joint law at length \(m\) and the normalized row \(F\) enter its two scalar moments.

There is a bounded prediction comparison as well. Write \({\cal A}(p,q)=\int\sqrt{pq}\). Cauchy applied to \((p_{xy}q_x)^{1/4},(p_{xy}q_y)^{1/4}\) gives
\[
         {\cal A}(p_{xy},q_x){\cal A}(p_{xy},q_y)\ge F(x,y),
\]
since the integral of their product is \(\sqrt{F(x,y)}\). By symmetry, \(\mathbb E{\cal A}(p_{UY},q_U)\ge\mathbb E\sqrt F\). Put \(z_x=\mathbb E[\sqrt{p_{xY}}\mid U=x]\). Pointwise \(z_x\le\sqrt{\bar p_x}\). Hence
\[
    \mathbb E{\cal A}(p_{UY},\bar p_U)
       \ge\mathbb E\|z_U\|_2^2
       \ge(\mathbb E\langle z_U,\sqrt{q_U}\rangle)^2
       \ge(\mathbb E\sqrt F)^2 .
\]
Thus the expected conditional affinity deficit is at most \(2d\), with no reciprocal moment. This need not bound the conditional entropy.

### 5. An elementary bounded comparison for the stochastic return

We prove (3) directly, without the midpoint. Use the finite measure \(\mu(dx)=D_r(x)\,dx\), and set
\[
           q(x)=\int F(x,z)^2\,d\mu(z)=D_m(x)/D_r(x),\qquad
           P_x(dz)=F(x,z)^2d\mu(z)/q(x).
\]
Here \(P_x\) is the true opposite law given \(U=x\). We have
\[
     G(x,y)=\frac{\int F(x,z)F(y,z)\,d\mu(z)}{\sqrt{q(x)q(y)}} .
\]
Suppose \(q(x)\ge q(y)\). Write \(a=F(x,z), b=F(x,y), c=F(y,z)\), all in \([0,1]\). The squared distance from \(F(x,\cdot)\) to the span of \(F(y,\cdot)\) is \(q(x)(1-G(x,y)^2)\). Testing the multiple \(b\) bounds it by \(\int(a-bc)^2d\mu(z)\).

The normalized kernel \(F\) is positive semidefinite with diagonal one, so the determinant of its three-point matrix gives \((a-bc)^2\le(1-b^2)(1-c^2)\). If \(a\ge bc\), then
\[
         (a-bc)^2\le\min(a^2,1-b^2)
                         \le a^2[(1-a^2)+(1-b^2)].
\]
The second inequality follows by comparing \(a^2\) with \(1-b^2\). If \(a<bc\), then \((a-bc)^2\le\min(b^2c^2,(1-b^2)(1-c^2))\le c^2(1-c^2)\), separating \(b^2\le1-c^2\) from its complement. Integrating both bounds and using \(q(y)\le q(x)\) gives
\[
 \begin{aligned}
      1-G(x,y)^2\le 1-F(x,y)^2
       &+\int(1-F(x,z)^2)\,dP_x(z)\\
       &+\int(1-F(y,z)^2)\,dP_y(z).
 \end{aligned}
\]
The right side is symmetric, so the other ordering holds too. Averaging proves (3).

For example, in the proof of YM-R294 at stochastic time \(s=\tau m^2/t\), put \(c_\tau=4+252\tau/25\). Its centered tensor feature has variance \(v=1-e^{-K_m}\) and deficit \(v-M=1-\mathbb E G^2\) at opposite Euclidean times. Thus (3) permits replacing its loss \(L\) by \(3c_\tau(1-\mathbb E F^2)\) throughout YM-R294 (2)–(3), with the same hypotheses on \(v,L\) as there. Only a bounded observation is used. The optimal numerical coefficient is outside the scope of this argument.

### 6. Why the logarithm can matter

Here is a finite transfer control for (12), separate from the Wilson law. Take \(m=4b\), \(N\) states, and the orthogonal projection \(J\) onto constant vectors. Use matrix entries relative to counting measure, equivalently multiply kernels by \(N\) for the uniform probability convention. Let \(c>0\) be fixed and take
\[
       T=I+\big((1+c)^{1/b}-1\big)J,\qquad
       T^{kb}=I+c_k J,\qquad c_k=(1+c)^k-1 .
\]
This transfer is strictly positive entrywise with positive spectrum. Here \(Z_m=N+c_4\), and \(F(x,y)=c_2/(N+c_2)\) off the diagonal. The probability of \(U\ne Y\) is \((N-1)c_2^2/[N(N+c_4)]\). Thus \(d\asymp 1/N\) and \(Q-1\to c_2\).

When \(x\ne y\), the probability that \(X_b=y\), conditional on \(U=x,Y=y\), is \(c(1+c/N)/c_2\). Conditional on \(U=x\) alone it is \(c c_3/[N(N+c_4)]\). These follow by multiplying the two appropriate matrix entries and dividing by the intervening kernel. The binary divergence for this event is at least the first probability times the log reciprocal of the second, minus \(\log 2\). On averaging over \(x\ne y\) this gives \(B\ge c'\log N/N\) for all large \(N\), with \(c'>0\) depending only on \(c\). Equation (2) gives a matching upper order. A linear bound in \(d\) would fail even with a bounded \(Q\).

In a tensor product of \(\lceil N/\log N\rceil\) independent copies the normalized \(F\)'s multiply and the pinned informations add. Consequently the new \(d\) tends to zero while \(B\) stays bounded below. The reciprocal moment of this product is no longer bounded uniformly. This control explains why the bounded substitute (3) has a different conclusion from (2). It says nothing about the feasibility of the Wilson stochastic return estimate.

## Not done / not checked

GAP: The information of a single pinned step has a length gain. Summing it over a macroscopic arc still charges a trace difference or an extensive bound. No required small value of \(B\), bounded row deficit, or stochastic heat return has been established at physical widths. These arguments give no continuum construction or mass gap.

## Resume here

Use (6)–(8) to charge the integrated Gaussian crossing scores of YM-R297. For an absolute bridge estimate keep the subtraction of the two arc terms. For the return test, check the bounded row deficit separately from any unbounded entropy approximation.
