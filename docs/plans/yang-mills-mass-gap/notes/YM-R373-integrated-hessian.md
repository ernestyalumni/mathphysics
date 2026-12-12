# YM-R373 | Positive low curvature after integrating a high-frequency band

## Result

Use the periodic four-dimensional fundamental \(SU(2)\) Wilson action \(S=\sum_p(1-\operatorname{Re}U_p)\), probability Haar and the product chart
\[
    U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1
\]
of YM-R351. Its ordinary transverse slice \(\mathscr V\) consists of mean-zero link arrays with \(d^*v=0,\ (d\xi)_{x,i}=\xi_x-\xi_{x+i}\). Use counting norms, imaginary quaternion colors and \(D\) the ordinary positive scalar Laplacian. Let \(b\le N_i\le 2b,\ W=\prod_i N_i\), with
\[
 \begin{aligned}
       \lambda=t^{-1/2},\qquad r=t^{-1/8},\qquad
       &\sqrt t\le b\le c_* t^{5/8},\\
       \max_i N_i|a_i|<0.55\pi,\qquad
       &b\,{\rm dist}(a,\mathcal C)<\kappa ,
 \end{aligned}                                                        \tag{1}
\]
where \(\mathcal C\) denotes collinear tuples. The constants \(c_*,\kappa,\epsilon_*,d_*>0\) in this note are sufficiently small and fixed. Use \(t\) sufficiently large. For frequencies \(p_i=2\pi n_i/N_i\) set
\(\rho_p^2=\sum_i|1-e^{\mathrm i p_i}|^2,\ \rho_\infty(p)=\max_i|1-e^{\mathrm i p_i}|\).
Split the slice into low and high subspaces \(\mathscr L,\mathscr H\) by \(\rho_\infty<r,\ \rho_\infty\ge r\), excluding zero in both. Write \(P_H\) for the orthogonal projection to \(\mathscr H\) and \(G_H=D^{-1}\) there, extended by zero.

At a fixed allowed \(a\), write \(S_a(v)\) for the action in this frame and \(j_a(v)=\log(J(a,v)/J(a,0))\) for the absolute Jacobian of the full chart. Define
\[
 \begin{aligned}
 V_a(x)&=\lambda^{-2}(S_a(\lambda x)-S_a(0))-j_a(\lambda x),\\
 \Omega_L&=\{z\in\mathscr L:\ \lambda\|z\|_\infty<\epsilon_*/b\},
 &\Omega_H&=\{y\in\mathscr H:\ \lambda\|y\|_\infty<d_* r^2\},\\
 \Phi_a(z)&=-\log\int_{\Omega_H} e^{-V_a(z+y)}\,dy .
 \end{aligned}                                                        \tag{2}
\]
The high-domain Lebesgue measure is for the induced counting metric. In particular the high boundary is independent of \(z\). We propose the following uniform estimates:
\[
 \boxed{\begin{aligned}
       V_a''(z+y)|_{\mathscr H}&\succeq D/2
                               &&\text{for }(z,y)\in\Omega_L\times\Omega_H,\\
        cD|_{\mathscr L}\preceq\Phi_a''(z)&\preceq C D|_{\mathscr L}
                               &&\text{for }z\in\Omega_L.
 \end{aligned}}                                                       \tag{3}
\]
This is a curvature statement for a marginal and its conditional high law. The full pointwise Hessian has negative directions on part of this range by YM-R369.

For every fixed \(P>0\), on the smaller range \(b\le c_P t^{5/8}/\sqrt{\log t}\) with \(c_P\) sufficiently small, the normalized local density on the product of the two domains gives probability at most \(t^{-P}\) to either norm exceeding half of its cutoff. This is a probability under the chart integral itself. A deterministic representative and coverage argument is needed to apply any chart result to the original Wilson law.

## Labels

**conjectured**. Paper argument conditional on the constant-background action estimate of YM-R351 and the projected Gaussian trace cancellation and complement derivative identities of YM-R369. The argument treats the ordinary angular columns as part of the Jacobian. No measurements or formal replay.

## Evidence

### 1. Bounds on the local chart with all angular columns

In the notation of YM-R369, let \(E=\mathscr V^\perp={\rm ran}\,d\oplus\{\text{constant link arrays}\}\), with orthogonal projection \(P_E\), and identify \(f\in E\) with \(f=d\xi+c'\), \(\xi\) mean zero and \(c'\) constant. Set \(A_e={\rm ad}(v_e),\ C_e=(A_e/2)\coth(A_e/2)\), with the continuous convention on the kernel. For an imaginary quaternion \(u\) let \(L_u=(e^{{\rm ad}(u)}-I)/{\rm ad}(u)\). We use
\[
      (B_0 f)_e=\tfrac12(-\xi_x-\xi_{x+i}+c_i'),\qquad
      (B_{\rm ang} f)_e=-( {\rm Ad}(e^{a_i})-I)\xi_{x+i}
                                             +(L_{a_i}-I)c_i' .
\]
Factoring the exponential differentials on rows and eliminating the transverse identity columns gives the square matrix on \(E\)
\[
      M_a(v)=I_E+P_E\big(C-I+A B_0+(C+A/2)B_{\rm ang}\big)|_E .    \tag{4}
\]
Indeed before factoring each row is
\(\xi_x-e^{A_e}{\rm Ad}(e^{a_i})\xi_{x+i}+L_{v_e}w_e+e^{A_e}L_{a_i}c_i'\).
The pinned-to-mean-zero change has angular action by conjugation and the same \(v\)-independent determinant factor as in YM-R351 Section 6. Thus \(j_a\) is the sum of \(\sum_e\log\det L_{v_e}\) and the change in \(\log|\det M_a|\) from \(v=0\).

At \(v=0\), \(M_a(0)\) on constants is the direct sum of the four \(L_{a_i}\), including the temporal direction. For \(p\ne0\), with \(z_i'=1-e^{\mathrm i p_i}\), the normalized longitudinal block differs from the identity by a matrix of norm at most
\[
      \rho_p^{-2}\sum_i |z_i'|\,2|a_i|\le 1.1\pi/4<1 ,
\]
using \(|z_i'|\ge4/N_i\) when nonzero. Thus the inverse has bounded norm. For \(v=\lambda(z+y)\) in (2), the terms \(P_E(C-I+A B_0)\) have norm at most
\(C(\|v\|_\infty^2+d_* r+\epsilon_*)\)
by the co-closed high-frequency estimate in YM-R369 (7). The additional term \(P_E(C-I+A/2)B_{\rm ang}\) has norm at most \(C\|v\|_\infty b|a|\), since the inverse vertex multiplier has size at most \(C b\). Consequently \(M_a(v)^{-1}\) is uniformly bounded, also on the closed product domain.

We need the bounds
\[
 \begin{aligned}
      \|j_a''(v)\|&\le C,\qquad
      \|j_a''(v)-j_0''(0)\|\le
                       C(\|v\|_\infty+|a|)\sqrt{\log(2b)} .
 \end{aligned}                                                        \tag{5}
\]
In particular \(j_0''(0)\) is the original product-chart derivative at the identity. Every component of the ambient derivative obtained from (4) is bounded. Here are details of the change from YM-R369 (5). The multipliers \(B_0P_E\) and \(B_{\rm ang}P_E\) have norm at most \(C a_p'\) and \(C|a| a_p'\), respectively, where \(a_0'=1,\ a_p'=1/\rho_p\) for \(p\ne0\). Each row and column has second norm at most \(C\) or \(C|a|\). Write \(s=\|v\|_\infty+|a|\). For a unit ambient test \(h\), \(M_{a,h}\) has Hilbert–Schmidt norm bounded by \(C\) and \(M_{a,hh}\) has nuclear norm bounded by \(C\). The changes from \(M_{0,h}(0),M_{0,hh}(0)\) in these norms are \(O(s)\). In particular the new second derivative involving \(B_{\rm ang}\) is a sum of local rows with absolute coefficient at most \(C|h_e|^2\) times rows of second norm \(O(|a|)\). A single-component first derivative has bounded rank, giving the individual derivative bound for \(j_a\).

For inverse factors put \(E_1=M_a(v)-I\). Each \(\|E_1P_E e_i\|_2\le C s\) for an ambient component unit vector \(e_i\) by the column bounds. Also \(\|E_1 M_{0,h}(0)\|_{\rm HS}\le C s\sqrt{\log(2b)}\) by the same two-multiplier calculation as for YM-R369 (5), since
\[
       \sup_q W^{-1}\sum_p (a_p')^2(a_{p-q}')^2\le C\log(2b).
\]
Use \(M_a^{-1}-I=-M_a^{-1}E_1\) on \(M_{0,hh}(0)\), a sum of local rank-bounded components, and on \(M_{0,h}(0)\). The trace of the second derivative and the trace of the square of the first derivative after inversion give (5). This avoids a bound proportional to \(b|a|\) in the Hessian error.

Write \(Q_a=S_a''(0)\) on \(\mathscr V\). It is translation invariant and \(cD\preceq Q_a\preceq C D\) by YM-R351 (2) at zero. Its difference from \(D\) has norm at most \(C |a|\) by the local derivative formula. On the high subspace the further change from \(S_a''(\lambda(z+y))\) costs \(C(d_*r^2+\epsilon_*/b)\) by bounded incidence. Because \(b^{-1}\le\lambda=o(r^2)\), \(D|_{\mathscr H}\succeq r^2 I\), and the Jacobian Hessian costs \(C\lambda^2\), this proves the first line of (3).

### 2. Uniform high conditional means and boundary estimates

Fix \(z\in\Omega_L\). Write \(\mathbb E\) for expectation over \(y\) under the normalized density in (2), and \(m=\mathbb E y,\ u=y-m,\ L=\log(2b)\). We prove
\[
                 \|m\|_\infty\le C\lambda r^{-2} L^4=o(r).        \tag{6}
\]
The curvature in Section 1 gives the high variance inequality
\[
                 {\rm Var} f\le 2\mathbb E\|G_H^{1/2}\nabla_H f\|^2 \tag{7}
\]
also for every linear tilt, by smooth convex exhaustion as in YM-R369 (10). Integration of the tilted variance gives
\[
   \mathbb E e^{s\langle p,u\rangle}
                        \le\exp\big(s^2\langle p,G_H p\rangle\big)
\]
for real \(s\) and deterministic \(p\), allowing ambient tests by projection. The diagonal of \(G_H\) is uniformly bounded. Thus \(u\) has bounded fixed coordinate moments, and \(\mathbb E\|u\|_\infty^j\le C_j L^{j/2}\) for fixed \(j\).

First suppose \(\|m\|_\infty\le1\). Then the same moment bounds hold for \(x=z+y\), since \(\|z\|_\infty\le\epsilon_*/(\lambda b)\le\epsilon_*\). Write \(O_{m_0}(t^{-m_0})\) for an error bounded this way for every fixed \(m_0>0\). Integration by parts on the high space gives
\[
               \mathbb E\nabla_H V_a(x)=O_{m_0}(t^{-m_0}),\qquad
               \nabla_H V_a(x)=Dy+R,\qquad R=P_H R_{\rm amb}(x),
\]
where the first error is in counting norm. To justify it insert a smooth product cutoff, one factor per link, equal to one for \(\lambda|y_e|\le d_*r^2/2\) and zero from \(3d_*r^2/4\) on, with derivative bounded by \(C\lambda/r^2\). Its transition or removal involves an event of probability at most \(C W\exp(-c r^4/\lambda^2)\) by the centered tails and \(\|m\|_\infty\le1\), since \(r^2/\lambda\to\infty\). The full derivative costs at most \(C W\lambda/r^2\). On the bounded domain all polynomial fields, gradients of \(V_a\), and finitely many products used below have at most polynomial size in \(t\). Indeed \(W\le16t^{5/2}\), \(\|G_H\|\le r^{-2}\), coordinate bounds are polynomial, and Section 1 bounds the determinant derivatives. Thus the cutoff gradient and removed mass cost \(O_{m_0}(t^{-m_0})\), including sums over all components. The same argument applies to the subsequent high integrations by parts.

Use ambient derivatives of the local action and (4) for
\[
   R_{\rm amb}(x)=
      \lambda^{-1}\big(S_a'(\lambda x)-S_a'(0)\big)
                                  -S_{0}''(0)x-\lambda j_a'(\lambda x).
\]
Here the subscript \(0\) indicates zero angular tuple. The omitted first derivative is constant in space and projects to zero. At zero angles the Hessian on the slice is \(D\), so \(P_H S_{0}''(0)x=Dy\). Each component of \(\mathbb E R_{\rm amb}\) has size at most \(C\lambda\). Indeed the linear coefficient change costs \(C |a|\le C\lambda\) on a bounded incidence list, the next order costs \(C\lambda\) times local second moments, and the Jacobian uses the individual derivative bound. Consequently
\[
                    m=-G_H\mathbb E R_{\rm amb}+O_{m_0}(t^{-m_0}).
\]

On ambient coordinates,
\[
                         \|G_H\|_{\infty\to\infty}\le C r^{-2}L^4 .
\]
To prove this, first use the smooth symbol \(\psi(\rho_p/r)P_p/\rho_p^2\), with \(\psi=0\) through \(1/2\), \(\psi=1\) from 1 onward, and \(P_p\) the transverse projector. Its kernel has first norm at most \(C r^{-2}\). Indeed on a smooth dyadic shell of radius \(s\gtrsim r\) through a fixed outer scale, the derivatives of order \(j\le6\) have norm at most \(C_j s^{-2-j}\). The kernel on that shell is bounded by \(C s^2(1+s\,{\rm dist}(x,0))^{-6}\), using the largest circular coordinate distance. The bound without decay follows by the count \(C W s^4\). For the decay, sum by parts six times in the angle coordinate corresponding to the largest distance. Each difference of the symbol costs \(C/(b s)\) relative to the zeroth-order bound, and division by the corresponding phase difference costs \(C b/{\rm dist}(x,0)\). The same support count holds on the enlarged shell since \(b r\to\infty\). The first norm is \(O(s^{-2})\), summable to \(C r^{-2}\). To get exactly \(G_H\), multiply by the complement of the low rectangular frequency indicator. Each of the four one-dimensional low indicators selects a consecutive Fourier interval around zero. Its counting kernel at circular distance \(j>0\) is bounded by \(C/j\) by the geometric sum, and by one at zero. Their tensor product has first norm \(C L^4\). This proves the bound by convolution.

Thus \(\|m\|_\infty\le C\lambda r^{-2}L^4<1/2\) whenever it is at most one, for all sufficiently large \(t\). At \(z=0\) the conditional law is translation invariant, giving \(m=0\) on the high slice. Along the segment from zero to \(z\), \(m\) is continuous by integration on a fixed bounded domain. A first exit at one is impossible, which proves (6) and justifies the boundary estimates everywhere in \(\Omega_L\). This bootstrap uses no bound on a conditional mean inferred solely from a centered variance.

### 3. Relative covariance and the high quadratic variance

In this section put \(G=G_H|_{\mathscr H}\) for the high inverse, and center the residual by \(R_c=R-\mathbb E R\). We have
\[
 \begin{aligned}
  \mathbb E\|R' p\|_2^2&\le C\lambda^2\|p\|_2^2
                              &&(p\in\mathscr H \text{ deterministic}),\\
             {\rm Cov}(R)&\preceq C\lambda^2 r^{-2}I,\\
    \|G^{-1/2}({\rm Cov}(u)-G)G^{-1/2}\|
                                   &\le C\lambda r^{-2}.            \tag{8}
 \end{aligned}
\]
The first line follows from the local action Hessian change, of entries at most \(C(|a|+\lambda\sum_{e\ {\rm near}}|x_e|)\) on a bounded incidence list, and the \(C\lambda^2\) Jacobian operator contribution. Use (6) and the coordinate moments. For the second use (7) on \(\langle p,R\rangle\), since \(R'\) is symmetric and \(\|G\|\le r^{-2}\). For the third integrate the derivative of \(\langle G^{-1/2}g,u\rangle\) in direction \(G^{1/2}f\), for unit \(f,g\in\mathscr H\). The score is \(G^{-1}u+R_c+O_{m_0}(t^{-m_0})\). Thus the covariance error tested at \(f,g\) is the negative covariance of \(\langle G^{-1/2}g,u\rangle\) with \(\langle G^{1/2} f,R\rangle\) up to that boundary error. Use (7) on the first and the second line of (8) on the second.

Fix a real unit \(h\in\mathscr L\), let \(T_h=S_0'''(0)[h,\cdot,\cdot]\) on the slice and \(T=P_H T_h|_{\mathscr H}\). We will use the estimates
\[
 \begin{aligned}
           A&=\langle u,T u\rangle,\qquad B_p=\langle p,u\rangle,\quad p\in\mathscr H,\\
                 {\rm Var} A&=2{\rm Tr}(G T G T)+O(\lambda r^{-2}),\\
                  |{\rm Cov}(A,B_p)|&\le C\lambda r^{-2}\|G^{1/2}p\|_2 .
 \end{aligned}                                                       \tag{9}
\]
First \({\rm Tr}(G T G T)\le C,\ {\rm Tr}(T G^2 T)\le C\) by YM-R369 (8), uniformly for arbitrary such \(h\). By (7), (8),
\[
       {\rm Var} A\le 8\mathbb E\|G^{1/2}T u\|_2^2\le C .
\]
Integrate the divergence of \(G T u(A-\mathbb E A)\) against the conditional density. The constant trace times the centered variable has mean zero. We obtain
\[
    {\rm Var} A=2\mathbb E\langle T u,G T u\rangle
       -{\rm Cov}\big(A,\langle R_c,G T u\rangle\big)+O_{m_0}(t^{-m_0}) .
\]
The first term is \(2{\rm Tr}(G T G T)+O(\lambda r^{-2})\) by (8), since the relative covariance error is tested against a positive matrix of bounded trace. The gradient of the second observable is \(R' G T u + T G R_c\). We check
\[
            \mathbb E\big(\|R' G T u\|_2^2+\|T G R_c\|_2^2\big)
                                                 \le C\lambda^2 r^{-2}.
\]
For the second term apply the covariance bound of (8) and \({\rm Tr}(T G^2 T)\le C\). For the first term the input is random and the first line of (8) alone would be insufficient. Use the pointwise local Hessian estimate preceding (9) with Cauchy in probability on the squared products. The components of \(x\) have bounded fourth moments. For \(w=G T u\), the linear subgaussian bounds give
\[
          \sum_i(\mathbb E|w_i|^4)^{1/2}
                 \le C\,{\rm Tr}(G T G T G)
                 \le C r^{-2}{\rm Tr}(G T G T)\le C' r^{-2}.
\]
Here \(i\) runs over ambient components, using the isometric inclusion of the high subspace. Bounded incidence and the \(C\lambda^2\) Jacobian operator bound now prove the claim. Inequality (7) then bounds the standard deviation of the second observable by \(C\lambda r^{-2}\). This proves the variance assertion in (9).

For the mixed covariance, integrate the derivative of \(A-\mathbb E A\) in direction \(G p\). The differentiated term has mean zero since \(\mathbb E u=0\), leaving minus the covariance with \(\langle R_c,G p\rangle\) up to the boundary error. Use (8) and \(\|G p\|\le r^{-1}\|G^{1/2}p\|\). To make the boundary estimate uniform, first take \(\|G^{1/2}p\|=1\) and then scale. This proves (9). All the integration by parts tests used here have bounded degree in \(y\) with at most polynomial coefficient norms, so Section 2 applies.

### 4. Compute the integrated Hessian

For a real unit \(h\in\mathscr L\) write
\[
         d_h=\|D^{1/2}h\|_2,\qquad w=z+m,\qquad \zeta=\|w\|_\infty .
\]
Then \(c/b\le d_h\le2r\), and \(\zeta\le\epsilon_*/(\lambda b)+C\lambda r^{-2} L^4\). We use two consequences of the first difference in the cubic:
\[
       |S_0'''(0)[w,h,h]|\le C\zeta d_h,\qquad
             \|G^{1/2}P_H T_h w\|_2\le C\zeta .                   \tag{10}
\]
At zero background the cubic is a sum of products with one linearized curl acting on one argument and two translated local entries of the other arguments, as in YM-R325 Section 5. A difference on \(w\) may be transferred to the other slots by summation by parts and the product rule. This gives the first bound by Cauchy. For the second test on \(G^{1/2}f\) with \(\|f\|_2=1\). Its first differences have bounded second norm and its own second norm is at most \(1/r\). The cost is \(C\zeta(1+d_h/r)\le C'\zeta\).

Differentiating the integral on the fixed high domain, using smoothness and nonsingularity through the closure for each finite lattice, gives
\[
           \Phi_a''(z)[h,h]=\mathbb E V_a''(x)[h,h]
                                           -{\rm Var}\,\partial_h V_a(x).
                                                                    \tag{11}
\]
We estimate its two terms separately. First, with \(S_4^\partial=S_0''''(0)\),
\[
 \begin{aligned}
 \mathbb E V_a''(x)[h,h]
   ={}& Q_a[h,h]
        +\lambda^2\big(\tfrac12{\rm Tr}(G_H S_4^\partial[h,h,\cdot,\cdot])
                                                       -j_0''(0)[h,h]\big)\\
     &+O\big(\lambda\zeta(d_h+b^{-1})
                          +\lambda^2(\zeta^2+\lambda r^{-2})\big).
 \end{aligned}                                                       \tag{12}
\]
Indeed \(x=u+w\). The first-order action term is \(\lambda S_a'''(0)[w,h,h]\). Apply (10) at zero. Here (1) gives \(|a|\le C/b\), so bounded local incidence and \(\|h\|_2=1\) bound the change of this cubic term by \(C\lambda |a|\zeta\le C\lambda\zeta/b\). Using only \(|a|\le C\lambda\) in this step would not justify (12) at the largest widths. In the second-order term two copies of \(w\) cost \(C\zeta^2\), the mixed terms vanish in expectation, and the remaining contraction uses (8). Specifically the error in any two-entry covariance is \(O(\lambda r^{-2})\) by the bounded diagonal of \(G_H\) and relative covariance. The two external entries of \(h\) occur on translated bounded incidence lists with total absolute product bounded by \(C\|h\|_2^2\). Thus the tensor contraction has that same error. Changing its coefficients from \(a\) to zero costs \(C|a|\le C\lambda\). The local fifth derivatives with bounded third coordinate moments control the Taylor remainder by \(C\lambda^3\). Finally (5) and \(\mathbb E\|x\|_\infty\le C\sqrt L\) bound the Jacobian error before the factor \(\lambda^2\) by \(C\lambda L\le C'\lambda r^{-2}\). This proves (12). In particular we kept the original \(Q_a\), with its transverse twist, intact.

For the second term in (11) let \(p=P_H T_h w\). We claim
\[
      {\rm Var}\,\partial_h V_a(x)
            =\tfrac12\lambda^2{\rm Tr}(G T G T)
                              +O\big(\lambda^2(\zeta^2+\lambda r^{-2})\big).
                                                                    \tag{13}
\]
The high gradient of
\(\partial_h V_a(x)-\lambda(A/2+B_p)\)
has expected squared norm at most \(C\lambda^4\). Indeed \(P_H Q_a h=0\) by translation invariance and separation of the frequencies. The first-order term is \(\lambda P_H T_h x\), which is exactly the differentiated polynomial, up to a change at nonzero \(a\) of second probability norm at most \(C\lambda |a|\le C\lambda^2\). Use locality, \(\|h\|_2=1\) and bounded coordinate second moments for this change. The local action remainder has second norm at most \(C\lambda^2\) by bounded fourth coordinate moments. The projected Jacobian Hessian contributes at most \(C\lambda^2\) by (5). This proves the gradient estimate. By (7) the standard deviation of this difference is \(O(\lambda^2/r)\).

Now \({\rm sd}(A/2+B_p)\le C\) by (7), (9), (10), since \(\zeta\) is bounded. Hence replacing the variance by \(\lambda^2{\rm Var}(A/2+B_p)\) costs at most \(C\lambda^3/r\). The quadratic part gives the trace in (13) by (9). The linear variance is \(O(\zeta^2)\) before the factor \(\lambda^2\), and the mixed covariance is \(O(\lambda r^{-2}\zeta)\) by (9)–(10). This proves (13). The factor \(1/2\) in front of the trace is essential. The quadratic optimization in YM-R369 subtracts a full trace.

Combining (11)–(13) with YM-R369 (8) gives
\[
 \boxed{\displaystyle
   |\Phi_a''(z)[h,h]-Q_a[h,h]|
       \le C\left(\lambda\zeta(d_h+b^{-1})
          +\lambda^2(\zeta^2+\lambda r^{-2}+r^2+d_h+b^{-1})\right).} \tag{14}
\]
The two traces here contain \(G_H\), with zero value on the whole low sector. The identity at zero angles controlling their combination in YM-R369 allows cost \(O(r^2)\) from the removed frequencies, and leaves the original twelve angular columns in the Jacobian.

To check the endpoint, divide the right side by \(d_h^2\). The terms involving \(\zeta\) cost at most \(C(\lambda b\zeta+(\lambda b\zeta)^2)\), where
\[
        \lambda b\zeta\le\epsilon_*+C b\lambda^2 r^{-2}L^4
                                      \le\epsilon_*+C c_* r L^4.
\]
The terms with \(\lambda r^{-2}=r^2\) and \(r^2\) cost at most \(C(\lambda b r)^2\le C c_*^2\). The remaining terms cost \(C\lambda^2 b=o(1)\). Choose \(\epsilon_*,c_*\) small relative to the constant in \(Q_a\succeq cD\), then take \(t\) sufficiently large. This proves (3) by homogeneity.

### 5. Boundary mass and a deterministic input for coverage

The marginal probability proportional to \(e^{-\Phi_a(z)}\) on \(\Omega_L\) is translation invariant and has \(\mathbb E z=0\), since all constant modes are absent. By the second line of (3) the variance inequality with \(C D^{-1}\) holds there with every linear tilt as well, using the same convex exhaustion. The diagonal of the low inverse is bounded by
\[
       C W^{-1}\sum_{0<\rho_p\le2r}\rho_p^{-2}\le C' r^2
\]
by the four-dimensional frequency count. Thus the low marginal satisfies
\[
        \Pr\left\{\lambda\|z\|_\infty>\epsilon_*/(2b)\right\}
             \le C W\exp\big(-c\epsilon_*^2/(\lambda^2 b^2 r^2)\big).
\]
For the high boundary use \(C W\exp(-c r^4/\lambda^2)\) from the conditional bound in Section 2, uniformly in \(z\). This proves the stated probability estimate after choosing \(c_P\) small. The argument uses a fixed product cutoff. If the high domain depends on the low coordinates, differentiation as in (11) could introduce additional boundary terms.

For a connection with the actual periodic integral, one needs representatives in the original product chart with **both** bounds
\[
       b\|\Pi_L v\|_\infty<\epsilon_*,\qquad
          r^{-2}\|\Pi_H v\|_\infty<d_*,
\]
where \(\Pi_L,\Pi_H\) are the exact rectangular projectors on the ordinary slice, the angular tuple satisfies (1), and the gauge frame is pinned. A deterministic continuation giving this placement may start after a permitted change of wrapping signs. For a signed sector weight supported on prescribed handle angles one needs unshifted placement on that support except for a separately controlled probability error. One also needs a multiplicity or injectivity statement and a comparison of the complement with the original Wilson integral. The low and high tail estimates of this section presume the local chart density at the outset and cannot supply that latter comparison.

## Not done / not checked

GAP: The proof is a proposed uniform curvature estimate conditional on the stated constant-background and trace calculations. The bootstrap of the high mean, the weighted covariance defect (8), the centered quadratic variance (9), and the absolute angular terms in (12) require independent checking. No pressure error estimate on the larger domain follows just from (3).

GAP: Global placement, injectivity, adequate pressure and action remainders and the angular integration are separate problems. The statement does not give a physical-scale seed or a continuum mass gap.

## Resume here

Check the fixed high boundary and the estimate on \(\langle R_c,G T u\rangle\) in (9). For an extension to the Wilson probability, retain the exact product domain (2) when evaluating its integral and prove high-probability coverage at the target widths independently.
