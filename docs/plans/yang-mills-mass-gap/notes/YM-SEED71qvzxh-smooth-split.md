# YM-SEED71qvzxh. A smooth frequency split in the Wilson entropy bound

## Result

Use the ordinary periodic isotropic fundamental SU(2) Wilson law at coupling t, price \(1-\operatorname{Re}U_f\) in unit quaternions, and product probability Haar. In the notation of R404 let \(g(N)\) be the log integral, \(W=\prod_i N_i\), \(p_\infty(t)\) the limiting log integral per site, and B a triple of spatial periods with product \(V_B\). Let \(T_B\) be the positive, fully gauge-projected transfer at those periods. Write
\[
 z_B(h)=\log\operatorname{Tr}(T_B/\|T_B\|)^h,\qquad
 K(h;B)=2g(h,B)-g(2h,B)=2z_B(h)-z_B(2h).
\]
Put \(L=\log t\). Under the antecedents listed below, for some fixed \(c>0\) and all sufficiently large t, use
\[
       b_*=\lfloor c\,t^{2/3}L^{-5/3}\rfloor,\qquad
       s_b=2\lceil3b/4\rceil .
\]
The proposed simultaneous bounds are
\[
 \boxed{\begin{aligned}
  0\le z_B(h)/V_B\le K(h;B)/V_B
     &\le C t^{-2}L^6 && (h,B_i\ge s_{b_*}),\\
  0\le g(N)/W-p_\infty(t)
     &\le C t^{-8/3} L^{23/3} && (N_i\ge s_{b_*}).
 \end{aligned}}                                                   \tag{1}
\]
Periods are integers. There is no upper restriction on any period in (1). At \(B=(2m,2m,2m)\) this bounds the thermal log trace density for every admissible h, including all \(h=jm,\ j\ge1\) when \(m\ge s_{b_*}\). No small thermal contrast is assumed at any physical aspect.

R404 §7 gives density exponents \(1+3q,\ 1+4q\) on L for every fixed \(q>19/3\). This note proposes \(q=5/3\) at the same powers of t. Two changes are needed. A Gaussian variable restricted to the transition frequencies permits a smooth division of the chart while keeping the two integration domains independent. A transverse test through the entire upper band and a separate estimate of the gauge velocity reduce the logarithmic losses before entering the chart.

## Labels, antecedents and scope

**Conjectured** pending independent review. This is a conditional paper argument. **Source-claims** are the inputs to R404 and the parts of its argument specified below. In particular the small-torus chart, angular and pressure estimates behind R374, the entropy inequality on comparison laws and the projected-transfer recurrence are required. This note does not verify those dependencies. No numerical or formal test was made.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 19c482e7f "$N" | grep -E '/YM-R(343-|351-|355-|369-|370-|373-|374-|375-|379-|380-|388-|397-|398-|404-)'
~~~

* R351, R369, R373 and R375 supply the deterministic chart, determinant derivatives, transverse trace cancellation and uniqueness estimates. Sections 1–3 below explain the changes to the high conditional and low marginal calculations of R373 and R404.
* R374 (2)–(4) on a small cube of side comparable to \(\sqrt t\), with its own hypotheses, is a separate probability input. We use the long-rectangle argument of R404 §4, including its smaller-width premise, and the grid construction and continuation of R379 and R380. Sections 4–5 give the changed scale checks. They use no probability inferred from an unproved placement in the larger chart.
* R397 supplies the information argument, R388 (2) its rectangular transfer application, and R398 the variable-step and all-axes comparisons. Sections 6–7 give the auxiliary-variable corrections and the induction closing the smaller-width premise. All comparisons keep t fixed.

### 1. The augmented chart

For an integer \(\sqrt t\le b\le b_*\) and \(b\le N_i\le2b\) set
\[
  \lambda=t^{-1/2},\qquad \tau=\lambda\sqrt L,\qquad
  r=A_* t^{-1/6} L^{1/6},\qquad s_0=r^2 .
                                                                    \tag{2}
\]
Here \(A_*\ge1\) will be a large fixed number and c will be chosen small after it. The numerical relations used in placement are
\[
     \tau/r^3=A_*^{-3},\quad L\tau b r\le cA_*,
       \quad L\tau/s_0=o(1),\quad b^{-1}\le\lambda,\quad
       s_0\sqrt t\longrightarrow\infty .
\]
All spatial and frequency calculations in the chart use **four** dimensions. Use counting norms on imaginary quaternion links and the ordinary mean-zero, co-closed slice \(\mathscr V\). With the notation of R373 the field after a choice of wrapping signs has representation
\[
        U'_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
        g_0=1,\quad v\in\mathscr V,\quad
        \max_i N_i|a_i|<.55\pi,\quad b\,\mathrm{dist}(a,\mathcal C)<\kappa .
\]
Here \(\mathcal C\) is the cone of collinear tuples. Let \(D\) be the positive scalar Laplacian acting componentwise, with symbol \(\rho^2=\sum_i|1-e^{\mathrm i p_i}|^2\). Take smooth real scalar Fourier multipliers
\[
       A=\cos\vartheta(\rho/r),\qquad B'=\sin\vartheta(\rho/r)
\]
where \(\vartheta=0\) through 1, equals \(\pi/2\) from 2 on, and is strictly intermediate in between. Write \(B'\) to distinguish this multiplier from the transverse triple. The low, high and transition spaces are the parts of \(\mathscr V\) on \(\rho<2r,\ \rho>r,\ r<\rho<2r\), respectively. In particular the first two overlap. Both multipliers have bounded maximum-norm operator norm on ambient arrays. Indeed A and \(1-B'\) have smooth compact cutoff symbols with counting kernels bounded by \(C r^4(1+r\,\mathrm{dist})^{-6}\) as in R379 (8).

Augment the original Wilson field by **one** independent centered Gaussian \(\xi\) on the transition space with covariance \(D^{-1}\) in scaled variables. Use the same \(\xi\) in all sign charts. In a specified chart let \(x=v/\lambda\). Make the orthogonal change of variables
\[
       z=A x+B'\xi,\qquad y=B'x-A\xi,\qquad
       x=A z+B'y,\quad \xi=B'z-Ay .                               \tag{3}
\]
Absent components are zero. On the transition this is a two-by-two orthogonal matrix for each real mode, and elsewhere it just assigns the mode. Use product domains
\[
  \lambda\|z\|_\infty<\epsilon_*/b,\qquad
  \lambda\|y\|_\infty<d_* r^2 .
\]
The low contribution \(v_1=\lambda A z\) has maximum norm at most \(C\epsilon_*/b\), and \(v_2=\lambda B'y\) has maximum norm at most \(C d_* r^2\) and frequencies \(\rho_\infty\ge r/2\). Both are co-closed and mean zero. Thus R375 (3) applies by linearity to the two contributions. Its first part uses only the bound \(b\|v_1\|_\infty\), with no frequency cutoff on that term. The other part uses just the lower frequency bound for \(v_2\). Apply the same argument to differences of two fields. Consequently the uniqueness proof R375 §§2–3 applies to the physical v for fixed wrapping signs. The same separation in R369 (7) gives the complement inverse of R373 §1. In particular there is no sharp projection of \(v_1\) in this step. Choose \(\epsilon_*,d_*,\kappa\) sufficiently small independently of b. Given the physical chart and \(\xi\), (3) is unique.

Write \(S_a(v)\) for the action in the chart, \(j_a(v)\) for the log ratio of its Jacobian to that at zero, \(Q_a=S_a''(0)\), and
\[
       V_a(x)=\lambda^{-2}(S_a(\lambda x)-S_a(0))-j_a(\lambda x).
\]
At fixed angle the augmented negative log density up to a constant is exactly
\[
 \mathcal V_a(z,y)=
      \tfrac12\langle z,Dz\rangle+\tfrac12\langle y,Dy\rangle+
      \left[V_a(x)-\tfrac12\langle x,Dx\rangle\right],\quad x=Az+B'y .
                                                                    \tag{4}
\]
This follows from the free quadratic form of \(\xi\) and the commutation of (3) with D. Every angle-dependent factor of the original law must still be included when integrating a. No determinant from an inverse smoothing multiplier occurs.

### 2. High conditional estimates

Here \(G=D^{-1}\) on the high space, zero elsewhere, and \(\overline G=B'G B'\) is the reference covariance for the high contribution to x. Ambient extensions include the ordinary transverse projection \(\Pi\). In particular
\[
             \|\overline G\|_{\infty\to\infty}\le C r^{-2}.        \tag{5}
\]
On smooth shells of radii \(s\gtrsim r\) the symbol \((B')^2\Pi/\rho^2\) has derivatives of order j bounded by \(C_j s^{-2-j}\). The counting kernel on a shell is bounded by \(Cs^2(1+s\,\mathrm{dist})^{-6}\) by the difference proof of R373 §2. The geometric sum of its first norms proves (5). We will also use the same bound with just one \(B'\). The vanishing at the lower edge is smooth, even for that multiplier. The coordinate variances of G and \(\overline G\) are bounded by the normalized inverse-square sum.

The determinant bounds R373 (5) hold on the product by the complement bound of §1. We use \(c_1D\preceq Q_a\preceq C D\) on the slice, translation invariance and \(\|Q_a-D\|\le C/b\). The high Hessian of (4) is at least \(D/2\) for large t. Indeed the perturbation from D is at most \(C(b^{-1}+d_*r^2+\lambda^2)\) by bounded incidence and the Jacobian bound, and \(D\ge r^2\) here. This gives the variance inequality with inverse \(2G\) for the high conditional, also after linear tilts. Write \(m_y=E y,\ u=y-m_y,\ w=Az+B'm_y\). In scaled units
\[
      \|m_y\|_\infty\le C\lambda r^{-2},\qquad
      \zeta:=\|w\|_\infty\le C\epsilon_*/(\lambda b)+C\lambda r^{-2},
      \qquad
      (E\|x\|_\infty^j)^{1/j}\le C_j\sqrt L .                     \tag{6}
\]
To verify this, first assume \(\|m_y\|_\infty\le1\). The tilted variance gives centered sub-Gaussian coordinates of u and \(B'u\), so the coordinates of x have bounded fixed moments. In
\(\nabla_y\mathcal V_a=Dy+R\),
the residual R is \(B'\) times the projection to the slice of the ambient residual of R373 §2. The ambient mean is \(O(\lambda)\) entrywise by its local expansion and the individual Jacobian derivative bound. The constant first derivative of the action is projected out. Integration by parts gives \(m_y=-G E R\) up to errors smaller than every power of \(1/t\). As in R373, insert a smooth cutoff in y between half and three quarters of its allowed maximum. Its cost, including removal in all the polynomial tests below, is polynomial in t times \(e^{-c_1 r^4/\lambda^2}\) by the coordinate tails. Here \(r^4/\lambda^2=A_*^4t^{1/3}L^{2/3}\), \(W\le16t^{8/3}\), and the chart derivative bounds are polynomial. The one-factor version of (5) gives the first bound of (6), strictly less than \(1/2\) for large t. At \(z=0\) the conditional is translation invariant and has zero mean in the high space. Continuation along each low segment now justifies the assumption. This proves (6).

For clarity we specify the fluctuation inputs from R404 §§2–3 in these variables. Put
\[
      \eta=\lambda\sqrt L/r,\qquad \chi=G^{-1/2}u,\qquad
      \mathcal R=G^{1/2}(R-E R),
\]
using the inverse only on the high space. The derivative of \(\mathcal R\) in \(\chi\) has fourth mean norm at most \(C\eta\), in the sense \((E\|\partial_\chi\mathcal R\|_{\rm op}^4)^{1/4}\le C\eta\). Indeed in the first-difference cubic bound of R404 (7) the two tests now have the form \(B'G^{1/2}f\). Their first differences have second norm at most 1, and their second norms are at most \(1/r\), for unit f. The bound is \(C(q/r+(q^2+\lambda^2)/r^2)\) with \(q=|a|+\lambda\|x\|_\infty\). Equation (6) proves the assertion. Thus
\[
    \mathrm{Cov}(\mathcal R)\preceq C\eta^2 I,\qquad
    \|\mathrm{Cov}(\chi)-I\|\le C\eta .
\]
The first follows by variance in whitened coordinates and the second by integrating the derivative of a linear test, as in R404 (8).

For any real unit low test h let \(l=A h,\ d_h=\|D^{1/2}h\|_2\), let \(T_l=S_0'''(0)[l,\cdot,\cdot]\) on the slice, and put
\[
     F=G^{1/2} B'T_l B' G^{1/2},\qquad J=\langle\chi,F\chi\rangle.
\]
R369 (8) gives \(\operatorname{Tr} F^2\le C\). The external frequencies have length at most \(2r\) and both retained internal ones have length at least r. Including the multipliers bounded by one can only decrease the sum of squared matrix entries. The two conclusions of R404 (9) are
\[
  \operatorname{Var}J=2\operatorname{Tr}F^2+O(\eta),\qquad
  |\operatorname{Cov}(J,\langle p,u\rangle)|\le C\eta\|G^{1/2}p\| .
                                                                    \tag{7}
\]
Indeed integrate the divergence of \(F\chi(J-EJ)\) against the whitened law. The main term \(2E\|F\chi\|^2\) has the stated value by the covariance bound. The correction pairs J with \(\langle\mathcal R,F\chi\rangle\). It costs \(O(\eta)\) by the variance inequality, the fourth moment of \(\partial_\chi\mathcal R\), \(E\|F\chi\|^4\le C\) from linear tails, and \(E\|F\mathcal R\|^2\le C\eta^2\). Integrating the derivative of \(J-EJ\) in a constant direction proves the second assertion since its mean derivative is zero. The cutoff argument above applies throughout.

### 3. The low curvature, including the new mixed block

Put \(\Phi_a(z)=-\log\int e^{-\mathcal V_a(z,y)}dy\) on the fixed high domain. The reference quadratic on z is \(Q_L=D+A(Q_a-D)A\), comparable to D since its quadratic form is \(Q_a[A h,A h]+\|D^{1/2}B'h\|^2\). We claim
\[
       c_2 D\preceq\Phi_a''(z)\preceq C D .                        \tag{8}
\]
In the formula \(E\partial_h^2\mathcal V_a-\operatorname{Var}(\partial_h\mathcal V_a)\) the expectation, by R404 §3, equals
\[
 \begin{split}
 Q_L[h,h]
  &+\lambda^2\big(\tfrac12\operatorname{Tr}(\overline G
            S_0''''(0)[l,l,\cdot,\cdot])-j_0''(0)[l,l]\big)\\
  &+O\big(\lambda\zeta(d_h+b^{-1})+
                       \lambda^2(\zeta^2+\eta)\big).
 \end{split}
\]
In detail the cubic with w costs \(C\zeta(d_h+b^{-1})\) by moving the first difference to a test, using \(\|l\|\le1,\ d_l\le d_h\). In the fourth derivative the centered covariance of \(B'u\) differs from \(\overline G\) by \(O(\eta)\) at any pair of coordinates by the whitened covariance bound. The products of two external entries have bounded absolute sum on local lists. The higher local terms have bounded entry moments and the Jacobian change before multiplication by \(\lambda^2\) costs \(C\lambda L=O(\eta)\) by R373 (5).

For the variance define \(p=B'T_l w\) projected on the high space. The first difference in R373 (10) gives \(\|G^{1/2}p\|\le C\zeta(1+d_h/r)\le C'\zeta\). There is now a **linear mixed term** in the centered derivative,
\[
       \langle p_0,u\rangle,\qquad p_0=B'(Q_a-D)A h,\qquad
       \|G^{1/2}p_0\|\le C d_h/(b r^2)=:e_h .                     \tag{9}
\]
Indeed \(Q_a\) is translation invariant, so only transition frequencies occur and the transition part of h has norm at most \(d_h/r\). Use \(\|Q_a-D\|\le C/b\) and one inverse square root on the high band. After subtracting that mixed term and \(\lambda(J/2+\langle p,u\rangle)\), the standard deviation of the remaining derivative is at most \(C\lambda^2/r\). To see this, take the high gradient as in R373 (13). The constant mixed part was removed in (9). The order-\(\lambda\) local term cancels against the high gradient of the displayed quadratic and linear tests, using \(x=w+B'u\). The coefficient change costs \(O(\lambda/b)\) and the next Taylor and determinant terms \(O(\lambda^2)\) in second probability norm of the counting gradient, by bounded incidence, the fourth entry moments and \(\|l\|\le1\). The extra high multiplier has norm at most one. Apply high variance.

Consequently (7) gives
\[
  \operatorname{Var}(\partial_h\mathcal V_a)
       =\tfrac12\lambda^2\operatorname{Tr}F^2+
         O\big(\lambda^2(\zeta^2+\eta)+\lambda e_h+e_h^2\big).
\]
Here \(\zeta=O(1)\) and \(\lambda/r\le\eta\). The last two errors divided by \(d_h^2\) are \(O(\lambda/r^2+(br^2)^{-2})=o(1)\) since \(d_h\ge c_3/b\).

The trace cancellation of R369 (8) applies to the two contractions and Jacobian together, leaving \(O(r^2+d_h+b^{-1})\) before \(\lambda^2\). To check the change from full inverse covariance, each changed summand in the quadratic loop has at least one internal length at most \(2r\), hence both at most \(4r\). Its normalized absolute cost is bounded by the sum of the two inverse squares, summed on this region, \(O(r^2)\). For the single fourth-order contraction just one such sum suffices. The external l is supported through \(2r\), and the bounds on the full transverse comparison scale by its squared norm and \(\|l\| d_l\). No external polarization is differentiated.

The remaining ratios to check are
\[
 \lambda b\zeta\le C\epsilon_*+C b\lambda^2 r^{-2},\qquad
 b\lambda^2 r^{-2}=O(L^{-2}),\quad
 \lambda^2 b^2(r^2+\eta)=O(L^{-3}),\qquad
 \lambda^2 b=o(1).
\]
Thus (8) follows by choosing \(\epsilon_*\) small enough. In the chart at fixed a the low mean is zero by translation invariance, and the low inverse diagonal costs \(C r^2\) by the inverse-square sum. The high mean was bounded in (6). The corresponding tilted variance inequalities give the original chart tail bound of R404 (12) with a changed constant,
\[
    C W\left[e^{-c_4/(\lambda^2 b^2 r^2)}
                    +e^{-c_4 r^4/\lambda^2}\right] .              \tag{10}
\]
This bounds the probability that either norm exceeds half its threshold at fixed angle. The first exponent grows at least as a constant times \(L^3\). This is still a chart statement and does not yet prove placement.

### 4. Placement inputs, including a test through the top frequencies

Use a **fixed** large failure exponent, for example 100, allowing larger fixed exponents in the input estimates to cover polynomial unions. For large b use the induction hypothesis R404 (14) at \(b'=\lfloor b/4\rfloor\) if \(b\ge5\sqrt t\). Section 7 closes it. Denote the small even cube side in R404 §4 by \(m_0\asymp\sqrt t\), choosing its constant sufficiently small for these fixed exponents and \(N_i\ge4m_0\). We claim the same input as R404 (13) on all its prescribed rectangles, with n the larger side,
\[
             |1-U_{\partial\mathcal R}|
                    \le C\tau(\sqrt n+n r/L).                     \tag{11}
\]
Here and below placement constants can be taken independently of \(A_*\ge1,\ c\le1\), with the lower threshold on t allowed to depend on those fixed numbers. We give the range checks for R404 §4.

* R374 covers \(n\le m_0\). Up to \(b<5\sqrt t\) a bounded number of subdivisions suffices for the rest. For larger b the offsets of width \(\lceil\sqrt b\rceil\) fit within \(m_0/4\), and the jump estimates R404 (15)–(17) use \(\sqrt{b/t}=o(1),\ b\tau^2 L^2=o(1),\ b^{3/2}\le t\). In particular \(b^{3/2}\tau^3L^2\le\lambda L^{7/2}\). All placement lists have polynomial size.
* The unobserved length in R404 (19) is at least \(b/2\ge s_{b'}\). The induction hypothesis gives \(z_B(j)\le C L^2\) there, with a uniform constant since \(B_i\le2b\). The displacement cost \(C\lambda L^5\sqrt n\) at \(n\ge m_0\), divided by \(\tau n\), is \(O(t^{-1/4}L^{9/2})=o(r/L)\).
* In R404 §4.4 the straightening cost divided by \(\tau n\) is at most \(C(\sqrt b/m_0+m_0^{-1/2})\). This is \(O(t^{-1/6}L^{-5/6}+t^{-1/4})=O(r/L)\). A bounded ratio here suffices. No extension of R374 to cubes larger than \(m_0\) is used.

Use R404 §5 and R380 §2 to choose wrapping signs, a periodic grid frame and provisional link logarithms u, so the framed field is \(e^u e^{a^0}\). We need
\[
 \begin{gathered}
 \max_i N_i |a_i^0|\le.53\pi,\qquad b\,\mathrm{dist}(a^0,\mathcal C)=o(1),\\
 \|u\|_\infty\le C\tau,\qquad \|C_{s_0}u\|_\infty\le C\tau r .
 \end{gathered}                                                     \tag{12}
\]
Here \(C_s\) are the smooth scalar multipliers of R379 (8), equal to one through \(\rho=2s\) and zero from \(4s\) on. For the handle and interpolation estimates, \(\tau\sqrt b=o(1)\), \(\tau b r/L=o(1)\) and \(\tau^2(b+b^2r^2)=o(1)\). The per-level \(r/L\) term in (11) sums to \(O(r)\). Thus the denominator argument R404 (20) still gives the discrepancy \(C\tau(R_k^{-1/2}+r)\) at grid scale \(R_k\). Through \(n_0=\lceil r^{-2}\rceil=o(m_0)\) the short path proof R380 (5) gives \(C\tau\sqrt n\). In converting products to sums the remainder divided by \(\tau\sqrt n\) costs at most
\[
             C n_0^{3/2}(\tau+b^{-1})\le C' A_*^{-3}.
\]
This only needs to be bounded for the partial summation in R380 (6). This proves (12).

We use **two** ordinary transverse tests, with \(\Pi\) the mean-zero co-closed projector,
\[
 \begin{split}
     K_r&=(C_r-C_{s_0})\Pi,\qquad K_1=(I-C_{s_0})\Pi,\\
     \|K_r u\|_\infty&\le C\tau r,\qquad
     \|K_1 u\|_\infty\le C\tau .
 \end{split}                                                       \tag{13}
\]
To see both, repeat R380 §§3–4 with upper scale \(v=r\) or 1, using a final smooth multiplier away from zero to complete the latter band. The kernel on each dyadic shell of radius s has first norm \(O(1)\), second norm \(O(s^2)\), and decay \(C s^4(1+s\,\mathrm{dist})^{-8}\). At frequencies of order one these are the same estimates for a smooth function on the frequency torus. Consequently the summed first norm is \(O(L)\), first distance moment \(O(1/s_0)\), and the omitted tail beyond \(m_0/3\) has first norm \(O((m_0 s_0)^{-4})=o(\tau r)\).

On the small comparison cube, restricting a shell row keeps those first and second norm bounds. Its counting inverse-Laplacian norm squared as in R380 (11) is at most \(C s^2\), by separating the frequencies below s from the rest on the small torus. Thus the summed row has inverse-square-root norm at most \(C v\). The test R380 (9) with output threshold \(C\tau v\) has the same required small-chart probability by R380 (10), including all reflected placements. The angular constant is killed up to the tail, and the local Taylor errors cost \(C L\tau^2=o(\tau r)\). Apply R374 (2)–(3) to the failure of **existence** of this local frame, as in R380 §3, then sum the polynomial list. The relative-frame identity R380 (12) and the first distance moment cost \(C\tau^2(L+1/s_0)\) in transferring to u, which is \(O(\tau r)\) since \(\tau/r^3=A_*^{-3}\). The finitely many tests may have different local frames. Both conclusions then hold for the same grid frame. This proves (13) at the chosen failure power in the original Wilson law.

### 5. The continuation with a separate gauge-velocity estimate

Use the path \(e^{\sigma u}e^{a^0}\) for \(0\le\sigma\le1\) as in R380 (14). Denote its gauge by G, its mean-zero gauge velocity by \(\xi_g=G^{-1}\dot G\), and put \(w_v=\dot v,\ h_a=\dot a\) in unscaled coordinates. This velocity has no relation to the auxiliary Gaussian. Write
\[
  Y=\operatorname{Ad}(G^{-1})u=M_0(a)(\xi_g,w_v,h_a)+N_{\rm nl},
  \quad
  M_0(a)(\xi_g,w_v,h_a)_{x,i}
     =(\xi_g)_x-\operatorname{Ad}(e^{a_i})(\xi_g)_{x+i}
                       +(w_v)_{x,i}+L_{a_i}(h_a)_i ,
\]
where \(L_a\) is the right-trivialized exponential differential. Use
\[
 \begin{gathered}
  V=\|v\|_\infty,\quad V_r=\|C_r v\|_\infty,\quad X=\|\xi_g\|_\infty,
  \quad F=\|\nabla\xi_g\|_\infty+\|w_v\|_\infty+|h_a| .
 \end{gathered}
\]
From R380 (15), at either \(s=s_0,r\),
\[
  \|N_{\rm nl}\|_\infty\le C V(F+X),\qquad
  \|C_s N_{\rm nl}\|_\infty\le C[(V_r+V^2)X+s_0^{-1}VF] .         \tag{14}
\]
Indeed move the shifted gauge velocity through \(C_s\) in the term linear in v, paying its nearest-neighbor gradient times the first moment. Also \(C_{s_0}=C_{s_0}C_r\) for large t.

Let \(W_a,J_a\) be the \(w_v,\xi_g\) outputs of \(M_0(a)^{-1}\). Their maximum-norm kernel bounds are
\[
 \begin{split}
 \|W_a\|&\le C L,\qquad
 \|(I-C_{s_0})(W_a-\Pi)\|+\|(C_r-C_{s_0})(W_a-\Pi)\|
                                        \le C/(b s_0),\\
 \|J_a\|&\le C b,\qquad
                     \|J_a(I-C_{s_0})\|\le C/s_0 .
 \end{split}                                                       \tag{15}
\]
For the first line use R379 (13) and R380 (17), completing the smooth top band as in (13). For the second, on nonzero frequencies let \(z_i'=1-e^{\mathrm i p_i}\), \(B'_i(p)=I-e^{\mathrm i p_i}\operatorname{Ad}(e^{a_i})\) just in this formula. The symbol of \(J_a\) is \(((z')^* B'(p))^{-1}(z')^*\), with the zero mode set to zero. For \(\rho\gg1/b\) its smooth shell derivatives of order j are \(O_j(\rho^{-1-j})\) by the inverse rule, since \(|a|\le C/b\). Their shell operators cost \(O(1/\rho)\) by the kernel argument of R379 (14). The \(O(1)\) modes with \(\rho\le C'/b\) have symbols \(O(b)\) separately by the angular cap as in R373 §1, and are absent in the high complement. Sum geometrically. The order-minus-one operator does not need a factor L.

Bootstrap up to \(V<K_0\tau,\ V_r+|a-a^0|<K_0 L\tau r\) and the angular cap. Along the prescribed path \(\|\nabla G\|_\infty\le C(\tau+V+b^{-1})\) by the endpoint link identity. Thus (12)–(13) also hold for Y, with a commutation error \(C(1+K_0)\tau^2/s_0\) by the first moments. Once \(A_*\) is sufficiently large after \(K_0\) this is at most \(\tau r\). Using (15) on the band and the low piece \(C_{s_0}Y\) separately gives
\[
 \|W_aY\|_\infty\le C\tau,\qquad
 \|C_r W_aY\|_\infty\le C L\tau r,\qquad
 \|J_aY\|_\infty\le C\tau(b r+s_0^{-1}).
\]
Here \(1/(b s_0)\le \lambda/s_0=O(r)\) and \(Lr=o(1)\). The angle output is bounded by \(C\tau r\) from the constant mode of \(C_{s_0}Y\). The gradient of the gauge output follows directly from \(M_0\), at cost the source, the two other outputs and \(C X/b\).

Put \(D_*=b r+s_0^{-1}\) in this paragraph and
\[
          H_*=\max\{F/\tau,\ X/(\tau D_*),\
                     \|C_r w_v\|_\infty/(L\tau r),\ |h_a|/(\tau r)\}.
\]
The contribution to this maximum from the nonlinear source can be bounded using
\[
  \|N_{\rm nl}\|_\infty\le C_{K_0}\tau^2 D_* H_*,
  \qquad
  \max_{s=s_0,r}\|C_s N_{\rm nl}\|_\infty
       \le C_{K_0}\tau^2(L rD_*+s_0^{-1})H_* .
\]
In fact the \(w_v\) output costs \(C L\|N_{\rm nl}\|_\infty\) and the smoothed one costs \(C L\|C_r N_{\rm nl}\|_\infty\). The gauge output costs
\(C(b\|C_{s_0}N_{\rm nl}\|_\infty+s_0^{-1}\|N_{\rm nl}\|_\infty)\).
Use \(b r\le D_*,\ D_*/b=r+1/(b s_0)\le C\) and the constant-mode bound \(C\|C_{s_0}N_{\rm nl}\|_\infty\) for the angle. The resulting inequality is
\[
       H_*\le C_0+C_{K_0}
            \left(L\tau D_*+\frac{\tau}{r s_0}\right)H_* .         \tag{16}
\]
In particular the \(s_0^{-1}VF\) term in (14) uses the unsmoothed bound \(F/\tau\), without an extra L. This is why (13) includes \(K_1\).

Choose \(K_0>8 C_0\), then \(A_*\) large and c small enough that (16) absorbs, using \(L\tau D_*\le cA_*+o(1)\) and \(\tau/(r s_0)=A_*^{-3}\). The constant \(C_0\) is absolute after fixing the placement failure exponent, since the only \(K_0\)-dependent commutation error in the prescribed source was already bounded by \(\tau r\) by enlarging \(A_*\). For a homogeneous output the same estimates drop \(C_0\) and need no prescribed-source bound on G. They prove invertibility by equality of dimensions. Integrate the velocities through unit time as in R380 §5, decreasing c further to keep the angles inside the \(.54\pi,\kappa/2\) margins. Indeed \(b\tau r\le cA_*/L\), and the initial angle displacement from the cone is \(o(1/b)\). This closes the strict bootstrap and gives continuation by compactness at fixed box. Pinning the frame by constant conjugation leaves the norms unchanged.

Finally \(A C_r=A\), so \(\|A v\|_\infty\le C K_0 L\tau r\). Also \(\|B' v\|_\infty\le C K_0\tau\). The unscaled auxiliary terms \(\lambda B'\xi,\lambda A\xi\) have maximum norms at most \(C\tau r\) except with the chosen polynomial failure, by their diagonal covariance bound \(C\lambda^2 r^2\) and a union bound. Thus decreasing c after the chart thresholds are fixed gives \(\lambda\|z\|_\infty\le\epsilon_*/(2b)\), \(\lambda\|y\|_\infty\le d_*r^2/2\) in at least one sign image with failure at most \(t^{-100}\), by allowing a few extra powers upstream. This uses the actual Wilson law times the auxiliary Gaussian. The chart tails (10) were not used to infer it.

### 6. Information with one common auxiliary variable

Use the R397 ensemble. The finite label I has positive priors \(\pi_i\) and positive smooth site-gauge-invariant likelihoods \(f_i(U)\) of mean one with \(\sum_i\pi_i f_i=1\) everywhere. Write
\(\bar E=\sum_i\pi_i\int|d\sqrt{f_i}|^2d\mu\)
in the original links of the ordinary Wilson law \(\mu\). For \(1\le s\le b\) we claim
\[
        I(I:U)\le C\big(L+(b/s)^4\big)+ C_E(s^2/t)\bar E .         \tag{17}
\]
In this section use unscaled variables \(z'=\lambda z,\ y'=\lambda y,\ \xi'=\lambda\xi\). The common reference law is the Wilson field times the independent Gaussian of \(\xi'\). The label likelihoods on this larger space still depend only on U. In particular the mutual information with the entire augmented input is exactly that with U.

**Selection and derivatives.** Use the four Lipschitz interior cutoffs of R397 §1 on each extended chart, for the angles and the two norms of §1. Let \(\chi_j\) be their product on sign image j, extended by zero. Construct \(s_j,s_\perp\) as the successive sine and cosine amplitudes of that note, with squares summing to one, and choose a record according to those squares. The fallback probability is at most \(t^{-100}\) by §5. The bound
\[
          \int\!\Big(\sum_j|d s_j|^2+|d s_\perp|^2\Big)
                          d\mu\,d\gamma(\xi')\le C/b^2             \tag{18}
\]
uses gradients in \((U,\xi')\), in the raw round and Euclidean metrics. The angle cutoffs have derivative \(C b/\sqrt W\) by R397 (6) since they are invariant under simultaneous conjugation. The norm cutoffs have polynomial derivative and their transition has probability smaller than every inverse power by (10) integrated on each specified sign image. To check the probability, integrate first under the actual angle weights of that chart. Its full mass is at most one by injectivity including (3). No lower mass is needed.

For the polynomial derivative bound one must allow a pin rotation when \(\xi'\) is fixed. The mean-zero gauge solution in R397 (6) has \(\|d\xi_g\|_2+\sqrt W|\dot a|\le C\) and \(\|\dot v\|_2\le C(1+b)\) on a unit raw variation. Returning to the pinned gauge adds a conjugation of speed at most \(C b\), by Poincaré on the mean-zero generator and evaluation bounded by counting norm. Its extra term in \(\dot v\) has norm at most \(C b\sqrt W\) since the entries of v are bounded. The extended inverse (3) is orthogonal and the additional direct variation in \(\xi'\) costs only one. Thus even \(C(b+r^{-2})(1+b\sqrt W)\) suffices on the norm transitions. These estimates prove (18) by the product rule. The sign choice need only be independent of the chart's interior gauge variables, which holds because every pinned chart is unchanged by a site gauge fixed at the root, with \(\xi'\) unchanged. This applies simultaneously to the other sign functions since the center wrapping operations commute with the site gauges.

**Posterior bounds.** As in R397 use angle bins of side \(t^{-6}\) on a nonfallback record and take the unselected comparison probability on the entire bin times the product domain for \(z',y'\), with density given by (4) including all angle factors. The unnormalized reference has mass at most one and comparison divergence at a record of true probability \(P_d\) is at most \(-\log P_d\), since \(s_j^2\le1\). On this record use the same dyadic scales u down to s as in R397. Observe all orthonormal coefficients with \(\rho_\infty<1/u\) of **each** of \(z',y'\) on its own space, with independent Gaussian noise of standard deviation \(u/\sqrt t\). There are at most twice the original row bounds and the total is at most \(C(b/s)^4\). The row map on the direct sum has norm at most one.

At \(u\ge 2/r\) only low coordinates have been observed because a high frequency has \(\rho_\infty\ge r/2\). The low marginal has Hessian at least \(ctD\) by (8), and at least \(c't/u^2\) after adding the penalties, including the initial scale b by the spectral minimum. The high conditional has Hessian at least \(ct r^2\). The mixed block has norm at most \(C t r^2\) by (4) and the local Hessian bound used in §2. Thus R397 §3 combines the low and high log-Sobolev inequalities with constant \(C u^2/t\). Specifically the high conditional covariance term for the derivative of a root second moment uses the Lipschitz constant \(C t r^2\) times the high log-Sobolev constant \(C/(t r^2)\), a bounded product. The low observations do not change that conditional.

At \(u\le2/r\) the full Hessian in the two unscaled variables is bounded below by
\[
       t(D\oplus D)-C t(b^{-1}+d_* r^2+t^{-1})I .
\]
The most recent penalty supplies \(t/u^2\) on every frequency below \(1/u\) in **both** spaces. The others have that much free precision. Since \(1/u^2\ge r^2/4\), small \(d_*\) suffices for full curvature \(c't/u^2\). The two domains are convex and independent. At every scale the angular comparison uses the unchanged bound \(C W(t+b)\) of R397 (7) because the auxiliary density in (3) is independent of the angle. Thus the entire comparison posterior satisfies R397 (13) in the direct-sum gradient and the same \(W^{-1}\)-weighted angle gradient.

**Integration.** The record costs \(O(L)\). R397 §4 now charges at most \(C(L+(b/s)^4)\) for observations. Its standardized prediction bound uses just the preceding log-Sobolev constant, the row norm, and consecutive scale ratio at most two. The single comparison divergence pays all the observations together by data processing. For completeness the residual label likelihood relative to the comparison posterior has square root proportional to \(s_j\sqrt{f_i}\). Integrating its entropy bound over true records, labels and observations cancels all these scalar normalizations, as in R397 (19). The differential from \((z',y',a)\) to \((U,\xi')\) at fixed gauges costs a constant in the input metric \(\|dz'\|^2+\|dy'\|^2+W|da|^2\), by (3) and the forward exponential differential. The energies after summing are therefore at most \(C(s^2/t)(\bar E+b^{-2})\) by (18) and the pointwise ensemble identity.

On fallback the label given U still has its original probabilities independent of the auxiliary, even after the selection event. Thus the conditional information with \((U,\xi')\) on this record equals that with U alone. Use the amplitude
\[
             \widetilde s_\perp(U)=
                \left(\int s_\perp(U,\xi')^2\,d\gamma(\xi')\right)^{1/2}.
\]
Its integrated squared gradient is bounded by (18) by the norm inequality. R397 (20)–(21) on the original Haar product now charges at most \(C t^{-1}(\bar E+b^{-2})+C W(t+L)t^{-100}\). This step avoids any assertion of a full Gaussian log-Sobolev constant of order \(1/t\) for the auxiliary. Combining the charges proves (17).

### 7. Closing the induction and the range

Fix t sufficiently large once and proceed in increasing integer b from \(\lceil\sqrt t\rceil\) through \(b_*\). For \(b<5\sqrt t\) the placement proof needs no earlier trace. Otherwise \(b'=\lfloor b/4\rfloor\) is already reached. At that width maintain the weaker bound \(z_B(j)\le L^2 V_B/(b')^3\) for \(j,B_i\ge s_{b'}\). Section 4 used only this weaker envelope, never a power of the constant in (17).

For each \(B_i\in[b,2b]\), apply R388 (2) in its rectangular form and R398 §1. Namely take \(\alpha=3/4,\ J=\lceil8L/|\log\alpha|\rceil,\ \delta=(1-\alpha^{1/32})/8\), \(k_j=\lfloor\delta b\alpha^{j/32}\rfloor\) for \(0\le j<J\). Step backward from \(s_b\) by \(2k_j\) at a time. The total removal is at most \(b/4\) and \(k_j\ge(\delta/2)b\alpha^{j/32}\) eventually since \(b t^{-1/4}\to\infty\). At each longer ring duration n use (17) at \(s=k_j/\sqrt{1440\sinh(2) C_E}\), enlarging \(C_E\) if necessary. This gives
\[
           z_B(n)\le\alpha z_B(n-2k_j)
                   +C(1-\alpha)[L+(b/k_j)^4].
\]
The geometric tail from the power-four charge is summable and \(\alpha^J\le t^{-8}\) kills the terminal crude \(O(t b^4)\). Thus \(z_B(h)\le C L\) for these B and all \(h\ge s_b\) by monotonicity. R398 §2, using positivity in every axis, permutation symmetry and \(2b-s_b\ge b/3\), gives
\[
  z_B(h)\le K(h;B)\le C L V_B/b^3\quad(h,B_i\ge s_b),
  \qquad 0\le g(N)/W-p_\infty(t)\le C L/b^4\quad(N_i\ge s_b).
\]
These constants are uniform in the induction. Increasing the original threshold on t once ensures \(C L\le L^2\), so the weaker input holds at the next required width. Substitution of \(b_*\) gives (1).

The constants at the endpoint use one fixed placement power. First fix that power and the source small-cube width, the cutoff profiles, and the chart thresholds. Choose the velocity bootstrap constant, then \(A_*\), then c small, as in §5. The uniform statement is for those fixed choices. Alternatively \(r=t^{-1/6}L^p,\ b\le t^{2/3}L^{-q}\) with \(p>1/6,\ q>3/2+p\) gives the strict version. Then \(\tau/r^3\) and \(L\tau b r\) both vanish, and \(q>2-2p\) suffices for the straightening step. This gives any fixed exponent greater than 6 on L in the first bound of (1).

## Checks and limits

Independent Codex readers checked the overlap correction (9), the simultaneous use of the two local tests (13), the constants of the order-minus-one inverse (15) in the angular cap, and the common auxiliary and pin rotation in (18). The older R-series antecedents remain separate review dependencies.

**GAP.** At \(t\asymp\log m\) the total log trace bound still grows like \(O(m^3(\log\log m)^6/(\log m)^2)\). This improvement of the density does not prove an absolute thermal seed or a continuum gap.
