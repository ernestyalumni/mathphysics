# YM-R346 | Uniform Wilson pressure and slope up to square-root periods with a logarithmic loss

## Result

Consider the periodic fundamental \(SU(2)\) Wilson law with product probability Haar and total action \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. Write \(L=\log t\) and take \(t\) sufficiently large. For a sufficiently small fixed \(c_0>0\) let
\[
  \sqrt L\le b\le c_0\sqrt t/L^{3/2},\qquad
   B=(b,2b,2b,2b),\quad C=(2b,2b,2b,2b),\quad N=B,C               \tag{1}
\]
with integer periods. Use \(W=\prod_i N_i,\ q=9(W-1)\), the ordinary scalar Laplacian determinant \(D_N\) omitting the constant, and
\[
 \begin{aligned}
 I_N&=\int e^{-t S}\,dU,\qquad j(t)=\int e^{-t(1-\operatorname{Re}u)}\,du,\qquad
                 Z_N=I_N/j(t)^{3W},\\
 B_*(t)&=3\log\!\left(\frac{c_H(2\pi/t)^{3/2}}{j(t)}\right)
                  +\frac{\beta}{t},\qquad c_H=(2\pi^2)^{-1},\\
 E_N&=\frac{b^2}{t}+\frac{W L^3}{t^2}+t^{-10},\qquad
                 \eta_N=E_N+\frac{t^{-1/4}}{L}.
 \end{aligned}
\]
Use the common coefficient \(\beta\) of YM-R340 (1) and the bounded angular constant \(\gamma_N\) of YM-R162 Section 6. We propose the following extension of the range of YM-R333:
\[
 \boxed{\begin{aligned}
 Z_N&=e^{W B_*(t)}\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
                     \big(L+\gamma_N+O(L\eta_N)\big),\\
 t\mathbb E_N S&=\frac q2+3+\frac{\beta W}{t}
                         -\frac1{L+\gamma_N}+O(\eta_N).
 \end{aligned}}                                                       \tag{2}
\]
These estimates are at the actual bare parameter and use the ordinary unconditioned probability. The angular input includes \(\sup_N|\gamma_N|\le\Gamma\) uniformly in (1). Since \(W\le16b^4\), \(\eta_N\le(c_0^2+16c_0^4)L^{-3}+t^{-10}+t^{-1/4}/L\), uniformly \(O(L^{-3})\) throughout (1). For \(K_b=2\log Z_B-\log Z_C\) the consequences include
\[
 \begin{aligned}
 K_b&=\tfrac32 L+\log(2^{9/2}/\sqrt\pi)-3\log\Phi_b(2b)
            +2\log(L+\gamma_B)-\log(L+\gamma_C)+O(\eta_C),\\
 tK_b'&=\tfrac32+\frac{2}{L+\gamma_B}-\frac1{L+\gamma_C}+O(\eta_C)\\
      &=\tfrac32+\frac1L+\frac{\gamma_C-2\gamma_B}{L^2}
                                                   +O(L^{-3}).
 \end{aligned}                                                       \tag{3}
\]
Here \(\Phi_b(2b)\) is the positive scalar product in Section 3 below. The derivative fixes both geometries and is estimated only at values of \(t\) satisfying (1) for those periods.

Set \(b_0=\lfloor c_0\sqrt t/L^{3/2}\rfloor\). For sufficiently large \(t\), \(b_0\ge\sqrt L\). Let \(K(h,n,t)\) compare two length-\(h\) rings with one length-\(2h\) ring on the same spatial lattice of side \(2n\). At the same coupling we obtain the **spatial density** estimate
\[
       \boxed{\displaystyle
 0\le\frac{K(h,n,t)}{(2n)^3}\le C'\,\frac{(\log t)^{11/2}}{t^{3/2}}
                \qquad\text{for all integer }h,n\ge b_0.}           \tag{4}
\]
The total defect at the reference width grows as \(\tfrac32 L+\log L+O(1)\). The number of spatial sites on the physical trajectory still grows much faster than the inverse of the bound in (4).

## Labels

**conjectured**. Conditional paper synthesis. Use YM-R339 for coverage, YM-R341 for both restricted transverse estimates and YM-R340 for a common coefficient under the angular integral. For the remaining scalar and angular calculations we use YM-R162 and YM-R326 as identified below, with the measure conventions of YM-R333. Only the last spatial comparison uses YM-R165. No measurements or formal replay.

## Evidence

### 1. Errors at a fixed angular background

Use the ordinary slice
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\quad g_0=1,\quad
 D_1^*v=0,\quad\sum_x v_{x,i}=0,\qquad (D_1\xi)_{x,i}=\xi_x-\xi_{x+i}
\]
and the chart domain (1) of YM-R339. Thus \(\mathcal A\) has \(\max_i N_i |a_i|<0.55\pi\), distance less than \(\kappa/b\) to the collinear tuples and the transverse domain has \(b\|v\|_\infty<\epsilon\) in Euclidean link lengths. Choose \(\kappa,\epsilon\) first, small enough for all three inputs. Use the four-handle cutoff \(w=\prod_i\chi(H_i)\) of YM-R162 with \(\chi(h)+\chi(-h)=1\) and support within angle \(0.53\pi\). Averaging wrapping sign flips gives exactly sixteen times the weighted integral for any test of \(S\). By YM-R339 with failure exponent 100, restricting that weighted integral to the injective chart introduces total error bounded by
\[
                         16 t^{-100} I_N\sup |f(S)|                  \tag{5}
\]
for the test \(f\). We choose \(c_0\le1\) at most the corresponding coverage constant and then increase the threshold on \(t\), so that \(b\ge\sqrt L\) exceeds every lower threshold for the chart. No union across \(a\) is involved.

Put \(S_0=S_a(0),\ z=tS_0,\ Q=S_a''(0)\) on the slice, and write \(J\) for the chart density in the metric \(\sqrt W\,|da|\) on constants. At fixed \(a\) take \(Y,G_N,\nu\) as in YM-R341. Its estimates are uniform on exactly the domain of YM-R339, with the same handle cutoff. YM-R340 and YM-R341 both use the counting metric on the transverse slice, the stated constant metric and the same \(J\) and coefficient (19) of YM-R327. Use
\[
 \begin{gathered}
 e_a=\tfrac Wt(\beta_N(a)-\beta),\qquad
 L_a=W^{3/2} D_N^3 J(a,0)/\sqrt{\det Q},\\
 F_N=t S-q/2-3-\beta W/t,\qquad
                 P_N=16c_H^{3W+1} W^{3/2}(2\pi/t)^{q/2}
                                       D_N^{-3}e^{\beta W/t}.
 \end{gathered}
\]
YM-R341 (1) gives, for \(w_0=w_a(0)\),
\[
 \begin{aligned}
 e^{-\beta W/t}Y/G_N&=e^{e_a}(1+O(E_N)),\\
 \mathbb E_\nu w&=w_0+O(E_N),\\
 \mathbb E_\nu[w F_N]&=(z-3+e_a)\mathbb E_\nu w+O(E_N).
 \end{aligned}                                                       \tag{6}
\]
The last line subtracts the fixed-background term times the exact mean of the weight before charging the error. Otherwise the diverging extensive correction could multiply an error in the amplitude. There is no division by any weight.

YM-R340 (1), (10) give
\[
 \begin{aligned}
 \sup_{\mathcal A}|e_a|&\le C b^2\log(2b)/t=O(L^{-2}),\\
 W^3\int_{\mathcal A}(1+z)e^{-z} L_a
             (|e_a|+|e^{e_a}-1|)\,da&\le C t^{-3} L\,b^2/t .         \tag{7}
 \end{aligned}
\]
The second estimate is needed for the coefficient of \(L^{-2}\) in the slope. The pointwise estimate alone gives an error of that same order. The extra gain uses \(\int |y|^2 e^{-z/2}\,dy=O(t^{-3})\) on a fixed ball in the variables below, while the integral without \(|y|^2\) costs \(O(t^{-3} L)\).

### 2. Keep the signed angular term

The metric conversion and integration over the gauge give \(16 c_H^{3W+1} W^6\) multiplying the integral of \(e^{-z}J(a,0)Y\) against \(da\) with the desired expectation. Indeed there are \(4W\) Haar link factors, \(W-1\) gauge factors integrated out, and twelve constant components each with scaling \(\sqrt W\). After division by \(P_N\) the common measure is \(W^3 e^{-z}L_a\,da\), with the first line of (6) multiplying either the second or the third. Since \(W^3\int (1+z)e^{-z}L_a\,da=O(t^{-3}L)\), (6)–(7) allow replacement of the respective products by
\[
                   w_0,\qquad (z-3) w_0
\]
at integrated cost \(O(t^{-3} L E_N)\) each. Indeed, writing \(d_a=e^{e_a}-1\), the difference in the signed product equals
\[
    w_0\big((z-3)d_a+e_a+e_a d_a\big)
         +O\big(E_N (1+|z-3+e_a|)\big).
\]
Both errors are bounded by \(C(1+z)(|e_a|+|d_a|+E_N)\) since \(e_a\) is bounded. Thus the extra \(+e_a\) in the last line is charged even at a zero of the signed leading term.

Here are the determinant and angular inputs justifying the common measure estimate and identifying the two integrals. They do not involve a comparison of \(W/t\) with a constant. Take
\[
 y_i=W^{1/4}\operatorname{Im}e^{a_i},\quad
 f(y)=\sum_{i<j}|y_i\times y_j|^2,\quad z=2tf(y),\quad
 \theta_i=2N_i|a_i|.
\]
The collinear determinant formula of YM-R162 Sections 2–3, with its ordinary zero index omitted, gives \(L_a=L_{*,a}\) for collinear \(a\), where
\[
          L_{*,a}=\prod_i {\rm sinc}^2|a_i|\,
                           (D_N(\theta)/D_N)^{-2}.
\]
The twisted determinant ratio appears once. The comparison in YM-R326 (2) and the twist gradient estimate of YM-R162 (7) give
\[
       |\log L_a-\log L_{*,a}|
                    \le C\log(2b)\sqrt{S_0}
\]
on \(\mathcal A\), as in YM-R333 (14). For the twist use the squared distance to the best common line, since the loss of squared lengths upon projection sums to this distance squared. On all caps the comparison determinant stays between positive constants. Absorb \(C\log(2b)\sqrt{z/t}\) into \(z/4+C'\log^2(2b)/t\). Thus \((1+z)e^{-z} L_a\le C e^{-z/2}\), and the same bound for the difference from \(L_{*,a}\) includes the additional factor \(C t^{-1/2}\log(2b)\). With \(W^3 da/dy\) bounded this proves the stated size and an integrated replacement cost \(O(t^{-3}t^{-1/4})\). Here we used \(t^{-1/2}L\log(2b)=O(t^{-1/4})\). Outside the collinearity tube within the caps, \(S_0\ge c\kappa^4\), so extending the comparison integrals to those caps is harmless.

Multiplying the coordinate Jacobian by the sinc terms leaves the amplitude
\[
 A_N(y)=w_0(D_N(\theta)/D_N)^{-2}
                     \prod_i(1-|y_i|^2/\sqrt W)^{-1/2}
\]
extended by zero, as in YM-R162 (13). The smooth handle weight vanishes before the edge of the angular caps. Thus this extension is uniformly Lipschitz on \(\mathbb R^{12}\) with fixed containing ball and \(A_N(0)=1\). Formula (5) for the constant test has relative error at most \(16t^{-100}\), so the preceding estimates give \(I_N/P_N=O(t^{-3}L)\). Now apply (5) also to \(F_N\) with \(\sup|F_N|\le C t W\) and \(W\le t^2\). Both coverage errors after division by \(P_N\) fit the errors below:
\[
 \begin{aligned}
 I_N/P_N&=\int e^{-2tf(y)} A_N(y)\,dy+O(t^{-3} L\eta_N),\\
 (I_N/P_N)\mathbb E_N F_N
          &=\int (2tf(y)-3)e^{-2tf(y)}A_N(y)\,dy+O(t^{-3}L\eta_N).
 \end{aligned}
\]
The fixed-dimensional radial formulas of YM-R162 Section 6 give respectively
\(\pi^6(2t)^{-3}(L+\gamma_N+O(t^{-1/4}))\) and
\(\pi^6(2t)^{-3}(-1+O(t^{-1/4}))\) for the two leading integrals. Their ratio yields the signed assertion of (2), with error \(O(\eta_N)\). For the pressure use the exact identity
\(16c_H(t/(2\pi))^{9/2}\pi^6(2t)^{-3}=t^{3/2}/(2^{9/2}\sqrt\pi)\)
and the exact kinetic normalizer. The one-link asymptotic with an unspecified error of order \(1/t\) would be inadequate here.

### 3. Subtract the two extensive terms

The scalar product calculation in YM-R162 Section 7 gives
\[
 \frac{D_C}{D_B^2}=\frac{4}{b^2\Phi_b(2b)},\qquad
 \Phi_b(2b)=\prod_{k\ne0}\tanh^2(b\omega_k/2),\qquad
 \cosh\omega_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/(2b)).
\]
Over centered nonzero spatial momenta, \(b\omega_k\ge c|k|\), hence \(\Phi_b(2b)\) is bounded below by a positive constant. Use \(W_C=2W_B=16 b^4\) and \(W_B^3/W_C^{3/2}=8 b^6\). The \(\log b\) terms cancel and the common \(W B_*(t)\) cancels, giving the first line of (3). Differentiating the exact finite integrals at fixed \(b\) gives \(tK'_b=t\mathbb E_C S-2t\mathbb E_B S\). Both the extensive correction and the exact kinetic normalization cancel. Since \((q_C-2q_B)/2-3=3/2\), the second line of (2) yields the remaining lines of (3). We take no derivative of a moving-period error.

Finally YM-R165 (1) gives \(0\le K(h,n,t)\le(2n/b_0-1)^3 K_{b_0}\). This uses only the pressure, at unchanged \(t\). With \(K_{b_0}=O(L)\) and \(b_0^3\ge c t^{3/2}/L^{9/2}\) this is (4). The derivative comparison is confined to the reference geometries.

## Not done / not checked

GAP: The paper inputs and their composition need independent review. At \(t\asymp\log M,\ h=n=L_0 M\) for fixed \(L_0>0\), the resulting upper bound on the **total** cost is of order \(M^3(\log\log M)^{11/2}/(\log M)^{3/2}\). It diverges. There is no small physical seed, continuum construction, uniqueness statement or Yang–Mills mass-gap theorem here.

## Resume here

Check (6) and the angular loss (7) together, retaining the same \(\beta\) in the signed and unsigned formulas. A wider range needs a coverage argument and an error estimate in that range. A physical estimate needs a mechanism controlling the volume or the low-energy multiplicity beyond this local expansion.
