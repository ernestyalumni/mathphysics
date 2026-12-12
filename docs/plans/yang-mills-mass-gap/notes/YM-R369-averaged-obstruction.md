# YM-R369 | An averaged chart obstruction and the cost of optimizing fast modes

## Result

Consider periodic four-dimensional fundamental \(SU(2)\) Wilson theory in unit quaternions, with probability Haar on links, action \(S=\sum_p(1-\operatorname{Re}U_p)\) and weight \(e^{-tS}\). Use periods \(b\le N_i\le 2b\), \(W=\prod_i N_i\). We propose two diagnostics for enlarging the comparison range of YM-R351.

1. For the union of the sixteen wrapping-sign images of its fifth-norm chart, with fixed angular and size constants, in particular \(b[v]_5\le K\) for a constant \(K\) independent of \(b,t\), the Wilson probability is at most \(e^{-c W}\) if \(b\ge C\sqrt t\) and \(t\) is sufficiently large. The same conclusion holds for a chart imposing only a bounded \(b\) times the average link deviation from a constant field of size \(O(1/b)\), in any gauge.
2. At the identity angular tuple split the ordinary transverse slice into low and high Fourier modes. For a specific normalized low wave of frequency \(O(1/b)\), minimizing the **quadratic Hessian form** over the high components gives a negative term of order \(1/t\) in the raw action Hessian. It also gives a strictly negative term of that order in the Hessian of the scaled negative log density after including the gauge Jacobian. The assertions hold with probability tending to one in a precise local high-mode Wilson law. A cancellation in a fluctuation determinant accounts for only half of the quadratic relaxation term.

We prove the second assertion in the regime
\[
        \lambda=t^{-1/2},\qquad r=t^{-1/8},\qquad
                        \sqrt t\le b\le t^{5/8},                   \tag{1}
\]
with the precise formula in (3) below. The relative size of \(b\) and \(\sqrt t\) determines the sign after adding the bare positive eigenvalue. The test concerns a local coordinate density on one fiber with the constant tuple and low modes fixed at zero. It supplies a diagnostic for any proposed uniform curvature bound on a chart containing those points. It gives no frequency decomposition of a globally sampled Wilson configuration.

## Labels

**conjectured**. Paper calculation, using the Wilson chart derivative of YM-R351 and the flat constant-wave calculation of YM-R358. The first assertion is elementary and independent of those derivative estimates. The second uses a local determinant test, a uniformly convex high-mode restriction and integration by parts on that restriction. No measurements or formal replay.

## Evidence

### 1. A lower bound on the typical average chord

Use the positive \(12\)-plaquettes with varying origin \(x\) and select a fixed positive density of their first links \(e=(x,1)\) so that no face contains two selected links. For instance use origins whose coordinates belong to
\(\{0,3,6,\ldots,3(\lfloor N_i/3\rfloor-1)\}\)
in each axis, for large \(b\). The cyclic separation in any changing coordinate is at least three. The associated \(12\)-plaquettes are distinct. Conditional on all unselected links the selected links are independent. Each has a density relative to Haar proportional to \(e^{\langle v_e,U_e\rangle}\) with \(|v_e|\le 6t\), since its six incident prices each give one linear fundamental trace contribution, with inversions acting orthogonally. The conditional density is bounded by \(C(1+t)^{3/2}\). Indeed a ball in \(S^3\) about a maximizing pole of radius \((1+t)^{-1/2}\) has Haar mass at least \(c(1+t)^{-3/2}\) and log weight within an absolute constant of the maximum. For a zero tilt choose any pole.

The chord \(|U_p-1|\) of the selected plaquette is the distance of its marked link from a fixed point of \(S^3\), given the other links. For \(t\ge1\) the conditional probability of a chord at most \(c_1/\sqrt t\) is thus at most \(C c_1^3\) by the upper ball volume bound. Fix \(c_1>0\) making this at most \(1/16\). For \(m\ge c W\) selected links, the chance at least half have such small chords is at most \(2^m(1/16)^{m/2}\), uniformly in the exterior. Consequently except on a set of probability \(e^{-c'W}\),
\[
                      \frac1W\sum_p |U_p-1|\ge c_2/\sqrt t .
\]
In the chart, each plaquette compares by telescoping to the constant commutator, of chord \(O(b^{-2})\), with cost at most the sum of the four \(|v_e|\). The average is at most \(C b^{-2}+C W^{-1}\sum_e |v_e|\le C b^{-2}+C'[v]_5\). The same argument uses any average bound on link chord deviations in this frame. Plaquette chords are unchanged by gauge transformations or wrapping signs. This proves assertion 1 simultaneously for all representatives under the stated bound.

### 2. Precise curvature test

Let \(d\xi\) denote the link array \(\xi_x-\xi_{x+i}\) on \((x,i)\). Use the ordinary transverse slice
\[
 \mathscr V=\{v:\ d^*v=0,\quad\sum_x v_{x,i}=0\}.
\]
Directions and the three imaginary quaternion colors have the counting metric. Let \(D\) be the ordinary positive scalar Laplacian, acting componentwise on this slice, \(G=D^{-1}\) there. The same letter \(D\) on mean-zero sites denotes \(d^*d\). For a frequency \(p_i=2\pi n_i/N_i\) define
\[
 \rho_p^2=\sum_i |1-e^{\mathrm i p_i}|^2,\qquad
              \rho_\infty(p)=\max_i |1-e^{\mathrm i p_i}|.
\]
Use the orthogonal decomposition \(\mathscr V=\mathscr L\oplus\mathscr H\) into \(\rho_\infty(p)<r\) and \(\rho_\infty(p)\ge r\), respectively. The ordinary transverse projector at \(p\ne0\) is \(P_p=(I-zz^*/\rho_p^2)\otimes I_3\) with \(z_i=1-e^{\mathrm i p_i}\). The zero mode is excluded in both spaces. Write \(P_H\) for projection to \(\mathscr H\), and \(G_H\) for \(D^{-1}\) on that space, extended by zero.

Use the chart \(g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1}\) at \(a=0\). Set \(S(v)\) equal to the action evaluated in that frame and \(j(v)=\log J(0,v)-\log J(0,0)\) for the absolute Jacobian of the **full** chart, including angular columns before fixing \(a\). Denote the local scaled potential by
\[
                    V(x)=\lambda^{-2} S(\lambda x)-j(\lambda x).
\]
Here \(S(0)=0,\ S'(0)=0,\ S''(0)=D\) on the slice. At fixed high-mode cutoff \(d_*>0\) sufficiently small, consider the probability \(\nu_H\) of density proportional to \(e^{-V(y)}\) on
\[
                       y\in\mathscr H,\qquad
                       \|\lambda y\|_\infty<d_* r^2.                \tag{2}
\]
This specifies a local integral with the physical action and full Jacobian. It requires only a nonsingular derivative at the points used. There is no assumption that the enlarged coordinate map has degree one, or that the full Wilson probability assigns a specified fraction to such a fiber.

Take the low test \(h_{x,1}=\sqrt{2/W}\cos(2\pi x_4/N_4)c\), \(h_{x,i}=0\) otherwise, for a unit imaginary quaternion \(c\). Write \(k=(0,0,0,2\pi/N_4)\). This real wave is transverse, of counting norm one. Use
\[
 T_h=S'''(0)[h,\cdot,\cdot],\qquad
        \Xi_h={\rm Tr}(G T_h G T_h),\qquad
        \mathcal C(A,h)=\inf_{u\in\mathscr H}
                         \langle h+u,A(h+u)\rangle .
\]
The internal slots of \(T_h\) are on the full ordinary slice. The restricted high blocks in the following formulas are positive. We propose, as \(t\to\infty\) in (1), in probability under (2),
\[
 \boxed{\begin{aligned}
 \mathcal C(S''(\lambda y),h)
       &=\rho_k^2+t^{-1}\big(j''(0)[h,h]-\tfrac12\Xi_h+o(1)\big),\\
 \mathcal C(V''(y),h)
       &=\rho_k^2+t^{-1}\big(-\tfrac12\Xi_h+o(1)\big),\\
                 j''(0)[h,h]&\le -c_3,\qquad
                                    c_4\le\Xi_h\le C_4 .
 \end{aligned}}                                                       \tag{3}
\]
In particular both optimized curvatures are negative of order \(1/t\) when \(b/\sqrt t\to\infty\) in this range. Optimizing concerns infinitesimal high-mode directions at a given \(y\). It does not replace the high-mode integral by its minimizer.

### 3. A local determinant criterion

We give a version allowing a later low displacement. Throughout this section take \(v=v_H+v_L\) in the slice and assume
\[
            \|v_H\|_\infty\le d_*r^2,\qquad
            \|v_L\|_\infty\le \epsilon_*/b                         \tag{4}
\]
with small enough fixed constants. The full derivative is nonsingular there and we claim
\[
 \begin{aligned}
    \|j''(v)\|_{2\to2}&\le C,\\
    \|j''(v)-j''(0)\|_{2\to2}
                           &\le C\|v\|_\infty\sqrt{\log(2b)}.       \tag{5}
 \end{aligned}
\]
There is a smooth local extension of \(j\) in ambient entries with every individual first derivative bounded by \(C\). At zero, \(j'(0)=0\) on the slice by translation invariance.

To see this, let \(A_e={\rm ad}(v_e)\), so \(A_e u=2v_e\times u\), and let \(L_e=(e^{A_e}-I)/A_e\) with the analytic convention on the kernel. The mean-zero gauge version of the derivative in YM-R351 Section 3 is
\[
               \xi_x-e^{A_e}\xi_{x+i}+L_e w_e+e^{A_e} c_i' ,
\]
for a gauge input \(\xi\), a transverse input \(w\) and all twelve constant inputs \(c'\). Passing from the pinned tangent to this one costs a \(v\)-independent determinant factor as in YM-R351 Section 6, since simultaneous conjugation preserves the slice and rotates the angular tuple. Factor \(L_e\) on every row. With \(C_e=(A_e/2)\coth(A_e/2)=I+A_e^2/12+O(|v_e|^4)\), the remaining row is exactly
\[
      w_e+C_e(\xi_x-\xi_{x+i}+c_i')
                       +\tfrac12 A_e(-\xi_x-\xi_{x+i}+c_i').
\]
Use the orthogonal complement \(\mathscr E={\rm ran}\,d\oplus\{\text{constant link arrays}\}\) to \(\mathscr V\), and its orthogonal projection \(P_E\). The isometric input convention on \(\mathscr E\) is the array \(f=d\xi+c'\), obtained by a fixed change of initial variables using \(\xi\) mean zero. Set
\[
   (B_0 f)_e=\tfrac12(-\xi_x-\xi_{x+i}+c_i'),\qquad
   M(v)=I_{\mathscr E}+P_E(C-I+A B_0)|_{\mathscr E}.
\]
The multiplier \(B_0P_E\) has norm at most \(C/\rho_p\) on \(p\ne0\) and is \(I/2\) at zero. By eliminating the identity \(w\) columns,
\[
                    j(v)=\sum_e\log\det L_e+\log|\det M(v)|.       \tag{6}
\]
This expression, with the same fixed columns, defines the needed ambient extension wherever the determinants are nonzero. In particular the constants remain present even though the angular value is zero.

The gradient-to-gradient block of \(P_E\,{\rm ad}(v_H) B_0\) is symmetric. For gauge tests \(\chi,\xi\) its bilinear form is
\[
         -\tfrac12\sum_e
             \langle \chi_x-\chi_{x+i},[v_{H,e},\xi_x+\xi_{x+i}]\rangle .
\]
The antisymmetric difference under exchanging \(\chi,\xi\) equals
\(-\sum_e(\langle\chi_x,[v_{H,e},\xi_x]\rangle-
                    \langle\chi_{x+i},[v_{H,e},\xi_{x+i}]\rangle)\),
zero by \(d^*v_H=0\). When both site inputs have \(\rho_\infty<r/3\) the pairing vanishes by Fourier support. On a gradient input supported on \(\rho_\infty\ge r/3\) the norm of \(B_0\) is at most \(C/r\). Use symmetry for the opposite mixed block. The constant output against a low gradient input also vanishes by support. On a constant input \(B_0\) is bounded. These estimates and the unrestricted norm \(C b\) for the low field give
\[
      \|M(v)-I\|\le C(\|v\|_\infty^2+
                        r^{-1}\|v_H\|_\infty+b\|v_L\|_\infty)
                                                             \le 1/2 .
                                                                    \tag{7}
\]
This proves local invertibility, without a claim of global injectivity.

For determinant derivatives write \(M_h,M_{hh}\) for variations in an ambient link test \(h\). Each row of \(B_0P_E\) has second norm at most \(C\) by the normalized inverse-square sum. It follows that
\[
   \|M_h\|_{\rm HS}\le C\|h\|_2,\qquad
   \|M_h(v)-M_h(0)\|_{\rm HS}\le C\|v\|_\infty\|h\|_2,\qquad
   \|M_{hh}\|_{S_1}\le C\|h\|_2^2 .
\]
Here \(S_1\) is the nuclear norm. In the last bound only \(C_e''\) occurs, a bounded number of components per edge, and the difference from zero has the extra factor \(C\|v\|_\infty\). For \(h\) on one component, \(M_h\) has bounded rank and hence bounded nuclear norm too. These facts prove the first bound of (5) and the stated first derivative estimate via (6) and the trace derivative formulas.

For the difference in (5), a crude use of (7) could lose a factor \(b\) on the low field. Write \(E=M-I\) and use \(M^{-1}-I=-M^{-1}E\). For each ambient component unit vector \(e_i\), \(\|E P_E e_i\|_2\le C\|v\|_\infty\) by the same multiplier sum on a column. Thus the term \({\rm Tr}((M^{-1}-I)M_{hh})\) costs at most \(C\|v\|_\infty\|h\|_2^2\), expanding the local second derivative in components. For the square of the first derivative use
\[
            \|E M_h\|_{\rm HS}
                  \le C\|v\|_\infty\sqrt{\log(2b)}\,\|h\|_2 .
\]
Indeed the only product with two inverse-gradient multipliers has the intervening multiplication by \({\rm ad}(h)\). After removing outer bounded maps and \(\|v\|_\infty\), its squared Hilbert–Schmidt norm is bounded by
\[
           \frac C W\sum_{p,q'} a_p^2 a_{q'}^2
                              |\widehat h(p-q')|^2,\qquad
             a_0=1,\quad a_p=1/\rho_p\quad(p\ne0).
\]
At fixed difference use Cauchy and \(W^{-1}\sum a_p^4\le C\log(2b)\). Products with one multiplier use only the inverse-square sum. Therefore \(M^{-1}M_h-M_h(0)\) has the asserted small Hilbert–Schmidt bound, and taking the trace of the difference of squares proves (5). The smooth local factors \(\log\det L_e\) have ordinary bounded derivatives in this domain.

### 4. Constant waves and the missing half

We record the Fourier comparisons used here and in a possible integration over the high modes. Write \(S_4^\partial=S''''(0)\) for the fourth derivative without factorials. For any **unit** real \(h\in\mathscr L\), let \(T_{h,H}=P_H T_h P_H\). Then
\[
 \begin{aligned}
 \Big|\tfrac12{\rm Tr}\big(G_H S_4^\partial[h,h,\cdot,\cdot]\big)
                       -j''(0)[h,h]
                       -\tfrac12{\rm Tr}(G_H T_h G_H T_h)\Big|
             &\le C\big(r^2+\|D^{1/2}h\|_2+b^{-1}\big),\\
              {\rm Tr}(G_H T_h G_H T_h)&\le C,\qquad
              {\rm Tr}(T_{h,H}G_H^2 T_{h,H})\le C .                 \tag{8}
 \end{aligned}
\]
For the first estimate on the full slice, polarize and use one nonzero external frequency \(k\) at a time. All mean quadratic forms are translation invariant. In YM-R358 Sections 2–4 the extension to zero external frequency drops only the external projection and keeps all internal inverses zero at frequency zero. At \(a=0\) and constant external wave the divided cubic operator there is \(Y_h=\tfrac12 G T_h\), since both internal squared frequencies coincide. Its last three Hessian terms in YM-R358 (3) sum to \((-1+1/4+1/4)\Xi_h\). Thus the whole first expression of (8) with \(G\) in place of \(G_H\) at the constant comparison point is \(O(b^{-2})\) by the flat calculation in YM-R358 (6). The extension in (6) above uses precisely the original constant columns for \(j''\).

For completeness, varying \(k\) in the single trace \(\Xi_h\) uses the same frequency comparison as YM-R358 Section 4. At a normalized complex external wave \(W^{-1/2}e^{\mathrm i kx}c'\) the trace of the quadratic product uses a conjugate pair and the two internal frequencies \(p,q'=p+k\). After suppressing \(W^{-1/2}\), the local cubic block has size \(C(\rho_p+\rho_{q'})\) by the first curl in the Wilson cubic and \(\rho_k\le\rho_p+\rho_{q'}\). The internal projections have norm at most one. Thus the normalized loop sum costs at most \(C(\rho_p^{-2}+\rho_{q'}^{-2})\) per summand, with the term set to zero if either internal frequency is zero. Through \(\rho_p\le C(\rho_k+b^{-1})\) the normalized sum costs \(C'(\rho_k+b^{-1})^2\). On its complement the internal frequencies stay comparable to \(\rho_p\) as \(k\) moves to zero. A first angle derivative costs at most \(C\rho_p^{-3}\) for the product, including the internal projections. Its normalized sum is bounded. This proves the error \(C(\rho_k+b^{-1})\) for this term. The local fourth derivative term and \(j''\) use the individual comparison bounds in YM-R358 Section 4. The same bound applies to \(\Xi_h\) separately relative to its constant comparison, and to \(j''\) separately. No derivative of an external transverse polarization is used.

In passing to \(G_H\), omitted internal frequencies have \(\rho_p\le 2r\) or \(\rho_{q'}\le 2r\), and the other length is at most \(4r\). The inverse-square cost on this set is \(O(r^2)\). The single trace with the fourth derivative needs only the same bound on the omitted modes of its single inverse. The bounds extend to real unit \(h\) by summing the squared Fourier amplitudes and using \(\sum|\widehat h(k)|^2\rho_k\le\|D^{1/2}h\|_2\). For the second trace on the last line of (8) the two retained lengths are comparable since \(\rho_k\le2r\) and each retained length is at least \(r\). The summand costs \(C\rho_p^2\rho_p^{-4}\) when \(G_H^2\) is at \(p\), which proves that bound.

We check the signs in (3) for the stated polarization. At constant external \(h_0\) supported in direction 1 with value \(c/\sqrt W\), let \(v=u h_0\) in the ambient extension (6), and set \(A={\rm ad}(c)\). At frequency zero the original constant block is \({\rm Ad}(e^{u c/\sqrt W})\) in direction 1 with determinant one, the other directions unchanged. At a nonzero \(p\), retaining the local exponential factors, the longitudinal determinant ratio is
\[
 \det\left(I-\frac{\mathrm i u\sin p_1}{\sqrt W\,\rho_p^2}A
              +\frac{u^2 |1-e^{\mathrm i p_1}|^2}{12 W\rho_p^2} A^2
                  +O_p(u^3)\right).
\]
Indeed project the factored gauge input onto the ordinary gradient using \(z^*/\rho_p^2\), with
\(\bar z_1(1+e^{\mathrm i p_1})=2\mathrm i\sin p_1\).
The exponential determinant factor per nonzero frequency in that direction is
\((\sin(u/\sqrt W)/(u/\sqrt W))^2\). Since \({\rm Tr}(A^2)=-8\),
\[
  j''(0)[h_0,h_0]
      =\frac1W\sum_{p\ne0}
        \left(-\frac23-\frac{4|1-e^{\mathrm i p_1}|^2}{3\rho_p^2}
                              -\frac{8\sin^2 p_1}{\rho_p^4}\right).
                                                                    \tag{9}
\]
These Fourier determinants use complexification of the real map and count the full grid once. In particular the expression is at most \(-2(W-1)/(3W)\).

For \(\Xi_{h_0}\) positivity is strict uniformly for large \(b\). Consider \(p=(\pi/2,0,0,0)\) in the continuous symbols and the direction-2 internal polarization. With background \(u h_0\), the \(12\)-face linearized on that component has multiplier \(e^{\mathrm i p_1}e^{uA/\sqrt W}-I\) up to sign. All other contributing faces in that direction have zero background derivative. The direction-2 exponential differential is the identity there, and the constant field is flat. Thus the derivative of the direction-2 Hessian block is \(-2\mathrm i\sin(p_1)A/\sqrt W\), nonzero on a color perpendicular to \(c\). The ordinary slice projector fixes that direction at this frequency. By continuity in an open neighborhood the squared Hilbert–Schmidt summand for \(G^{1/2}T_{h_0}G^{1/2}\) is at least \(c'/W\) on the grid there. This gives a fixed positive lower bound, since the number of points in that neighborhood is at least \(c'' W\) for large \(b\). The separate comparisons above transfer both signs to the cosine wave of (3). Its two opposite frequencies contribute equal weights \(1/2\), with no cross term in a translation-invariant real quadratic form since \(2k\ne0\) on the angle torus.

### 5. The high-mode probability

On (2), \(V''\) restricted to \(\mathscr H\) is at least \(D/2\). Indeed the change in \(S''\) has norm at most \(C d_* r^2\) by bounded incidence, while the log Jacobian costs \(C\lambda^2\) by (5). Choose \(d_*\) small, since \(D|_{\mathscr H}\succeq r^2 I\). The same applies to \(S''\) alone. The variance inequality on this convex domain is
\[
                 {\rm Var}_{\nu_H} f\le 2\mathbb E_{\nu_H}
                        \|G_H^{1/2}\nabla_H f\|_2^2 .              \tag{10}
\]
One can exhaust the maximum-norm ball by the smooth convex sets \(\sum_e|\lambda y_e/(d_*r^2)|^{2j}<1\) and use the Neumann gradient identity after the \(D^{1/2}\) change of coordinates, as in YM-R327 (5). The same bound holds for a linear tilt. Translation invariance gives \(\mathbb E_{\nu_H} y=0\). The diagonal of \(G_H\) is bounded uniformly by the normalized four-dimensional inverse-square sum. For each real coordinate, integrating the tilted variance bound twice in the log moment-generating function gives a subgaussian tail \(C e^{-c u^2}\) at \(u>0\). In particular all fixed coordinate moments are bounded and \(\mathbb E\|y\|_\infty^p\le C_p(\log t)^{p/2}\) for fixed \(p\ge1\) by the union bound. Expectations in the rest of this section refer to (2).

Set \(R_H=\nabla_H V-D y\). Uniformly in the domain,
\[
            \|R_H'\|\le C(\lambda\|y\|_\infty+\lambda^2).
\]
We need a sharper second moment on a deterministic test \(u\in\mathscr H\),
\[
                      \mathbb E\|R_H' u\|_2^2\le C\lambda^2\|u\|_2^2 .
\]
Before projection, each action row difference uses a bounded number of nearby coefficients \(O(\lambda |y_e|)\) summed over its finite neighborhood. Use bounded coordinate moments and bounded incidence. The Jacobian contribution is controlled by (5). Therefore for any unit \(f\in\mathscr H\), (10) yields
\[
             {\rm sd}\langle R_H,G_H^{1/2}f\rangle\le C\lambda r^{-2}.
\]
We claim
\[
            \|D^{1/2}({\rm Cov}(y)-G_H)D^{1/2}\|
                                          \le C\lambda r^{-2}       \tag{11}
\]
on \(\mathscr H\). For unit \(f,g\) integrate the derivative in direction \(G_H^{1/2} f\) of \(\langle D^{1/2}g,y\rangle\) against \(e^{-V}\). The identity after substituting the score \(Dy+R_H\) gives the matrix entry of the left difference as minus the covariance with \(\langle R_H,G_H^{1/2}f\rangle\), up to a negligible boundary error. The first scalar has bounded variance by (10), so Cauchy proves (11).

Here and below the boundary error can be taken \(O_A(t^{-A})\) for any fixed \(A\). In the integration first insert a product cutoff over edges, each factor a smooth function of \(|\lambda y_e|^2/(d_*r^2)^2\) equal to one for ratio at most \(1/4\), zero from \(9/16\) onward, valued in \([0,1]\). Its gradient is bounded by \(C W\lambda/r^2\), supported on the event \(\|y\|_\infty>d_* r^2/(2\lambda)\). The event has probability at most \(C W\exp(-c r^4/\lambda^2)\) by the tilted tails. On the domain every test and derivative just used has at most polynomial size in \(t\), uniformly for unit inputs. This follows from the cutoff size, \(W\le16t^{5/2}\), \(\|G_H\|\le r^{-2}\), locality, and (5) with the first derivative bound. Thus both removing the cutoff and dropping its derivative have the stated error. No zero flux at the hard boundary is assumed.

### 6. Schur curvature at the specified wave

Use the real \(h\) in (3). The linear variation \(S'''(0)[y,h,h]\) vanishes for every \(y\) in (2) by Fourier support, since the two tests together have frequencies only \(0,\pm 2k\). Let \(A_H\) denote the restriction of either \(S''(\lambda y)\) or \(V''(y)\) to \(\mathscr H\). We have
\[
 \|G_H^{1/2}(A_H-D)G_H^{1/2}\|
                      \le C r^{-2}(\lambda\|y\|_\infty+\lambda^2)=o(1)
\]
in probability by (1) and the high-mode tails. Thus \(A_H^{-1}\) between the corresponding \(D^{1/2}\) factors differs from the identity by \(o(1)\). Writing \(A\) for the chosen full Hessian,
\[
              P_H A h=\lambda T_{h,H}y+e,\qquad
                                \mathbb E\|e\|_2^2\le C\lambda^4
\]
by bounded local fourth derivatives, bounded coordinate moments and (5). In particular \(\mathbb E\|G_H^{1/2}e\|_2^2=o(\lambda^2)\).

For the two needed quadratic observables we have
\[
 \begin{aligned}
 S_4^\partial[h,h,y,y]
      &={\rm Tr}(G_H S_4^\partial[h,h,\cdot,\cdot])+o(1),\\
 \langle T_{h,H}y,G_H T_{h,H}y\rangle
      &={\rm Tr}(G_H T_h G_H T_h)+o(1)
 \end{aligned}
\]
in probability. Indeed both quadratic matrices have norm at most \(C/W\). For the first use the local fourth tensor and \(\|h\|_\infty\le C/\sqrt W\). For the second the matrix is \(T_{h,H}G_H T_{h,H}\). Each retained Fourier block of \(G_H^{1/2} T_{h,H}\) has norm at most \(C/\sqrt W\) by comparability of the two retained lengths in (8), and at most two frequency shifts occur. For either observable (10) gives variance at most \(C/(Wr^2)=o(1)\) using \(\mathbb E\|y\|_2^2\le C W\), and (11) bounds the error in the mean by \(C\lambda r^{-2}{\rm Tr}(G_H)/W=o(1)\).

For the action, the direct low test therefore has value
\[
  \langle h,S''(\lambda y)h\rangle
    =\rho_k^2+\tfrac12\lambda^2
       {\rm Tr}(G_H S_4^\partial[h,h,\cdot,\cdot])+o(\lambda^2)
\]
in probability. The Taylor remainder costs \(C\lambda^3\) in first absolute moment by locality and the fixed coordinate moments. For the density, additionally subtract \(\lambda^2 j''(0)[h,h]+o(\lambda^2)\) by (5). Optimizing the quadratic form subtracts exactly
\[
     \langle P_H A h,A_H^{-1}P_H A h\rangle
               =\lambda^2{\rm Tr}(G_H T_h G_H T_h)+o(\lambda^2)
\]
in probability. This follows by completing the square since the high block is positive, and using the preceding inverse, mixed test and quadratic bounds. Now (8) yields both claims in (3), since removing the low internal frequencies changes the cubic trace by \(O(r^2)\). This proves the diagnostic.

## Not done / not checked

GAP: The locally defined fiber in (2) fixes all low modes and all twelve angle coordinates. The estimate gives a failure of uniform convexity for the pointwise Hessian on a larger product domain. It makes no assertion about the frequency of this fiber in the unreduced Wilson law or the existence of a global gauge choice there.

GAP: The flat comparison (8) cancels only the coefficient with **one half** of the trace. Formal differentiation of the high-mode integral would subtract a score variance, whose Gaussian quadratic part has precisely that half by the two Wick pairings of \(\tfrac12 y^*T_{h,H}y\). This suggests integrating a high band first. A true variance estimate, low-background continuation, boundary control, and an integral comparison for the original Wilson law are additional requirements. The chart obstruction gives no bound on a physical mass gap.

## Resume here

Check the complement and constant columns in (6)–(7), the sign of both terms from the longitudinal determinant in (9), and the cutoff in (11). Test the integrated alternative by controlling the high conditional mean and the centered quadratic variance for low fields of size \(O(1/b)\) in unscaled link coordinates.
