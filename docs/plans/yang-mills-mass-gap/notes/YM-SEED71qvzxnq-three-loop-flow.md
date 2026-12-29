# YM-SEED71qvzxnq. Bounds for the three-loop Hessian and higher coefficients by nested shell integration

## Result

Take the four-dimensional SU(2) Wilson law on a periodic box of volume \(W=\prod N_i\), \(b\le N_i\le2b,\ d=1/b\). The face price is \(1-\operatorname{Re}U_f\) on unit quaternions. Write \(S(u)\) for the price on links \(e^{u_e}\) and \(j(u)\) for the full chart log Jacobian at zero angle, extended as in SEED71qvzxnc (3). Use \(\rho_p^2=\sum_i|1-e^{ip_i}|^2,\ \rho_\infty(p)=\max_i |1-e^{ip_i}|\). The slice is ordinary divergence-free with zero means. Fix \(d\le R\le1/4\) and retain its high modes \(H=\{\rho_\infty\ge R\}\).

At fixed lattice, use the coefficient \(C_H\) of \(\varepsilon^2\) in the log integral over H in (2) below. On the plane of two low tests at \(k,-k\), with \(\rho_\infty(k)<R\), the mixed second derivative agrees with the ordinary log integral without a source. With \(h=W^{-1/2}e^{ikx}c,\ |c|\le1\), even allowing ambient tests, we obtain
\[
              |C_H''(0)[h,\bar h]|\lesssim_L 1 .                      \tag{1}
\]
Here L allows fixed powers of \(\log(2b)\). The estimate holds also for the alternative integral using the Taylor polynomial of j through degree four. By translation invariance this bounds the whole low Hessian in counting norm, allowing a fixed component factor.

**Conjectured**, conditional on the paper **Source-claims** in MJ (3) and the direct quadratic and cubic estimates of NA §4. MJ, NA and NC denote SEED71qvzx with the indicated lowercase suffix. The nested shell argument arose in the independent review of the marked three-loop terms.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 588df774e "$N" | grep -E '/YM-SEED71qvzx(mj|na|nc)-'
~~~

### 1. Centering and coefficient identities

Let E be an active real Fourier subspace of H, always using full transverse slots at its selected frequencies. Let P be a nonnegative translation-invariant penalty on E. Near zero use the normalized integral
\[
 I=(2\pi\varepsilon)^{-\dim E/2}\int_E
 e^{-[S(u+v)+v^*Pv/2-J^*v]/\varepsilon+j(u+v)}\,dv,\qquad \mathbb E v=0.       \tag{2}
\]
Here the expectation uses these same weights and the source J on E. In the truncated version use \(j_{\le4}\) throughout. Work on a small fixed ball in E at fixed box and P. The restricted Hessian there is strictly positive for sufficiently small u. All identities are for local Laplace coefficients. Translating the ball in an integration by parts only produces exponentially small errors at this fixed lattice. Indeed with \(J_0=S'_E(u)\) the minimum is at zero and the price excess at the boundary is strictly positive. The same holds with half the boundary margin for \(J=J_0+O(\varepsilon)\). Rescaling \(v=\sqrt{\varepsilon}Y\) gives the Gaussian expansion with a uniform dominating Gaussian locally for u near zero, including any prescribed finite jets by Taylor expansion and integration of the polynomial factors.

In these expansions the mean starts at order \(\varepsilon\), with invertible leading derivative in J equal to \(G=(S''(u)|_E+P)^{-1}\). Thus its vanishing determines successive source coefficients, with jets in u, by finite recursion. Odd Gaussian integrals vanish. Equivalently solve for \((J-J_0)/\varepsilon\) from \(\mathbb E v/\varepsilon=0\) by the local implicit theorem. Extend G by zero off E.

Put
\[
   \Gamma=-\varepsilon\log I
    =S+\varepsilon D-\varepsilon^2 B-\varepsilon^3 C+O(\varepsilon^4),
 \qquad D=\tfrac12\log\det(S''(u)|_E+P)-j(u).
\]
Here \(C_H\) means C at \(E=H,P=0\). By translation, J vanishes at the origin. Its two separate first jets in the low waves and their mixed second jet have frequencies \(k,-k,0\), all absent from E. Thus they also vanish. This identifies the desired mixed derivative with that at zero source. No such removal is made for general insertions on active modes.

Integration by parts in v and centering give \(\Gamma'_E=J\). Shifting the integration variable to \(u+v\), differentiate its mean in active directions. The derivative of the log density in those directions, modulo a constant, is \((\Gamma''|_E+P)v/\varepsilon\). Thus the covariance is \(\varepsilon(\Gamma''|_E+P)^{-1}\) at the level of jets. For a variation of P alone we have
\[
 \dot\Gamma=\tfrac{\varepsilon}{2}\operatorname{Tr}
                        ((\Gamma''|_E+P)^{-1}\dot P).
\]
Using \(\dot G=-G\dot P G\) and comparing terms gives
\[
 \dot B=-\tfrac12\operatorname{Tr}(\dot G D''),\qquad
 \dot C=\tfrac12\operatorname{Tr}\{\dot G[B''+D'' G D'']\}.            \tag{3}
\]
All inner indices are restricted by the incident propagators.

### 2. Exact cutoff and the one-loop input

Start with no modes, so \(B=C=0\). Open successive shells in decreasing order of \(\rho_\infty\), dyadically from a fixed small constant to R, with a single top shell and a possible partial width at the bottom. Keep an exact lower boundary R. On the shell of scale s use
\(P=(\xi^{-1}-1)\rho_p^2 I\), \(0<\xi\le1\), leaving previously opened frequencies unpenalized. Dots now mean \(\partial_\xi\). At zero, the shell propagator is \(\xi P_\perp(p)/\rho_p^2\) for the ordinary transverse projection. Its dotted value has factor 1 in place of \(\xi\), and is zero off this shell. These rules apply to every differentiated inverse chain by dotting one segment. At \(\xi\downarrow0\) the coefficients B, C and the field derivatives of D agree with the preceding stage. Indeed the Gaussian contractions and successive centering terms extend by zero in every propagator meeting the removed space. To see continuity of source corrections without inverting a vanishing covariance, use \(J=\Gamma'_E\) successively in powers of \(\varepsilon\). The only singular term is an additive constant in D. No asymptotic remainder in the fixed-box Laplace expansion is integrated over the stages.

Use plane waves of amplitude at most one and divide each extensive scalar coefficient by W. An insertion with two normalized open legs then has the same bound. Translation fixes the momentum through each open matrix product. A trace divided by W costs the normalized sum over a single starting momentum, with bounded component factors.

At a shell of scale s let \(D_l\) denote a symbol of \(D^{(2+l)}\), with two transverse legs at radii comparable to s and l further inputs at radii \(O(s)\). We claim, uniformly in \(\xi\),
\[
                  |D_l|\lesssim_L s^{2-l},\qquad 0\le l\le4.         \tag{4}
\]
For \(l=0\) use the direct quadratic cancellation of NA §4 before the stationary substitution. This is the **full** determinant including the constant columns. For \(l=1\) use the direct three-mark estimate in the same argument. They apply for the sharp cutoff at the lower shell boundary. The correction for a partial weight in the action determinant has a line in the current shell. All lines have radii between constant multiples of s since they are active and differ from this one by \(O(s)\). A cycle of n action vertices with v single marks costs \(O(s^{4-2n+v})\) including its grid sum. Each single mark gains s from the cubic symbol at joint zero, and \(2n-v\le2+l\). This gives (4) for the correction. For the top shell the estimates with s a fixed constant require only boundedness. For \(2\le l\le4\) the same estimate works for the whole action determinant by summing over the largest line scale \(q\gtrsim s\). All line lengths remain comparable to q, with fixed constants depending on the ratio bound for the external momenta.

For \(l\ge2\) use the complement representation MJ (3) at zero angle. Its one-link determinant contributes bounded symbols. In the other determinant the factored matrix on gradients and constants is
\[
 I+P_c\{C(u)-I+\operatorname{ad}(u)B_0\}P_c,\qquad
 C(u)=\tfrac{\operatorname{ad}(u)}{2}\coth\!\left(\tfrac{\operatorname{ad}(u)}{2}\right),
\]
where \(P_c\) is projection on that space. On input \(\xi_x-\xi_{x+i}+f_i\) with mean-zero \(\xi\), \(B_0\) gives \((-\xi_x-\xi_{x+i}+f_i)/2\). Vertices with at least two marks are bounded. A single mark at p between g and \(g'=g+p\) costs \(O(1/\delta_g)\), \(\delta_g=d\vee\rho_g\). For transverse amplitude h the sharper bound is
\[
                       C/(\delta_g\vee\delta_{g'}).                   \tag{5}
\]
At nonzero endpoints put \(\sigma_i(g)=1-e^{ig_i}\). On unit gradient columns the numerator over \(\rho_g\rho_{g'}\) is, up to bounded color factors,
\(\sum_i \bar\sigma_i(g')(1+e^{ig_i})h_i\).
The identity
\[
 \bar\sigma_i(g')(1+e^{ig_i})
   -e^{-ip_i}\bar\sigma_i(g)(1+e^{ig'_i})=2\bar\sigma_i(p)
\]
and \(\sum_i\bar\sigma_i(p)h_i=0\) give the other bound. At \(g=0\) the input column is bounded. At \(g'=0\) the first bound suffices. This proves (5).

For a fixed cycle let a be the minimum floored radius of its shifted internal frequencies. The fraction of grid points with \(a\le v\) is \(O(v^4)\) for \(v\ge d\), by a union over its fixed number of slots. Each of the two specified transverse marks costs at most \(C/(a\vee s)\) by (5), since its two neighboring momenta differ by a wave of size comparable with s. Other marks cost \(C/a\). A multi-mark vertex obeys the same product majorant by boundedness. Thus the full trace is bounded by the average of
\(C a^{-l}(a\vee s)^{-2}\).
Dyadic summation below and above s gives \(O_L(s^{2-l})\) through \(l=4\), including repeated indices. In the quartic version the last two degrees of j are zero. This proves (4).

### 3. Nested estimates

At any stage of scale w consider \(B^{(2+j)}\) with all external momenta of size \(O(w)\), \(j=0,1,2\). Integrate the first equation (3) over every previous shell \(s\gtrsim w\) and the opened part of this one. In the trace, derivatives of \(\dot G\) with n marks cost \(O(s^{-2-n})\). Indeed the dotted line forces its momentum into the shell and each active segment is within \(O(s)\) of it. A new inverse costs \(s^{-2}\), and a single mark at the joining Hessian gains s. Two or more marks pay that inverse directly. The free dotted index has normalized mass \(O(s^4)\).

When l marks hit \(D''\), its two open legs are the ends of that differentiated chain, hence transverse and of size comparable with s in frequency. Apply (4). The shell price is at most
\[
              O_L(s^4 s^{-2-(2+j-l)}s^{2-l})=O_L(s^{2-j}).
\]
Consequently every required \(B^{(2+j)}\) has normalized symbol \(O_L(1)\). This estimate includes derivatives in active directions by (2).

Now differentiate the second equation (3) twice in the two low waves. On shell w the term with j marks on \(B''\) costs \(O_L(w^4 w^{-2-(2-j)})=O_L(w^j)\). For the other term let i and j be the numbers hitting the two one-loop insertions. Both have the transverse open legs of (4), and the undotted inverse has the same propagation bound as the dotted one in this cycle. The cost is
\[
            O_L(w^4 w^{-4-(2-i-j)}w^{2-i}w^{2-j})=O_L(w^2).
\]
Sum the shells. Two normalized external waves absorb the factor W. This proves (1) without a comparison with a full constant-angle three-loop coefficient.

With \(\varepsilon=\lambda^2,\ u=\lambda x,\ d\asymp\lambda^{2+\sigma}\), the resulting term in the scaled negative log Hessian is \(-\lambda^6 C_H''\), bounded relative to \(d^2\) by \(O_L(\lambda^{2-2\sigma})\). This tends to zero for fixed \(\sigma<1\).

### 4. Further fixed orders with the quartic Jacobian

In this section take the integral with \(j_{\le4}\). Write its series as
\(\Gamma=S-\sum_{n\ge1}\varepsilon^n A_n\), so \(A_1=-D,\ A_2=B,\ A_3=C\). For fixed \(n\ge2,\ j\ge0\), at an intermediate scale w and with all external radii \(O(w)\), the normalized symbol satisfies
\[
 \left|A_n^{(2+j)}\right|\lesssim_{L,n,j} w^{a_n-j},\qquad
 a_1=2,\qquad a_n=\min(0,\,2-2\lfloor(n-1)/2\rfloor)\quad(n\ge2).
                                                                    \tag{6}
\]
For \(n=1\) the size estimate with \(a_1=2\) holds on the transverse open legs at the shell scale needed here, with any fixed number of further arguments. Indeed (4) extends immediately for the action, while the higher derivatives of the truncated j vanish. No high-degree estimate for the full Jacobian is used.

In (3) the general coefficient of \(\dot A_n\) is half the trace of the sum
\[
            \dot G A_{i_1}'' G A_{i_2}'' \cdots G A_{i_k}'',
    \qquad i_1+\cdots+i_k=n-1,\quad i_j\ge1,
\]
over ordered positive compositions, from the finite inverse expansion. Differentiate \(2+j\) times. For each summand on shell s the bound from the preceding coefficients and the k propagators is
\[
  O_L\left(s^{\,2-j-\sum_{\nu=1}^{k}(2-a_{i_\nu})}\right).
\]
The two open legs on every inserted symbol are transverse, their frequencies comparable to s. All other arguments are \(O(w)\). Each \(2-a_i\le2\lfloor i/2\rfloor\), so the sum in the exponent is at most \(2\lfloor(n-1)/2\rfloor\). Summing over \(s\gtrsim w\) proves (6) with a possible logarithm at exponent zero. This argument is an induction in n with all fixed j available at earlier orders. In particular \(A_4''\) on a low pair is \(O_L(1)\), so its scaled contribution costs \(O_L(\lambda^8)\) in the quartic convention. As in §1 the actual fixed-box source jets vanish on this pair at every order. There is no bound uniform in the order.

**GAP.** The estimate covers the coefficient at the origin. The true growing-box integral requires separate control of its remainders, its middle and low integrations and the angular chart. There is no physical thermal or continuum conclusion here.
