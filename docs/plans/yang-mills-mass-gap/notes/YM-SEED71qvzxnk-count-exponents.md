# YM-SEED71qvzxnk. Weighted count from width exponent one up to 11/10

## Statement and status

Consider the ordinary isotropic four-dimensional SU(2) Wilson integral at coupling t, with product probability Haar and price \(1-\operatorname{Re}U_f\) per face in unit quaternions. Write \(g(N)\) for the log integral on four integer periods, \(W=|N|=\prod N_i\), and \(p_\infty(t)\) for the limiting log integral per site. At three fixed spatial periods B of volume \(V_B\), let \(T_B\) be the positive site-gauge-projected transfer. Put
\[
 U_B=T_B/\|T_B\|,\qquad z_B(h)=\log\operatorname{Tr} U_B^h,\qquad
 K(h;B)=2z_B(h)-z_B(2h).
\]
Both lengths use the same t and B. Include every positive eigenvalue with its multiplicity.

**Conditional conclusion.** Fix \(1\le\alpha<11/10\) and put \(L=\log t,\ b=\lfloor t^\alpha\rfloor,\ s_b=2\lceil3b/4\rceil\). For all sufficiently large t, simultaneously,
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C_\alpha L V_B/b^3
                                  &&(h,B_i\ge s_b),\\
 0\le g(N)/W-p_\infty(t)&\le C_\alpha L/b^4
                                  &&(N_i\ge s_b).
 \end{aligned}}                                                    \tag{1}
\]
The periods can be arbitrarily large with arbitrary aspect ratios. Only the intermediate renewal uses even lengths. In particular at periods at least \(2t^{11/10}\) the respective density bounds are \(O_\varepsilon(t^{-33/10+\varepsilon})\) and \(O_\varepsilon(t^{-22/5+\varepsilon})\) for each fixed \(\varepsilon>0\). Take a fixed \(\alpha\) sufficiently close to \(11/10\) before increasing t. The constants need not stay bounded as \(\alpha\) increases to the endpoint.

**Conjectured**, subject to the following paper **Source-claims** and their antecedents. This is an exponent check on SEED71qvzxng (NG). Suffixes in capitals abbreviate SEED71qvzx followed by the lowercase suffix. The input for the new exponents is NH, including its use of NA and NC. The original reference law comes from MD with the earlier R-series inputs, MFT, ML, NE, the MA appendix, NB and ND. We adapt NF and then use R388 (2) and the proofs in R398 §§1–2. In particular NF (9) below needs a stronger estimate than the last line of its supplementary one-loop proof. No new numerical evidence is used.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 8e5cc0803 "$N" | grep -E '/YM-(R(351|369|373|374|375|388|397|398|404)-|SEED71qvzx(|k|m(a|d|ft|j|l)|n[a-h])-)'
~~~

Use the accompanying NH note *Uniform expansion errors for two integrations in the Wilson chart*. The dependence on it is local to §§1 and 3 below. For \(7/10\le\alpha<1\), (1) is MD (1).

### 1. Local scales

Put
\[
 \lambda=t^{-1/2},\quad \sigma=2\alpha-2,\quad d=b^{-1}\asymp\lambda^{2+\sigma},
 \quad\theta=d/\lambda,\quad R=\lambda^\zeta,\quad r=\lambda^{1+c}.
\]
Choose fixed exponents satisfying
\[
 2\sigma<\zeta<(1-\sigma)/2,\qquad
 \sigma<c,\qquad 2c<\min(\zeta+\sigma,1-\zeta-\sigma).                \tag{2}
\]
Indeed \(\zeta+3\sigma<1\), so c just above \(\sigma\) works, with \(c<\zeta\). For example \(\sigma=.19,\ \zeta=.395,\ c=.191\) gives \(\alpha=1.095\). All strict powers below absorb any fixed power of L as indicated by \(O_L\).

Use the same angular region and chart NF (2) as NA. At periods in \([b,2b]\), after one of the sixteen wrapping signs, the pinned representation is \(U'_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\ g_0=1\), with \(v\) co-closed and mean zero. The angular tuple satisfies
\(\max_i N_i|a_i|<.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) for the collinear cone \(\mathcal C\). Write D for the positive ordinary Laplacian, \(\rho^2(p)=\sum_i|1-e^{\mathrm i p_i}|^2\) for its symbol and \(\rho_\infty\) for the maximum of the four lengths. On this transverse slice use S, M and H for \(\rho_\infty<r,\ r\le\rho_\infty<R,\ R\le\rho_\infty\) respectively. The link domain has
\[
 v=\lambda(z+m+y),\quad z\in S,\quad m\in M,\quad y\in H,\qquad
 \|\lambda z\|_\infty<\epsilon d,\quad
 \|\lambda m\|_\infty<\lambda R L^{12},\quad
 \|\lambda y\|_\infty<c_*R .                                        \tag{3}
\]
The constants \(\kappa,\epsilon,c_*\) are fixed sufficiently small. At fixed a use the scaled negative log density V from NF, including the full log Jacobian, and its successive negative log integrals \(\Psi(x),\Phi(z)\) over H then M, where \(x=z+m\).

Use NH (1), §§2–7 for \(V''|_H\succeq D/2,\ \Psi''|_M\asymp D|_M,\ \Phi''|_S\asymp D|_S\), and probability \(O_P(t^{-P})\) for any fixed P of exceeding half any transverse cutoff under the **unselected** chart law at fixed angle. Among the controlling ratios to \(d^2\) are
\[
 \lambda^4R/d^2\asymp\lambda^{\zeta-2\sigma},\qquad
 \lambda^6 R^{-4}/d^2\asymp\lambda^{2-4\zeta-2\sigma},\qquad
 \lambda^2r^2/d^2\asymp\lambda^{2(c-\sigma)} .
\]
Here one uses the signed NC estimate, the controlled grade-six error, and the one-loop sum down to r including the mixed contraction NA (27). The other ratios in NH (10)–(12) have strict margins by (2). The first two displayed bounds together lose their saving at \(\sigma=1/5\). The calculation at fixed angle alone supplies neither the probability of chart coverage nor a full joint curvature estimate at every observation scale.

### 2. Coverage in the original Wilson law

Repeat the reference step of NG §§1–2 at \(D_0=\lfloor t^{.999}\rfloor\), independently of (1) at the new b. Both statements of MD §1 are needed. These are pressure within \(C_p L\) per torus on \([2D_0,4D_0]^4\) and coverage with prescribed polynomial success on \((2D_0)^4\), at the supplied threshold \(r_0=t^{-\gamma}\), \(.499<\gamma<.4995\).

To recall how the local hypotheses arise, write \(v=d_1^*Y,\ Y=d_1 D^{-1}v,\ A_i=e^{a_i}\) in the reference chart. Apply MFT (9) at fixed angle to the joint transverse law. The variance proxy per component of Y is at most
\(C\lambda^2(2D_0)^{-4}\sum_{p\ne0}\rho(p)^{-4}\le C\lambda^2 L\).
The maximum over this polynomial list costs \(\|Y\|_\infty+\|v\|_\infty\le C_P\lambda L\) with failure \(O_P(t^{-P})\). ML (3), **after** angle integration, yields \(D_0^2\max |A_i A_j-A_j A_i|\lesssim_L D_0\lambda r_0\), with a power saving. Add the uncovered probability and failures in all sixteen images, each of unnormalized probability at most one by injectivity. This gives an actual field event. Apply NE (3) to improve the commutator bound to \(O_L(\lambda/D_0^2)\). The collision argument there uses conditional independence of the reflected halves given the two tangent planes. The conclusion for every successful witness keeps the required Y bound.

On each closed lifted \(D_0\)-cube test existence of ND (1) with fixed constants and \(X=\lambda/D_0^2\). Closed inequalities give a measurable test by compact projection. Wrapping signs restrict to site changes. Under reversed orientation \((e^{v_e}A_i)^{-1}=e^{-v_e}A_i^{-1}+O_L(\lambda/D_0)\), with oriented pullback of the potential on the interior. Thus the reference estimate holds for the reflected placements as well. By the MA appendix (A5)–(A6), reference failure \(O_A(t^{-16A})\) gives \(O_A(t^{16C_p-A})\) in the target law. Indeed all target periods in \([b,2b]\) eventually exceed \(4D_0\). Fix \(C_p\) first, then take \(A>16C_p+70\) and sum over the \(n^4\) centers of ND. The resulting failure is at most \(t^{-60}\). These are probabilities of existence. No frame independence across overlaps is used.

For ND let
\[
 n=\lceil128 b/D_0\rceil\asymp t^{.001+\sigma/2},\quad
 \delta=\lambda/D_0+D_0 X,\qquad \eta_0=D_0\delta,\qquad\omega_0=n\delta.
\]
Then \(n^2\eta_0,\ b\omega_0=O(t^{\sigma-.498})\) and
\(\omega_0=O(t^{-1.498+\sigma/2})\). In particular \(n^2\eta_0\) is small by a power, as required by the deterministic patching proof. ND (2),(12) give a single target chart with
\[
 \max_i N_i|a_i|\le .54\pi,\quad b\,{\rm dist}(a,\mathcal C)=o(1),\quad
 v=d_1^*T+w,\quad \|T\|_\infty\le C\lambda L,\quad
 \|w\|_\infty\lesssim_L\omega_0.
\]
For a sharp rectangular projection below \(q=r,R\), its four one-dimensional first norms cost \(O(L^4)\) and the low derivative costs \(O(q)\) with the same logarithms. Hence
\[
 \|P_{<q}v\|_\infty\le C\lambda L^5 q+O_L(\omega_0).
\]
Since \(b\lambda r\asymp\lambda^{c-\sigma}\), the S component is \(o(d)\). The M component is \(o(\lambda R L^{12})\), using \(\omega_0/(\lambda R)=O(t^{-.998+(\sigma+\zeta)/2})\) and \(5<12\). The H component is \(o(R)\) by the full pointwise bound and \(\lambda/R\to0\) by a power. This establishes NF (4) with the stated original-law failure. The patching step keeps the potential structure through the change of frame. An unstructured link error of order \(\lambda^2\) here could cost \(b\lambda^2\) in S.

### 3. Joint curvature between the cutoffs

Here are the checks for using the **proof** of NF beyond its printed exponent range.

The injectivity and complement parameter of NF (5) is bounded by
\[
 b\|v_S\|_\infty+r^{-1}\|v_M\|_\infty+R^{-1}\|v_H\|_\infty
                  \le\epsilon+\lambda^{\zeta-c}L^{12}+c_* .
\]
Use the low pairing on S and the high pairing separately on M and H in R375 (3)–(6) and R369 (7). In each high pairing the part with both site frequencies below one third the threshold vanishes. Symmetry of the co-closed form puts the high cost on an undifferenced site variable. Thus the same uniform smallness absorbs the relative-frame terms in the injectivity proof.

For clarity, in R373 (4) retain **all twelve** constant angular columns, factoring out the row exponential differentials. At zero transverse argument the constant block consists of \(L_{a_i}=(e^{\operatorname{ad}a_i}-I)/\operatorname{ad}a_i\) by analytic extension. On a nonzero mode the deviation of the complement matrix from identity is bounded by
\(\rho(p)^{-2}\sum_i|1-e^{\mathrm i p_i}|\,2|a_i|\le1.1\pi/4\)
using the minimum nonzero component in each direction. In NF §2 the linear term \(P\operatorname{ad}(v) B_0\) has the preceding pairing bound. The remaining changes cost \(O(\|v\|_\infty^2+\|v\|_\infty b|a|)\). Consequently the inverse is bounded. The row second norms and two-mark Hilbert–Schmidt estimates of R373 (5) still use the bounded normalized inverse-square sum and logarithmic normalized inverse-fourth sum in four dimensions. This gives NF (6), including bounded transverse log-Jacobian Hessian. In particular there is no assumption that \(b\|v\|_\infty\) is small. The mean-zero to pinned change of gauge velocity has the constant determinant factor and simultaneous conjugation shear of R351. Retain the same volume factors in the full chart density. Scalar cutoff velocities do not see the conjugation. For unit raw velocities NF (7) gives
\[
 |\dot a|\le C W^{-1/2},\qquad \|\dot v\|_2\le C(1+b)
 \quad\text{modulo simultaneous conjugation},\qquad
 |\partial_a(t S_a(v)-\log J_a(v))|\le C W(t+b).                    \tag{4}
\]
In fact the orthogonal sum of a gauge difference and a constant angular change is bounded by inversion, the gauge velocity then costs b by Poincaré, and the angular determinant derivative is a trace in dimension \(O(W)\) with matrix derivative \(O(1+b)\).

The essential replacement is NF (9). Its supplementary proof uses both \(\lambda/R^2\lesssim R\) in a mean estimate and \(\lambda^2 R=o(r^2)\) in an unsigned variance estimate. These inequalities need not hold in (2). Instead, take a unit test h anywhere below R, \(d_h=\|D^{1/2}h\|_2\). Use the **general** second row of NH (8) with NA (11),(13) and \(\|x\|_\infty\lesssim_L R\). The first difference in the cubic can be assigned to either h by summation by parts. With \(Q_a=S_a''(0)\) this gives
\[
 \begin{split}
 |(\Psi''(x)-Q_a)[h,h]|
 &\lesssim_L \lambda R d_h+\lambda^2 R^2+\lambda d R+
                 \lambda^3 R^2+\lambda^4 R^{-2}\\
 &\lesssim_L\lambda R d_h+\lambda^2R^2
                   =o(1)(d_h^2+r^2).                               \tag{5}
 \end{split}
\]
Indeed the one-loop quadratic and quartic with two x inputs cost \(O_L(R^2)\) before \(\lambda^2\), and the one-loop cubic and bare stationary fifth derivative cost \(O_L(R)\) and \(O_L(R^{-1})\) before the one and three inputs. The last line uses \(\lambda/R^2\to0\) and \(\lambda R/r=\lambda^{\zeta-c}\to0\) by powers. In the shorter NH §1 range the general remainder \(O_L(\lambda^4R^{-6})\) works as well since \(\lambda/R^4\to0\) by a power.

Use the constant-angle estimate R351 (2) at zero transverse argument for \(Q_a\asymp D\). Its cross block vanishes by translation. Polarize (5) in the \(D+r^2I\) metric on a unit soft test and \(D^{-1/2}P_M f\) for unit f. This gives the mixed bound \(o(r)\). For V use NF §3 with \(q=|a|+\|v\|_\infty\le(c_*+o(1))R\). The bilinear error from D is bounded by
\(Cq(d_h\|k\|+\|h\|d_k)+C(q^2+\lambda^2)\|h\|\|k\|\).
Here \(d_k=\|D^{1/2}k\|\). Use Young for the lower bound, and \(d_h\le2R,\ k=D^{-1/2}P_H f\) for the mixed one. Thus in both splits \((F,\omega)=(V,R),(\Psi,r)\),
\[
 F''\succeq c_0D-\epsilon_0\omega^2 I,\qquad
 \|D^{-1/2}P_{\rm hi} F''P_{\rm lo}\|\le C\omega,                    \tag{6}
\]
with \(\epsilon_0\) sufficiently small relative to \(c_0\) and one, after choosing the fixed chart constants. Here hi is H or M respectively, and lo is its complement within the current arguments.

### 4. Selection, observations and information

For a finite label I with positive prior \(\pi_i\), take smooth positive site-gauge-invariant likelihoods \(f_i\) of mean one under the original Wilson probability \(\mu\), with \(\sum\pi_i f_i=1\) pointwise. Write \(\bar E=\sum\pi_i\int |d_U\sqrt{f_i}|^2\,d\mu\) in the round link metrics. Claim
\[
          I(I:U)\le C[L+(b/s)^4]+C_E(s^2/t)\bar E,\qquad 1\le s\le b. \tag{7}
\]
We check the scale and measure requirements in NF §§4–6.

* For the fixed-angle comparison posterior, at each step \(u=\max(s,u_{\rm prev}/2)\) starting from \(u_{\rm prev}=b\), observe all coefficients of unscaled v at \(\rho_\infty<1/u\) in an orthonormal real basis with fresh independent normal noise of standard deviation \(u/\sqrt t\). Stop at s. There are no observations at b. Repeated readings count each time, giving \(O((b/s)^4)\) total. For \(u\le1/R\), add the latest precision on all modes below \(1/u\) in (6) for V. Elsewhere the Laplacian is at least \(1/u^2\). The resulting curvature is at least \(c't/u^2\) in unscaled variables. For \(1/R\le u\le1/r\) apply the argument to \(\Psi\), then lift H. For \(u\ge1/r\) apply it to \(\Phi\) by the soft Hessian, then lift M and H. At b the nonzero spectral minimum suffices. Strict frequency cuts and observation histories ensure each lifted upper band has been unobserved.
* In the lift the conditional upper Hessian is at least \(ctD_{\rm hi}\). For Q the unscaled potential derivative along a unit lower direction, (6) bounds its upper gradient in the inverse square-root Laplace metric by \(Ct\omega\). Thus the conditional log-Sobolev argument of NF §4 gives Q a centered variance proxy \(Ct\omega^2\). Its covariance with \(g^2\) is bounded by \(C(E_{\rm hi}g^2)^{1/2}(E_{\rm hi}|\nabla_{\rm hi}g|^2)^{1/2}\) by entropy duality. Take the supremum over unit lower directions after applying this bound to the derivative of \((E_{\rm hi}g^2)^{1/2}\). This pays no dimension factor. Since \(u\ge1/\omega\) at each lift the final log-Sobolev cost is \(Cu^2/t\) by the entropy decomposition. The same fixed convex exhaustions apply.
* Select among the sixteen signs and fallback by NF §5 using the same scalar cutoffs and successive sine and cosine amplitudes. Section 2 gives fallback probability at most \(t^{-60}\). The angular cutoff derivative costs \(Cb/\sqrt W=O(1/b)\). By (4) the transverse cutoff derivatives cost at most \(C(1+b)(b+(\lambda R L^{12})^{-1}+R^{-1})=O(b^2)\). Their support is in the half-cutoff tails from §1. Integrate before selection with each sign's unselected angle mass at most one. The squared cost \(O(b^4 t^{-60})\) is \(o(b^{-2})\). This proves NF (14).
* Bin the twelve angles of a selected sign with side \(\ell=t^{-9}\). The entropy of sign and bin, including fallback, is \(O(L)\). Now \(b\ell=o(1),\ W\ell^2=o(1/t)\), and the full potential oscillation at fixed v within a retained bin is at most \(C\ell W(t+b)=O(t^{-9+5\alpha})=o(1)\). Thus the angle freezing comparison of NF (15) holds for every history under the unselected binned comparison probability with the angular gradient weighted by \(1/W\).
* For an actual record of probability \(p_e>0\) the selection density relative to this comparison law is at most \(1/p_e\). Charge the divergence \(-\log p_e\) once for the whole history. As in NF §6, the standardized prediction error under the comparison has a bounded sub-Gaussian proxy because \(u_{\rm prev}/u\le2\). This pays the observation information by total dimension and that divergence. The final entropy bound applied to the square root of the selection-weighted likelihood and averaged with the actual record and observation probabilities pays \(C(s^2/t)(\bar E+b^{-2})\). This uses the forward differential at fixed gauges, uniformly bounded in the metric \(\|dv\|^2+W|da|^2\). The Haar fallback cost is \(O(t^{-1}(\bar E+b^{-2})+W(t+L)t^{-60})\). The added terms fit the constant allowance, proving (7).

### 5. Renewal and extension in all directions

Take \(B_i\in[b,2b]\), \(h_0=s_b,\ \rho=3/4,\ J_0=\lceil8L/|\log\rho|\rceil\), and enlarge \(C_E\) to at least one. Use
\[
 k_j=\left\lfloor(1-\rho^{1/32})b\rho^{j/32}/8\right\rfloor,\quad
 h_{j+1}=h_j-2k_j,\qquad s=k_j/\sqrt{1440\sinh(2)C_E}
\]
for \(0\le j<J_0\). The smallest step is at least a constant times \(b t^{-1/4}\) eventually, and \(\sum 2k_j\le b/4\). Hence \(1\le s\le b\) and all lengths are even in \([b,2b]\). Apply R388 (2) on the actual ring of length \(h_j\), in the rectangular form of R398 §1. Its slice information is bounded by (7) by data processing. The same algebra yields
\[
 z_B(h_j)\le\rho z_B(h_{j+1})+C[L+(b/k_j)^4] .
\]
The weighted fourth powers are summable by \(\sum_{j\ge0}\rho^{7j/8}<\infty\). The terminal estimate \(0\le z_B(h_{J_0})\le12t h_{J_0} V_B\) from the face prices costs \(O(t^{-7+4\alpha})=o(1)\) after weighting. Thus \(z_B(s_b)\le C_\alpha L\) for all the indicated triples.

For the unrestricted periods use R398 §2. Briefly, let \(s_0=s_b,\ u_0=2b\), and subtract \(qW\) from g where \(q=s_0^{-3}\log\|T_{(s_0,s_0,s_0)}\|\). By axis permutation and positive powers, the result is separately convex and nonincreasing on \(N_i\ge s_0\). It lies between \(-30C_\alpha L\) and \(C_\alpha L\) on the initial cube \([s_0,u_0]^4\) by the just proved bound at the corner triples and R398 (9). Each longer axis multiplies the deficit from the upper bound by at most \((N_i-s_0)/(u_0-s_0)\) by the secant inequality. Since \(u_0-s_0\ge b/3\), the two evaluations at \(s_0,2s_0\) cost \(O_\alpha(L V_B/b^3)\). Monotonicity of K in h follows by log-convexity of the power sums. Dividing by W and taking all periods to infinity gives \(0\le q-p_\infty\le C_\alpha L/b^4\). The same bound up to constants holds for \(g(N)/W-p_\infty\) by monotonicity of the density and the global upper bound. This proves (1).

### 6. Total count and deterministic cost

At fixed B and \(m>h=s_b\), put \(F=z_B(h)\), and list \(E_i=-m\log\lambda_i(U_B)\) in increasing order. For \(A\ge0,\ D_1\ge1\) integer rank, NG (5) gives
\[
 \log\#\{i:E_i\le A\}\le F+h A/m,\qquad
 \sum_{i>D_1} e^{-E_i}\le e^F\left(e^F/(D_1+1)\right)^{m/h-1}.
\]
These bounds use \(\sum e^{-h E_i/m}=e^F\) and ordering alone. Thus \(\log D_1\ge(m F+h v\log2)/(m-h)\) ensures omitted weight at most \(2^{-v}\) and truncation error in K between zero and \(2^{1-v}\) by NG §4.

For rational t, \(B_i=2m,\ \log m\asymp t,\ v=\lceil100t V_B\rceil\), use SEED71qvzx (1)–(2) with \(b_{\rm alg}=\lceil t^6\rceil\) and the same h. The three contributions to its log work apart from polynomial factors are bounded by
\[
 O(t^7m^2),\qquad O_\alpha(V_B L t^{-3\alpha}),\qquad
 O_\alpha(V_B t^{\alpha-5}).
\]
Since \(4\alpha<5\), the matrix side and deterministic bit work for the stated \(2^{-v}\) thermal enclosures are bounded by
\[
     {\rm poly}(\operatorname{bits}(t),m)
                \exp[O_\alpha(V_B L t^{-3\alpha})] .
\]
One can use a fixed rational exponent between \(\alpha\) and \(11/10\) for h if necessary, with the same upper bound. No supplied value of F is required. The estimate still grows faster than \(\exp(m^{3-\delta})\) at every fixed \(\delta>0\) when the upper bound is taken with a positive fixed coefficient.

**GAP.** The count estimate controls a density and does not certify a small absolute retained contribution at the physical length. The signed response over the remaining interval, a native sequence meeting the required threshold, and the continuum gap are separate questions. No numerical evaluation or contraction is reported.
