# YM-SEED71qvzxod. Weighted count beyond the width exponent 3/2

## Result

Use the ordinary periodic four-dimensional SU(2) Wilson integral, face price \(1-\operatorname{Re}U_f\) in unit quaternion coordinates, coupling t and probability Haar measure. Denote its log by g on integer periods N, \(W=\prod N_i\), and the limiting log per site by \(p_\infty(t)\). For a fixed spatial triple B, \(V_B=\prod B_i\), write \(U_B=T_B/\|T_B\|\) for the positive site-gauge-projected transfer divided by its top eigenvalue. Put \(z_B(h)=\log\operatorname{Tr}U_B^h,\ K(h;B)=2z_B(h)-z_B(2h)\). Include all multiplicities. Both traces use the same B and t.

**Conjectured**, conditional on the paper **Source-claims** below. For sufficiently large t put
\[
 \alpha=1.5005,\qquad L=\log t,\qquad b=\lfloor t^\alpha\rfloor,\qquad
 s_b=2\lceil 3b/4\rceil .
\]
Then, uniformly in all the indicated periods,
\[
 \boxed{\begin{aligned}
 0\le z_B(h)\le K(h;B)&\le C L V_B/b^3 && (h,B_i\ge s_b),\\
 0\le g(N)/W-p_\infty(t)&\le C L/b^4 && (N_i\ge s_b).
 \end{aligned}}                                                    \tag{1}
\]
For \(B_i=2m,\ \log m\asymp t\), this gives a sufficient log rank \(O(V_B L\,t^{-4.5015})\) for absolute omitted weight at most \(2^{-\lceil100t V_B\rceil}\). The same bound applies to log work apart from polynomial factors for the deterministic finite thermal enclosure at rational t, as detailed in §4.

**Evidence.** In this note capital-letter suffixes abbreviate the local SEED71qvzx notes with corresponding lowercase suffixes. The inputs are NX for the placement from a smaller ordinary Wilson torus, OA for the first two conditional comparisons, OB for the integrated remainders, NY and NZ for the sixth coefficient with the full Jacobian, OC for the last variance, and the proofs in NF and NK for information and renewal. The underlying claims include the chart, Gaussian expansions, reference pressure and reflection arguments in their histories, and R388 and R398. Use all these as mathematical hypotheses with the scopes in the source notes. The derivation below explains the interfaces between them. For reproduction, the new sources are in the following history.

~~~sh
git ls-tree -r --name-only 7785f92bd docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(n[w-z]|o[a-c])-'
~~~

### 1. The successive laws

On \(b\le N_i\le2b\), use \(\lambda=t^{-1/2},\ d=b^{-1}\asymp\lambda^{3.001},\ \theta=d/\lambda\) and
\[
 R=\lambda^{.95},\qquad Q=\lambda^{1.01},\qquad r=\lambda^{2.0025}.
\]
In the ordinary co-closed mean-zero slice use the maximum chord frequency. Take S below r, M from r to Q, I from Q to R and H from R up, with lower endpoints included and upper endpoints excluded. Write \(v=\lambda(z+m_0+i+y)\) in these four spaces. We use \(m_0\) to distinguish the M field from the thermal length. Keep the four open maximum cutoffs
\[
  \epsilon\theta,\qquad QL^{12},\qquad RL^{12},\qquad c_*R/\lambda
\]
on these scaled fields and take small fixed chart constants.

Use the periodic product chart \(g_x e^{v_{x,j}}e^{a_j}g_{x+j}^{-1}\) with pinned site frame and \(\max_j N_j|a_j|<.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) for the collinear cone \(\mathcal C\). At fixed a, form V, the scaled Wilson action minus the full log Jacobian with its twelve constant columns. Let \(\Psi,\Xi,\Phi\) denote successive negative log integrals of the densities, eliminating H, I, M. All use the above cutoffs before image selection. Let \(D=-\Delta_{\rm lat}\), and use \(O_L\) for a bound allowing fixed powers of L.

OA choice C with \(u=.0025,\ \sigma=1.001\) applies. Its bands N and M are our M and I, and its q is Q. It gives the chart inverse and the higher half-cutoff estimates. For
\[
    (F,\omega,{\rm hi})=(V,R,H),\quad(\Psi,Q,I),\quad(\Xi,r,M)
\]
it gives, in the scaled variables and on each remaining space,
\[
 F''\succeq c_0D-\epsilon_0\omega^2 I,\qquad
 \|D^{-1/2}P_{\rm hi} F''P_{\rm lo}\|\le C\omega ,                    \tag{2}
\]
where lo is the sum of the bands below hi. Take \(\epsilon_0\) sufficiently small relative to \(c_0\) and one. For the last split this uses the actual signed restoration in OA (2). It holds even before any small-mean hypothesis on M.

For the last conditional mean use only the temporary bound \(\|E_M m_0\|_\infty\le\epsilon\theta\) in OC (4). Under it the three errors from OB (10) have orders \(\lambda^{6.05},\lambda^{5.05},\lambda^{6.05}\) up to logarithmic powers in the order requested in OC (3). The second error there is a second moment with one soft input. The fixed-input operator estimate in OB (10) implies it directly. The remaining coefficient in the third line is
\[
                 C_*=-\mathfrak M_6^H=C_H''(0).
\]
This uses the **first** cutoff R, the full Jacobian, and the positive log convention on the right. The terms in NZ §11 beyond a quartic log Jacobian include the sextic direct Hessian, the quintic direct Hessian against the cubic tilt and two quintic score covariances. OB §§2–4 retain all four. There is no replacement of a true probability normalizer by an unnormalized high expansion. By NZ at soft frequencies,
\[
                    \|C_*\|_{S\to S}\lesssim_L R+d+r ,
\]
which implies the last line of OC (3). OC §2 closes the temporary bound from zero by continuation. OC §§3–4 then yield \(\Phi''\asymp D|_S\) and all half-cutoff tails with superpolynomial saving. In particular the full one-loop expression after the last variance subtraction costs \(O_L(\lambda^2r^2)=O_L(\lambda^{6.005})\). The quadratic two-loop term costs \(O_L(\lambda^4(d+Q^2+r))=O_L(\lambda^{6.0025})\). Both beat \(d^2\asymp\lambda^{6.002}\) by strict powers.

### 2. Placement and information

Use NX §§1–5 with the completed reference \(D_0=\lfloor t^{1.1}\rfloor\). Here \(1.1<\alpha<1.6\), \(b\lambda/D_0\ll1,\ b\lambda r\ll1,\ D_0 r\gg1\). For any prescribed P these estimates give the same-field placement at the four cutoffs, with inner margin, except on a set of original probability \(O_P(t^{-P})\). The angular placement has slack at the .55 boundary. The reference needs its own already completed pressure and coverage from NW. No target pressure assumption occurs.

For a finite label J with positive prior \(\pi_j\), let \(f_j\) be smooth positive gauge-invariant likelihoods of mean one under the original Wilson probability \(\mu\), with \(\sum_j\pi_j f_j=1\). Put \(\bar E=\sum_j\pi_j\int |d_U\sqrt{f_j}|^2d\mu\) in the round link metrics. We verify the input for R388,
\[
           I(J:U)\le C[L+(b/s)^4]+C_E(s^2/t)\bar E,\qquad 1\le s\le b. \tag{3}
\]

Use the posterior comparison from NF §4 and NK §4. At step \(u=\max(s,u_{\rm prev}/2)\), starting from b and stopping at s, observe the coordinates of unscaled v below frequency \(1/u\) in an orthonormal real basis with fresh Gaussian noise of variance \(u^2/t\). There are \(O((b/s)^4)\) readings including repeats. At b the nonzero spectral minimum already suffices. At each u use the following choices.

\[
\begin{array}{c|c|l}
 u&\text{potential before latest precision}&\text{bands restored in order}\\ \hline
 1\le u\le1/R&V&\text{none}\\
 1/R<u\le1/Q&\Psi&H\\
 1/Q<u\le1/r&\Xi&I,H\\
 1/r<u\le b&\Phi&M,I,H
\end{array}
\]
At every line the latest precision and the Hessian on the current arguments give a lower bound \(ct/u^2\) in unscaled variables, by (2) or the soft estimate. No previous reading uses a restored band. At threshold \(\omega\), (2) gives conditional curvature \(ctD_{\rm hi}\) and bounds the upper gradient of the potential derivative along a unit lower direction by \(Ct\omega\) in the inverse Laplace metric. Thus its centered log moment generating function has variance proxy \(Ct\omega^2\) by the conditional logarithmic Sobolev estimate. In the derivative of \((E_{\rm hi}g^2)^{1/2}\) the corresponding covariance term costs at most \(C(E_{\rm hi}|\nabla_{\rm hi}g|^2)^{1/2}\) by entropy duality, uniformly over the lower directions. With \(u\ge1/\omega\) at each restoration the full logarithmic Sobolev constant is \(Cu^2/t\), by the entropy chain rule at most three times.

For selection use NF §5. The extra cutoff on I costs \(O((1+b)/(\lambda R L^{12}))\) in the differential, and that on M costs \(O((1+b)/(\lambda Q L^{12}))\). Both lie below \(O(b^2)\) and have support in the unselected tails. The soft and H cutoffs have the same \(O(b^2)\) bound. The angular cutoff costs \(O(b/\sqrt W)=O(1/b)\).

Integrate the squared derivatives before selection within each of the sixteen signs. Each sign's unselected angular mass is at most one. Use polynomial failure at most \(t^{-60}\) in placement and in the half-cutoff estimates. Then the additional energy is \(O(b^{-2}+b^4 t^{-60})=O(b^{-2})\). Bin the twelve angles at side \(t^{-9}\). We have \(Wt^{-18}\ll 1/t\) and within-bin oscillation at most \(Ct^{-9}W(t+b)=O(t^{-9+5\alpha})=o(1)\), including the Jacobian. This justifies the fixed-angle comparison for all histories as in NF (15). The entropy of signs, fallback and bins is \(O(L)\). Use the density bound \(1/p_e\) for the actual selection against the comparison conditional on each record e of mass \(p_e>0\), paying \(-\log p_e\) once for the whole observation history. The adjacent radius ratio is at most two, so NF §6 charges the comparison predictions by total dimension and the same divergence. The final comparison costs \(C(s^2/t)(\bar E+b^{-2})\) by the derivative bound at fixed gauges and the restored logarithmic Sobolev estimate. The fallback costs \(O(t^{-1}(\bar E+b^{-2})+W(t+L)t^{-60})\). This proves (3).

### 3. Pressure and thermal extension

Use the even sequence in NK §5 at spatial triple \(B_i\in[b,2b]\). For \(\rho=3/4,\ J_0=\lceil8L/|\log\rho|\rceil\), let
\[
 h_0=s_b,\quad k_j=\lfloor (1-\rho^{1/32})b\rho^{j/32}/8\rfloor,\quad
 h_{j+1}=h_j-2k_j\quad(0\le j<J_0).
\]
All the lengths are in \([b,2b]\), and \(k_j\gtrsim b t^{-1/4}\). In R388 (2) and its rectangular version in R398 §1 take \(s=k_j/\sqrt{1440\sinh(2)C_E}\) with \(C_E\ge1\). These are admissible for large t. Using (3) gives
\[
 z_B(h_j)\le\rho z_B(h_{j+1})+C[L+(b/k_j)^4].
\]
The weighted fourth powers sum to a constant by \(\sum_j\rho^{7j/8}<\infty\), and the terminal face bound costs \(O(t^{-7+4\alpha})=o(1)\) after weighting. Thus \(z_B(s_b)\le C L\). The proof uses the ordinary transfer at every renewal.

Apply the separate secant estimate of R398 §2 as in NK §5. Subtract \(q W\) from g with \(q=s_b^{-3}\log\|T_{(s_b,s_b,s_b)}\|\). The result is separately convex and nonincreasing above the corner, and between \(-30CL\) and \(CL\) on \([s_b,2b]^4\) by the corner estimates. Beyond \(2b\), multiply the deficit from the upper bound in each longer direction by at most \((N_i-s_b)/(2b-s_b)\). Hence the two times \(s_b,2s_b\) cost \(O(L V_B/b^3)\). The extensive part cancels in K. Monotonicity in h gives the bound for all \(h\ge s_b\). The nonincreasing pressure per site and the same secant estimate give \(0\le q-p_\infty\le CL/b^4\), and then (1).

### 4. Weighted multiplicities

Take \(B_i=2m,\ \log m\asymp t,\ h=s_b,\ F=z_B(h)\). List energies \(E_i=-m\log\lambda_i(U_B)\) in increasing order from \(E_1=0\), padding by infinities if needed. From \(\sum_i e^{-hE_i/m}=e^F\),
\[
 \begin{split}
 \log\#\{i:E_i\le A\}&\le F+(h/m)A\qquad(A\ge0),\\
 \sum_{i>D_1} e^{-E_i}
 &\le e^F\left(e^F/(D_1+1)\right)^{m/h-1}\qquad(D_1\ge1).
 \end{split}
\]
Indeed every tail entry to the power \(h/m\) is at most the indicated average. With \(v_0=\lceil100tV_B\rceil\), take \(\log D_1\ge(m F+h v_0\log2)/(m-h)\), rounding the required rank up. The omitted weight is at most \(2^{-v_0}\). The error of truncating K is nonnegative by sorted order and at most \(2^{1-v_0}\) by the two log sums. Thus a sufficient log rank is \(O(V_B L t^{-3\alpha})\).

For rational t apply SEED71qvzx (1)–(2) at \(v_0\) with \(b_{\rm alg}=\lceil t^8\rceil\). The three contributions to log work apart from polynomial factors are at most
\[
       O(t^9m^2),\qquad O(V_B L t^{-3\alpha}),\qquad
               O(V_B t^{\alpha-7}).
\]
Since \(4\alpha<7\), the algorithm bounds both the matrix side and the deterministic bit work by
\[
      {\rm poly}(\operatorname{bits}(t),m)\,
          \exp[O(V_B L t^{-4.5015})].
\]
No advance value of F is required. This is a sufficient size for the enclosures, with no estimate of the practical prefactor.

**GAP.** On these boxes (1) gives
\[
 \frac{\log(1+\sum_{i>1}e^{-E_i})}{V_B}
    \le \frac{K(m;B)}{V_B}
    =O\!\left(\frac{\log\log m}{(\log m)^{4.5015}}\right).
\]
With the small omitted weight already charged, the absolute retained sum can still be too large to meet the thermal threshold. In particular this density estimate does not give \(K(m;B)\le .061\) along the required native sequence. No numerical contraction or continuum mass gap is asserted.
