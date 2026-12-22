# YM-R552cr. Independent paper review of the transported temporal slab

Targets: ab8293f50 (YM-R552cr-temporal-slab.md), on its base b981140cb (YM-R552cq-buffer-repair.md). Reviewer: Codex, independent same-family paper check.

## Result

1. **Accept the conditional temporal-slab comparison, with a clarification to Section 1.** Equation (1) is the exact transported Wilson action. Intermediate frames are independent Haar when the added temporal data are only the products \(\Omega\) and the conditional transported fields/pins. When all temporal links are given, the frames are determined. The two conditional transported-field laws nevertheless depend on the same end data and \(\Omega\), which suffices for the later argument. The \(\Omega\) marginal is weighted by the slab partition integral.
2. The reset exponent \(\beta/h^6\), temporal Dirichlet chart Hessian lower bound \(c\beta/h^2\), symmetric weighted-gradient range of order h, block TV loss, adaptive marginal preservation and mean buffer bound \(C n^3 e^{-cw/h}\) all survive the paper check, conditional on the earlier normalized face-deletion inequality. An independent free Gaussian Dirichlet-mode control exhibits the same mass and spatial range orders.
3. The score loss identity (8), nested exposures and eight parallel updates in (9) are correct. They do not give a lower bound on the exposed conditional variance in terms of the entire loss or the information energy. A bounded CL-form sign-chain model gives an exact counterexample to a general uniform fraction of temporal loss for unbalanced shrinking slabs, even without a temporal transport variable.
4. The finite SU(2) invariant-test check of the \(\Omega\)-variance term is valid. A separate exactly computed \(\mathbb{Z}_2\) plaquette example confirms the same transport dependence. Neither example establishes a lower bound on the transport term for the actual CL score.
5. The polylogarithmic physical scale and inverse-power time accounting are valid under the stated ordered-limit and mesh assumptions. The slab has vanishing physical depth. The required uniform score exposure (10), positive physical-depth transport estimate and infrared conclusion remain open.

## Labels

**Conjectured**, natural-language derivation and same-family independent paper review. The normalized face-deletion comparison CH (1) and earlier Wilson/CL identities are inherited conditional inputs; this audit does not independently reprove the full CH face-deletion theorem or the physical reconstruction of the CL route. The independent free, Ising and \(\mathbb Z_2\) model controls below are exact on paper. No measurements, hardware reservation, external source call, or continuum claim.

## Evidence

### 1. Conditional transport, exactly which pins are retained

For the proper arc from slices 0 to h, regard the temporal links along these h intervals and the intermediate spatial links as the slab variables. The other temporal/spatial links and the two bounding spatial slices are exterior data. Set \(P_{0,v}=1\), \(P_{j+1,v}=P_{j,v}T_{j,v}\), and \(x_{j,e}=P_{j,v}X_{j,e}P_{j,v'}^{-1}\) for e:v to v'. Then for a temporal plaquette in the orientation \(X_{j,e}T_{j,v'}X_{j+1,e}^{-1}T_{j,v}^{-1}\), conjugating by \(P_{j,v}\) yields
\[
 P_{j,v}X_{j,e}T_{j,v'}X_{j+1,e}^{-1}T_{j,v}^{-1}P_{j,v}^{-1}
  = x_{j,e}x_{j+1,e}^{-1}.
\]
Quaternion norm is invariant under left and right multiplication by unit quaternions, so the temporal chord from identity is \(|x_{j,e}-x_{j+1,e}|\). Spatial holonomy becomes its conjugate by the base frame P. The action of all faces that can vary is therefore precisely CR (1). The final transported slice is \(\Omega_v B_e\Omega_{v'}^{-1}\) with \(\Omega=P_h\), not merely the fixed original B slice.

The change of variables from the temporal T's to the successive P's is triangular and preserves product probability Haar. Given these P's, the interior X to x change likewise preserves Haar. Write A,B for the original spatial ends. Up to an exterior-only factor, at fixed A,B and other exterior fields the density in these coordinates is
\[
 \exp[-\beta H_{A,B,\Omega}(x)]\,
       d\mu_{\rm Haar}(\Omega)\,
       \prod_{0<j<h,v}d\mu_{\rm Haar}(P_{j,v})\,d\mu_{\rm Haar}(x).
\tag{R1}
\]
This factorization yields two alternatives:
- Conditioning on \(\Omega\) alone (plus the exterior), P's are independent Haar under additional conditioning on the transported x or a deterministic subset of transported columns. The latter observation contains no extra P-information in these coordinates.
- Conditioning on all T's fixes both \(\Omega\) and every intermediate P. There is no remaining independent Haar draw of these frames. Nevertheless the conditional x-density is again the action in (R1), because no P appears separately in H.

Thus replace the phrase in CR lines 57--59 about Haar frames "given the displayed data" by the first alternative. When bounding completed marginals with only \(\Omega\) conditioned on, the independent intermediate frames may be appended according to (R1) to recover the exact original full-field law. When all T's are pinned, just invert the x transformation. In either case the reference diagnostic \(r_e=x_{0,e}\), \(|r_p-1|\), \(|x_{h,e}-r_e|\), and all interior chord deviations are invariant under changing the underlying gauge. Indeed every transported link transforms in the endpoint frames of time zero. Under \(\Omega\)-only conditioning, the \(\Omega\) law given exterior is weighted by the actual slab partition integral \(\int e^{-\beta H_{A,B,\Omega}}dx\); if transported columns are also observed, the corresponding restricted integral is used. An independent Haar product draw would change that law.

This derives the conditional statement directly. The slab in R179-dirichlet-slab.md lines 19--27 integrates its interior temporal links with lateral walls; it is a different set of conditioning data, as CR states. No estimate of that integrated slab is assumed here.

### 2. Reset rate and chart Hessian

For CR Section 2, use CQ lines 91--110 and CH's normalized face-deletion (1). A violation of any transported link or end diagnostic at threshold \(\epsilon=\epsilon_0h^{-8}\) has a witness original temporal chord exceeding \(\epsilon/h\), since an endpoint or intermediate transported deviation is bounded by the sum of the at most h consecutive temporal chords on that column. A reference plaquette violation already gives a spatial witness. Witness selection from disjoint enlarged spatial neighborhoods uses distinct original faces. The inherited face-deletion estimate bounds each specified choice by
\[
 [C\beta^{3/2}\exp(-\epsilon_0^2\beta/(2h^{18}))]^k .
\]
There are at most \(C h\ell^3\) choices per neighborhood. With \(h\le\beta^{1/20}\) and \(\ell=\lceil K h^2\log(2+\beta)\rceil\), the exponential in that probability estimate dominates \(\ell/h\) and the logarithmic witness factors uniformly, since \(\beta/(h^{19}\log(2+\beta))\) tends to infinity. This establishes CR (3) from the inherited comparison. No conditional smallness of a rare observation is asserted.

Let a=a_0 h^{-2} and \(J=\lceil C_0 h^2\log(2+h)\rceil\). A free central column outside the small chart implies \(D_0>a^2\). If no j<J satisfies the stated small-shell condition, then
\[
D_J>a^2(1+\lambda/h^2)^J
\ge a_0^2h^{-4} (2+h)^{C_0\lambda/2}
\]
for small fixed \(\lambda\) (use \(\log(1+u)\ge u/2\) when \(u\le1\)). The upper bound \(D_J\le12h(2J+1)^3=O(h^7\log^3(2+h))\) contradicts this for fixed sufficiently large \(C_0\), uniformly over h>=2. Choose K in \(\ell\) afterward to ensure these neighborhoods fit, so no periodic wrap invalidates the shell argument.

For the replaced free columns the temporal terms alone are at least \(D_j/(2h^2)\). Indeed \(x_t-r=\sum_{k=0}^{t-1}(x_{k+1}-x_k)\) and the sum of the resulting Cauchy--Schwarz bounds over t<h costs at most \(h^2\sum_k |x_{k+1}-x_k|^2\). After resetting every free interior link in those columns into its epsilon ball, each temporal term is \(O(\epsilon^2)\), because the bounding slices meet the reference diagnostics. Each spatial face touching the set has all replacements and earlier good pins epsilon-close to reference and any uncontrolled free neighboring link in the next shell. Apply the triangle inequality to quaternion multiplication and use bounded face incidence. The replacement cost is at most \(C h(J+2)^3\epsilon^2+C(D_{j+1}-D_j)\), in particular the shell coefficient is independent of h. The \(\lambda\) term can cost at most \(D_j/(8h^2)\), and \(h(J+2)^3\epsilon^2=O(\epsilon_0^2 h^{-9}\log^3(2+h))\) is at most \(a^2/(8h^2)\) after choosing epsilon0 small. The energy decrease is at least \(a_0^2/(4h^6)\). At each fixed outside compare the bad integral to the replacement-ball integral. For one quaternion that Haar mass is at least a constant times \(\epsilon^3\). The log reciprocal product mass and the sum over j are bounded by \(C h^7\log^4(2+h)\). Their ratio to \(\beta/h^6\) vanishes uniformly, since \(h^{13}\log^4(2+h)/\beta=o(1)\). This is a valid conditional reset with arbitrary farther pins, provided the local reference tests and already pinned local columns are good. It makes no assumption that a previous reset succeeded. The constants can be chosen in sequence \(b_0,a_0,\lambda,C_0,\epsilon_0,K,\beta_0\) with a sufficiently large final spatial side multiple of \(\ell\).

For the Hessian, in the quaternion chart \(\phi(z)=(\sqrt{1-|z|^2},z)r_e\), derivatives of \(\phi\) of order one and two are bounded on a fixed smaller hemisphere, and \(\|D\phi(z)\zeta\|\ge|\zeta|\). Let \(\xi_t=D\phi(z_t)\zeta_t\), with zero variations at both fixed end slices and at every pinned column. The Gram part of each temporal cost contributes
\(\sum_{t=0}^{h-1}|\xi_{t+1}-\xi_t|^2\). In particular
\[
\sum_t|\xi_{t+1}-\xi_t|^2
\ge 4\sin^2\!\left(\frac{\pi}{2h}\right)\sum_{t=1}^{h-1}|\xi_t|^2
\ge h^{-2}\sum_t|\zeta_t|^2.
\]
The first inequality is the elementary Dirichlet sine diagonalization, or a weaker \(h^{-2}\) estimate follows by telescoping. Endpoint transport is fixed, so there is no free common temporal displacement. All adjacent transported chords and spatial face chords in the current chart are \(O(b+\epsilon)\) by the reference tests and the bounded product length. The second-derivative remainder of a chord-square cost is bounded by its chord times a numerical bound on its second derivative; sum by uniformly bounded incidence in spacetime, as in CQ lines 183--196. Thus the total negative Hessian remainder of H is \(O(b+\epsilon)\) times squared variation. Choose \(b=b_0 h^{-2}\) with small b0, then epsilon0 sufficiently small. The Haar chart density is proportional to \((1-|z|^2)^{-1/2}\), so its negative log has a bounded negative Hessian per link. Since \(\beta/h^2\) tends to infinity uniformly on the chosen regime, it is absorbed. The upper Hessian bound is \(C\beta\) by bounded local derivatives and incidence, including temporal nearest-neighbor pairs. This proves CR (4) on the product of chart cubes, including any principal submatrix associated with column pins. It is not a coordinate assertion on a gauge quotient or an unconstrained temporal zero mode.

### 3. Symmetric weighted-gradient estimate and the local TV comparison

Use the CQ Neumann identity lines 212--269 for the smooth uniformly convex density on the product rectangle. That proof uses the weak Neumann solution in H^2 via unweighted cosine expansion at each finite regulator; the boundary normals and tangents give the weighted gradient identity, with no corner boundary differentiability assumption. Its application with the modified chart mass in CR is valid. In particular, if -L u=D-E D with Neumann boundary, the derivative energy has the nonnegative second-derivative term and the Hessian term
\[
 E\sum_{jk}m_j^2 (\partial_j u)V''_{jk}(\partial_k u)
 =E\sum_{jk}w_jV''_{jk}w_k
       \cosh(\log m_j-\log m_k),
 \qquad w_j=m_j\partial_j u,
\]
where \(m_j=\exp[\alpha\,{\rm dist}(j,S)/h]\) and S is the spatial support of the gradient of D. The equality uses symmetry of the real Hessian. Nonzero entries couple the same or neighboring spatial columns. Each scalar coordinate has at most a numerical fixed number of such entries because temporal interactions are nearest-neighbor and spatial plaquettes local. Therefore \(|\log m_j-\log m_k|\le C\alpha/h\) and the symmetric error has absolute row-sum norm at most \(C\beta\alpha^2/h^2\). For fixed small alpha, absorb it into the mass \(c\beta/h^2\). With \(m=1\) on S, the right side of the Neumann identity is bounded by \(\|m\nabla u\|_2\|\nabla D\|_2\), hence
\[
 \|m\nabla u\|_2\le C h^2 \beta^{-1}\|\nabla D\|_2.
\]
The covariance energy pairing with a test supported at T bounds the covariance by
\[
 C h^2 \beta^{-1}e^{-\alpha\,{\rm dist}(T,S)/h}
                 \|\nabla f\|_2\|\nabla D\|_2.
\]
The symmetric form is important. A first-order bound on the unsymmetrized row-ratio perturbation would only give a range of order \(h^2\), which is avoidable here.

For CR (6), inspect CQ lines 271--326 with columns instead of slice cells. The reset applies to every column in the smaller window and its exterior shell, so the averaged cost of restricting the free variables to the product chart is at most \(C\ell^3e^{-c\beta/h^6}\). This is a union over columns, each of which already includes all interior times. There is no need to bound failure after conditioning on a particular rare shell: integrate over the shell, pay a bad shell by its probability, then condition the free variables in the fixed chart. The two laws after interpolation share interior end data and earlier pinned columns. The derivative of the potential D under moving the remaining good shell to reference touches only the inner boundary layers in space and has gradient at most \(C\beta\sqrt{h\ell^3}\). Bounded tests supported on T need not be smooth: replace one by its conditional expectation given the remaining variables, as D is exterior to T. This smoothed test depends only on neighbors of T and its derivatives are bounded by \(C\beta\) per neighboring scalar variable, by the differentiated conditional integral with bounded local action derivatives. It has the same gradient bound. The two derivative supports are at distance \(\ell-O(1)\). Therefore the comparison contribution is bounded by \(C\beta h^3\ell^3 e^{-c\ell/h}\), as in the target. Both this polynomial factor and the reset failure are absorbed in \(e^{-c'\ell/h}\) for \(K\) sufficiently large, since \(\ell/h\ge K h\log(2+\beta)\) and \(\beta/h^6\gg \ell/h\) uniformly for the stated h. The actual comparison remains on group-valued columns, not a replacement of the Wilson law by the chart trial.

**Independent exact free control.** Take a quadratic Gaussian field with time interior t=1,...,h-1, fixed zero temporal ends, and a nearest-neighbor quadratic cost in one infinite spatial coordinate. Let the action Hessian be \(\beta(L_h^{\mathrm{Dir}}\otimes I+I\otimes L_{\rm spatial})\), where \(L_h^{\mathrm{Dir}}\) is the one-dimensional Dirichlet tridiagonal matrix with diagonal 2 and off-diagonal -1. The normalized lowest temporal sine component has temporal eigenvalue \(\lambda_1=4\sin^2(\pi/(2h))\). Its spatial covariance is
\[
 C_x=\frac{e^{-\kappa|x|}}{2\beta\sinh\kappa},
 \qquad \cosh\kappa=1+\lambda_1/2 .
\]
This follows by solving \((\lambda_1+2)C_x-C_{x+1}-C_{x-1}=\delta_{x0}/\beta\). Thus the temporal Dirichlet mass has order \(\beta/h^2\), and the spatial exponential range of the soft mode has order h, since \(\kappa\sim\pi/h\). This gives an exact independent check on the powers of h in CR (4)--(5) and explains why a spatial range bounded uniformly in h is not available merely from this Dirichlet argument. It supplies no Gaussian approximation of the Wilson conditional law.

### 4. Adaptive block coupling and information costs

The exploration in CQ lines 329--431 carries over because every action factor in (1) touches a spatially bounded number of columns, in cells of base distance at most one. A temporal factor never crosses columns. At each fixed common initial datum H0 choose independent actual R values and use each one's own pinned conditional law. In the joint history, the chosen revealed index set may depend on both copies. If a bounded test of the final field in copy k is F, let \(M_k\) be its one-copy conditional expectation given that copy's currently revealed pins under its prescribed original conditional law, using exactly the selected set. This is a martingale in the joint exploration history: given a history the next index is fixed, and integration over its draw in copy k uses precisely that one-copy conditional marginal. The tower identity gives \(E[M_{k,\mathrm{new}}\mid\mathrm{joint\ history}]=M_{k,\mathrm{old}}\). This argument does not require the actual conditional full field given the joint history to equal the one-copy conditional, which would generally fail. At termination complete each conditional field while preserving its remaining one-copy marginal. On successful separation the unexplored L-side can be sampled identically because its full boundary band is fixed common and the conditional interior kernel depends only on that band. Then complete the remaining explored interiors conditional on that common sample. The procedure yields a coupling of the two original complete marginals after averaging the initial pins, as required for (3).

Whenever a new frontier block is eligible, its entire enlarged window avoids R and all earlier bad blocks. Every earlier revealed pin there is common and small, and reference/end data are identical, so (6) applies uniformly at that joint history. Observed failures and excessive drawn values in either one copy imply the corresponding original witness event in the completed marginal of that copy. For any specified k bad blocks of one such type, extract a fixed fraction with disjoint enlarged spatial windows by the bounded degree of the block grid, then use (3). For a specified set of eligible unequal-draw failures use the CQ supermartingale: multiply the running indicator by the inverse of the uniform failure probability on each required query and kill it if a required queried block is not eligible or does not fail. It is a supermartingale under adaptive ordering, and the terminal event requires all marked queries to occur and fail. The final probability is at most \(e^{-c k\ell/h}\) for that type. Hölder across the four types and the \(4^k\) possible assigned labels preserves such an exponential after enlarging the lower beta gate, because \(\ell/h\) tends to infinity. This does not multiply incompatible conditional probabilities of witness events from different marginals.

The predecessor chain from the thickened R region to L has at least \(cw/\ell\) blocks for \(w\ge C\ell\). Grid degree is numerical, so at most \(n^3 C_1^k\) chains of length k are possible. Summing their exponential bound gives \(C n^3e^{-cw/h}\), since the prefactor \(\ell/h\) in the cost cancels the step size in the chain length. This proves the mean-over-actual-pins assertion (7) under the inherited CH comparison. The slab time is already included in the column tests; no fourth spatial counting factor arises.

For the repair and two-copy exchange, appending the same exact conditional buffer kernel to the independent-product and true interior laws preserves TV and both directed KLs, because the interior coordinates remain explicit. Changing an R column can affect only crossing spatial face factors at its interior times, at most \(3(h-1)n^3\). Each unnormalized log ratio contribution is bounded by \(2\beta\) per crossing face, and normalization doubles. Projection to L and convex mixture over the other R preserve the resulting finite likelihood bounds. Integrating the bound \(4\beta N_R\) on \(|\log(p/q)|\) against \(p-q\) gives the claimed summed KL cost \(8\beta N_R\eta_h\). The swap rejection bound follows by comparing \(p\otimes p\) and its swap to the exchange-invariant \(q\otimes q\): TV each way is at most \(2\operatorname{TV}(p,q)\), yielding mean rejection at most \(4\eta_h\). The temporal products and both ends are fixed during these transitions. This is a mathematical conditional-kernel comparison, not a sampling runtime bound.

### 5. Score exposure, retained pins and independent countercontrols

The CL angular likelihood setup is in YM-R552cl-angular-memory.md lines 39--65, 68--116; CM full-field lift is in YM-R552cm-parallel-loss.md lines 37--76. The probe history and probe value involve X and earlier spatial readings, strictly before the slab interior and its starting slice A. At a fixed history, probe and theta, both mixture components have the same slab conditional law given exterior and the chosen temporal pins: the extra conditions are functions of that exterior. The score \(g_i(Z_i)\) is invariant under the full slice's vertex gauge action at time i, since each such transformation preserves the original law and leaves the earlier readings unaffected. Compact group averaging yields an invariant version of the conditional score. It can consequently be evaluated on \(x_i\) in transported coordinates even when the P's are fixed.

With all temporal links given, for fixed S the original-link and transported-link observations outside S in the interior are equivalent. Moving either end outward enlarges the slab and removes spatial observations only within its newly interior S-columns. All temporal observations remain, so the conditioning sigma-fields really are nested, even though the base transport frame changes. This proves the stated monotonicity in both p and q and identifies the h=2 result with CQ single-slice exposure.

Repeated CL (3) uses the actual forward Markov bridge kernels (not a reset prior). For \(B=Z_{i+q}\), with the same fixed probe parameters,
\[
 E_i-E_{i+q}=\langle E_{\mathcal M}\operatorname{Var}(g_i\mid B)\rangle .
\]
The fields satisfy \(\sigma(B)\subset\sigma(A,B)\subset\sigma(\mathcal O)\). Under the common conditional slab specification, since the score is invariant, its \(\mathcal O\)-prediction is a function of A, B and \(\Omega\). This is true even with all T given: the remaining transported law is (1). Applying total variance in the nested sigma-fields gives CR (8) exactly, with the two extra nonnegative variance terms. One may also view the first predictor as a function of A and the transported B. Neither the conditioning identity nor gauge invariance makes that predictor constant in \(\Omega\) at fixed A,B.

The eight-set inequality inherited from CQ Section 7 is valid in this geometry. With the conditional score centered, its projections onto the two exclusive portions have norm at most twice the score bound in L-infinity. Their covariance under the independent product of the actual marginals is zero. TV replacement of their product has absolute cost at most \(8\|g_i\|_\infty^2\) times the conditional diameter, or 16 with its factor two. In CL each likelihood ratio lies between \(e^{-48\beta}\) and \(e^{48\beta}\); the mixture score denominator \(1+\theta(a_i-1)\) lies between a_i and one. Thus \(\|g_i\|_\infty\le e^{48\beta}\) uniformly in theta. The mean conditional-TV term is a bounded function of actual exterior/pin data. Integrating over probe u with its conditional law q_j and then history restores the original full-field marginal in both components of \(\mathcal M\). The weight \((1-\theta)d\theta\) has mass 1/2. This explains the \(M n^3 e^{96\beta-cw/h}\) term in (9). The seven overlapping splits give eight deterministic sets, each a union of disjoint spatial boxes throughout interior time. Distinct boxes of any one color have disjoint action incidence, hence conditionally independent redraws given their common exterior. One counts the joint change of the score and must not add the changes for individual boxes as though the score were a sum of independent modes.

**Transport dependence on actual invariant tests.** CR Section 6 is correct. For h=2, bounding original slices identity, and \(\Omega_v=1\), the single transported middle slice is tilted by \(F(x)=\exp(2\beta\sum_e\tau(x_e))\) against spatial Wilson law \(\sigma_0\). At checkerboard center \(\Omega_v=(-1)^{v_1+v_2+v_3}\) on an even periodic spatial torus each transported final link is -1 and the two temporal fields cancel. Let f be the gauge projection of F. Haar gauge-invariant plaquette half-trace has expectation zero; after the product tilt by F it has expectation \(r_1(2\beta)^4>0\), because each oriented link and its inverse has central mean \(r_1 I\) (CK lines 53--70) and the four links are distinct. The gauge projection leaves this invariant-test expectation unchanged, so f is nonconstant. Invariance of \(\sigma_0\) gives \(\sigma_0(fF)=\sigma_0(f^2)\) and \(\sigma_0(F)=\sigma_0(f)\). Accordingly its means at the two product choices differ by a strictly positive amount \(\operatorname{Var}_{\sigma_0}f/\sigma_0(f)\). Though individual identity or checkerboard pin values have probability zero in continuous groups, strict positivity and continuity of the finite conditional densities imply a common neighborhood of A=B=identity and two disjoint product neighborhoods on which the means remain separated. Positive probability for both neighborhoods at a fixed admissible end implies a nonzero averaged transport-variance term for this bounded invariant test. This does not concern the particular CL score.

For an independent explicit analogue, consider one four-link loop of \(\mathbb Z_2\) spatial links on an h=2 slab, fixed ends both +1. The invariant middle plaquette variable is \(P=\prod_{i=1}^4 x_i\). At uniform product \(\Omega=+1\) the pinned middle law is proportional to \(e^{\beta P}e^{2\beta\sum_i x_i}\); at the alternating center product the temporal fields cancel and it is proportional to \(e^{\beta P}\). Writing \(t=\tanh\beta\), \(s=\tanh(2\beta)^4\), the two plaquette means are exactly \((t+s)/(1+ts)\) and t. This follows from expanding \(e^{\beta P}=\cosh\beta(1+tP)\) and the independent-link expectation s under the field. The first exceeds the second by \(s(1-t^2)/(1+ts)>0\) at every finite positive beta. This independent gauge model agrees with the mechanism of the SU(2) control.

**A bounded CL-form score example of earlier-pin loss.** Consider the actual stationary fair sign Markov chain \(X_j=\pm1\) with step kernel \(P(Y=y\mid X=x)=(1+rxy)/2\), \(r=e^{-\mu a_*}\) for fixed \(\mu>0\). Use a single earlier probe U at a fixed positive physical lag from the target \(X_0\), trivial history, and the same conditional/unconditional mixture as CL. Write \(\kappa=r^{\ell}\) for the lag \(\ell\) elementary steps, take the probe u=+1, and set \(t=\theta\kappa\). Then the likelihood ratio at the target is \(1+\kappa x\), its law in the mixture has mass \((1+t x)/2\), and the score is
\[
 g_i(x)=\frac{\kappa x}{1+\theta\kappa x}.
\]
On the two-point space this is affine with nonzero slope \(\kappa/(1-t^2)\). Put \(A=X_{-p}\), \(B=X_q\), with A after the probe. There is no additional transport pin in this model. The later conditional expectation is \(E[X_0\mid B=b]=(t+r^q b)/(1+t r^q b)\). Hence an exact conditional variance calculation gives
\[
 E_{\mathcal M}\operatorname{Var}(X_0\mid B)
  =\frac{(1-t^2)(1-r^{2q})}{1-t^2r^{2q}}.
\]
In contrast, conditioning on both ends yields
\[
 E_{\mathcal M}\operatorname{Var}(X_0\mid A,B)
  \le E_{\mathcal M}\operatorname{Var}(X_0\mid A)=1-r^{2p}
\]
because the transition given A is unchanged by the earlier probe. These formulas also apply for u=-1 with the sign of t reversed. Since g is affine in the target sign, the ratio of the two score variances is at most
\[
 \frac{1-r^{2p}}{(1-\kappa^2)(1-r^{2q})}.
\tag{R2}
\]
For probe lag approaching a fixed positive physical length, \(\kappa\) stays away from one, so this bound is uniform in theta and after the CL averaging over the probe. If \(p/q\to0\), \(q\to\infty\), and \((p+q)a_*\to0\), the ratio in (R2) tends to zero: the quotient \( (1-r^{2p})/(1-r^{2q})\) is asymptotic to p/q. This is a counterexample to any deduction of uniform positive fractional exposure from the temporal Markov property and bounded CL-form likelihood score alone for all unbalanced shrinking slabs. There is no transport term here, so the earlier-end loss alone suffices. It is not a Wilson counterexample or evidence of that behavior for a balanced or suitably chosen actual Wilson slab. It supports the necessity of a separate score input such as (10).

### 6. Physical scales and summing the loss

At fixed issued period with comparable spatial sizes, assume the stated tuning \(\beta\to\infty,\ \beta=O_p(\log n)\), and \(a_*\asymp_p n^{-1}\). For \(h\le\beta^{1/20}\), \(\ell\asymp K h^2\log(2+\beta)\) and \(w=\lceil h(\log n)^2\rceil\),
\[
w/\ell\to\infty,\qquad
w=o(n),\qquad h a_*\to0,\qquad w a_*\to0
\]
because \(h=O_p((\log n)^{1/20})\). All side gates for the block cover are then met. The factor \(n^3e^{-cw/h}\) is superpolynomially small in n. Multiplying by the score factor \(e^{96\beta}\) and \(M\le3n^3\), the information-cost factor \(O(\beta h n^3)\), or a polynomial number of such applications, still gives superpolynomial decay. These are ordered cutoff estimates at fixed period and rely on the assumed tuning. No re-derivation of that tuning is supplied. In particular they do not reach a fixed positive physical slab depth: the largest allowed h grows at most polylogarithmically whereas that depth would require h of order \(a_*^{-1}\).

Let the lower exposure (10) be given for the specified deterministic collection of forward intervals with at least lambda_D P total physical forward time and overlap multiplicity at most B_*. The upper bound in (9), not its lower bound, supplies
\[
 E_i-E_{i+q_i}
 \ge c_Dq_i a_* P^{-3/d} E_i^{1+1/d}.
\]
For positive energies, convexity of \(x^{-1/d}\) at E_i gives
\[
 E_{i+q_i}^{-1/d}-E_i^{-1/d}
 \ge \frac{c_D}{d}q_i a_*P^{-3/d}.
\]
Each difference is the sum of the nonnegative elementary inverse-power increments across the forward interval. Summing, each elementary increment appears at most B_* times, so
\[
 B_*E_m^{-1/d}\ge (c_D\lambda_D/d)P^{1-3/d}.
\]
Equivalently \(J_D=E_m\le[d B_*/(c_D\lambda_D)]^dP^{3-d}\), under the common all-coordinate and order-of-limit assumptions. If any intermediate energy is zero then its later energies are zero. The earlier p_i parts of the windows can overlap arbitrarily because they are not intervals of the charged temporal loss. With increasing B_* replace the total-duration condition by the stated normalized duration \(\sum_i q_i a_*/B_*\ge\lambda_D P\); the same bound without B_* follows. All this arithmetic is conditional on (10). It supplies neither the uniform exposure nor a bound on either extra conditional variance in (8).

## Clarifications and evidence limitations

- CR Section 1, lines 57--59: qualify the intermediate Haar frame assertion to \(\Omega\)-only conditioning, with transported pins. With all T's they are fixed. Equations (1), (7) and (8) use the correct transported conditional law in either case.
- For the shell comparison and exploration, choose the thresholds and radius in the order given above; retain the actual \(\Omega\) law and whole transported column observations when recovering the Wilson marginals. No independent temporal product resampling is allowed.
- Keep the unknown score estimate separate from the geometric TV and variance identities. The binary CL-type example supplies a limitation of an abstract fractional-exposure deduction, not a counterexample to the finite Wilson slab theorem.

Source locations opened at the CR branch ancestry: CQ Sections 1--7 (lines 28--110, 112--195, 212--326, 329--429, 432--575), CH Section 1 (normalized comparison (1)), CL Sections 1--2 (lines 39--116), CM Section 1 (lines 28--76), CK lines 53--70, CN lines 189--228 and 327--355, and R179 Section 1 (lines 19--27). The CP cut-cost obstruction is background to the CQ repair and no new CP estimate is used in this review.

## Not done / not checked

No independent proof of CH's normalized face-deletion theorem, no numerical Wilson calculation, no native tuning/mesh derivation, no score-specific transport or earlier-end loss estimate, no bound (10) for the actual Wilson scores, and no mass-gap or continuation claim. The conditional geometric comparison survives. The bounded sign-chain and free Gaussian / center-plaquette controls are separate exact mathematical models, not native simulations. No master edit, integration or push.

## Resume here

Accept the conditional geometric slab comparison with the clarified Haar pin statement. The next substantive input is a uniform bound on the score-specific extra variance terms in (8), or a direct lower exposure estimate (10) on a suitably chosen deterministic family of time windows. Gauge invariance alone and general Markov propagation do not supply that input.
