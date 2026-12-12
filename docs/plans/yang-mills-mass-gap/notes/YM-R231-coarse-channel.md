# YM-R231 | Noisy coarse observations at the ensemble optimizer

## Result

A coarse observation of the unconditioned field has two separate costs. The first is its ordinary mutual information with the field. The second is the residual entropy of the actual ensemble in the observation-conditioned field. A bound on the latter by the square-root Dirichlet energy gives the full R227 recursion with the first cost in place of the average log heat diagonal.

For a Gaussian reference the least observation cost that enforces a specified posterior logarithmic Sobolev coefficient is explicit, even among nonlinear observations. It only pays for modes whose prior variances exceed half the requested entropy-energy coefficient. Its four-dimensional massive scalar and transverse gauge calibrations satisfy the R227 price envelope. The exact Gaussian entropy-energy defect can be smaller and is also computed below.

For the periodic fundamental \(SU(2)\) Wilson measure, one noisy bare block action per coarse block has a price bounded above by a constant times the number of blocks divided by \(t^2\). A separate estimate for the thermally normalized block action holds in terms of the specific heat. A cell comparison gives the required specific heat bound at some coupling in every specified short interval, with all observing scales on the same torus. A randomly signed block average of the scaled cell actions has a small price at the prescribed coupling. These estimates do not give the posterior functional inequality.

## Labels

**conjectured**. Paper calculation. We use YM-R227 for the ensemble optimizer and the restart, and YM-R174 for its Wilson cell Hölder inequality and plaquette moment. The Gaussian calculations use Gaussian entropy, Gaussian logarithmic Sobolev and rate-distortion arguments. No priority claim, numerical run or continuum conclusion.

## Evidence

### 1. Observation and residual entropy

Use the field \(U\) with its unconditioned periodic law \(\mu\), and draw any observation \(Z\) from a kernel depending only on \(U\). In the Wilson case below its law given \(U\) is invariant under all site gauges, so the posterior \(\mu_z\) is invariant. Give label \(i\) prior \(\pi_i>0\) and field likelihood \(h_i\) with \(\int h_i\,d\mu=1\) and \(\sum_i\pi_i h_i=1\). Define \(\bar D=\sum_i\pi_i\operatorname{Ent}_\mu h_i\), \(\bar E=\sum_i\pi_i\int|d\sqrt{h_i}|^2d\mu\), and use the homogeneous entropy \(\operatorname{Ent}_\nu h=\int h\log(h/\int h\,d\nu)d\nu\) on each posterior. All logarithms are natural. Then
\[
 \bar D=I(i;Z)+\sum_i\pi_i\,\mathbb E_z\operatorname{Ent}_{\mu_z}h_i,
 \qquad I(i;Z)\le I(U;Z).                                        \tag{1}
\]
Here \(z\) is drawn under the original law. Indeed the conditional label weights are \(\pi_i\int h_i\,d\mu_z\), which also accounts for the normalizations inside the entropy. The energy summed in the same way over \(z\) is exactly \(\bar E\), by the mean law. Hence the sufficient test at a chosen time parameter \(\theta\) is
\[
 \sum_i\pi_i\mathbb E_z\operatorname{Ent}_{\mu_z}h_i
 \le \theta\bar E+\delta.                                        \tag{2}
\]
One can impose (2) only on the relevant smooth maximizing families of R227 §3. A stronger sufficient condition with \(\delta=0\) is posterior logarithmic Sobolev on all invariant tests, in the convention \(\operatorname{Ent}_{\mu_z}f^2\le\theta\int|df|^2d\mu_z\), for almost every \(z\). Use the ambient differential of the original test restricted in the integral to the posterior. If a hard record disconnects its support, even posterior Poincaré can fail. A named record in a null set needs separate verification. Thus the usual logarithmic Sobolev coefficient is \(\theta/2\). The exceptional posterior entropy, integrated with the displayed weights, must be retained for a defective test.

At stride \(d=v-u\), \(q\in(0,1)\), let \(Q_*=4\sqrt{28}/\pi\) and \(\theta=q^2d^2/(2tQ_*)\). Suppose \(P=I(U;Z)\) is bounded and (2) holds for each maximizing family needed when the crossing weight is truncated as in R227. Require a common \(\delta\) across the truncations, partitions and chosen optimizers. Its known energy is at most \(tQ_w\bar D/(qd)^2\). By (1)–(2), \(\bar D\le(P+\delta)/(1-Q_w/(2Q_*))\) whenever the denominator is positive. The maximized objective in that note is at most \(d(1-q)\bar D\). Taking \(Q_w\to Q_*\) and then using its actual-label argument, with \(d I_v\) bounded by \(qd I_u\) plus that objective, gives
\[
 I_v\le q I_u+2(1-q)(P+\delta).                                  \tag{3}
\]
The same observation at this fixed \(\theta\) can be used for all sufficiently long truncations. No continuity of a discretely chosen observing channel as a function of \(\theta\) is needed. For different neighborhoods or strides use their respective prices and defects in the geometric iteration. The label partition and optimizer may vary at every application.

### 2. Gaussian observation price and sharp entropy defect

Suppose \(X\sim N(0,\Sigma)\) on a finite Euclidean space with eigenvalues \(\sigma_j>0\), and write \(\tau=\theta/2\). The infimum of \(I(X;Z)\) over all kernels for which the posterior satisfies the logarithmic Sobolev inequality in §1 on all smooth tests, including linear forms by truncation, is
\[
 P_{\rm G}(\theta)=\tfrac12\sum_{\sigma_j>\tau}\log(\sigma_j/\tau).
                                                                    \tag{4}
\]
Indeed entropy applied near constants gives \(\operatorname{Var}_{z} f\le\tau\int|\nabla f|^2d\mu_z\). For a linear form, this says \(\operatorname{Cov}(X\mid z)\preceq\tau I\). It suffices for the lower bound that this covariance inequality hold after averaging in \(z\). Project to the subspace \(\sigma_j>\tau\). A Gaussian maximizes differential entropy at given covariance by nonnegativity of relative entropy, and log determinant is concave. The conditional differential entropy on this subspace is therefore at most its dimension times \(\tfrac12\log(2\pi e\tau)\). Subtracting it from the prior differential entropy proves (4), with infinite information harmless. Linear tests may be truncated to justify them in posterior Poincaré.

In eigen-coordinates set \(p_j=(1/\tau-1/\sigma_j)_+\). Observe \(Z_j=\sqrt{p_j}X_j+G_j\) on the active coordinates with independent standard Gaussian noises. The posterior covariance has eigenvalues \(B_j=\min(\sigma_j,\tau)\) for every output. The posterior is a translated Gaussian and has the required logarithmic Sobolev coefficient. Its information price is (4) by subtraction of Gaussian entropies.

For completeness, optimizing the actual entropy-energy inequality over finite exact-mean label ensembles gives the following sharp cost. For the related mutual-information and statistical Fisher objective see A. Pensia, V. Jog and P.-L. Loh, *Extracting robust and accurate features via a robust information bottleneck*, arXiv:1910.06893, (3), specialized algebraically to identical input and target with no separate compression term and penalty \(\theta/4\). The calculation below uses a direct Gaussian argument.
\[
 \sup(\bar D-\theta\bar E)
   =\tfrac12\sum_{\sigma_j>\tau}
           [\log(\sigma_j/\tau)-1+\tau/\sigma_j].                  \tag{5}
\]
Let \(\eta=N(0,B)\) with the covariance above. Gaussian logarithmic Sobolev in anisotropic form is \(D(\nu\Vert\eta)\le\tfrac12\int|\nabla\log(d\nu/d\eta)|_B^2d\nu\), where \(|v|_B^2=v^TBv\). This follows by integrating entropy dissipation along the Ornstein–Uhlenbeck semigroup with stationary covariance \(B\). The gradient commutes through that semigroup with factor \(e^{-v}\) at elapsed time \(v\), and conditional Cauchy–Schwarz bounds its relative Fisher information by \(e^{-2v}\) times the initial information.

Apply this inequality to \(h_i\mu\), then average. The left side is \(\bar D+D(\mu\Vert\eta)\). On the right write the score as \(\nabla\log h_i+\nabla\log(d\mu/d\eta)\). The cross term vanishes because \(\sum_i\pi_i\nabla h_i=0\). The first squared term after the factor one half is at most \(2\tau\bar E\). In coordinate \(j\), subtracting \(D(\mu\Vert\eta)\) from half the remaining relative Fisher information gives \(\tfrac12[\log(\sigma_j/B_j)-1+B_j/\sigma_j]\), proving the upper bound. Equality for a continuous label follows by drawing \(m\sim N(0,\Sigma-B)\) and taking \(X\mid m\sim N(m,B)\). The Gaussian entropy inequality is exact for every such translate of \(\eta\), and the likelihood gradients are supported in the active directions. Finite refining partitions of \(m\) converge in mutual information to \(I(m;X)\) by relative entropy under increasing finite observations. Upon label coarsening, convexity of square-root Dirichlet energy only decreases the average energy. This proves sharpness for the supremum in (5). Equations (4) and (5) have different optimization constraints. Inactive modes cost exactly zero in both.

### 3. Four-dimensional calibrations

For the massive scalar use precision \(t(\Delta+M^{-2})\) on the periodic torus of lengths \(m,2m,2m,2m\) with \(m=LM\). Take \(s=t\theta,\ u=s/M^2,\ R=m/\sqrt{s}\). Centered real Fourier coordinates, including the random constant coefficient in the massive law, have lattice eigenvalues \(\lambda_k=4\sum_\nu\sin^2(\pi k_\nu/P_\nu)\). Counting the full Fourier grid counts real dimensions with the correct multiplicities. The price is
\[
 P_{\rm scalar}=\tfrac12\sum_k [\log(2/(u+s\lambda_k))]_+.       \tag{6}
\]
It is zero for \(u\ge2\). For \(0<u<2\), a layer integral gives \(P_{\rm scalar}=\tfrac12\int_u^2 \#\{k:s\lambda_k<v-u\}\,dv/v\). For signed frequency representatives, \(\lambda_k\ge4|k|^2/m^2\), so the number in that integral is at most \((1+R\sqrt{v-u})^4\le8(1+R^4(v-u)^2)\). Since \(R^4=L^4/u^2\) and \(L\ge1\), this yields the explicit R227 price
\[
 P_{\rm scalar}\le R^4{\bf1}_{u<2}
             [4u^2\log(2/u)+2(2-u)^2].                           \tag{7}
\]
Formula (6) gives the exact finite-volume answer even close to disappearance of the last active mode. The positive heat-diagonal price in R227 generally remains nonzero above threshold. A zero observation price in (6) means that the Gaussian reference already satisfies the prescribed logarithmic Sobolev inequality.

For a linear gauge calibration take ordinary Euclidean one-cochains with \(n_c\) independent real color copies and quotient by the linear gradients \(d\varphi\) using the orthogonal representative. On the orthogonal complement of gradients put precision \(t(d^*d+M^{-2}I)\), with \(d\) here the exterior derivative from one-cochains to two-cochains. At each nonzero momentum there are three transverse polarizations per color, with \(d^*d=\lambda_k I\) on this space. At zero momentum there are four harmonic coordinates per color if the regulator is applied to them. With their inclusion the exact price is
\[
 P_{\rm lin}=3n_cP_{\rm scalar}
                +\tfrac{n_c}{2}[\log(2/u)]_+.                     \tag{8}
\]
For fixed-zero harmonic coordinates subtract the full \(2n_c[\log(2/u)]_+\). With harmonics included the total is at most \(4n_c\) times the scalar price, since the scalar sum includes its own constant coordinate. A transverse coefficient at nonzero momentum can be observed as \(\lambda_k^{-1}\langle dA,d e_k\rangle\) for its normalized real polarization \(e_k\). Harmonic modes, when retained, require period observations and cannot be read from curl alone. Null gauge-gradient directions are removed before defining the Gaussian probability. If a residual compact common color rotation is also quotiented, observing only the orbit of the displayed noisy vector gives at most (8). Its posterior mixture of rotations of a single Gaussian posterior still obeys the same inequality for invariant tests, since their entropies, means and energies are identical on each rotated component. Optimality on that smaller invariant algebra is a separate question. The quadratic regulator here is an assumption of the calibration.

In the massless scalar with constant removed, the longest spatial direction has \(\lambda_1=4\sin^2(\pi/(2m))\). At \(s=c m^2\) for \(c<2/\pi^2\) the three long axes each supply a sine and cosine. These six modes contribute a total limiting price \(3\log(2/(c\pi^2))>0\) by (4), uniform as \(L\) increases. The transverse massless quotient with harmonics fixed retains the corresponding transverse modes. The very small fixed \(c\) at the longest R227 stride lies in this range. One cannot infer the decaying physical envelope merely by deleting the zero mode. A massless unpinned real harmonic sector has no normalized Gaussian law.

### 4. Wilson prices for actual gauge-invariant observations

Set \(W=8m^4\), \(S=\sum_p c_p\), \(c_p=1-\operatorname{ReTr}(U_p)/2\). For each unit four-cell set \(A_Q=\tfrac14\sum_{p\subset Q}c_p\), summing its 24 two-faces. Each positive face appears in four cells and \(\sum_Q A_Q=S\). The periodic measure is proportional to \(e^{-t S}\) against product Haar. Choose \(0<\gamma<1\), \(t\ge1\), and an upper bound on \((\log t)/m\), as on the specified logarithmic sequences. R174 (4) then gives \(\mathbb E e^{\gamma t c_p}\le e^{C_\gamma}\) uniformly. In particular
\[
 \mathbb E(t A_Q)^2\le K_\gamma,\qquad
 K_\gamma=36(4e^{-2}/\gamma^2)e^{C_\gamma}.                      \tag{9}
\]
Use \(A_Q\) equal to six times the average of its face prices, Jensen for the square, and \(x^2\le4e^{-2}e^{\gamma x}/\gamma^2\). All estimates in this section use the untwisted probability.

At each R227 scale let \(b=\lfloor\sqrt{s}\rfloor\), with \(1\le \sqrt s\le m\) as holds on its eventual list. In direction of length \(P\), partition into \(\lfloor P/b\rfloor\) nearly equal integral intervals of lengths between \(b\) and \(2b\). There are \(K\le W/b^4=8(m/b)^4\) disjoint blocks of cells, each of size \(k_B\ge b^4\). Write \(A_B=k_B^{-1}\sum_{Q\in B}A_Q\). Observe one \(Z_B=A_B+G_B\) per block, with independent standard Gaussian noises. All \(A_B\) are real, smooth and gauge invariant. The entropy upper bound at a fixed covariance, followed by the determinant bound by the product of diagonal entries, gives
\[
 0<I(U;Z)\le \tfrac12\sum_B\log(1+\operatorname{Var} A_B)
       \le \frac{K K_\gamma}{2t^2}.                              \tag{10}
\]
The strict inequality holds at fixed finite parameters since the smooth positive Wilson law supports configurations with distinct block actions. Equation (9) and Jensen give the last bound with no decorrelation assumption. As \(b\ge\sqrt{s}/2\), (10) is \(O(R^4/t^2)\). On R227's list \(R_j^4=O(16^j)\) and \(q=1/64\). Hence the total geometric price is \(O(t^{-2})\), tending to zero at each fixed \(L\). The noises in (10) resolve unit *bare* action. For \(tA_B\) those same noises have growing resolution width \(t\).

There is a stronger statement about the naturally normalized coherent actions \(tA_B\). Put
\[
 \chi_t=t^2\operatorname{Var}_t S/W,\qquad
 \mathcal Z((t_Q))=\int \exp[-\sum_Q t_Q A_Q]\,d{\rm Haar}.
\]
R174 (2) gives \(\log\mathcal Z((t_Q))\le W^{-1}\sum_Q\log Z(t_Q)\) for arbitrary nonnegative cell couplings. At \(t_Q=t>0\) there is equality. In direction \(t_Q=t+\lambda v_Q\), arbitrary real \(v_Q\) are allowed for sufficiently small \(|\lambda|\). Twice differentiating the nonnegative difference at its minimum gives the positive semidefinite comparison
\[
 \operatorname{Var}_t\!\left(\sum_Q v_Q A_Q\right)
       \le \frac{\operatorname{Var}_t S}{W}\sum_Q v_Q^2.          \tag{11}
\]
The constant direction attains equality. Consequently for \(Z_B=t A_B+G_B\),
\[
 I(U;Z)\le\tfrac12\sum_B\log(1+\chi_t/k_B)
                    \le \tfrac K2\log(1+\chi_t/b^4).              \tag{12}
\]
This exact inequality, including its specific heat factor, holds at each prescribed \(t\).

For \(t_0\ge1\) and \(0<\Delta\le t_0\) in the moment regime, \(\mathbb E_{t_0}S/W\le\sqrt{K_\gamma}/t_0\) and \(-\partial_t\mathbb E_t S=\operatorname{Var}_t S\). Therefore the average of \(\chi_t\) on \([t_0,t_0+\Delta]\) is at most \(4\sqrt{K_\gamma}\,t_0/\Delta\). For every \(0<\eta<1\), on at least a proportion \(1-\eta\) of that interval,
\[
  \chi_t\le 4\sqrt{K_\gamma}\,t_0/(\eta\Delta).                   \tag{13}
\]
At any such \(t\) (12) holds for every blocking and every scale simultaneously. For example take \(t_0\sim a\log M,\ \Delta=M^{-2}\), \(\eta=1/2\) at each fixed \(L\). The smallest \(b\) in R227 is at least \(c m/\log m\) for large \(m\). Here \(K_j\le8(\log m/c)^4\), so \(\sup_j K_j\chi_t/b_j^4=O_L((\log M)^9/M^2)\to0\) and the weighted price tends to zero. At a selected coupling one must check the corresponding posterior test afresh. The \(s_j=t\theta_j\) in that list are independent of \(t\). Selecting the good \(t\) may change a prescribed trajectory or a preselected hierarchy. Positivity at \(t_0\) and proximity of couplings alone give no such specific heat bound at \(t_0\).

There is a normalized contrast at a prescribed \(t\) without the specific heat factor. For each cell draw an independent fair sign \(\varepsilon_Q\) and record all signs as public randomness together with
\[
 Z_B=k_B^{-1}\sum_{Q\in B}\varepsilon_Q t A_Q+G_B .
\]
The signs by themselves have zero information with \(U\). Conditional on the signs, bound the price by one half of the sum of signal variances. Averaging the signs cancels all cross terms and gives \(I(U;Z,\varepsilon)\le K K_\gamma/(2b^4)\) by (9). At each fixed list there is also a deterministic sign array at each scale with price at most this bound. This measures signed microscopic contrasts. It suppresses the response to a coherent mode across a large block. A different observation \(\sqrt{k_B}tA_B+G_B\) retains the fluctuation normalization. By (11) its signal variance is at most \(\chi_t\), giving price at most \(K\log(1+\chi_t)/2\). A small price need not survive this change.

### 5. Using rare large-action blocks

One can afford additional fixed-resolution data where a block's normalized action is exceptionally large. For example let \(E_B=\{t A_B>K_0\}\). The weights in \(\sum_{Q\in B}A_Q\) count each touched face with coefficient at most one, and at most \(24 k_B\) distinct faces are touched. R174 (4) and Markov give
\[
 p_B=\mu(E_B)\le \exp[-(\gamma K_0-24 C_\gamma)k_B]
                =e^{-a k_B}
\]
when \(a>0\). Increase \(C_\gamma\) if necessary to be the per-face constant for joint sets in R174. On a marked block record any \(N_0\)-valued gauge-invariant function, for instance a quantized trace of a designated large Wilson loop. On an unmarked block record one null symbol. The price added to any previous record is at most the sum of the marginal entropies of these symbols. For \(ab^4\ge1\) it is at most
\[
          K e^{-a b^4}(1+a b^4+\log N_0),                        \tag{14}
\]
using \(h_2(p)\le p(1+\log(1/p))\). There is no independence assumption. The bill covers arbitrarily placed unions of blocks when all their symbols are included. The hard record has posterior support restrictions. Test (2) then uses its actual posterior entropy and the original ambient derivatives of smooth test functions restricted to those fibers. The chain argument does not presuppose a regular Dirichlet boundary at a threshold.

### 6. What the posterior test would require

Bounds (10), (12)–(14) apply to observations of the actual unconditioned Wilson field. Prices alone can be made small by losing sensitivity to physically slow variables. In particular the constant observation has zero price and reinstates the original entropy-energy problem. To use any of the displayed records one must establish (2) at the specified \(\theta_j\), with defects whose weighted sum fits R227 (9). For the Gaussian-noise block records the posterior is explicitly the Wilson weight times \(\exp[-\tfrac12\sum_B(z_B-F_B(U))^2]\), normalized separately for each \(z\). Here \(F_B\) is the chosen block statistic. R174 controls the unconditioned law. It supplies neither posterior logarithmic Sobolev nor the optimizer-specific inequality after these tilts.

A diagnostic for the stronger uniform posterior logarithmic Sobolev condition is available already at the level of variances. For any bounded smooth invariant \(f\), total variance, posterior Poincaré and Pinsker imply
\[
 \operatorname{Var}_\mu f\le
   \tfrac{\theta}{2}\int|df|^2d\mu+
   \tfrac{\operatorname{osc}(f)^2}{2} I(U;Z).                     \tag{15}
\]
Indeed \(|\mu_z f-\mu f|\le\operatorname{osc}(f)\sqrt{D(\mu_z\Vert\mu)/2}\). A cheap record that leaves a large bounded slow fluctuation unexplained cannot meet the uniform test. The weaker (2) asks only about the actual maximizing labels and does not imply (15) for arbitrary tests. The exact Gaussian optimum and the Wilson upper bounds therefore answer the price question under distinct hypotheses. The posterior test along the physical hierarchy and a physical mass gap remain open.

## Not done / not checked

GAP: (2) for the Wilson optimizer remains open. Tuning the coupling in (13) has no implication for a predetermined sequence of couplings, and the price calculations alone supply no positive lower bound on sensitivity to a slow variable.

## Resume here

Check the covariance criterion in (15) against observables on the specified scales. For an informative test, compare the actual posterior response in (2) with the information spent measuring the field.
