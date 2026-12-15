# YM-R433b. Unique stationary path limit for the fixed-mesh strong-electric rotor

## Result

Under the local logarithm expansion used in YM-R433, the infinite system of ground-transformed SU(2) rotors has a unique path law from every prescribed spatial initial law throughout the convergence domain \(|u|<u_*\). The coefficient series gives an exponentially weighted row bound for the drift's coordinate Lipschitz constants. In the spatial Gibbs uniqueness window \(|u|\le1/10\), this identifies every stationary periodic path limit of YM-R433 with the same reversible diffusion. Its gauge-invariant cyclic time reconstruction inherits the gap lower bound of YM-R433.

## Labels

**Conjectured** under the program's review standard. This is a conditional paper deduction from the K1 expansion and YM-R433. There is no numerical evidence or formal replay here.

## Evidence

### 1. The continuous drift and its coordinate variations

Use the infinite edge set \(\mathcal E\) with distance \(d(e,f)\) in the graph joining links of a common plaquette. Work in the same dimensionless time as YM-R433. With right-invariant tangent fields \(D_{e,a}U_e=U_e I_a\), where \(I_a\) are the three orthonormal imaginary quaternions, define \(b_e^a\) from the local coefficient series for \(D_{e,a}g\). The sum is well defined without a global scalar \(g\) by the per-edge derivative bound in YM-R433. Each term has a finite connected plaquette union containing every active edge, even if the final active support is disconnected. For a block at order \(n\), any two active edges are separated by at most \(n\) in this metric, there are at most \(3n+1\) active edges, and the labels are at most \(n\). The label bound follows from successive fusions of \(n\) fundamental plaquettes.

A single invariant derivative on representation \(i\) has operator norm bounded by a universal constant times \(i\). A mixed derivative in coordinates \(e,f\) of one coefficient term is therefore bounded by \(C i_e i_f\|C_{n,\alpha}\|_1\), also when \(e=f\). To bound differences of the frame components \(b_e^a\), join corresponding link values by round geodesics with length at most \(\pi/2\) times chordal distance, changing the coordinates of each finite-support term one at a time. Using \(i_e i_f\le C n k_{i_e}\) gives
\[
 |b_e(x)-b_e(y)|\le \sum_f L_{ef}|x_f-y_f|,\qquad
 \sup_e\sum_f e^{\theta d(e,f)}L_{ef}
       \le C\sum_{n\ge1}(n+1)^2 e^{\theta n}r_n |u|^n .
 \tag{1}
\]
The \(L_{ef}\) can be taken as sums of the indicated derivative bounds over all blocks using \(e\) and \(f\). Equation (1) follows by summing over the at most \(3n+1\) possible \(f\) in a block, then using the per-edge \(K\)-norm majorant. The sum converges for some \(\theta>0\) when \(|u|<u_*\). The same estimates hold on finite tori. If \(b_e^{(L)}\) denotes the finite-volume drift, for each fixed \(e\) the difference from \(b_e\) evaluated on the periodically extended configuration tends to zero uniformly. Truncate to any finite order first, where local coefficient stabilization applies, then use the uniform tail bound. We use only finite cylinder tests near fixed coordinates in passing to the infinite system.

### 2. Infinite rotor dynamics

Use Itô equations in the quaternion embedding:
\[
 dU_e=\sum_{a=1}^3 U_e I_a\,dW_e^a
      +\left(\sum_{a=1}^3 U_e I_a\,b_e^a(U)-\tfrac32 U_e\right)dt .
 \tag{2}
\]
The \(W_e^a\) are independent standard Brownian motions. The radial correction gives generator \(\frac12\Delta_e\) for each free rotor. The other drift is intrinsic.

For existence, start a Picard iteration at the constant initial configuration process. At each iteration solve the one-site quaternion SDE with \(b_e^a\) evaluated at the previous process and with the new \(U_e\) multiplying the imaginary units. Those coefficients are bounded adapted processes. The one-site equation is linear in the new quaternion coordinates, and Itô's formula gives \(|U_e|=1\) when it starts on the sphere. Use the same independent Brownian family and initial field at each iteration. On any fixed interval \([0,T]\), set
\[
 D_m(t)=\sup_e\mathbb E\sup_{0\le s\le t}
           |U^{(m+1)}_e(s)-U^{(m)}_e(s)|^2 .
\]
The martingale maximal inequality and Cauchy–Schwarz for the drift integral give
\[
 D_m(t)\le C_T\int_0^t [D_m(r)+D_{m-1}(r)]\,dr .
\]
Here the old-iterate contribution uses \(|\sum_f L_{ef}\delta_f|^2\le(\sum_f L_{ef})\sum_f L_{ef}|\delta_f|^2\), with the uniform row bound of (1). The new-iterate term uses only the uniform drift bound and the linear quaternion multipliers. Gronwall's inequality yields \(D_m(t)\le C'_T\int_0^t D_{m-1}(r)\,dr\). Since \(D_0\le4\), the resulting factorial estimate is summable after square roots. The processes converge for each edge in the \(L^2\) continuous-path norm and, by summable expected sup increments, almost surely on a common event for the countably many edges. The row bound passes the drift integrals to the limit. The same argument for two solutions on common noises and initial field, with their difference replacing both iterates, gives a homogeneous inequality and pathwise uniqueness. This also constructs a measurable solution from the initial field and the Brownian family. No bound depends on the number of edges.

### 3. Identification of stationary periodic limits

For each fixed finite collection of sites the finite periodic rotor processes solve the coordinate martingale equations of (2) once the torus is large enough that no two of the chosen sites have the same periodic image. Uniform local drift stabilization and continuity of \(b_e\) in the product topology pass the bounded finite-cylinder martingale tests to any subsequential path limit from YM-R433. In more detail, subtract the time integral of each coordinate's drift to obtain a martingale \(M_e\). Its product test with another coordinate martingale has bracket
\[
 [M_e,M_f]_t=\mathbf 1_{e=f}\int_0^t (I-U_eU_e^{\mathsf T})\,ds .
\]
The coefficients of these bracket integrals are continuous and bounded. The coordinate variables are bounded and the integrated drifts are bounded on compact time windows, which permits taking these expectations in the limit. Monotone classes extend the cylinder tests to the past filtration.

For every \(e,a\), recover a Brownian coordinate \(W_e^a=\int (U_e I_a)\cdot dM_e\). The tangent vectors are orthonormal and complete, so the finite sets of these martingales have identity bracket matrices. Lévy's characterization gives independent Brownian motions relative to the common initial filtration. Also \(M_e=\sum_a\int U_e I_a\,dW_e^a\), since the difference has zero quadratic variation by the same bracket identity. Thus every path limit solves (2). Its one-time law is the unique spatial marginal of YM-R433 in the stated window. The Picard construction and synchronous uniqueness now identify its forward path law. Stationarity identifies all finite intervals of the two-sided path, so the full sequence of stationary even-torus paths converges locally. Weak uniqueness here concerns this SDE with its prescribed initial law. No property of an arbitrary space-time Gibbs specification is required.

As a separate consequence for the equal-time spatial measure, the influence matrix of YM-R433 satisfies the stronger row bound
\[
 \sup_e\sum_f e^{\theta d(e,f)}C_{ef}
                    \le 4|u|e^\theta r'(|u|e^\theta).
\]
It remains below one for sufficiently small \(\theta>0\) throughout the closed interval \(|u|\le1/10\). The path expansion for the DLR boundary comparison then bounds its error at \(e\) by \(e^{-\theta d(e,\Lambda^c)}\rho_\theta/(1-\rho_\theta)\), with \(\rho_\theta\) the weighted row bound. This uses the triangle inequality along each matrix-product path. It also makes clear that the uniqueness estimate applies to arbitrary exterior link values for the spatial specification, even though the paths considered above come from ground-state stationarity.

## Not done / not checked

GAP: The proof still requires independent review of the local coefficient stabilization, martingale-limit step, and identification of the reconstructed physical cyclic space in YM-R433. The conclusions hold at fixed spatial mesh, with the stated strong-electric coupling window for the stationary limit. Relaxing the static uniqueness window, classifying other stationary laws, and proving a bound on the weak-coupling continuum trajectory are separate questions.

## Resume here

Audit (1) for mixed derivatives on the wrapping clusters and the Brownian bracket construction in (2). Compare the spectral conclusion on the identified cyclic space with the earlier fixed-mesh limit of YM-R98c.
