# YM-R450. An all-twist conditional estimator from active plaquettes

## Result

The positive Wilson ensemble with a uniform prior over the 64 center twists admits a common conditional estimator for all six-bit Fourier coefficients and the ordinary-to-average ratio. The estimator uses one binary linear elimination per retained configuration, independent of the magnitude of each local plaquette trace once the active set has been sampled. The same elimination gives an exact conditional update of the twist class together with the link signs.

This extends the single-comparison active expansion of YM-R83j to all classes at once. It is an estimator for the inputs of YM-R447–R449. The derivation does not bound the time for the joint chain to mix or establish a finite-size seed.

## Derivation

Represent the twist by \(b(z)=\sum_{i<j}z_{ij}b_{ij}\), with \(z\in V=\mathbb F_2^6\) and the six indexed stacks of R447. Put the uniform prior on \(z\) and normalized product Haar on links before weighting by the positive Wilson action. Disintegrate each link over its adjoint image and a binary center sign \(x\). At fixed adjoint link images \(Y\), choose a Borel lift and write the plaquette half-trace of the lifted field as \((-1)^{s_p}|h_p|\). Expand its Boltzmann factor as in YM-R83j:
\[
 e^{-\beta|h_p|}\left[1+(e^{2\beta|h_p|}-1)
               \mathbf 1_{(\delta x)_p+b(z)_p=s_p}\right].
\]
Conditionally on the actual links and \(z\), draw the active set \(P\) by independent Bernoulli variables with probability \(1-\exp(-2\beta t_p)\) where the actual signed trace \(t_p>0\), and zero elsewhere.

Conditionally on \(Y,P\), the pair \(x,z\) is uniform over the affine linear solution set. Under its projection to \(z\), let
\[
 S=\{v\in V: s_P+b(v)|_P\in\operatorname{im}\delta_P\},
 \qquad K=\{v\in V: b(v)|_P\in\operatorname{im}\delta_P\}.
\]
Since the observed pair is feasible, \(S=z+K\). Every element of S has the same number of compatible x, namely \(2^{\dim\ker\delta_P}\). It follows that \(z\mid Y,P\) is uniform on S. All these statements are independent of the measurable lifts. The real-valued conditional estimators are
\[
 \widehat r_h=(-1)^{h\cdot z}\mathbf1_{\{h\in K^\perp\}},\qquad
 \widehat{(1+R)}=\frac{64}{|K|}\mathbf1_{\{z\in K\}}.              \tag{1}
\]
Their equilibrium expectations equal \(r_h\) and \(Z[0]/\bar Z\), respectively. In particular the denominator for the ordinary return is handled by the expanded ensemble. Restricting the prior to a linear subgroup of electric twists and replacing 64 by its order gives the corresponding estimator for the coarse charge inputs of R449. That subgroup can consist of a single center cut.

The independent per-draw variance reduction for each \(h\) is exactly \(1-\Pr(h\in K^\perp)\) relative to the raw sign, because both means agree and the conditional second moment is the displayed indicator. The improvement at fixed finite volume and finite \(\beta\) is strict for \(h\ne0\), since the all-inactive event has positive probability and then \(K=V\). Its magnitude may tend to zero. For the ordinary ratio the variance drop is the expectation of \(64^2\mathbf1_{z\in K}|K|^{-1}(1-|K|^{-1})\). This identity compares the same equilibrium ensemble with and without conditioning. Autocorrelation of these observables is separate.

## Implementation and efficiency gate

Treat each active face as a row with link incidences, six twist incidences, and one sign bit. Eliminate only link columns first. Rows left with zero link coefficients give a linear system on at most six bits and select S, or determine K with zero right-hand sides. From a current feasible state the sign bit can be replaced by zero to find allowed differences from that state. To make an exact update, sample a difference uniformly from K and back-substitute a uniform compatible link sign change. Independent Haar or local heat-bath updates of the physical links at fixed z also preserve the target. At finite \(\beta\), the all-inactive event gives a positive chance to move to any twist class. Its probability may decay sharply with box size. Neither this event nor per-draw variance reduction provides a uniform mixing estimate.

For a physical trial, measure the dimension histogram of K and the autocorrelation of the conditional estimators separately, and compare error per wall time to the existing integration and common-event methods. A twist update that typically sees \(K=\{0\}\) has little effect on that bottleneck. Dense binary elimination on the \(4N\) link variables may itself dominate a large lattice run. A sparse or block implementation needs independent checks across periodic cuts.

## Antecedents and scope

The equal-weight ensemble over twisted \(SU(2)\) partitions is established in de Forcrand and Jahn, *Comparison of SO(3) and SU(2) Lattice Gauge Theory*, arXiv:hep-lat/0211004, Section 2.1. Hasenbusch's fluctuating boundary conditions and cluster algorithm yield a corresponding estimator for periodic and antiperiodic spin partition functions, arXiv:hep-lat/9209016. The local dual representation in R448 and centered-twist measurements in R83j and N09 separate tensor contraction and statistical options for the same observables. The additions here are the rank-six affine estimator for the stated gauge ensemble, its exact variance comparison and the associated linear-algebra update. Novelty beyond those ingredients has not been assessed.

Status: author derivation. An independent paper check and a registered finite exact control precede reliance. The calculation leaves the neutral excitation weight and cutoff-uniform physical seed open.
