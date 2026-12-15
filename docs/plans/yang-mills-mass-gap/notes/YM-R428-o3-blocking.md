# YM-R428. What survives blocking the O(3) transfer?

## Result

The low-beta test works. At beta 0.1 the direct width-four vector rate differs from the strong-coupling polynomial by 0.000024. At beta 2, the same estimator moves 29.62% under a change of width and 16.49% under a change of angular grid.
Our small-bond higher-order tensor renormalization group (HOTRG) test reaches widths 32 and 64 but fails its decision rule at every tested coupling. A follow-up that keeps the transfer as an orthogonal compression exposes a large loss of spectral weight at large beta.
For continuous spins, two elementary low-beta comparisons and a harmonic-tail estimate below give controls independent of the numerics.
The four-dimensional Wilson problem remains open. The useful next target is an upper bound on total discarded weight at fixed physical time, including all sectors.

## Labels

**Reproduced** for finite numerical controls and cross-family reductions. **Inconclusive** for large-volume scaling. **Conjectured** under the program review convention for the paper arguments pending formal program review. **Source-claims** for the literature survey. No new kernel-checked result.

## Evidence

### What a transfer calculation would have to prove

For a positive physical transfer \(T\) with simple vacuum on a finite slice and time step \(a\), the energy difference is \(a^{-1}\log(\lambda_0/\lambda_1)\). A block representing s time steps requires division by \(sa\). A correlator sees the least energy with nonzero overlap in its channel. It can miss lower states. Gauge invariance, the neutral excited states and the electric-flux sectors all matter.

For a direct continuum argument one sufficient spectral input is
\[
 \| (T/\lambda_0)^m(1-P_0)\|\le C e^{-Mma}
\]
with \(M>0\), C uniform along the tuned trajectory, the required growing boxes, and arbitrarily long time separations. Pass to limits on a dense set of reconstructed, vacuum-subtracted observables with controlled norms and vacuum projections. Positivity of diagonal spectral measures then excludes weight below M, since any mass in \([0,M-\epsilon]\) contradicts the time bound. This argument assumes the reconstruction and compatibility of limits. In particular the ratios \(e^{-a^2}\) and \(e^{-Ma}\) are both strictly below one at every cutoff and give different answers in physical units. Entire local weights do not control either limit. Even a zero-free real interval for the free energy does not bound excited-state multiplicity.

The repository's more specific sufficient route uses a physical length \(L_*\) with \(n=L_*/a\) integral and a spatial box of side \(2n\). For \(K=T^{n/2}\) when n is even,
\[
 e^{-\kappa}=\frac{Z(2n)}{Z(n)^2}
 =\frac{\operatorname{Tr}K^4}{(\operatorname{Tr}K^2)^2}.
\]
A lower bound \(e^{-1/45}\) in the required directions with the appropriate mesh and volume quantifiers is the seed. See YM-A05r, lines 107–116, for the frequent condition and the stronger eventual version, with the selected-refinement conclusion for \(b<\log(45/44)/L_*\). This does not give uniqueness. A low eigenvalue count or an upper bound on the whole heat trace is essential for this particular route. For example one vacuum plus N excited states of equal fixed positive energy has purity tending to zero at fixed time as N grows.

YM-R131, Result, covers a finite Wilson box through beta 0.395 for the 1/45 test. YM-N20b, Result, statistically excludes 1/45 at \(6\times12^3,\ \beta=2.3898\), upper witness endpoint 0.95861762 versus 0.97802287. A method certifying success there would need to resolve that conflict. Neither observation answers the physical-scale question. The O(3) and Wilson beta conventions are different.

### Direct periodic transfer

Meurice [2612.06189v1](https://arxiv.org/abs/2612.06189v1), sections on positivity at strong coupling, the 2D O(3) gap, Conclusions and Appendix, proposes disentangling angular cutoff, bond dimension, width and scaling. The plotted input consists of a series, an asymptotic curve and Monte Carlo estimates. Reference 46 is identified as work in progress. The paper describes a prospective width-32 calculation with harmonic degree 3 and bond dimensions 32 to 96. Our bond caps below are smaller.

The angular quadrature uses n polar nodes and 2n azimuths. The two vector starts probe distinct components of the zero-momentum triplet. The direct contraction keeps all intermediate indices. The z rate is \(g_z=\log(e/z)\). The width column below changes 3 to 4 at n=4, the angular column changes n=3 to 4 at width 4, and the final column checks x against z at width 4 and n=4. Differences are relative to the wider or finer z estimate.

| beta | g_z | width change | angular change | x-z split |
|---:|---:|---:|---:|---:|
| 0.1 | 3.33522134 | 0.00222% | 0.0000010% | <0.000001% |
| 0.3 | 2.10950550 | 0.0963% | 0.000154% | <0.000001% |
| 0.6 | 1.24577704 | 1.317% | 0.00598% | 0.0000020% |
| 1.0 | 0.60137149 | 9.43% | 0.140% | 0.000260% |
| 1.2 | 0.42121398 | 16.30% | 0.392% | 0.00187% |
| 1.4 | 0.31029180 | 22.33% | 0.682% | 0.0102% |
| 1.6 | 0.24292017 | 26.24% | 0.260% | 0.0424% |
| 1.8 | 0.19986412 | 28.42% | 3.27% | 0.143% |
| 2.0 | 0.17030177 | 29.62% | 16.49% | 0.408% |

At beta 2 and n=3 the split at width 4 is 42.10%. At width 3, refining n=5 to 6 changes the z rate by only 0.00465%. Local angular convergence can coexist with substantial finite-size effects. The 1% sensitivity flag first fires at 0.6 on this grid. This does not locate a thermodynamic crossover. All four predictions in design.md hold. The comparison at 0.1 uses \(-\log(\beta/3)-2\beta/3+\beta^2/15\).

Two CUDA devices split 90 and 54 cells. Two CPU builds repeated 18 cells each with maximum relative discrepancy below \(3.1\,10^{-14}\). A blind independent program used explicit matrices and reflection sectors on 27 cells. The three odd-channel leaders matched the next three eigenvalues there. The two reducers agreed within \(5\,10^{-15}\) on the 144 rows at printed precision. Both rejected an omitted row and a 1% change in one x eigenvalue. The separate width-6 capacity run produced three rows within the residual tolerance, outside the core decision. A residual alone cannot establish eigenvalue ordering.

### HOTRG and the cost of compression

Use real spherical harmonics up to degree 2 or 3, each leg weighted by \(\sqrt{i_l(\beta)}\) in probability normalization. Their fourfold product is integrated exactly in exact arithmetic by the stated grid, since azimuthal frequencies are at most 12 and the constant term is a polynomial of degree at most 12 in z. Block space then time. At each step the higher-order singular-value decomposition selects an isometry from a paired-leg Gram matrix. Keep spin inversion separate and use a common map on opposite faces. Check the final transfer after closing two blocks in space. The time stride is \(L/2\).

At width 2 a separate Legendre-kernel reduction agreed within \(5.6\,10^{-15}\) in log gap. For beta 1.2, degree 1, width 4 and stride 2 the full matrix and uncompressed blocking agreed to \(5.4\,10^{-15}\) or better on all five diagnostics. At cap 9 the differences are large.

| Quantity for the stride-two operator B | Exact contraction in floating point | cap 9 |
|---|---:|---:|
| log Tr B | 5.634814 | 5.412484 |
| log Tr B² | 9.168992 | 9.046817 |
| log Tr B⁴ | 17.579354 | 17.428440 |
| Tr B⁴ / (Tr B²)² | 0.468307 | 0.514174 |
| log ratio divided by 2 | 0.470828 | 0.504828 |

Full-scan verdicts agree across the two reductions. Of 144 cells, 44 met the local tests. Of the 100 unresolved, 92 violated the eigenvalue floor, 16 failed the ratio window and 12 failed the triplet test, with overlaps. At beta 0.1, width 4, degree 3, cap 16 the resolved value 3.33522254 agrees with the direct rate to relative \(3.6\,10^{-7}\). At beta 2, width 4, cap 9 the rate is unresolved. At beta 1.4, width 32 both caps fail the positivity test. Thus H1–H3 hold, including the two failure predictions. No beta passes the joint screen. Carrying a positive transfer through this truncation cannot be assumed. Small negative eigenvalues can reflect the particular coarse graining, rounding or the initial harmonic approximation. At low beta a very large time stride also suppresses the signal below resolution.

### Spatial projection with an exact finite-model denominator

Instead of alternating the directions, join only spatial neighbors. If each combined top and bottom leg uses the same isometry and every spatial bond survives, induction gives \(C=V^*T_L V\) with V isometric. Tensoring the two previous maps and composing with the new one preserves isometry. Restore each common scale factor twice on doubling and twice again when closing the final two blocks. Rotation of the original isotropic periodic network gives
\(S=\operatorname{Tr} T_L^2=\operatorname{Tr} T_2^L\).
Both equalities concern the full harmonic model before compression. Anisotropic coefficients would have to be exchanged on rotation.

Let \(r_i=s_i(C)/\sqrt S\) and \(u_i=s_i(T_L)/\sqrt S\) in descending singular-value order. Compression by contractions gives \(r_i\le u_i\) by the rank-approximation characterization of singular values. Pad the r sequence by zeros. Then \(\delta=1-\sum r_i^2=\sum(u_i^2-r_i^2)\) includes leakage as well as discarded diagonal blocks. Thus
\[
 \max\{0,\log(r_0/\sqrt{r_1^2+\delta})\}
 \le \log(u_0/u_1)\le \log(\sqrt{r_0^2+\delta}/r_1),
 \qquad \sum r_i^4\le \operatorname{Tr}T_L^4/S^2.
\]
These formulas assume nonzero denominators. The magnitude gap is the ordinary gap in lattice units for a positive transfer. The degree-3 spatial polynomial has a negative minimum near −0.01364 at beta 2. Pointwise positivity of that approximation is lost. Use singular values there.

| beta | width | missing fraction at cap 16 | retained log ratio | numerical lower endpoint |
|---:|---:|---:|---:|---:|
| 0.1 | 4 | 0.00000886 | 3.335223 | 3.331692 |
| 0.1 | 64 | 0.162592 | 3.336622 | 0.798471 |
| 0.6 | 32 | 0.909512 | 1.257804 | 0 |
| 1.2 | 4 | 0.100396 | 0.424090 | 0.071256 |
| 1.4 | 32 | 0.99997769 | 0.240208 | 0 |
| 2.0 | 32 | 0.99999898 | 0.109338 | 0 |

All three follow-up predictions hold. The largest tested width with a positive lower endpoint at cap 16 is 64, 8, 4, 2, 2, 2 in increasing beta order. At cap 9 only the third entry changes, to 2. The 72 decisions use one-step transfers. At large width a short time probes a huge number of states. An apparent gap in the compressed space can coexist with an uninformative bound. A useful next test is to grow the physical time before taking the trace and keep the two time faces adjoint-paired. In four dimensions exchanging axes does not reduce the remaining two transverse widths to two sites.

### What the untruncated transfer implies at low coupling parameter

Here the spins are continuous. These estimates do not use floating-point results.
Write \(d\mu\) for probability area measure, \(V(s)=\sum_i s_i\cdot s_{i+1}\)
and \(D(s)=e^{\beta V(s)/2}\). Let \(K(s,t)=e^{\beta s\cdot t}\) on a single sphere.
On a ring \(T_L=D K^{\otimes L}D\) is a compact, self-adjoint positive operator.
The power series for K is a sum of positive Gram kernels. Its strictly positive
integral kernel gives a simple leading eigenvalue and positive eigenfunction.
One can see simplicity directly by replacing a sign-changing maximizer
by its absolute value, which strictly increases the quadratic form.

#### A two-row bound using the same rotation as the measurement

For \(2\le L\le64\) and \(0<\beta\le1/10\), I obtain
\(\log(\lambda_0/\lambda_1)>\frac12\log 3\).
Set \(c(x)=\sinh(x)/x\), so \(1+x^2/6\le c(x)\le e^{x^2/6}\)
by termwise comparison. The constant eigenvector of K has eigenvalue
\(c(\beta)\), and K is positive on its complement.
The rank-one contribution is \(c(\beta)^L |D\rangle\langle D|\).
Taking the Rayleigh quotient on D gives
\(\lambda_0(T_L)\ge c(\beta)^L\int D^2\,d\mu^L
=c(\beta)^L\operatorname{Tr}K^L\ge c(\beta)^{2L}\).

Rotate the periodic rectangle. Then
\(\operatorname{Tr}T_L^2=\operatorname{Tr}T_2^L
\le\|T_2\|^{L-2}\operatorname{Tr}T_2^2\).
The weighted Schur bound with weight \(D\) for \(T_2\) uses
\[
 \frac{(T_2D)(a,b)}{D(a,b)}
 =\int e^{\beta a\cdot u}c(\beta|b+2u|)\,d\mu(u)
 \le e^{5\beta^2/6}c(\beta+2\beta^2/3)
 \le e^{(1+2\beta/9+2\beta^2/27)\beta^2}.
\]
On the two by two torus the four distinct edges of a square have coupling
\(2\beta\). Integrate one vertex at cost at most \(c(4\beta)\), then the
remaining path gives \(c(2\beta)^2\), altogether at most \(e^{4\beta^2}\).
Using \(\log(1+x)\ge x-x^2/2\),
\[
 \log\frac{\operatorname{Tr}T_L^2}{\lambda_0^2}
 \le \beta^2[(L-2)(1+2\beta/9+2\beta^2/27)+4-2L/3+L\beta^2/18]<1/4.
\]
The right side increases in both arguments and is below 0.249 at the
upper corner. Hence \((\lambda_1/\lambda_0)^2<e^{1/4}-1<1/3\).
The loss linear in L is explicit.

#### A width-independent small-beta check by single-site comparison

A standard high-temperature comparison also gives a coupling criterion with no width restriction. For \(q=\tanh\beta<1/4\),
each \(r>1\) with \(q(2+r+1/r)<1\) gives
\(\lambda_1/\lambda_0\le r^{-1}\) for every finite ring of width at least two.
This is the familiar single-site contraction argument, included to separate
the finite-size limitation of the trace test from the physical gap.

Changing one neighbor across one bond changes the log of the conditional
density, up to normalization, by a function of oscillation at most \(4\beta\).
If the likelihood ratio has endpoints \(a\le1\le b\) with \(b/a\le e^{4\beta}\),
the chord bound for the positive part gives total variation at most
\((b-1)(1-a)/(b-a)\le\tanh\beta\), with the constant case understood.
Parallel bonds are counted separately by interpolation. On a finite time
strip fix both end rows and use a maximal coupling of single-site heat-bath
updates with common random scan. Start with the two Gibbs marginals.
The time averages of the site disagreement probabilities admit a convergent
subsequence. The one-step recursion, summed in time, gives in the limit
\(p_i\le q\sum_{j\sim i}p_j\) at interior sites with boundary values at most one.
No stationary coupling assumption is needed. On times \(0,\ldots,N\),
\(r^{-t}+r^{-(N-t)}\) dominates those boundary values and is a supersolution.
The maximum principle follows from \(4q<1\).
Thus the difference of expectations of any bounded row observable at time t
is at most \(2L\|F\|_\infty(r^{-t}+r^{-(N-t)})\).

Let \(h\) be the strictly positive top eigenfunction and \(v\) any eigenfunction
at a positive subleading eigenvalue. Both are continuous on the compact
slice, so \(F=v/h\) is bounded. The Markov kernel \(T_L(s,du)h(u)/(\lambda_0h(s))\)
has exactly these strip bridges. Mix the right endpoint separately for
each starting state, then send N to infinity at fixed t. The oscillation
of its t-step expectation is \((\lambda/\lambda_0)^t\operatorname{osc} F\).
Take t-th roots and send t to infinity at each fixed L.
For example \(r=7\) works through \(\beta=0.1\).
Neither comparison reaches the large-beta regime.

#### Removing a harmonic cutoff, conditionally on validated arithmetic

For \(\beta<9\), truncating the Legendre expansion at degree 3 has uniform
single-edge absolute error at most
\[
 \tau=\frac{\beta^4}{105}\frac{e^{\beta^2/22}}{1-\beta/9}.
\]
Indeed \(|P_l|\le1\), and the series for \(i_l\) gives
\((2l+1)i_l(\beta)\le\beta^l e^{\beta^2/(4l+6)}/(2l-1)!!\).
The ratios of the majorants after degree four are at most \(\beta/9\).
Let \(\epsilon=e^\beta\tau<1\). In the symmetric spin-coordinate kernel
use the same polynomial \(f_3(t)=\sum_{l=0}^3(2l+1)i_l(\beta)P_l(t)\)
on every bond. In particular each half-weight is \(\sqrt{f_3(t)}\).
The full-bond ratio \(f_3(t)/e^{\beta t}\) belongs to
\([1-\epsilon,1+\epsilon]\), and each half-weight ratio lies in the
square root of this interval. There are L time factors and 2L spatial
square roots. Their ratio product lies between \((1-\epsilon)^{2L}\)
and \((1+\epsilon)^{2L}\). Therefore
\[
 \|T_L-T_L^{(3)}\|_{\rm op}\le
 \|T_L-T_L^{(3)}\|_{\rm HS}
 \le [(1-\epsilon)^{-2L}-1]\|T_L^{(3)}\|_{\rm HS}.
\]
The last norm equals that of the dual leg transfer by the common nonzero
spectrum of \(XX^*\) and \(X^*X\), with X the weighted temporal feature map
multiplied by the truncated spatial half-weight. Write \(\rho=(1-\epsilon)^{-2L}-1\).
Weyl's singular-value perturbation inequality uses the same denominator
\(\sqrt S=\|T_L^{(3)}\|_{\rm HS}\) for both operators. Thus a lower
endpoint for the continuous-spin log gap in exact arithmetic is
\[
 \max\{0,\log[(r_0-\rho)/(\sqrt{r_1^2+\delta}+\rho)]\}
\]
when \(r_0>\rho\), and only zero otherwise. An upper endpoint
\(\log[(\sqrt{r_0^2+\delta}+\rho)/(r_1-\rho)]\) requires \(r_1>\rho\). This is an analytic allowance, not a
rounding certificate. If the condition fails, this argument gives no bound.

### Reading the citations as possible proof inputs

The table screens the primary arXiv abstracts and conference record, with the bibliography numbering of [Meurice v1](https://arxiv.org/abs/2612.06189v1). It describes the advertised results. It is not a theorem-by-theorem audit of the cited papers.

| Ref. | What to take from it | What still needs proof |
|---|---|---|
| [45, Akiyama](https://arxiv.org/abs/2603.02741v1) | Review of tensor RG for lattice field theory and critical observables. | A controlled 4D Wilson transfer error at every scale. |
| 46, Akiyama and Meurice | The bibliography calls the numerical scaling study work in progress. | No public dataset or completed result identified under that title. |
| [76, Vallée et al.](https://arxiv.org/abs/2610.06272v1) | Semidefinite lower bounds paired with variational upper bounds, tested for Z2 gauge theories. Try a dual certificate for a finite sector. | A vacuum energy interval alone cannot bound the first excited energy below. Orthogonality to an uncertain vacuum needs a separate argument. |
| [77, Zache et al.](https://arxiv.org/abs/2304.02527v2) | Finite quantum-group representation spaces with structured fusion. | Show convergence to the original regulator with quantified errors as the deformation is removed. |
| [78, Schotte et al.](https://arxiv.org/abs/1909.06284v3) | String-net phase diagnostics and comparison with an Ising mapping. | A phase diagnostic is insufficient for a uniform spectral inequality. |
| [79, Ardonne and Slingerland](https://arxiv.org/abs/1004.5456v2) | Explicit Clebsch–Gordan and recoupling data for rank-two quantum groups. | Check group, deformation and conventions before using any coefficient in Wilson SU(2). |
| [80, Hayata et al.](https://arxiv.org/abs/2601.13530v1) | Real-time thermalization in a deformed 2+1-dimensional theory. | Thermalization tests a different limit and observable. |
| [81, Nakayama and Takeda](https://arxiv.org/abs/2610.02394v1) | Stochastic retention of modes for coarse graining, demonstrated on two- and three-dimensional Ising models. | Check unbiasedness for the actual linear contraction, then control variance and covariance. Unbiased traces need not yield unbiased ratios or logarithms. |
| [82, Itou and Okubo](https://arxiv.org/abs/2611.13852v2) | Gauge-invariant projected entangled pair states, deterministic contractions and sensitivity near a Z2 phase transition. | A variational state does not control the complement or the neutral tower. |
| [83, Yao](https://arxiv.org/abs/2608.16783v2) | Energy, volume and precision dependence in axial-gauge Hamiltonian simulation with fixed boundaries and matter. | Recover periodic pure-gauge global modes and control the Euclidean comparison. |
| [84, Az-zahra et al.](https://arxiv.org/abs/2606.22321v1) | The closest spectroscopy example. Identify states with operator insertions and size dependence in 1+1-dimensional Ising. | Transfer this identification to the gauge-invariant spectrum with rigorous omission errors. |
| [85, Itatani et al.](https://indico.global/event/16565/contributions/161770/) | Singular-value analysis of the Euclidean Laplace kernel and spectral resolution. | Weakly coupled or invisible states can be missed in a single current channel. |

For an implementation start with [exact blocking](https://arxiv.org/abs/1307.6543v1) and [higher-order singular-value decomposition](https://arxiv.org/abs/1201.1144v4). The [3D SU(2) result](https://arxiv.org/abs/2205.08883v2) tests free energy. The [finite-density O(3) result](https://arxiv.org/abs/2406.08865v2) scans chemical potential. Neither performs the required Wilson comparison.

For a proof, prioritize the [two-dimensional high-temperature map](https://arxiv.org/abs/2107.11464v3), [three-dimensional extension](https://arxiv.org/abs/2401.04229v2) and [computer-assisted tensor bounds](https://arxiv.org/abs/2506.03247v2). These suggest a tractable local task. Bound sectors of a normalized blocked tensor in a norm stable under subsequent contractions. Prove that blocking enters and stays inside a contracting neighborhood, including a bound on the accumulated normalization error in the trace ratio. The missing step is entry into that neighborhood along the weak-coupling Wilson trajectory. A high-temperature contraction theorem alone cannot provide entry.

### Reproduction

Use ledger/evidence/YM-R428. The direct design is at 3d00f545, source at 4995863b and reducer at 3b6faa27. The pre-run completeness correction restored the specified width-three n=6 cells. The first remote compile produced no data because the compiler was outside the shell search path. Specifying the installed compiler path fixed it. HOTRG was registered at 3f8d065c with source b94d31a7. The spatial follow-up was registered at 9c8c75f3 with source 3190b631. The confidence labels apply to the finite cases only. All three independent reducers were written by Claude Sonnet 5.5 without access to the producer programs or data. Machine details and raw outputs are excluded from the repository.

Run with the evidence directory as the current directory. Put build products and output files in an external directory defined by OUT. Use separate machines for the A and B CUDA invocations, returning their files before reduction. The CPU replay named arm uses the second architecture. The optional extension is separate. The following commands express the runs with machine-specific paths, thread priorities and timeouts omitted.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
nvcc -O3 -std=c++17 -arch=sm_86 row.cu -lcublas -o "$OUT/row"
"$OUT/row" A > "$OUT/A.csv"
"$OUT/row" B > "$OUT/B.csv"
"$OUT/row" extension > "$OUT/extension.csv"
c++ -x c++ -std=c++17 -O3 row.cu -o "$OUT/cpu"
"$OUT/cpu" cpu > "$OUT/cpu.csv"
clang++ -x c++ -std=c++17 -O3 row.cu -o "$OUT/arm"
"$OUT/arm" arm > "$OUT/arm.csv"
python3 -B reduce.py "$OUT"/{A,B,arm,cpu}.csv > "$OUT/gaps.csv"
python3 -B independent.py "$OUT"/{A,B,arm,cpu}.csv
python3 -B hot.py control
python3 -B hot.py scan > "$OUT/hot.csv"
python3 -B hot_reduce.py "$OUT/hot.csv" "$OUT/gaps.csv"
python3 -B hot-independent.py "$OUT/hot.csv" "$OUT/gaps.csv"
python3 -B projection.py scan > "$OUT/projection.jsonl"
python3 -B projection.py "$OUT/projection.jsonl" "$OUT/hot.csv"
python3 -B projection-independent.py "$OUT/projection.jsonl" "$OUT/hot.csv"
```

Run the independent scripts with Python, NumPy and SciPy, without Python optimization. The producer environment used NumPy 2.4.4 and SciPy 1.18.1. The input digest list identifies the original runs. Floating-point reruns can differ in the last digits or the basis selected in a near-degenerate cluster.

## Not done / not checked

No trajectory of periodic 4D Wilson ensembles was measured here. No infinite-volume or asymptotic-freedom fit was accepted. We have no rigorous floating-point enclosure, all-scale error propagation, or full transfer error for 4D. There is no attribution of the observed failures to reference 46. Higher caps, symmetry-resolved compression, stochastic comparisons and rigorous contracting maps remain open. No originality claim is made for the elementary high-temperature comparisons.
