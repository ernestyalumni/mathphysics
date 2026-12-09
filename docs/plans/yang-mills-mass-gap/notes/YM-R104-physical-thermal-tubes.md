# YM-R104. Four temporal plaquettes per occupied cut of the physical Wilson cover

## Result

Consider the actual four-dimensional isotropic SU(2) Wilson measure with probability Haar and weight $\exp(\beta\operatorname{Tr}(U_p)/2)$ per plaquette. The spatial torus has side $L\ge4$. Let $Z_m$ be its full periodic partition function with temporal size $m\ge3$ and $H_m=2\log Z_m-\log Z_{2m}$. Define
$$
h=e^{2\beta}-1,\qquad D=2048,\qquad
S=\frac{\exp(1)/D}{1-400\exp(1)/D}.
$$
For $0<\beta<\beta_*=\tfrac12\log(1+1/2048)\approx2.44081\times10^{-4}$, equivalently $0<Dh<1$,
$$
0\le H_m\le 24 S L^3m(Dh)^{4m}.\tag{1}
$$
At $L=2m$, (1) gives $H_m\le1/45$ for every $m\ge3$ throughout $0<\beta\le1.29675\times10^{-4}$ ([YM-R104r, check D](../ledger/evidence/YM-R104r/check.txt)). At larger coupling [YM-R96](YM-R96-temporal-gauge-cylinder.md) certifies the seed for $m\ge65$ at $\beta=0.16$ and for $m\ge433$ at $\beta=0.168$. Here the exponent counts the minimal physical flux around each occupied temporal cut.

At fixed $L,m$, the first Taylor coefficient is
$$
H_m=2N_4(L)(\beta/4)^{4m}+O_{L,m}(\beta^{4m+1}),\qquad
N_4(L)=3L^3+\mathbf1_{L=4}\,3L^2.\tag{2}
$$
For the physical transfer in time-lattice units let $\Delta_L=-\log(\lambda_1/\lambda_0)$. In the infinite-spatial-volume strong-coupling vacuum use the spectral infimum off its constant vector. In both cases
$$
\lim_{\beta\downarrow0}\frac{\Delta}{|\log\beta|}=4.\tag{3}
$$
The explicit lower bound $\Delta_L\ge4\log(1/(2048h))$ is uniform in $L\ge4$. The matching $\limsup_{\beta\downarrow0}\Delta/|\log\beta|\le4$ uses uniform Cauchy estimates on an unspecified polydisk and gives no explicit upper-bound threshold in $\beta$. The physical spatial and temporal lattice spacings in (1)–(3) are equal and fixed. These estimates address the strong-coupling end of the bare Wilson action. They supply no positive mass in physical units on the logarithmically tuned weak-coupling trajectory.

## Labels

**Conjectured** for the paper derivations of (1)–(3). **Reproduced** for the finite cycle counts, exact binary doubled-period partitions, and nonabelian finite-group multiplicities in the evidence. The leading strong-coupling glueball power is a benchmark for the method; no historical novelty claim is made.

[YM-R104r](YM-R104r-review.md) — accept with changes, 2026-12-09 UTC.

## Evidence

### The expansion on all four-dimensional links

Set $J=\int\exp(\beta\operatorname{Tr}(U)/2)dU$ and $v(U)=e^{\beta\operatorname{Tr}(U)/2}/J-1$. Its integral in any single plaquette link vanishes at fixed values of the other three. For real $\beta\ge0$, $|v|\le h$. Expand $\prod_p(1+v(U_p))$ under independent link Haar. The overall constant $J^{6L^3m}$ cancels on the cover. Two plaquettes are adjacent when they share a link. A selected subset factors into connected supports $A$, each with activity $a(A)=\int\prod_{p\in A}v(U_p)$. Consequently the normalized partition function is the exact hard-core gas of nonadjacent connected supports, $|a(A)|\le h^{|A|}$. Using all temporal links here implements the physical gauge constraint around the time circle.

Each time cut between slices $j,j+1$ carries an ordinary spatial graph: include the edge $xy$ exactly when the vertical plaquette built on $xy$ at that cut lies in $A$. At a degree-one vertex $x$ the temporal link from $(x,j)$ occurs in just one selected plaquette within the entire supported integral. Integrating it makes $a(A)=0$. Thus in **each single polymer of nonzero activity**, every nonempty cut has a cycle. A finite simple cubic torus graph at side at least four has no cycle of length below four. This argument works separately in each polymer, including repeated polymer types in a logarithm cluster. It also holds with fixed strictly spatial source insertions.

The plaquette graph has degree at most $d=20$. At most $d^{2(k-1)}$ connected sets of size $k$ contain a given plaquette by encoding a spanning tree by its depth-first walk. Tilt absolute activities by $(Dh)^{-|A|}$, giving the majorant $D^{-|A|}$. The sum of $D^{-|A|}e^{|A|}$ over supports through a particular plaquette is at most $S$ and $(d+1)S<1$. For completeness, the logarithm is the sum over ordered polymer lists with $1/k!$ times the connected signed incompatibility graph coefficient. Its absolute value is at most the number of spanning trees, since Kruskal's algorithm partitions the contributing graphs into edge-subset intervals indexed by a spanning tree. Each interval has alternating sum zero or a unit. In the rooted-tree expansion, the sum of child activities meeting a fixed root or its neighbors is bounded by $|A|(d+1)S\le |A|$. Summing unordered children by exponentiation and induction on tree height bounds the rooted series by $D^{-|A|}e^{|A|}$. Rooting at any member through the prescribed plaquette therefore bounds the tilted absolute logarithm through that plaquette by $S$, uniformly in the box. Absolute convergence identifies this with the logarithm of the finite partition by scaling all activities from zero and exponentiating.

### Cancellation on the double cover

Label projected cuts modulo $m$ in both boxes. Call a connected ordered list *good* if its union of supports misses at least one projected cut, meaning no vertical plaquette there. Choose the first such projected cut in the fixed labeling. Once its vertical plaquettes are erased the double cover is the disjoint union of two copies of the cut-open cylinder (for the graph of remaining plaquettes). Every good connected list in the base lifts in exactly two ways, and every good list in the double cover is one of these lifts. The local link integrals, incompatibility graph, ordering and factorial coincide. Missing a cut makes the distinct link variables in the copied supports correspond bijectively, so even the activities match. Thus their contributions to $H_m$ cancel.

Any remaining contributing term meets all $m$ projected cuts. In the double cover it meets at least one *actual* cut over each of these $m$ classes. By the cut-graph result each such cut contributes at least four plaquettes to one nonzero polymer. The sum of member sizes is at least $4m$. Recover the factor $(Dh)^{4m}$ from the tilted estimate and sum over possible roots, using $6L^3m$ and $12L^3m$ plaquettes in the two respective volumes. This gives (1), including its stated prefactor. Positivity of $H_m$ follows from the positive physical transfer eigenvalues. For the explicit seed example use $h\le 1/4999$ and $S\le11/3792$ by $\exp(1)<11/4$. At $m=3$ the resulting bound $192S m^4(2048/4999)^{4m}$ is below $1/45$, and its one-step ratio is at most $(4/3)^4(2048/4999)^4<1$ thereafter.

Every selected plaquette factor starts in degree at least one in $\beta$. At order $4m$ no horizontal plaquettes are possible in a surviving bad list. For a nonzero vertical-only polymer, each selected spatial edge at one cut must also be selected in the next: otherwise integrating the shared spatial link at the intervening time slice kills the activity. Periodicity forces an entire temporal tube for each selected spatial edge. Thus in the double cover a nonempty vertical-only polymer costs at least $8m$, while in the base there can be exactly **one** polymer, the tube on a four-edge simple cycle. On $L\ge5$ these are precisely elementary squares. At $L=4$ the straight spatial winding cycles add $3L^2$.

The fundamental convolution eigenvalue of $v$ on a single link equals $\beta/4+O(\beta^2)$, since $\tau=\chi_2/2$, $\int\chi_2^2=1$ and $d=2$. The first-order coefficient is supported only on the fundamental irrep. In the tube integral the temporal links average the gauge action at each spatial vertex. On the four-cycle the sector fundamental on every edge has physical multiplicity one, by the unique two-valent singlet (or by tree gauge fixing to the class characters of one cycle holonomy). Thus each tube contributes $(\beta/4)^{4m}$ to leading order. Its sign in the short-period logarithm is positive; its factor in the defect is two. This proves (2). The fixed-box error statement does not imply a uniform error estimate for growing periods.

### What the local vacuum sees

Write $s_m=Z_m/\lambda_0^m$ in transfer normalization. Constants in the Wilson action can be absorbed into $\lambda_0$. Positivity gives $1\le s_{2m}\le s_m$ and $\log s_m\le H_m$. Consequently $(\lambda_1/\lambda_0)^m\le e^{H_m}-1$. Fix $L,\beta$ before taking $m$th roots as $m\to\infty$. By (1), $\lambda_1/\lambda_0\le(Dh)^4$, independently of $L$. In particular the lower bound on $\Delta/|\log\beta|$ tends to four.

For a complementary bound take a single spatial square $O=\tau(U_p)$ and its centered vacuum covariance $C_\beta(s)$. In every volume, including infinite space,
$$
C_\beta(0)=1/4+O(\beta),\qquad
C_\beta(1)=\tfrac14(\beta/4)^4+O(\beta^5).\tag{4}
$$
Here the constants can be chosen uniformly in $L$. To justify analyticity and this uniformity, insert $1+\lambda_i O$ on each of the two spatial faces in the full Haar-integral expansion. Add two distinguished plaquette labels (also allowed on the same face), with the same shared-link adjacency rule. The maximum degree is then at most 22; the connected animal bound still converges, for example for activities per label at most $1/4096$. For complex $\beta$ small, $|v|\le2(e^{|\beta|}-1)/(2-e^{|\beta|})$ by the triangle inequality. Take a fixed circle strictly inside that small disk and fixed sufficiently small source circles. Mixed derivatives of the logarithm give the connected covariance; all contributing clusters contain the first marked label. The uniform anchored series and Cauchy bounds give uniform Taylor remainders. Periodic temporal boxes tending to infinity give the vacuum correlation at fixed spatial size by compactness and strict positivity of the physical transfer. The same rooted expansion converges along the spatial exhaustion as well. Every bounded-order term is eventually equal to its infinite-lattice value at fixed marked support, and the tails vanish uniformly on a smaller polydisk.

At order zero Haar square variance is $1/4$. For marks on adjacent distinct slices, every contributing logarithm cluster connecting them must cross a temporal cut. In a long temporal circle at total ordinary degree at most four it can cross only the cut directly between the marks: going the other way requires more than four vertical plaquettes. The cuts with nonzero marked activity still have no leaf because the marks use no temporal links. At degree four the vertical support therefore lies on a single cut. At both ends every spatial edge of that four-cycle must be hit by a mark, or the unique factor integrating that link vanishes. All four therefore lie on the chosen square, in the same polymer as both marks. Fundamental electric propagation of this Haar square has eigenvalue $(\beta/4)^4$ to leading order and Haar norm squared $1/4$. This gives (4).

The spectral measure of the centered word then gives $e^{-\Delta}\ge C_\beta(1)/C_\beta(0)$ and proves the matching upper limit in (3). For infinite space, positive-time cylinder correlations have local limits by the same expansion. Freeze the marked link variables. Then all ordinary plaquette activities and their incompatibility still obey the same smallness and counting bounds; factorization across disjoint link supports still holds. The log ratio relative to the unfrozen partition has only clusters incident on the frozen variables. Each surviving finite cluster stabilizes along the exhaustion, and their anchored absolute tails are uniform in all frozen link values. Integrating this bounded limiting density against the local cylinder functions gives convergence, first in time and then in space. The argument applies to arbitrary bounded cylinders.

Finite-volume reflection positivity and the physical spectral bound imply for any centered bounded physical future word the reflected correlation at translation $s\in\mathbb N$ is at most $4\|F\|_\infty^2(Dh)^{4s}$. Pass to the local limits and then use density of those word vectors in the physical reconstruction. The vacuum is simple there and the same spectral bound holds on its entire complement. The positive norm in (4) supplies non-vacuum physical states. No spatially uniform bound on the sup norms of finite-volume transfer eigenfunctions is required.

### Reproduction

From the YM-R104 evidence directory run `python3 thermal_tubes.py`. It enumerates all simple spatial four-cycles at sides four through six; computes the full binary two-square Wilson transfer on four doubled temporal circles, including every horizontally capped history; and independently counts the low electric multiplicities on a nonabelian quaternion gauge graph with genuine site projection. Its doublet Haar-contraction check runs on every pair of quaternion-subgroup elements. These controls exercise different parts of the argument. The compact Haar proof and uniform estimates above carry the SU(2) conclusion.


## Not done / not checked

An explicit analyticity radius for the upper gap estimate remains undetermined. The review did not independently rederive all details of the infinite-volume local limit, density of physical word vectors and simplicity of the reconstructed vacuum.
