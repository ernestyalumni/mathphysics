# YM-R103. The physical electric energy in the weakly perturbed compact rotor

## Result

Take the continuous-time Wilson SU(2) Hamiltonian of YM-R98 on the periodic cubic spatial lattice of side at least four. Each edge carries its compact rotor, the electric operator is the sum of the positive operators $-\Delta_{S^3}/(2B)$, and the perturbation is $-b\sum_p\operatorname{Tr}(U_p)/2$, with $B>0$, $b\ge0$. Write $e=3/(2B)$ and $D=32768$. If a time $T>0$ satisfies
$$
eT>\log D,\qquad e^{bT}-1\le e^{-4eT},
\tag{1}
$$
then the gap $\Delta_L=\inf\sigma(H|_{\mathcal H_{\rm phys}\ominus\operatorname{span}\{\psi\}})-E_0$ above the normalized ground state $\psi$ of energy $E_0$ is at least
$$
g(T)=4e-4\log(D)/T.\tag{2}
$$
The side restriction is necessary in every periodic direction. A side of length three admits a three-edge Polyakov loop of excitation energy $3e$ at $b=0$. At fixed volume the eigenvalues vary continuously under the bounded magnetic perturbation, while (1) permits $g(T)>3e$ at sufficiently small $bB$.

For fixed $B$, $\lim_{bB\downarrow0}\inf_{L\ge4}B\Delta_L=6$ follows in finite volume alone. Equation (2) gives the uniform lower limit with the choice of $T$ below. At $L=4$, bounded-perturbation continuity and the free gap $\Delta_4(0)=4e$ give the upper limit.

In infinite space (2) and both bounds in (3) are conditional on the paper result of [YM-R98c](YM-R98c-infinite-space-rotor.md), including uniqueness, local convergence and boundary constants uniform near $b=0$. Condition (1) lies inside its uniqueness window. For fixed $B$, the reconstructed physical gap $\Delta(b,B)$ satisfies
$$
\lim_{bB\downarrow0} B\Delta(b,B)=6.\tag{3}
$$
Time rescaling makes the dimensionless statement independent of the choice of $B$. This is a small magnetic coupling result at fixed spatial mesh. In the Hamiltonian scaling toward weak spatial bare coupling, $bB$ grows. No bound along that continuum trajectory follows from (1).

## Labels

**Conjectured** under the program's convention for the finite-volume proof and its infinite-space consequence conditional on YM-R98c. **Reproduced** for the finite exact support enumeration, the connected-component partition function and the compact one-plaquette control in the evidence directory. These finite checks do not establish (2).

[YM-R103r](YM-R103r-review.md) — accept with changes, 2026-12-09 UTC.

## Evidence

### Support in one slab

Use integer slabs of time length $T$ and free temporal boundary vectors $\mathbf1$. All calculations up to the spatial limit concern a finite spatial torus. Haar measures are probabilities. Write $P_e=|1\rangle\langle1|$, $Q_e=I-P_e$ on a link (the subscript labels a link). An electric heat step preserves each projection and has norm at most $w=\exp(-eT)$ on $Q_e$.

Expand the **exact** semigroup in the magnetic potential by the Dyson formula. In a slab group the terms by the subset $M$ of plaquettes used at least once. Factor out the ordinary heat steps of links outside their union. On the touched links the remaining operator has norm at most $z^{|M|}$, $z=\exp(bT)-1$. Indeed the heat factors are contractions, each Wilson multiplier has norm one, and for multiplicities $k_p\ge1$ the summed time-simplex volume over the orderings gives $\prod_{p\in M}(bT)^{k_p}/k_p!$. This also proves absolute convergence before any regrouping. For subsets supported on disjoint sets of links the slab operator factors as a tensor product. Partition the product of the component time simplexes according to their joint orders; independent factors commute and their heat intervals recombine.

Insert $\bigotimes_e(P_e+Q_e)$ at each interior slab boundary. On an untouched link only equal labels on the two boundaries survive. An untouched $Q,Q$ link contributes a norm factor at most $w$. An occupied cell is a pair (link, slab). In each slab occupy every link of every selected plaquette and every link carrying a $Q$ at either of its ends. The exterior labels at the initial and final time are $P$. Join cells at equal time when their links lie in a common plaquette, and join equal links in neighboring slabs. This graph has maximum degree $d=14$.

At two time slices one may insert $I+\lambda_i O_i$, where $O_i$ are bounded gauge-invariant multiplication operators. Choose a finite hull, connected by the equal-time common-plaquette adjacency defined above, of $h_i\ge1$ spatial links containing the support of each, allowing unused padding links. Attribute each selected insertion to the slab immediately to its right, acting at the beginning, after the boundary projection. Occupy its whole hull there. In every free-link factorization “untouched” excludes all selected magnetic links and all selected source hulls. The hull makes every insertion internal to one component. Use complex parameters of modulus at most $r_i=w^{h_i}/(1+\|O_i\|)$. On each marked hull the factor $|\lambda_i|\|O_i\|$ pays $w^{h_i}$. Every occupied cell is paid at least once by an untouched $Q$, by a marked hull or by the four link incidences of a selected plaquette using (1). Intersections only improve this norm bound, so the weight assigned to any pattern of $m$ cells is at most $w^m$. The proof takes a slab operator norm after tensoring out each untouched free heat link; no estimate of the rank of $Q$ enters a vacuum matrix element.

### Exact factorization and the physical cost

For fixed magnetic subsets, boundary labels and choices of marks, the vacuum matrix element is the product of scalar weights of the connected components of the occupied cells. In fact the spatial factors in each slab separate across these components. If the same spatial link reappears later in another component, some intervening boundary on that link is $P$. Cutting its two legs against the normalized constant vector factorizes the contraction there. The remaining unoccupied link-time segments have vacuum amplitude one. Conversely independently chosen patterns on mutually disjoint and nonadjacent connected supports assemble to the original pattern. These arguments allow components touching the temporal ends; the prescribed free vector is already a tensor product. They prove the exact finite hard-core polymer representation, with one activity $a(A)$ for each connected support $A$, obtained by summing its isolated patterns having precisely that support. Incompatibility means intersection or adjacency, including a support with itself.

Given $A$ of size $m$, at most $m$ magnetic labels (plaquette, slab) are candidates. Each candidate requires four incidences in $A$ and each cell has four incident plaquettes. At most $2m$ boundary bits can be nontrivial. There are at most four choices of marks. Thus $|a(A)|\le (32w)^m$ also throughout the marked polydisk. All operators and projections commute with the product of site gauge transformations, including the $P,Q$ of a single link, since left and right translations preserve its Haar constant. An isolated pattern starting with the free vector therefore has a gauge-invariant intermediate state. At a boundary, a degree-one vertex of the active $Q$ link graph forces this state to vanish: average over that site group, which acts on just one nonconstant link factor and on constant factors on the other incident links. The average there is $P$ on the sole active link. Hence a nonzero intermediate state with any active links has a cycle, of length at least four on this torus. In an unmarked slab with some occupied cells, either a selected magnetic plaquette already occupies four, or the slab is free and propagates a nonempty, unchanged set of $Q$ links. **Every occupied unmarked layer of every nonzero pattern therefore contains at least four cells.** Isolating the pattern matters when several polymers in a connected logarithm cluster occur at the same time.

### Uniform connected bound

Here are details of the cluster estimate used to take large volumes. Set $\sigma=eT-\log D>0$ and tilt every absolute activity by $e^{\sigma |A|}$, giving the majorant $v(A)=(32/D)^{|A|}$. The number of size-$k$ connected supports through a prescribed cell is at most $d^{2(k-1)}$: fix deterministic neighbor orders and encode a depth-first spanning-tree traversal by its walk of that length. Therefore
$$
S=\sum_{k\ge1}d^{2(k-1)}(32\exp(1)/D)^k
=\frac{32\exp(1)/D}{1-d^2 32\exp(1)/D},\qquad (d+1)S<1.
$$
In particular $\sum_{A'\not\sim A}v(A')\exp(|A'|)\le |A|$. For completeness the finite hard-core gas exponential formula expands its logarithm as the sum over ordered lists with factor $1/k!$, multiplying the activities by the signed sum over connected spanning subgraphs of their incompatibility graph. This follows by decomposing an arbitrary graph into connected components in the exponential generating series. In a fixed order of edges, partition connected spanning subgraphs by their Kruskal tree; those giving a fixed tree form an interval from the tree to the graph adjoining precisely the allowable cycle edges, so their signed sum has absolute value at most one. The absolute connected coefficient is bounded by the spanning-tree count. With the root labeled, summing unordered children of a rooted tree gives the exponential majorant by iteration
$$
B_0(A)=v(A),\qquad B_{k+1}(A)=v(A)\exp\!\left(\sum_{A'\not\sim A}B_k(A')\right)
\le v(A)\exp(|A|).
$$
The factorials for children count the labeled rooted-tree series with the nonroot $1/(k-1)!$ normalization (repeated polymer types are allowed). Rooting at any member containing a specified cell thus bounds the sum of tilted absolute connected terms through that cell by $S$. This establishes absolute convergence, the analytic logarithm continuing the empty-gas value, and uniformity in both volumes. For the equality with the finite physical partition function one can first scale all activities by a common parameter, use the exponential identity near zero, and continue the exponential of the convergent logarithm up to one.

If the two source slabs are $n$ layers apart, a term of the logarithm contributing to $\partial_1\partial_2$ must contain supports covering both fixed marked hulls. The union is graph-connected. The n−1 intervening slabs are unmarked. Every intervening unmarked slab contains a cell, and if the term is nonzero then at least four cells in that slab belong to one of its polymers by the preceding argument. Formally the coefficient is extracted on the two Cauchy circles, omitting terms which do not depend on both marks. An activity identically zero there can be discarded. A nonzero activity admits at least one nonzero pattern on its exact support. Thus $\sum_j|A_j|\ge4(n-1)$, counting repeated or overlapping polymers separately if necessary. Fix a cell of the first hull as root. Cauchy's inequality and the tilted bound give the connected free-boundary covariance
$$
|\langle O_1(0) O_2(nT)\rangle_c|\le S(r_1r_2)^{-1}e^{-4\sigma(n-1)}.
\tag{4}
$$
Derivatives of the logarithm of the two-source vacuum-to-vacuum amplitude give precisely this normalized covariance. Cylinder sizes enter the prefactor, independent of the number of layers and the spatial volume for fixed local hulls.

### Physical spectrum and the two limits

In each finite spatial volume the compact elliptic Hamiltonian with bounded potential has a strictly positive heat kernel and a simple positive continuous ground vector $\psi$. Gauge symmetry fixes it and the free boundary vector has positive overlap. Send both temporal ends to infinity at fixed observation separation in (4), obtaining ground-state correlation. Take $O_1=O^*$, $O_2=O$. The positive spectral measure of $(O-\langle O\rangle)\psi$ has no support below (2) outside zero, since the positive Laplace integral at times $nT$ bounds from below the mass of each $[0,g']$ times $e^{-ng'T}$ for $g'<g(T)$. Bounded invariant multipliers applied to the strictly positive $\psi$ are dense in the finite physical Hilbert space: truncate the quotient of a gauge-invariant $L^2$ vector by $\psi$. One may use the whole finite torus as observation hull. This proves the finite-volume assertion with a volume-independent exponent.

To pass to infinite space, apply the resulting finite-volume spectral inequality to **all** centered bounded continuous gauge-invariant positive-time cylinder words. Their reflection-form vectors at the cut are physical, by equivariance of all transfer kernels and the invariant ground vector. Their squared norms are bounded by $4\|F\|_\infty^2$ after centering, using the reflection Cauchy–Schwarz inequality for the path measure. The connected reflected correlation at a continuous translation $s$ is bounded by this number times $\exp[-s g(T)]$. The local cylinder laws in YM-R98c converge, so the same inequality holds after the spatial limit. The words generate the physical reconstruction and its centered subspace is dense in the vacuum orthogonal complement. Spectral positivity gives (2) there. This step does not require the infinite-volume time-zero algebra to be cyclic.

For $b/e=\epsilon\downarrow0$ take $T=\log(1/\epsilon)/(8e)$. Then $w^4=\sqrt\epsilon$ and $e^{bT}-1=O(\epsilon\log(1/\epsilon))$, so (1) applies eventually. It gives $\liminf\Delta\ge4e$. For the reverse direction, the selected infinite-volume laws converge locally as $b\downarrow0$ to the free product of stationary electric Brownian rotors. Indeed the YM-R98c local boundary comparison can use the same block length $4B$ and constants for all $bB$ in a closed neighborhood of zero contained in $[0,1/256)$. First cut to a fixed window with fixed pins with uniformly small boundary error, then let $b$ decrease there by bounded convergence of the finite-window Brownian-bridge tilt. Removing the window gives the free law. For one elementary spatial plaquette $O=\operatorname{Tr}(U_p)/2$ write $C_b(s)$ for its centered infinite-volume correlation. At $b=0$ each of its four links is a fundamental heat eigenfunction and Haar integration gives $C_0(s)=e^{-4es}/4$. Consequently for fixed $s,h>0$, $C_b(s+h)/C_b(s)\to e^{-4eh}$. The spectral inequality $C_b(s+h)/C_b(s)\le e^{-h\Delta(b,B)}$ proves the reverse limsup and (3).

### Reproduction

In the YM-R103 evidence directory run `python3 support_gas.py` and `python3 electric_square.py`. The first compares a gauge-projected two-plaquette binary transfer and finite polymer partition functions using exact rational arithmetic. The second checks the compact isolated-square physical character Hamiltonian, including explicit variational bounds. Neither substitutes for factorization and the time and spatial limits above. Check D of [YM-R103r](../ledger/evidence/YM-R103r/check.txt) tests the four-link lemma with the nonabelian quaternion and binary tetrahedral groups.

### Size of the sufficient window

The grouped single-slab operator also has the direct inclusion–exclusion description as the alternating sum over $J\subset M$ of the complete semigroups using only magnetic terms in $J$, with sign $(-1)^{|M|-|J|}$. Unused links carry the same free heat factors in every summand. This gives a second proof of gauge equivariance and of tensor factorization for link-disjoint components. The ordered-integral estimate is still needed for its norm.

Put $u=eT$. Condition (1) is $u>\log D$ and $b/e\le\log(1+e^{-4u})/u$. The right side is continuous and strictly decreasing, so some $T$ exists exactly when $bB<(3/2)\log(1+D^{-4})/\log D$, approximately $1.25134\times10^{-19}$. Equivalently the threshold is $c^*=\log_2(1+2^{-60})/10$. For $0<bB<c^*$ let $u_{\max}$ solve $(2/3)bB=\log(1+e^{-4u_{\max}})/u_{\max}$. Optimizing (2) over the admissible $T$ gives $B\Delta_L\ge6(1-15\log 2/u_{\max})$. At $b=0$ take $u_{\max}=\infty$. The review’s exact trade-off gives $B g(T)=3$ (half the free physical gap) for $bB\le\log_2(1+2^{-120})/20\approx5.43\times10^{-38}$. For comparison, it gives $B g(T)=1.5$ up to about $8.95\times10^{-26}$ and exceeds the YM-R98c rate at $bB=3.02\times10^{-20}$ (YM-R103r, check A). The earlier weaker cutoff-gap estimate of YM-R98c applies on its larger window. The binary control exercises support combinatorics. The four-link SU(2) conclusion uses gauge averaging and cannot be verified by that binary control alone.

## Not done / not checked

The four-link argument and the transfer to the infinite-space reconstruction have no formal verification here. Controlling the spatial continuum or a common physical rate for the November local words remains open.
