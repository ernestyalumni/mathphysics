# YM-R67. The periodic purity defect as a sum over clusters that do not lift to the doubled torus

## Result

1. **Exact lifting identity (conjectured; paper proof below).** Let $t\ge2$, let $\Sigma$ be a spatial torus with all periods at least two, and put $B=C_t\times\Sigma$, $D=C_{2t}\times\Sigma$, with the same coupling and normalized Haar measure. Whenever the Wilson cluster expansions on $B$ and $D$ converge absolutely,
$$\kappa(t)=2\log Z(B)-\log Z(D)=2R_B-R_D,$$
where $R_B$ sums the clusters of $B$ whose support has nontrivial monodromy in the time double cover $D\to B$, and $R_D$ sums the clusters of $D$ whose link support meets its own deck translate. Every other cluster cancels exactly, term by term: clusters meeting any chosen cut, clusters wrapping spatial directions or wrapping time an even number of times, clusters with repeated polymers, and clusters of mutually incompatible polymers all occur twice in $D$ with the same weight and Ursell coefficient.
2. **Length of the non-lifting clusters (conjectured; paper proof).** For $\Sigma=(2t)^3$ every cluster of nonzero weight in $R_B$ or $R_D$ has total size at least $4t$ plaquettes and contains a temporal link of one of one or two prescribed slabs.
3. **Sharpest proved bound (conjectured; paper proof).** With $\varepsilon=e^{2\beta}-1$, $x=80\varepsilon e^{a+b}<1$ and $(3/10)\,x/(1-x)\le a$,
$$0\le\kappa(t)\le 4a(2t)^3e^{-4bt}=32\,a\,t^3e^{-4bt}\qquad(t\ge2).$$
Decay requires $\varepsilon<0.00479$, that is $\beta<0.00239$ for every admitted group. At $\beta=10^{-3}$ the bound certifies $\kappa(t)\le1/45$ for every $t\ge3$ (not only dyadic $t$).
4. **What fails on $\beta(N,i)$ (source-checked input; conjectured analysis).** The November bare interval forces $\beta(N,i)\ge\tfrac12\big(r+2b_0\log d_N\big)\to\infty$ with $b_0>0$ and $d_N\ge3^N$, so the smallness hypothesis of item 3 fails for all large $N$. Independently of convergence, the anchored bound carries the transverse multiplicity $(2t)^3=8L^3d_N^3$, while at fixed physical length the decay exponent $4bt$ of a genuine winding contribution stays bounded. An absolute anchored bound therefore cannot reach $1/45$ along $t=Ld_N$.
5. **First missing estimate (GAP).** An $N$-uniform bound $\sup_\ell\sum_{C\ni\ell,\ C\ \text{non-lifting}}|\Phi(C)|\le 1/\big(180\,(2Ld_N)^3\big)$ in a polymer representation whose activities are exactly invariant under the deck translation and local enough for item 1. The required $d_N^{-3}$ decay of the anchored winding sum is the return-probability factor of a massive excitation at physical time $L$; a lattice-scale absolute cluster bound cannot produce it.

## Labels

- Items 1, 2, 3 and the analytic part of item 4: **conjectured** (natural-language proofs here; not kernel-checked, not reviewed). The Kotecký–Preiss theorem used in item 3 is cited (from memory, unverified).
- The facts quoted from sources in item 4 (bare interval, positivity of the one-loop coefficient, block sizes, price range): **source-claims**, opened at the cited lines in this session.
- Item 5: a statement of what is missing; no label applies.
- The finite control (soluble model, two methods) is announced below under *Not done* for this first report and is added in the next commit.

## Evidence

### Setting and polymer representation

Fix an admitted gauge group. The program's Wilson weight is $\exp(-\beta\sum_p\mathrm{price}(U_p))$ with a continuous conjugation-invariant price of range $[0,2]$ (`ledger/evidence/YM-R54/GraphTorus.lean:18`, the definition of `spaceEnergy`; `ledger/evidence/YM-R59/BoxBounds.lean:10-16`, which uses `G.price_range`). On a torus $\Lambda$ with all periods at least two every plaquette has four distinct links. Put
$$c_0=\int e^{-\beta\,\mathrm{price}(g)}\,dg\in[e^{-2\beta},1],\qquad f_p=e^{-\beta\,\mathrm{price}(U_p)}/c_0-1,\qquad |f_p|\le\varepsilon:=e^{2\beta}-1 .$$
Expanding $\prod_p(1+f_p)$ and integrating gives
$$Z(\Lambda)=c_0^{P(\Lambda)}\sum_{\{\gamma_1,\dots,\gamma_k\}}\prod_i w(\gamma_i),\qquad w(\gamma)=\int\prod_{p\in\gamma}f_p\,dU,$$
summed over families of pairwise link-disjoint polymers. A polymer is a nonempty set of plaquettes connected through shared links; two polymers are compatible when they share no link. Haar invariance gives $\int f_p\,dU_\ell=0$ for a link $\ell$ of $p$, so $w(\gamma)=0$ unless every link of $\gamma$ lies in at least two plaquettes of $\gamma$ (call $\gamma$ closed). Also $|w(\gamma)|\le\varepsilon^{|\gamma|}$. Since $P(D)=2P(B)$ the factors $c_0^{P}$ cancel in $\kappa$. The cluster expansion is
$$\log\frac{Z(\Lambda)}{c_0^{P(\Lambda)}}=\sum_{C}\Phi(C),\qquad \Phi(C)=\frac{1}{n!}\,\varphi^T(\gamma_1,\dots,\gamma_n)\prod_i w(\gamma_i),$$
over ordered tuples with connected incompatibility graph (repetitions allowed), with the Ursell coefficient $\varphi^T$ equal to the signed count of connected spanning subgraphs of that graph.

For the general compact group the bound $|f_p|\le e^{2\beta}-1$ follows from $c_0\in[e^{-2\beta},1]$. For a price $1-a$ with $a\in[-1,1]$ of Haar mean zero (for example $SU(N)$ with $a=\mathrm{Re\,tr}/N$), convexity gives $\int e^{\beta a}\le\cosh\beta$ and hence $|f_p|\le e^{\beta}-1$, which doubles the admissible coupling below.

### Item 1: which clusters cancel by lifting

Let $\pi:D\to B$ reduce the time coordinate modulo $t$ and let $\tau$ be the deck translation by $t$. For a set $S$ of plaquettes of $B$, connected through shared links, choose a lift of one plaquette and propagate: if $p$ is lifted to $\tilde p$ and $q\in S$ shares the link $\ell$ with $p$, lift $q$ to the unique preimage containing the preimage of $\ell$ in $\tilde p$. $S$ has *trivial monodromy* if this assignment is consistent around every closed chain. Then:

- If $S$ has trivial monodromy, its lift $\tilde S$ maps bijectively onto $S$ on plaquettes and on links, and two plaquettes of $\tilde S$ share a link exactly when their images do. The activity $w$ depends only on this incidence structure (orientations agree because $\tau$ is a translation), and compatibility is link-disjointness, so every cluster with support $S$ lifts to two clusters $\tilde C$ and $\tau\tilde C$ of $D$ with the same $\varphi^T$ and the same product of activities. A repeated polymer lifts to a repeated polymer, so Ursell multiplicities agree.
- If a cluster of $D$ has a link support $\tilde L$ with $\tilde L\cap\tau\tilde L=\emptyset$, then $\pi$ is injective on its links, hence on its plaquettes, and preserves incidence. Its image is a cluster of $B$ of the same weight whose support has trivial monodromy, and the given cluster is one of its two lifts.

Thus the clusters of $D$ with $\tau$-free support are in two-to-one correspondence with the clusters of $B$ of trivial monodromy, with equal weights. Under absolute convergence the sums may be rearranged, which gives $\log Z(D)-2\log Z(B)=R_D-2R_B$.

A cut-based comparison is also exact but cancels nothing term by term. Removing the slice $x_0=0$ from $B$ and the slices $0,t$ from $D$ leaves two copies of the same open slab, so the clusters avoiding the cut correspond. The two cut-meeting sums are each of order $(2t)^3\varepsilon^6$, the first closed polymers being elementary cubes. They cancel only after the lifting bijection pairs a cube across slice $0$ of $B$ with its two lifts across slices $0$ and $t$ of $D$. Support that meets the cut with trivial monodromy is therefore never a residual. Polymers that wrap a spatial direction (spatial slices, spatial torelon tubes) or wrap time twice also have trivial monodromy and cancel exactly.

### Item 2: non-lifting clusters are long and anchored

Take $\Sigma=(2t)^3$, $t\ge2$. Every polymer of nonzero activity is closed. Its temporal plaquettes in one time slab $[s,s+1]$ correspond to spatial links, and closedness at the temporal links of that slab says that they form a graph of minimum degree at least two on the transverse sites. Such a graph contains a cycle, and cycles in a three-torus with even periods at least four have length at least four. So a polymer that has a temporal plaquette in a slab has at least four there.

- If a cluster of $B$ has nontrivial monodromy, some closed chain of its plaquettes lifts to a chain from $\tilde p$ to $\tau\tilde p$, whose time displacement is congruent to $t$ modulo $2t$. Its image crosses all $t$ slabs of $B$, in particular the slab $[0,1]$.
- If a cluster of $D$ contains links $\tilde\ell$ and $\tau\tilde\ell$, a chain of its plaquettes joins them, with displacement congruent to $t$ modulo $2t$. It crosses at least $t$ consecutive slabs of $D$. Any $t$ consecutive slabs of $C_{2t}$ include slab $0$ or slab $t$.

Hence the total size $\|C\|=\sum_i|\gamma_i|$ is at least $4t$ in both residuals. $R_B$ clusters contain a temporal link of the slab $[0,1]$ ($(2t)^3$ links); $R_D$ clusters contain a temporal link of the slab $[0,1]$ or $[t,t+1]$ ($2(2t)^3$ links).

### Item 3: tail bound

Kotecký–Preiss (Commun. Math. Phys. 103 (1986) 491; from memory, unverified): if $\sum_{\gamma'\not\sim\gamma}|w(\gamma')|e^{a(\gamma')+d(\gamma')}\le a(\gamma)$ for every polymer $\gamma$, the cluster expansion converges absolutely and $\sum_{C\not\sim\gamma}|\Phi(C)|e^{d(C)}\le a(\gamma)$, with $d(C)=\sum_i d(\gamma_i)$. Use $a(\gamma)=a|\gamma|$, $d(\gamma)=b|\gamma|$.

*Counting.* Two plaquettes are adjacent when they share a link; in four dimensions each plaquette has at most $4\cdot5=20$ neighbors and each link lies in at most six plaquettes, also on the tori here. A connected set of $n$ vertices containing a given vertex in a graph of maximum degree $\Delta$ has a rooted spanning tree whose depth-first traversal is a Dyck word of length $2(n-1)$ with a neighbor label on each of the $n-1$ descents; hence there are at most $(4\Delta)^{n-1}=80^{n-1}$ such sets. So
$$\sum_{\gamma'\ni\ell}|w(\gamma')|e^{(a+b)|\gamma'|}\le6\sum_{n\ge1}80^{n-1}(\varepsilon e^{a+b})^n=\frac{6}{80}\,\frac{x}{1-x},$$
and since $\gamma$ has at most $4|\gamma|$ links, the Kotecký–Preiss hypothesis holds when $(3/10)\,x/(1-x)\le a$. No closedness is used here; it is used only in item 2.

*Anchoring.* A cluster containing the link $\ell$ is incompatible with the one-plaquette polymer $\{p\}$ for any $p\ni\ell$ (a polymer of zero activity, still admissible as a test polymer), so $\sum_{C\ni\ell}|\Phi(C)|e^{b\|C\|}\le a$. With item 2,
$$|R_B|\le(2t)^3a\,e^{-4bt},\qquad |R_D|\le2(2t)^3a\,e^{-4bt}.$$
Transfer-matrix positivity gives $\kappa\ge0$ (the spectral form $\kappa=2\log(1+s_t)-\log(1+s_{2t})$ of `notes/YM-N06-spectral-seed.md`), and item 1 gives $\kappa\le2|R_B|+|R_D|$, which is the bound of item 3.

*Constants.* With $a=\tfrac{3}{10}\,x/(1-x)$, positive decay $b$ needs $\varepsilon<x e^{-a}/80$; the right side is maximized near $x=0.58$, where it equals $0.004791$. At $\beta=10^{-3}$: $\varepsilon=0.0020020$, $a=0.41429$, $b=\log\big(x/(80\varepsilon e^{a})\big)=0.8725$. Then $32at^3e^{-4bt}$ equals $0.0986$ at $t=2$ and $0.0102$ at $t=3$, and it decreases for $t\ge3$. The general-group window $\beta<0.00239$ is smaller than the R60 window $(24\beta)^2\le1/45$; the gain is that the bound holds at every $t\ge2$ with explicit $t$-dependence and without the doubling recursion. Exact recomputation of these numbers is part of the next commit.

### Item 4: the actual coupling

In `LEAN2@c1bb5a5:lean/YangMills/CutoffTrajectory.lean:30-41` the trajectory has $d_0=1$, $d_m\mid d_{m+1}$, block ratio at least three (so $d_N\ge3^N$), and the bare interval $\beta(N,p)\in[c_N/2,\,2c_N]$ with $c_N=r+2\,b_0\log d_N$ and $r>0$. The one-loop coefficient $b_0=$ `wilsonOneLoop B` is a positive field of the reference (`lean/YangMills/LatticeFields.lean:13-18`, definition; line 52, `positive`). Hence $\varepsilon(N)=e^{2\beta(N,i)}-1\ge e^{r+2b_0\log d_N}-1\to\infty$, and item 3 applies to at most finitely many $N$.

The failure is not only one of convergence radius. Write $\rho=\sup_\ell\sum_{C\ni\ell\ \text{non-lifting}}|\Phi(C)|$. Any bound obtained by anchoring is $\kappa\le4(2t)^3\rho$. At $t=Ld_N$ the decay of a winding contribution per lattice time step is the lattice energy of the excitation, which at fixed physical length is of order $m/d_N$ for a physical mass $m$; the exponent $4bt$ then stays of order $mL$ while $(2t)^3$ grows like $d_N^3$. The sum $\kappa$ itself stays bounded only because the anchored winding sum carries an extra factor of order $(mL)^{3/2}/t^3$: a single excitation must return to its transverse starting point after time $t$, and its spatial spread over that time is of order $(t/m)^{1/2}$ in lattice units. In the spectral form this is $\sum_{p}e^{-tE(p)}\approx 8(mL/2\pi)^{3/2}e^{-mL}$ for one particle species in the nonrelativistic regime (a heuristic, not a bound). Absolute values of polymer activities at lattice scale cannot see this factor. Any proof along these lines must therefore control polymers at a physical block scale, where the multiplicity is $(2L/\delta)^3$, and keep the lifting identity exact there; renormalization-group representations in which polymer activities depend on torus propagators make the lifting identity hold only up to finite-volume corrections that would also need a bound.

## Not done / not checked

- The soluble periodic model by two methods (graph expansion and transfer trace) is not yet in this commit. Planned: three-dimensional $\mathbb Z_2$ gauge theory on $C_n\times T^2_m$, exact power series of $\kappa$ from the transfer trace, against $2R_B-R_D$ from connected closed surfaces classified by monodromy, with the lifting bijection checked order by order.
- The constants in item 3 were computed by hand; an exact recomputation is pending.
- No kernel check of items 1 to 3. The Kotecký–Preiss theorem is cited from memory.
- The heuristic return-probability factor in item 4 is not a bound.
- No attempt yet at a closedness-improved counting (minimal polymer size six), which would enlarge the coupling window.

## Questions for the strategist

- Is a block-scale polymer representation with exact deck invariance available anywhere in the November source (for example in its regulator or attachment layers)? Item 1 transfers to any such representation; item 5 is the estimate it would then need.
