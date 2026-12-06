# YM-R67. The periodic purity defect as a sum over clusters that do not lift to the doubled torus

## Result

1. **Exact lifting identity.** For $t\ge2$, $B=C_t\times\Sigma$ and its time double $D=C_{2t}\times\Sigma$ at the same coupling, whenever both Wilson cluster expansions converge absolutely, $\kappa(t)=2\log Z(B)-\log Z(D)=2R_B-R_D$. Here $R_B$ sums the clusters of $B$ whose support has nontrivial monodromy in the cover $D\to B$, and $R_D$ the clusters of $D$ whose link support meets its deck translate. All other clusters cancel term by term, including cut-meeting, spatially wrapping, doubly time-wrapping, repeated and mutually incompatible ones.
2. **Length and anchoring.** For $\Sigma=(2t)^3$ every cluster in $R_B$ or $R_D$ has at least $4t$ plaquettes and at least four temporal links in one of one ($B$) or two ($D$) prescribed slabs.
3. **Sharpest proved bound.** If $x=80\varepsilon e^{a+b}<1$ and $(3/10)x/(1-x)\le a$, where $\varepsilon=e^{2\beta}-1$ (or $e^\beta-1$ for a centered price such as $SU(N)$), then $0\le\kappa(t)\le(2t)^3a\,e^{-4bt}=8at^3e^{-4bt}$ for all $t\ge2$. Decay needs $\beta<0.00239$ (general group) or $\beta<0.00478$ (centered price). At $\beta=10^{-3}$ the bound gives $\kappa(t)\le1/45$ for every $t\ge3$ (every $t\ge2$ for a centered price).
4. **Finite control, two methods.** In three-dimensional $\mathbb Z_2$ gauge theory on $C_t\times T^2_m$ the exact transfer-trace series of $\kappa$ equals $2R_B-R_D$ from connected closed surfaces classified by covering monodromy, order by order, for $(m,t)=(3,2),(3,3)$ through $u^{17}$ and $(4,2)$ through $u^{13}$. For $(4,2)$, $\kappa=48u^8-64u^{10}+800u^{12}+O(u^{14})$. The leading term counts $2\times(16\text{ tubes}+8\text{ torelons})$, and $-64u^{10}$ is entirely $-R_D$: the $4\cdot16$ capped columns of length $t$ in $D$. A failed cancellation that involves no winding therefore occurs already at the second nonzero order.
5. **Wilson in four dimensions.** For $t\ge3$, $\kappa(t)=6(2t)^3\sum_{r\ne0}u_r^{4t}-6t(2t)^3\sum_{r\ne0}d_r^2u_r^{4t+2}+O(u^{4t+4})$ as a formal series. The transverse multiplicity $(2t)^3$ is in the exact leading term, not only in the bound.
6. **What fails on $\beta(N,i)$.** The November bare interval gives $\beta(N,i)\ge\tfrac12(r+2b_0\log d_N)\to\infty$, so item 3 covers only finitely many $N$. Separately, along $t=Ld_N$ any anchored absolute bound carries the factor $(2t)^3=8L^3d_N^3$, while the decay exponent of a genuine winding term stays of order $mL$.
7. **First missing estimate (GAP).** An $N$-uniform bound on the anchored non-lifting cluster sums, $\rho_B(N)+\rho_D(N)\le1/(180\,L^3d_N^3)$, in a polymer representation whose activities are exactly deck-invariant. This $d_N^{-3}$ decay is the return-probability factor of an excitation over physical time $L$; an absolute bound of Kotecký–Preiss form at lattice scale does not produce it (item 6).

## Labels

- Items 1, 2, 3, the analytic part of 5 and of 6: **conjectured** (natural-language proofs; not kernel-checked, not yet reviewed). The Kotecký–Preiss theorem used in item 3 is cited (from memory, unverified).
- Item 4: **reproduced** in the program's sense for exact finite controls (two independent computations agree exactly; review pending). The dense floating transfer comparison is a third check for $m=3$.
- Item 5, the coefficients: **conjectured**. They are derived from the character expansion and checked against the exactly analogous terms of item 4, but they are not computed in four dimensions.
- Source facts in item 6 (bare interval, $b_0>0$, block ratios, price range): **source-claims**, opened at the cited lines in this session.
- Item 7: a statement of what is missing.

## Evidence

### Setting and polymer representation

Fix an admitted gauge group. The program's Wilson weight is $\exp(-\beta\sum_p\mathrm{price}(U_p))$ with a continuous, conjugation-invariant price of range $[0,2]$ (`ledger/evidence/YM-R54/GraphTorus.lean:18`, definition of `spaceEnergy`; `ledger/evidence/YM-R59/BoxBounds.lean:10-16`, which uses `G.price_range`). On a torus with all periods at least two every plaquette has four distinct links. Put
$$c_0=\int e^{-\beta\,\mathrm{price}(g)}\,dg\in[e^{-2\beta},1],\qquad f_p=e^{-\beta\,\mathrm{price}(U_p)}/c_0-1,\qquad |f_p|\le\varepsilon:=e^{2\beta}-1 .$$
For a price $1-a$ with $a\in[-1,1]$ of Haar mean zero (for example $SU(N)$ with $a=\mathrm{Re\,tr}/N$; whether the November price has this form for each admitted group was not opened here), convexity gives $\int e^{\beta a}\le\cosh\beta$ and hence $|f_p|\le e^\beta-1$. Expanding $\prod_p(1+f_p)$,
$$Z(\Lambda)=c_0^{P(\Lambda)}\sum_{\{\gamma_1,\dots,\gamma_k\}}\prod_iw(\gamma_i),\qquad w(\gamma)=\int\prod_{p\in\gamma}f_p\,dU,$$
over families of pairwise link-disjoint polymers. A polymer is a nonempty plaquette set that is connected through shared links. Compatibility means link-disjointness. Haar invariance gives $\int f_p\,dU_\ell=0$ for a link $\ell$ of $p$, so $w(\gamma)=0$ unless every link of $\gamma$ lies in at least two plaquettes of $\gamma$ (call $\gamma$ closed). Also $|w(\gamma)|\le\varepsilon^{|\gamma|}$. Since $P(D)=2P(B)$, the factors $c_0^P$ cancel in $\kappa$. The cluster expansion is $\log(Z/c_0^P)=\sum_C\Phi(C)$, $\Phi(C)=\varphi^T(\gamma_1,\dots,\gamma_n)\prod_iw(\gamma_i)/n!$. It runs over ordered tuples with connected incompatibility graph, with repetitions allowed. The Ursell coefficient $\varphi^T$ is the signed count of connected spanning subgraphs of that graph.

### Item 1: which clusters cancel by lifting

Let $\pi:D\to B$ reduce time modulo $t$ and let $\tau$ be the deck translation by $t$. For a plaquette set $S$ of $B$, connected through shared links, lift one plaquette and propagate: if $p$ is lifted to $\tilde p$ and $q\in S$ shares the link $\ell$ with $p$, lift $q$ to the unique preimage containing the preimage of $\ell$ in $\tilde p$. $S$ has *trivial monodromy* if this is consistent around every closed chain.

- If $S$ has trivial monodromy, its lift $\tilde S$ maps bijectively onto $S$ on plaquettes and on links, and plaquettes of $\tilde S$ share a link exactly when their images do. The activity depends only on this incidence structure (orientations agree, since $\tau$ is a translation), and compatibility is link-disjointness. Every cluster with support $S$ therefore lifts to two clusters $\tilde C$, $\tau\tilde C$ of $D$ with the same $\varphi^T$ and the same activities. A repeated polymer lifts to a repeated polymer, so the Ursell multiplicities agree.
- If a cluster of $D$ has link support $\tilde L$ with $\tilde L\cap\tau\tilde L=\emptyset$, then $\pi$ is injective on its links, hence on its plaquettes, and preserves incidence. Its image is a cluster of $B$ of the same weight with trivial monodromy, and the given cluster is one of its two lifts.

So the deck-free clusters of $D$ correspond two to one, with equal weights, to the trivial-monodromy clusters of $B$; under absolute convergence this gives $\log Z(D)-2\log Z(B)=R_D-2R_B$.

A comparison by a cut is also exact but cancels nothing term by term. Removing slice $0$ from $B$ and slices $0,t$ from $D$ leaves two copies of one open slab, so the clusters avoiding the cut correspond, and $\log Z(D)-2\log Z(B)$ equals the difference of the two cut-meeting sums. Each of these sums is of order $(2t)^3\varepsilon^6$ (elementary cubes). Only the lifting bijection pairs a cube across slice $0$ of $B$ with its two lifts across slices $0$ and $t$ of $D$. Support that meets the cut with trivial monodromy is therefore never residual. Neither are polymers wrapping a spatial direction (spatial slices, spatial tubes) or wrapping time twice. Item 4 checks all of this exactly, including the cut-restricted sums.

### Item 2: non-lifting clusters are long and anchored

Take $\Sigma=(2t)^3$, $t\ge2$. In a closed polymer, the temporal plaquettes of one slab $[s,s+1]$ correspond to transverse links, and closedness at the temporal links of that slab says they form a graph of minimum degree at least two. That graph contains a cycle. The transverse lattice is bipartite with periods at least four, so the cycle has at least four edges and at least four vertices (temporal links).

- In $B$, nontrivial monodromy gives a closed chain lifting to a chain from $\tilde p$ to $\tau\tilde p$, with time displacement $\equiv t\pmod{2t}$. Its image crosses all $t$ slabs, in particular $[0,1]$.
- In $D$, a cluster containing $\tilde\ell$ and $\tau\tilde\ell$ contains a chain joining them, displaced by $\equiv t\pmod{2t}$. It crosses at least $t$ consecutive slabs, and any $t$ consecutive slabs of $C_{2t}$ include slab $0$ or slab $t$.

Hence $\|C\|=\sum_i|\gamma_i|\ge4t$ in both residuals. Each $R_B$ cluster contains at least four temporal links of slab $[0,1]$, and each $R_D$ cluster at least four temporal links of slab $[0,1]$ or of slab $[t,t+1]$. Define the anchored densities $\rho_B=\sum_{C\in R_B,\,C\ni\ell}|\Phi(C)|$ and $\rho_D=\sum_{C\in R_D,\,C\ni\ell}|\Phi(C)|$ for a temporal link $\ell$ of the anchor slab; by transverse translation invariance (and the deck symmetry in $D$) they do not depend on $\ell$. Counting each cluster at no fewer than four anchors,
$$|R_B|\le\tfrac14(2t)^3\rho_B,\qquad |R_D|\le\tfrac14\,2(2t)^3\rho_D,\qquad \kappa\le2|R_B|+|R_D|\le\tfrac12(2t)^3(\rho_B+\rho_D).$$
This is the general sufficient criterion: $\rho_B+\rho_D\le1/(180t^3)$ implies $\kappa\le1/45$. Transfer positivity gives $\kappa\ge0$ (spectral form $\kappa=2\log(1+s_t)-\log(1+s_{2t})$ in `notes/YM-N06-spectral-seed.md`).

### Item 3: the Kotecký–Preiss tail bound

Kotecký–Preiss (Commun. Math. Phys. 103 (1986) 491; from memory, unverified): if $\sum_{\gamma'\not\sim\gamma}|w(\gamma')|e^{a(\gamma')+d(\gamma')}\le a(\gamma)$ for every polymer $\gamma$, the cluster expansion converges absolutely and $\sum_{C\not\sim\gamma}|\Phi(C)|e^{d(C)}\le a(\gamma)$, with $d(C)=\sum_id(\gamma_i)$. Take $a(\gamma)=a|\gamma|$, $d(\gamma)=b|\gamma|$.

In four dimensions each plaquette shares a link with at most $4\cdot5=20$ others, and each link lies in at most six plaquettes; both hold on the tori here. A connected set of $n$ vertices containing a given vertex in a graph of maximum degree $\Delta$ has a rooted spanning tree whose depth-first traversal is a Dyck word of length $2(n-1)$ with a neighbor label at each of the $n-1$ descents, so there are at most $(4\Delta)^{n-1}=80^{n-1}$ of them. Hence
$$\sum_{\gamma'\ni\ell}|w(\gamma')|e^{(a+b)|\gamma'|}\le6\sum_{n\ge1}80^{n-1}(\varepsilon e^{a+b})^n=\tfrac{6}{80}\,\tfrac{x}{1-x},$$
and since $\gamma$ has at most $4|\gamma|$ links, the hypothesis holds when $(3/10)x/(1-x)\le a$. Closedness is not used here, only in item 2. A cluster containing $\ell$ is incompatible with the zero-activity test polymer $\{p\}$, $p\ni\ell$, so $\sum_{C\ni\ell}|\Phi(C)|e^{b\|C\|}\le a$. With $\|C\|\ge4t$ this gives $\rho_B,\rho_D\le a\,e^{-4bt}$, hence item 3. Both expansions converge absolutely in this window, which is what item 1 needs.

The constants, minimized over $x$ for each $t$ ([calculator](../ledger/evidence/YM-R67/kp_constants.rs), [output](../ledger/evidence/YM-R67/kp-constants.txt)):

| price | $\beta$ | bound at $t=2$ | $t=3$ | $t=4$ | first $t$ with bound $\le1/45$ |
|---|---:|---:|---:|---:|---:|
| general | 0.0005 | 8.8e-5 | 5.8e-7 | 2.7e-9 | 2 |
| general | 0.001 | 2.25e-2 | 2.4e-3 | 1.8e-4 | 3 |
| general | 0.0015 | 0.58 | 0.31 | 0.12 | 6 |
| centered | 0.001 | 8.8e-5 | 5.8e-7 | 2.7e-9 | 2 |
| centered | 0.002 | 2.25e-2 | 2.4e-3 | 1.8e-4 | 3 |

The general window $\beta<0.00239$ is narrower than the R60 window $(24\beta)^2\le1/45$, but here the bound holds at every $t\ge2$ with explicit $t$-dependence and no doubling recursion. At the $x$ of the first certified $t$, the bound stays below $1/45$ for all larger $t$ (checked through $t=200$; beyond $t>3/(4b)$ it decreases).

### Item 4: the soluble control by two methods

Model: $\mathbb Z_2$ gauge theory on $C_n\times T^2_m$ with $u=\tanh\beta$. Then $Z=\cosh(\beta)^P\sum_Su^{|S|}$ over closed plaquette sets, and the prefactor cancels in $\kappa$. A closed set is a sequence of even transverse link sets $E_s$ (temporal plaquettes of slab $s$) and transverse plaquette sets $F_s$ with $\partial F_s=E_{s-1}+E_s$.

- *Method A, transfer trace.* $Z(n)=\operatorname{Tr}T^n$ with $T(E,E')=u^{|E'|}\sum_{\partial F=E+E'}u^{|F|}$ on all $2^{m^2+1}$ flux states, in exact integer polynomial arithmetic truncated at degree $K$, then $n[u^n]\log Z$ by the integer recursion $c_n=na_n-\sum_{j<n}c_ja_{n-j}$.
- *Method B, graph expansion.* All connected closed plaquette sets with at most $K$ plaquettes (polymers), all one- and two-polymer clusters (three-polymer clusters start at order 18 here), each classified by monodromy of its support (sheet propagation in $D$) in $B$, and by whether its link support meets its deck translate in $D$.

The program checks four things at every order: the slice enumeration against the transfer trace (and, for $B$ with $m=3$, against a Gray-code enumeration of the whole two-cycle space of the three-dimensional complex); the sum over all clusters against $\log Z$; the lifting bijection, also restricted to cut-meeting clusters; and $\kappa=2R_B-R_D$. All four pass in every case. [Program](../ledger/evidence/YM-R67/cover_z2.rs) · [README](../ledger/evidence/YM-R67/README.md)

Results ($\kappa_n$ is the coefficient of $u^n$; all lower orders vanish):

| case | $\kappa$ | first nonzero order of $\log Z(B)$ |
|---|---|---|
| $m=3,t=2$ | $12u^6+18u^8+180u^{10}+438u^{12}+1224u^{14}+48u^{15}+1476u^{16}+792u^{17}$ | 6 |
| $m=3,t=3$ | $12u^9+18u^{12}+216u^{13}-54u^{14}+360u^{15}+270u^{16}+3456u^{17}$ | 6 |
| $m=4,t=2$ | $48u^8-64u^{10}+800u^{12}$ (orders 9, 11, 13 vanish) | 6 |

Readings, each confirmed by the classified sums:

- **Cut-meeting clusters cancel by lifting.** For $(3,3)$, $\log Z(B)$ starts with $27u^6$ (cubes), 18 of which meet the cut; $\kappa$ vanishes through $u^8$. The spatial slices ($F_s$ = all nine plaquettes; size nine for $m=3$) wrap both spatial directions and also cancel.
- **Leading winding terms.** $m=3$: the six torelons ($3t$ plaquettes) give $2\cdot6=12$. $m=4,t=2$: 16 elementary tubes and 8 torelons, all of size $8=4t$, give $48$. At $(3,3)$ the 9 tubes give $2\cdot9=18$ at $u^{12}$.
- **A failed cancellation that is not winding.** At $(4,2)$ the term $-64u^{10}$ has $R_B=0$ and $R_D=64$. It is the $2t\cdot16$ capped columns of length $t$ in $D$ ($4t+2$ plaquettes). They meet their deck translates at the two caps, but their image in $B$ is the tube of a different size. At $(3,3)$ the same term is $-2t\cdot9\,u^{14}=-54u^{14}$. In the spectral form this is the level shift $\lambda_q/\lambda_0=u^4(1-u^2+\dots)$ of a plaquette excitation by virtual annihilation into the vacuum (second-order perturbation through $T(q,\emptyset)T(\emptyset,q)=u^6$), entering $2s_t$ as $-2t\,u^{4t+2}$ per state.
- **Ursell structure.** At $(3,2)$, order 12, $2R_B=408$ splits into singles $666$ and pairs $-258$ (both computed). A hand count by type, in units of $1/2$, reproduces the pair total: each torelon with itself, $-6$; crossing torelons sharing temporal links, $-18$; torelon–cube pairs sharing a link, $-144$; and stacked cubes in slabs $0$ and $1$ at equal or edge-adjacent plaquettes, $-90$. The last pairs consist of two individually lifting polymers that are incompatible in $B$ and whose union winds. In $D$ the corresponding pairs (cubes in consecutive slabs, $4\cdot9\cdot5$ unordered) are deck-meeting and give the computed pair total $-360$. At $(4,2)$, order 12, the computed splits are $2R_B=896-160$ and $2R_D=512-640$; the hand counts are $16\cdot5\cdot2=160$ ordered stacked-cube pairs in $B$, $4\cdot16\cdot5\cdot2=640$ in $D$, and $4\cdot16\cdot4=256$ once-bent capped columns of length $t$ in $D$ (512 in units of $1/2$).
- **Absolute convergence.** For $m=3$ a dense floating transfer trace of $\kappa$ at $u=0.1,0.15,0.2$ agrees with the series through order 17 to $8\times10^{-15}$ (the floating floor), $1.6\times10^{-12}$ and $2.4\times10^{-10}$ for $t=2$. The ratios to $u^{18}$ are near $10^3$, consistent with an $O(u^{18})$ remainder.

### Item 5: the leading terms for the four-dimensional Wilson action

Write $e^{-\beta\,\mathrm{price}(U)}=c_0\sum_rd_ru_r\chi_r(U)$, so $f_p=\sum_{r\ne0}d_ru_r\chi_r(U_p)$. For a connected closed polymer in which every link lies in exactly two plaquettes and which is a closed surface, Peter–Weyl orthogonality forces one representation on all plaquettes, and $w(\gamma)=\sum_{r\ne0}d_r^{\chi(\gamma)}u_r^{|\gamma|}$ (one factor $1/d_r$ per link from the Haar integral of $D^r\otimes\bar D^r$, one $d_r$ per vertex from the closed index loop, one $d_r$ per face from $f_p$). It agrees with the standard count for two-dimensional lattice gauge theory on a closed surface (from memory, unverified); the index count is the derivation used here.

For $t\ge3$ and $\Sigma=(2t)^3$ the two cheapest non-lifting classes are as follows.

- A single winding polymer with exactly four temporal plaquettes per slab has a 4-cycle in each slab. With periods $2t\ge6$, a 4-cycle is a plaquette boundary $\partial q_s$. Changing $q_s$ costs at least two spatial plaquettes, and a closed winding tube must change back, so the only size-$4t$ polymers are the $3(2t)^3$ elementary tubes. These are tori ($\chi=0$), so $w=\sum_{r\ne0}u_r^{4t}$. Slabs with six temporal plaquettes, bends and attached cubes cost at least $4t+4$; torelons cost $2t^2\ge4t+6$.
- In $D$, the cheapest deck-meeting polymers are the capped columns of length $t$: $2t\cdot3(2t)^3$ of them, each a sphere with $4t+2$ plaquettes, so $w=\sum_{r\ne0}d_r^2u_r^{4t+2}$.

Hence, as a formal series in the $u_r$, $\kappa(t)=6(2t)^3\sum_{r\ne0}u_r^{4t}-6t(2t)^3\sum_{r\ne0}d_r^2u_r^{4t+2}+O(u^{4t+4})$. The $\mathbb Z_2$ control has exactly this structure with $d=1$ (rows $(4,2)$ and $(3,3)$ above). For $SU(2)$ with $a=\mathrm{tr}/2$, $u_{1/2}=I_2(\beta)/I_1(\beta)$, and the leading term is $48t^3u_{1/2}^{4t}$. The relative correction $-t\,d^2u^2$ is the per-step level shift; the expansion parameter is $tu^2$, not $u$ alone. GAP: no rigorous remainder bound of this precision. The Kotecký–Preiss remainder decays like $(80\varepsilon e^a/x)^{4t}\gg u^{4t}$ and is far larger than the leading term.

### Item 6: what fails on the actual coupling

In `LEAN2@c1bb5a5:lean/YangMills/CutoffTrajectory.lean:30-41` the trajectory has $d_0=1$, $d_m\mid d_{m+1}$, block ratio at least three (so $d_N\ge3^N$), and $\beta(N,p)\in[c_N/2,\,2c_N]$ with $c_N=r+2b_0\log d_N$, $r>0$. The coefficient $b_0=$ `wilsonOneLoop B` is defined at `lean/YangMills/LatticeFields.lean:13-18`, and its positivity is the field `positive` at line 52. Hence $\varepsilon(N)\ge e^{r+2b_0\log d_N}-1\to\infty$, and item 3 applies to at most finitely many $N$.

The obstruction is not only the convergence radius. By item 2 every anchored argument gives at best $\kappa\le\frac12(2t)^3(\rho_B+\rho_D)$. At $t=Ld_N$ a winding contribution decays per lattice step at the lattice energy of the excitation, of order $m/d_N$ for a physical mass $m$. So the exponent stays of order $mL$ while $(2t)^3$ grows like $d_N^3$. The true $\kappa$ stays bounded because the anchored winding sum carries an extra factor of order $(mL)^{3/2}/t^3$: one excitation must return to its transverse start after time $t$, with spread of order $(t/m)^{1/2}$ lattice units. For one species in the nonrelativistic regime, $\sum_pe^{-tE(p)}\approx8(mL/2\pi)^{3/2}e^{-mL}$ (a heuristic, not a bound). Item 5 shows the same structure at strong coupling: the factor $(2t)^3$ is in the exact leading term, and the per-step hopping $u^2$ generates the dispersion. An absolute polymer bound at lattice scale cannot see the return factor. A proof by this route needs polymers at a physical block scale $\delta$, with multiplicity $(2L/\delta)^3$, and an exactly deck-invariant representation there. Renormalization-group representations whose activities depend on torus propagators satisfy item 1 only up to finite-volume corrections, which would then need their own bound.

### Reproduction

From the plan directory:

    rustc --edition 2021 -O -C overflow-checks=on ledger/evidence/YM-R67/cover_z2.rs -o <scratch>/cover_z2
    <scratch>/cover_z2 3 2 17 gray full=0.05,0.1,0.15,0.2     # 23 s
    <scratch>/cover_z2 3 3 17 gray full=0.1,0.15,0.2,0.25     # 40 s
    <scratch>/cover_z2 4 2 13                                  # about 5 min, about 2 GB
    rustc --edition 2021 -O ledger/evidence/YM-R67/kp_constants.rs -o <scratch>/kp_constants && <scratch>/kp_constants

The outputs are stored next to the programs; each run prints `CHECK ... pass` four times (three without `gray`) and exits nonzero on any failure.

## Not done / not checked

- No kernel check of items 1–3, 5. The Kotecký–Preiss theorem and the closed-surface character count are cited from memory. A Lean formalization of the lifting bijection for a finite polymer system would be feasible and is not attempted.
- No rigorous remainder for item 5. Its coefficients are not computed in four dimensions; only the three-dimensional $\mathbb Z_2$ analogue is computed exactly.
- The counting in item 3 ignores closedness (minimal polymer size six); using it would widen the coupling window. It cannot remove the failure on $\beta(N,i)$.
- The control uses $\mathbb Z_2$ and three dimensions, with $m=4=2t$ only at $t=2$. The four-dimensional $(2t)^3$ geometry is out of reach of exact enumeration here.
- The return-probability factor in item 6 is a heuristic.
- The centered-price constant ($\varepsilon=e^\beta-1$) assumes a price $1-a$ with $a$ of Haar mean zero; the November price of each admitted group was not opened. The general constant $e^{2\beta}-1$ needs only the range $[0,2]$.
- The $m=4$ control stops at order 13: an order-14 run was stopped at 8 GB because swap was nearly full on the shared desktop.
- No block-scale (multiscale) polymer representation was attempted.

## Questions for the strategist

- Does the November source contain a block-scale polymer representation with exact deck invariance (for example in its regulator or attachment layers)? Item 1 transfers verbatim to any such representation, and item 7 is the estimate it would then need.
- Is a strong-coupling seed at fixed small $\beta$ for all $t\ge3$ (item 3) useful, given that R60 already covers dyadic $t$ at $\beta\le1/161$?

## Resume here

Done: items 1–6 with the control. Next concrete steps: (a) a Lean statement of the lifting bijection for finite polymer systems with a covering map (pure combinatorics); (b) a closedness-improved count for item 3; (c) a rigorous remainder for item 5 in the regime $tu^2\ll1$, which would give two-sided strong-coupling asymptotics of $\kappa$. None of these addresses item 7, which is the open seed itself in cluster form.
