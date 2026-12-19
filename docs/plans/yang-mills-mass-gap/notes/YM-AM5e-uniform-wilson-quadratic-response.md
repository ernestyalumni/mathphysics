# YM-AM5e. The uniform Wilson quadratic response seen by one coarse plaquette

## Proposed result

Let the spatially uniform conventional Wilson action on the fine four-dimensional lattice have density proportional to $\exp(\beta\sum_p W_p)$ with $W_p=\operatorname{Tr}(U_p)/2$. Use the projected factor-two map of Hexagon v7, and fix one coarse elementary plaquette $P$ in directions $0\le\mu<\nu\le3$. Put $W_P^c=\tau(C_P)$ with $\tau(U)=\operatorname{Tr}(U)/2$. On every fitting periodic fine torus of side at least eight, the Haar-point derivatives satisfy
$$
 \mathbb E_0 W_P^c=0,\qquad
 \left.\partial_\beta\mathbb E_\beta W_P^c\right|_0=0,\qquad
 \boxed{\left.\partial_\beta^2\mathbb E_\beta W_P^c\right|_0
        =\frac12\sum_{(p,q)\in\mathcal S_{\mu\nu}} b_{pq}>0}.
 \tag{1}
$$
The sum is over exactly
$$
 |\mathcal S_{\mu\nu}|=2^\mu(3+2^{\nu-\mu})
 \tag{2}
$$
unordered fine plaquette pairs, specified below. Their terms have the explicit positive form $b_{pq}=\frac14\alpha_1\alpha_2\alpha_3\alpha_4$, with one-pair projected fundamental moments defined in YM-AM5d. In particular (1) has the volume-independent lower bound $3\cos^4(7/8)/512$. The coefficient and its finite integral also apply to the infinite local expectation at Haar, using the parent near-Haar original-link mixing proof.

This is a complete sign classification for the uniform quadratic coefficient tested by a *single* coarse Wilson plaquette. The full induced interaction at second order can have other components, including terms on larger coarse supports.

## Labels

- **conjectured**: all new claims, including the exact classification and derivative formula, pending independent review of this note, YM-AM5d, and the Haar line arguments.
- **source-claims**: the same projected average, ordered block tree and inverse as YM-AM5a and YM-AM5d.
- The exact computational design in Section 5 is unexecuted. No measurement, model call or formal verification was used.

## Evidence

### 1. Two exact parity filters

Work in the block tree gauge. Its active fine links are independent Haar and the gauge variables decouple, so the local trace observables may be evaluated on this representative. The variables in the four directional pairs defining $W_P^c$ have disjoint coordinate sets $A_1,\ldots,A_4$ because the sides lie on distinct coarse lines. Each pair contributes eight crossing links and at most fourteen active inside links, hence the union $A$ has size at most 88. The four projected coarse variables of these pairs are independent Haar, even on fitting finite periodic tori: each depends on its own disjoint active coordinates, and its one-link pushforward is Haar by left and right endpoint covariance. Thus $\mathbb E_0 W_P^c=0$ and $\mathbb E_0[(W_P^c)^2]=1/4$.

For any coarse directional pair, flip the sign of **all** eight crossing links while keeping its inside links fixed. The arguments $g^{-1}p_a,g^{-1}q_a$ of the projected exponent are unchanged, so its coarse variable flips sign. All other pairs are unchanged, and the active Haar law is invariant. A fine plaquette changes sign exactly when it has an odd number of crossings in that pair. Its crossing parity on coarse edges is zero when its fine unit square crosses zero or one block boundaries, and is the four-edge boundary of its projected elementary coarse square when it crosses two. Consequently
$$
 \mathbb E_0[W_P^c W_p W_q]\ne0
 \quad\Longrightarrow\quad
 \partial_\# p\mathbin\triangle \partial_\# q=\partial P ,
 \tag{3}
$$
where $\partial_\#$ denotes this crossing parity set, and $\triangle$ symmetric difference. Two distinct elementary square boundaries share at most one edge on the fitting coarse lattice. They cannot have symmetric difference consisting of just four edges. Thus exactly one of $p,q$ projects to $P$ with two crossing directions and the other has collapsed crossing parity zero. We name them $p,q$ respectively, so each subsequent pair is counted once. The analogous argument for one fine plaquette shows that a nonzero first derivative would require it to project to $P$.

There is a second sign symmetry. Fix a direction $\mu$, a coarse directional line, and an active transverse offset $a$ for that line. Within this one active offset channel flip the sign of both the inside link $u_i^a$ and crossing link $\ell_i^a$ at every position $i$ along the line. Each path product $u_i^a\ell_i^a$ and $\ell_i^a u_{i+1}^a$ is unchanged, leaving every coarse variable unchanged. The active Haar law remains invariant. This works on any periodic line and on the infinite line. The label of such a channel includes the full transverse fine position (its coarse transverse line and its offset). A fundamental fine link occurring with either orientation changes its sign under this operation. Thus in a nonzero trace expectation, each active channel must have an even total number of fine links from the inserted fine plaquettes. Distinct parallel fine edges of a unit plaquette have different channel labels. A plaquette projecting to $P$ always has an active lower $\mu$ crossing due to the higher $\nu$ offset one. This removes the remaining possibility for the first derivative.

### 2. Exhaustive list of surviving pairs

Translate by whole blocks and take $P$ to span coarse coordinates zero and one in each of the two directions $\mu,\nu$, with all other coarse coordinates zero. Use $x,y$ for the corresponding fine coordinates. The projecting fine plaquette $p$ necessarily has lower corner $x=y=1$. Its physical coordinates in the other directions are fixed offsets $b_\sigma\in\{0,1\}$ for $\sigma\ne\mu,\nu$.

The lower $\mu$ edge of $p$ lies at $y=1$ and is active. The upper $\mu$ edge at $y=2$ is active if and only if there is some $\sigma>\mu$, $\sigma\ne\nu$, with $b_\sigma=1$; denote this condition by $H_\mu$. The two $\nu$ edges are both active if and only if some $\sigma>\nu$ has $b_\sigma=1$; denote that condition by $H_\nu$. In particular $H_\nu$ implies $H_\mu$.

From the active-channel parity rule, $q$ must carry the same lower active $\mu$ channel. It cannot have an orientation with different other direction $\rho\ne\nu$. If $H_\mu$ holds, its two $\mu$ edges would have fixed fine $y$ and could not match both channels of $p$ at $y=1,2$. If $H_\mu$ fails, the matching edge at $y=1$ has higher transverse offset $\nu=1$ and both its parallel $\mu$ edges would be active in different channels, leaving an unmatched one. Thus $q$ has the same orientation $\mu\nu$ and the same other offsets $b_\sigma$.

The lower active $\mu$ channel of $p$ is represented in the active-coordinate set $A$ of the coarse test only by three fine links: the inside link at $x=0$, the crossing at $x=1$, and the inside link at $x=2$. If the matching link of $q$ has any other $x$, it appears once in $W_pW_q$, lies outside $A$, and is an independent active Haar coordinate. Flipping just that coordinate forces the tested expectation to vanish. Thus $q$ has lower $x$ in $\{0,1,2\}$.

When $H_\mu$ holds, matching both channels forces the lower $y$ of $q$ to be one. Its projected crossing parity is zero, so $q$ cannot also cross $\mu$ and must have $x=0$ or $2$. If $H_\nu$ holds, these two possibilities both fail: the active $\nu$ edges of $p$ at $x=1,2$ lie on different coarse lines, while the two $\nu$ edges of such a $q$ lie within one coarse $x$ block and cannot match both channels. Hence all $H_\nu$ cases vanish.

When $H_\mu$ fails, matching the single active channel at $y=1$ permits lower $y=0$ or $1$. Both are consistent with the other parallel $\mu$ edge being tree type. At $y=1$, the crossing parity condition again permits only $x=0,2$. At $y=0$ the $\nu$ direction does not cross a block boundary, allowing $x=0,1,2$. The $\nu$ edges of these below plaquettes are tree-fixed inside links, since all offsets higher than $\nu$ are zero.

In summary the surviving possibilities are

| Projecting plaquette offsets | Collapsed companion lower fine corners $(x,y)$ |
|---|---|
| $H_\nu$ holds | none |
| $H_\nu$ fails, $H_\mu$ holds | $(0,1),(2,1)$ |
| $H_\mu$ fails | $(0,1),(2,1),(0,0),(1,0),(2,0)$ |

The exact trace evaluations in Section 3 show that each listed possibility has strictly positive tested expectation. There are $2^\mu$ offset choices with $H_\mu$ false and $2^\mu(2^{\nu-\mu-1}-1)$ with $H_\nu$ false and $H_\mu$ true. This proves the count (2). In direction order $(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)$ the counts are respectively $5,7,11,10,14,20$.

### 3. Sign and value for every listed pair

Only condition on the four coarse sides of $P$ for the following single-cell calculation. Their coordinate sets are disjoint. For every two-endpoint covariant path $X$ in such a pair, its conditional fundamental expectation is $\alpha_X c$ as in YM-AM5d. The root coefficient satisfies $\alpha_g\ge c_0:=\cos(7/8)>0$. For an active path $u_a\ell_a$ or $\ell_aw_a$ the coefficient lies in $[3c_0/64,3/64]$. For a non-root tree-type crossing $\ell_a$, both path contributions coincide, so the proof of YM-AM5d applies with vector weight $1/8$ rather than $1/16$ and gives
$$
 3c_0/32\le\alpha_{\ell_a}\le3/32 .
 \tag{4}
$$
Here $B$ in that proof excludes two identical contributions and has norm at most $12/16$. Each Haar path quaternion and the remaining exponent part are independent in the indicated cases. Thus every scalar used below is positive.

For the horizontal adjacent rectangle with $q$ to the left of $p$, write $l,e,r$ for the three vertical crossings from left to right, and use $u,\ell$ for the lower inside and crossing links and $v,D$ for the upper ones. Then
$$
 W_q=\tau(u e v^{-1}l^{-1}),\quad
 W_p=\tau(\ell rD^{-1}e^{-1}).
$$
Put $a=u\ell$ and $d=vD$. The lower $u$ is active, so its crossing $\ell$ is independent Haar of $a$ and of its own coarse link, and conditionally independent of the other directional lines' variables. Integration over $\ell$ using YM-AM5d (7) gives exactly
$$
 \frac14\tau(d^{-1}l^{-1}a r).
 \tag{5}
$$
This formula holds when the upper $v$ is active and when $v=I$. The shared $e$ and the upper $D$ cancel algebraically after the integration; their independence from the remaining variables on their own lines has not been assumed. The surviving variables occupy the four different directional pairs and are respectively active path $a$, active path or tree-type crossing $d$, and tree-type crossings $l,r$. Taking expectations given the four coarse sides yields $b_{pq}W_P^c$ with all four factors as claimed. For $q$ on the right, let the lower and upper path products be $a=\ell w$ and $d=Dv$ using the right-block inside links $w,v$. The two traces are $\tau(\ell eD^{-1}l^{-1})$ and $\tau(wr v^{-1}e^{-1})$. The same identity integrates $\ell$ to $\frac14\tau(a r d^{-1}l^{-1})$, the same coarse loop trace with the corresponding path coefficients.

For the three below possibilities $H_\mu$ is false. The upper $\mu$ crossing $D$ of $p$ is tree type and the lower $\ell$ is active; denote its vertical sides by $l,r$. The collapsed $q$ is one of $\tau(u)$, $\tau(w)$, or $\tau(k\ell^{-1})$, because its two $\nu$ sides and any lower inside $\mu$ side are tree-fixed. Here $u,w$ are lower-pair inside links and $k$ its tree-type crossing at the adjacent transverse $\nu$ offset zero. Integration over $\ell$, which is independent Haar of the path products $u\ell,\ell w$ and of the other crossings in that pair given its coarse value, yields respectively
$$
 \frac14\tau(a rD^{-1}l^{-1}),\qquad
 a=u\ell,\ \ell w,\ \text{or }k .
 \tag{6}
$$
Again the surviving four variables lie in the disjoint coarse pair coordinate sets. Their scalar coefficients are all positive.

Equations (5)–(6) prove the coefficient expression in (1). They require only the one-pair unconditioned Haar transformation and its conditional law given that pair's single coarse link. Consequently the tested expectation identity
$$
 \mathbb E_0[W_P^c W_p W_q]=\tfrac14 b_{pq}
 \tag{7}
$$
holds exactly on the specified finite periodic tori as well; no uniform finite-torus conditioning on the full coarse field is invoked here.

### 4. Derivative and volume limit

Write $S=\sum_p W_p$ on the finite lattice. Since $\mathbb E_0W_P^c=\mathbb E_0S=0$ and $\mathbb E_0[W_P^c S]=0$, elementary differentiation of the normalized Wilson Gibbs expectation gives
$$
 \left.\partial_\beta^2\mathbb E_\beta W_P^c\right|_0
 =\mathbb E_0[W_P^c S^2].
$$
The diagonal terms and all omitted pairs vanish by (3) and the active-channel rule. The surviving ordered pairs are counted twice in $S^2$, so (7) gives (1). The offset choice $b_\sigma=0$ and companion $(0,1)$ is exactly YM-AM5d and contributes at least $3c_0^4/256$ to the sum of the $b_{pq}$, proving the displayed lower bound. The coefficient of $\beta^2$ in the expectation itself is one-quarter of that sum.

The finite uniform derivative also identifies the infinite derivative using the small original-link interaction neighborhood of YM-AM6 Section 6. Indeed $W_P^c$ as an original fine observable is local, continuous and bounded, because the four projected pairs and the tree-gauge paths in their endpoint blocks are finite. Hereditary original-link weighted comparison gives the exponential maximal correlation used in YM-AM5b Section 3, by the same alternating conditional projection proof, at every real sufficiently small Wilson coupling. Apply the three-function estimate there with finite plaquette supports in place of the chart perturbation boxes. Its double absolute sum is uniform in volume; terms distant from the fixed support of $W_P^c$ are uniformly summable and tend to zero on exhausting those neighborhoods. Thus the finite-volume second-derivative identity
$$
 \partial_\beta^2\mathbb E_\beta W_P^c
 =\sum_{p,q}\kappa_\beta(W_P^c,W_p,W_q)
$$
converges for sufficiently small real $\beta$ uniformly on compact subintervals, using local convergence of Gibbs laws from AM6. The same argument for the first derivative uses the covariance sum. This justifies differentiation of the infinite expectation through order two and identifies its Haar coefficient with (1). A review of this limit uses the same small-coupling hypotheses as the parent AM6/AM5b proofs.

This is a statement about a coarse local test and its uniform fine Wilson coupling response. It gives the elementary-plaquette component of the quadratic response to a probing Wilson character. Products of fine plaquettes can have crossing parity given by other coarse edge sets and may induce interactions that are invisible to this test.

### 5. Independent exact reader design, unexecuted

A weekend arithmetic task can check the geometry and coefficients without relying on either the sign proof or high-precision integration of the original Gibbs weight.

**Geometry input.** For each of the six ordered direction pairs choose the coarse plaquette in a fine torus of side eight. Construct the ordered block tree directly from the condition for a tree inside link (all higher transverse offsets zero). Independently construct each of the four coarse pair variable sets from Definition 438. Enumerate all fine plaquettes meeting $A$, and pair each of them with every fine plaquette meeting $A$ or at least one active variable of the first. This list suffices even before using (3): if neither plaquette meets $A$ the tested trace is independent and has mean zero; if one meets $A$ but the other shares no variable with it or $A$, the other has mean zero and factorizes. Deduplicate unordered pairs, and include diagonal pairs in the candidate list so that their predicted zero contribution is checked. Filter by crossing parity and then by active channel and individual outside-variable parity. For an independent reader, enumerate directly all fine plaquette pairs on the side-eight torus and apply the same parity rules implemented from fine link coordinates, rather than using the first reader's reduced geometry. The frozen expected surviving counts in the specified direction order are $(5,7,11,10,14,20)$ with no extra nonzero candidates.

**One-pair integral input.** Compute the exact Haar expectation $\alpha_X=\mathbb E\tau(Xc^{-1})$ separately for all directions and required root, non-root tree-type and active path choices. Replace $\exp A$ by the degree-polynomial quaternion
$$
 P_N(A)=I\sum_{n=0}^N\frac{(-1)^n|A|^{2n}}{(2n)!}
       +A\sum_{n=0}^N\frac{(-1)^n|A|^{2n}}{(2n+1)!}.
$$
Because $|A|\le r=7/8$, the quaternion norm error is at most
$$
 \delta_N=2r^{2N+2}/(2N+2)! .
$$
Use quaternion conjugation for the polynomial replacement of an inverse. For the one-pair integral the expectation error is at most $\delta_N$. For the direct trace of four coarse links the error is at most $4\delta_N(1+\delta_N)^3$ by telescoping the trace product, even when multiplied by $W_pW_q$ of absolute value at most one.

Each quaternion coordinate integration is exact by the sphere moments: odd coordinate exponents give zero, and with $K=\sum_{j=0}^3 k_j$,
$$
 \mathbb E\prod_{j=0}^3 X_j^{2k_j}
 =\frac1{(K+1)!}\prod_{j=0}^3\frac{(2k_j)!}{4^{k_j}k_j!}.
 \tag{8}
$$
A more efficient independent reduction sets the root $g$ to identity by an endpoint Haar change, and uses the substitution $(u,\ell,w)\mapsto(\ell,p=u\ell,q=\ell w)$ on active offsets. The exponent is then a weighted sum of imaginary parts of independent Haar quaternions. There is one weight-$1/8$ term for each non-root tree-type offset and two weight-$1/16$ terms for each active offset. Unmarked sums can be integrated by multiplying their radial moment-generating series; for one Haar imaginary vector $v$,
$$
 \mathbb E e^{z\cdot v}
 =\sum_{n\ge0}\frac{|z|^{2n}}{4^n n!(n+1)!}.
 \tag{9}
$$
Equation (9) follows from (8) after rotating $z$ to a coordinate direction. Marked variables retain their coordinate moments. Both reductions use finite rational arithmetic, with optional modular arithmetic and proved reconstruction where useful. Neither reader needs a simulation or fitted parameter.

**Predictions and decision rule.** Compare the exact rational polynomial reductions and keep the directed Taylor errors separate. Expected one-pair signs and bounds are $\alpha_g\in[c_0,1]$, tree-type non-root $\alpha\in[3c_0/32,3/32]$, active path $\alpha\in[3c_0/64,3/64]$. At fixed low order, bound $c_0$ directly by alternating cosine truncations. Compute sums (1) and verify positivity using these bounds or the sharper exact enclosures. In addition a direct polynomial integral of $W_P^cW_pW_q$ for at least one pair from each nonempty row of the geometry table and each compatible orientation should overlap $b_{pq}/4$ from the product formula. Increase $N$ from an inexpensive pilot if the enclosures cannot resolve a positive value or agreement. Any parity count disagreement, disjoint rigorous enclosures, negative resolved contribution, or dependence on a changed torus size is a failure to be diagnosed before using the exact coefficient. Design and prediction are fixed here before arithmetic execution; a separately frozen reader of another model family is required under the program's measurement protocol.

## Further proof target

The argument has classified the components visible to one coarse elementary plaquette. To understand the entire quadratic induced action, derive the analogous crossed-edge characters and conditional transports for arbitrary pairs of fine plaquettes. Same active-channel labels can occur at separated positions along one coarse directional line, so no finite interaction radius is inferred from the finite tested list above. The near-Haar conditional line mixing gives exponential decay, but the possible larger loop or connected multi-loop supports must still be identified. None of these Haar response results reaches the physical weak-coupling continuum regime.
