# YM-R111r. Independent review of long-range order in the pinned layer

**Verdict — accept with corrections.** The proof at `87d6db8` gives $\langle c_xc_y\rangle\ge1/8$ for every pair of sites on every periodic square of side $8N$, $N\ge1$, at $\kappa\ge630000$. Every subsequential periodic limit inherits the bound. For fundamental $SU(2)$ this one diagonal field rules out every diverging $V$ in the periodic version of Durhuus and Fröhlich (1.35) at $\beta=\kappa/2$. Corrections concern the normalization of an earlier measurement, the scope of the reflection-positivity citation and the assertion about averaged criteria. Neither the theorem nor its periodic corollary needs a change of bound.

## Findings and repairs

| Severity | Finding | Repair |
|---|---|---|
| Fatal | None found in Theorem 1 or the periodic Corollary 2. | Retain their quantifiers and constants. |
| Substantive | The Result, line 17, and the task's scope paragraph say that the averaged hypotheses of YM-R109 §E4 are equivalent to confinement. The corrected YM-R109 and its review give sufficient one-step and block norm conditions. Identification of a charged spectral radius with a specified Wilson-loop rate also requires spectral overlap. | Replace the equivalence by “The averaged criteria of YM-R109 §E4 remain open.” Retain the direction of each implication and the overlap qualification in any elaboration. |
| Substantive | The first FV entry in Labels, line 25, attributes reflection positivity to reflection invariance of a Hamiltonian alone. An interaction joining the two open halves can violate positivity. | Require the decomposition of FV Lemma 10.8, or restrict the statement to reflection-covariant nearest-neighbor interactions through sites. The model under review satisfies this restriction. |
| Substantive | The Result, line 16, and §6, line 120, use the symbol $\beta$ of DF for the couplings in YM-R109v. The latter multiplies the scalar quaternion part $a_0=\tfrac12\operatorname{tr}$ and used one frozen Haar-bond sample on a single $16\times16$ torus. | Report $\kappa=2,4,6$, or $\beta_{\rm DF}=1,2,3$, for that finite-distance observation. The field differs from the period-four field. The theorem's conversion $630000\mapsto315000$ is correct. |
| Minor | The title omits periodic boundary conditions. “Largest” in the corollary concerns the absolute value of a complex entry. | Qualify the title by periodic layer states and write $\max_{mnkl}\lvert\langle [U^{-1}]_{mn}U_{kl}\rangle\rvert$. The displayed theorem and the body of the corollary have the necessary boundary restriction. |
| Minor | Lemmas 1 and 2 use the real-function convention of Friedli and Velenik (FV). A constant $f=i$ would give $\langle f\Theta f\rangle=-1$ under the printed linear definition. The $N=1$ blocks can share two opposite faces or four corners. | Specify real bounded measurable functions and define overlap by the coordinate map below. The application uses real indicators. |
| Minor | The statement in §7 that only the central symmetry survives overcounts what pinning proves. Every global component sign change preserves these diagonal bond forms. | Say that there are two ground states, exchanged by $S\mapsto-S$. Additional symmetries can fix each ground state. |

## Labels

- **Conjectured** is the program label for Theorem 1, Corollary 2 and the new paper arguments here. Independent review accepts the reasoning within the periodic scope. The program reserves a stronger proof status for a kernel check or acceptance by a named human expert.
- **Verified** for the field, ground-state fixed space, block paths, energy-bound constants and threshold arithmetic checked independently against YM-R111. **Reproduced** for its complete executable report, including its Hessian eigenvalues by replay. The files and commands are in `ledger/evidence/YM-R111r/README.md`.
- **Source-claims** for FV, Chapter 10, and Timár, arXiv:0711.1713v2, Lemma 2. Their statements were checked at the locations below. The comparison with DF uses the printed equations (1.19) and (1.35), as well as YM-R109 §§E1, E2.2, its corrections, and the review YM-R109r.
- **Reproduced** for the numerical constrained minimum to the reported precision. **Inconclusive** for its global optimality and for infinite-volume order inferred from moderate-coupling simulations. The table gives finite-volume statistical estimates.

## Field and ground states

Write $h(x,y)$ for the forward horizontal link. The four rows, starting at $y=0$, are $(i,1,1,-i)$, $(1,1,1,1)$, $(1,j,-j,1)$, $(1,1,1,1)$. Vertical links are $1$. These residue tables give (F1). Under $x\mapsto2a-x$ the left endpoint of a reflected horizontal link becomes $2a-x-1$ after reorientation. For even $a$, $h(-x-1,y)=h(x,y)^{-1}$. Under the corresponding $y$ reflection $h(x,-y)=h(x,y)$. These identities give (F2) for the oriented field itself. Counterclockwise multiplication starting at the lower left gives $h(x,y)h(x,y+1)^{-1}$. The rows of this plaquette table are
$$
(i,1,1,-i),\quad(1,-j,j,1),\quad(1,j,-j,1),\quad(-i,1,1,i).
$$
This proves (F3), with both signs and all eight flat plaquettes. The independent integer program checks all four directed steps on all residues.

At zero energy each identity link identifies its two spins. The full columns and a full odd row connect the torus, so every spin equals one quaternion $g$. A nontrivial link of each type then requires $g$ to commute with both $i$ and $j$. Their real-linear centralizers are $\mathrm{span}(1,i)$ and $\mathrm{span}(1,j)$, whose intersection on $S^3$ is $\{1,-1\}$. Both constants attain zero. The unit quaternions $i,j$ fail to commute, although their diagonal adjoint rotations commute. The pinning calculation uses their common fixed space in the same frame, supplied by the identity paths.

## Lemma 1. The two fixed lines

Let $P$ be the union of the two fixed lines, and $H_+$, $H_-$ the two closed halves. A nearest-neighbor bond either belongs to $P$, or belongs to exactly one half. Denote the energy sums in these three classes by $E_P,E_+,E_-$. Reflection fixes each bond in the first class pointwise and carries $E_+$ to $E_-$ by (F2). Thus $A=-\kappa(E_++E_P/2)$ gives $A+\Theta A=-\kappa E$, including the horizontal twisted bonds when they lie along a fixed line.

For a real function $f$ on $H_+$ set
$$
I_f(S_P)=\int f e^A\,d\sigma^{H_+\setminus P}.
$$
Condition on the single copy of $S_P$ and reflect the other open half. The bilinear form becomes $Z^{-1}\int I_f I_g\,d\sigma^P$. It is symmetric and positive semidefinite, so Cauchy–Schwarz applies. This is the empty-cross-interaction case of FV Lemma 10.8, pp. 442–443. Example 10.9, p. 443, starts with translation-invariant short-range pairs and imposes reflection covariance in (10.7). Its decomposition uses the latter identity and absence of bonds between open halves. Here (F2) supplies covariance despite the inhomogeneity. No sign restriction on a twisted component enters the proof. To see why the range qualification matters, put Ising spins at two distinct mirror sites and give them the reflection-invariant Hamiltonian $J s_xs_{\theta x}$, $J>0$. For $f=s_x$ the reflection form is $-\tanh J<0$. This interaction joins the open halves.

## Lemma 2. Chessboard estimate through vertices

FV Theorem 10.11, p. 445, is stated for disjoint edge-reflected blocks. The opening of §10.4.1, p. 444, permits vertex reflections. The following gives the adaptation, including the zero-denominator case in the maximization argument.

Put $m=L/4=2N$. In one coordinate let $I_t=4t+\{0,1,2,3,4\}$ modulo $L$. Use the map
$$
\phi_t(r)=4t+
\begin{cases}r & t\text{ even},\\4-r & t\text{ odd}.\end{cases}
$$
Reflection across the face between $t$ and $t+1$ sends $\phi_t(r)$ to $\phi_{t+1}(r)$ for every $r$, including the endpoints. The inverse step obeys the same rule. Winding around the torus preserves this map since $m$ is even. In two dimensions apply it to each coordinate separately. Steps in distinct directions commute, so every path, including a path across a seam, yields the same map on all 25 sites. Let $f^{[i,j]}$ evaluate $f$ on the resulting ordered array. The closed blocks share their interface variables. For $m=2$ both interfaces of an interval are shared with the same neighbor. The two possible reflecting faces then specify the same torus reflection.

**One coordinate.** A “spin” at position $x$ may be an entire transverse column. Write $\bar h$ for the reversal of the five entries of an interval function and define
$$
F(h_0,\ldots,h_{m-1})=\Big\langle\prod_t h_t^{[t]}\Big\rangle.
$$
Translation by four positions interchanges the two reading directions. Hence the analog of FV (10.12) is
$$
F(h_0,\ldots,h_{m-1})=F(\bar h_{m-1},\bar h_0,\ldots,\bar h_{m-2}).
$$
For lists $P=(h_0,\ldots,h_{N-1})$ and $Q=(h_N,\ldots,h_{m-1})$ let $P^R,Q^R$ reverse their **order**, leaving each function intact. Reflection $\theta$ in the faces at $0$ and $4N$ sends slot $t$ to $m-1-t$ with its unfolded argument preserved. The product of the factors in $P$ and the reflected product of those in $Q$ are functions of the closed first half. Lemma 1 therefore gives the analog of FV (10.13),
$$
|F(P,Q)|^2\le F(P,P^R)F(Q^R,Q).
$$
Both factors on the right are nonnegative. The original products can depend on the same fixed spins. Conditional Cauchy–Schwarz uses their common values, exactly as in Lemma 1. Periodicity and the barred shift allow the cut at any pair of opposite faces.

Write $D(h)=F(h,\ldots,h)\ge0$ by reflection positivity, and observe $D(\bar h)=D(h)$ by the shift. Fix $\epsilon>0$ and normalize each function by $(D(h)+\epsilon)^{1/m}$. Take the finite alphabet of these normalized functions and their reversals. Among words attaining the largest absolute $F$ choose one with the longest cyclic run of identical letters, of length $k$. If the maximum is zero the bound is immediate. Otherwise the barred shift puts the run at the beginning without changing its length or the maximum. In the folding inequality each of the two new words has absolute value at most the maximum, so both attain it. The word $(P,P^R)$ has a run of length at least $\min(2k,m)$ across its cyclic seam. This contradicts the choice if $k<m$. A constant word has value $D(h)/(D(h)+\epsilon)\le1$. Undoing the normalization and sending $\epsilon\downarrow0$ gives
$$
|F(h_0,\ldots,h_{m-1})|\le\prod_t D(h_t)^{1/m}.
$$
The barred alphabet matters for the shift. The regularization also handles cases in which shared spins force a disseminated product to vanish. The argument needs only even $m$.

**Two coordinates.** Denote the separate placements by $X_i,Y_j$. On the first closed vertical strip form $H_i=\prod_jY_j f_{ij}$. Using a column as a single variable, the one-coordinate estimate bounds $|\langle\prod_iX_i H_i\rangle|$ by $\prod_i\langle\prod_p X_p H_i\rangle^{1/m}$. For fixed $i$ put $K_j=\prod_p X_p f_{ij}$ on the first horizontal strip. Since $X_pY_j=Y_jX_p$, the inner expectation is $\langle\prod_jY_j K_j\rangle$. Now use rows as single variables, and apply the same inequality in the second coordinate. The result is
$$
\left|\left\langle\prod_{i,j} f_{ij}^{[i,j]}\right\rangle\right|
\le\prod_{i,j}
\left\langle\prod_{p,q}f_{ij}^{[p,q]}\right\rangle^{1/m^2}.
$$
This is the dimension induction of FV (10.14)–(10.16) and Remark 10.14, pp. 449–450, written for closed strips. Regrouping products leaves every occurrence of a boundary spin in place. Translation by four follows from (F1), reflection positivity in each face $a\in4\mathbb Z$ follows from Lemma 1, and $8\mid L$ guarantees even $m$. Independence of neighboring block functions is never a hypothesis.

## Lemma 3. Rigidity and its numerical margin

Write $\varepsilon=E_0$. Each weight is at least $1/2$, so every bond mismatch $|S_x-\mathrm{Ad}(b_{xy})S_y|$ is at most $2\sqrt\varepsilon$. Three identity paths give the pinning estimate.

1. From $p=(0,0)$ to $q=(1,0)$ go through $(0,1),(1,1)$. Comparing with the direct $i$ link gives $|(1-\mathrm{Ad}\,i)S_p|\le8\sqrt\varepsilon$, hence $v_{p,2}^2+v_{p,3}^2\le16\varepsilon$.
2. From $p'=(1,2)$ to $q'=(2,2)$ go through $(1,1),(2,1)$. The direct $j$ link gives $v_{p',1}^2+v_{p',3}^2\le16\varepsilon$.
3. From $p$ to $p'$ go through $(0,1),(1,1)$. Thus $|v_{p,1}|\le(6+4)\sqrt\varepsilon$ and $|v_p|^2\le(100+16)\varepsilon$.

Every $(x,y)$ can be reached from $p$ on identity links via row 1 in at most $1+x+|y-1|\le8$ steps. Consequently $|v_z|^2\le(\sqrt{116}+16)^2\varepsilon=716.6505476\ldots\,\varepsilon$. If $\varepsilon<\eta/718$ then $|c_z|=\sqrt{1-|v_z|^2}\ge1-|v_z|^2>1-\eta$. Opposite signs across an identity link would require $|c_x-c_y|>2(1-\eta)\ge1$, whereas $|c_x-c_y|\le2\sqrt\varepsilon<1$. Connectivity propagates a single sign. The strict tests leave equality in the bad event, as required for $\delta=1/1436$.

In 20,000 perturbations for each $\eta=1/2,1/4,1/100$, the numbers strictly below $\eta/718$ were 8,404, 8,066, 6,406. None was bad. The trials include both poles, wide perturbations and single-site sign reversals. Separately, simultaneous projected gradient descent with $c=1/2$ fixed at each of the 25 sites, eight starts per site, gave $0.2820535582$ at all four corners and $0.8142058775$ for the center. The corner value is an estimate from feasible configurations. Fifteen of 200 starts reached the iteration cap. The gradient norm of the best corner configuration was $7.9\times10^{-8}$.

Here is why this search probes the bad-block minimum. If a bad configuration has $|c_z|>1/2$ everywhere, both signs occur. The cut between the signs contains at least two edges because every edge of the grid lies in a square. Each costs more than $1/4$ including its weight. A corner with $c=1/2$ and all other spins $e_0$ has energy exactly $1/2$, so this mixed-sign case cannot minimize. Otherwise fold $c_z$ to $|c_z|$, which can only decrease the energy. Scale all $v_z$ by a common $r\in[0,1]$ and take $c_z(r)=\sqrt{1-r^2|v_z|^2}$. The transverse mismatch scales by $r$. Each scalar difference in absolute value decreases as $r$ decreases, by rationalizing the difference of square roots (or by continuity at a zero denominator). Choose $r$ so that $\max_z r|v_z|=\sqrt{3}/2$. Some site now has $c=1/2$, and the configuration is still bad. Conversely every configuration with such a site is bad. The reduction identifies a constrained minimum to estimate. It does not give a global optimality certificate for gradient descent.

## Lemmas 4 and 5. The partition function and the bad event

The angle $\psi$ from $e_0$ on the unit three-sphere has density $(2/\pi)\sin^2\psi$. For chord radius $\epsilon=\kappa^{-1/2}\le1$ the cap has angular radius $r=2\arcsin(\epsilon/2)$ and mass $(r-\sin r\cos r)/\pi$. Since $r\ge\epsilon$ and $\sin\psi\ge2\psi/\pi$ up to $\epsilon$, its mass is at least $a\epsilon^3$ with $a=8/(3\pi^3)$. Every transport fixes $e_0$, so two spins in the cap have bond mismatch at most $2\epsilon$ and energy at most $2\epsilon^2$.

There are $L^2=16m^2$ distinct spins and $2L^2=32m^2$ bonds on the torus. One closed block contains 25 sites and 40 bonds, of which 16 are boundary bonds. Giving boundary bonds weight $1/2$ yields $24+16/2=32$ bonds per block. A boundary bond is counted twice globally and an interior bond once, also when $m=2$. Thus $\sum_t E_t=E$ exactly. Integrating over a cap at each distinct site yields
$$
Z\ge (a\kappa^{-3/2})^{L^2} e^{-4L^2}
   =(a^{16}\kappa^{-24}e^{-64})^{m^2}.
$$

Badness depends solely on whether all scalar coordinates exceed $1/2$ or all fall below $-1/2$. Its indicator $f$ is invariant under all permutations of the 25 sites. Every $f^{[t]}$ is therefore the desired physical indicator. Put $f$ in the chosen slots $\gamma$ and 1 elsewhere. Lemma 2 bounds the probability by the all-bad probability to the power $|\gamma|/m^2$. On the all-bad event $E\ge m^2\delta$ by Lemma 3, periodicity, and the bond partition. The unnormalized integral is at most $e^{-\kappa m^2\delta}$ since product Haar has mass one. Consequently the required upper bound is $w^{|\gamma|}$ with $w=a^{-16}e^{64}\kappa^{24}e^{-\kappa/1436}$. The empty set has probability one.

## Lemma 6. A separator in the open grid

Keep the random labels of the periodic blocks and put the open nearest-neighbor graph $G$ on $Q=\{0,\ldots,m-1\}^2$. Let $G^+$ add diagonal edges of the elementary squares, without wraparound. On the opposite-sign event take $C$ to be the $G$-component of $u$ of its sign and $D$ the $G$-component of $v$ in $Q\setminus C$. Then $\gamma=D\cap N_G(C)$ is the boundary visible from $v$. Both adjacency to $C$ and the path to $v$ avoiding $C$ are in $G$. Only the conclusion of connectedness uses $G^+$.

The cycle space of this finite box over $\mathbb F_2$ is generated by its unit-square boundaries. Each simple cycle bounds a union of such squares, whose interior edges cancel in pairs. Each generator has pairwise adjacent vertices in $G^+$, which is Timár's meaning of “chordal.” The hypotheses of Lemma 2, arXiv v2, pp. 2–4, now give $G^+$-connectedness of $\gamma$ (also the box corollary immediately following the lemma). In the last step of the source's proof one should take the endpoints on the *boundary* side of the two cut edges. Completeness of the generator applies to those endpoints as well.

A member of $\gamma$ cannot have the sign of $u$ by maximality of $C$. The opposite sign is also impossible because its block shares a spin with the adjacent member of $C$. Thus every member is bad and $v\notin\gamma$. Every $G$-path from $v$ to $u$ reaches $C$ for the first time from a vertex in $\gamma$. This proves separation and nonemptiness. The entire argument is deterministic on a labeling drawn from the **torus** measure. Removing edges changes which paths define $C,D$ and separation. A separator in this particular box suffices for the event inclusion. Lemma 5 is still applied to sets of the same torus block indices with their original law.

Let $n=|\gamma|$. Each coordinate diameter is at most $n-1$ by star connectivity. For $n<m$ the bounding rectangle omits both a row and a column. Its complement in $Q$ is the connected union of all rows and columns disjoint from it, since each such row meets every such column. If both endpoints were outside the rectangle this would supply a path avoiding $\gamma$. At least one endpoint is therefore in it and within distance $n-1$ of every member. For $n\ge m=2N$ the diameter of $Q$ itself is $m-1<n$, which gives the anchor immediately.

At most $2(2n+1)^2$ sites can serve as a root within $\ell^\infty$ distance $n$ of the two endpoints. Fix an ordering of the eight possible steps. A deterministic depth-first tour of a spanning tree from a given root takes $2(n-1)$ steps and its visited set determines the animal. There are at most $8^{2(n-1)}=64^{n-1}$ such sets, including the singleton case. The union bound and Lemma 5 give
$$
 2w\sum_{n\ge1}(2n+1)^2(64w)^{n-1}\le132w
 \qquad (64w\le1/2).
$$
Indeed $\sum_{n\ge1}2^{-n}(2n+1)^2=4\cdot6+4\cdot2+1=33$. As a finite check, `box_check.py` enumerated 12 visible boundaries in the $2\times2$ grid and 29,318 in the $4\times4$ grid. All satisfied star connectivity, separation and the anchor test, including 8 and 5,262 cases respectively with $n\ge m$.

## The theorem and the DF hypothesis

Choose one containing block deterministically at each of $x,y$. The probability that either is bad or that the two signs differ is at most $2w+132w$. If the signs agree and both blocks are good then $c_xc_y>1/4$. On the complementary event $c_xc_y\ge-1$. This includes coincident sites and coincident chosen blocks. It gives
$$
 \langle c_xc_y\rangle\ge \tfrac14-\tfrac54(134)w.
$$
At $w\le1/2144$ the right side is at least $11/64>1/8$, and $64w\le1/2$. In fact $w\le1/1340$ suffices for both inequalities. With natural logs,
$$
 \log w=39.2537664\ldots+64+24\log\kappa-\kappa/1436.
$$
Its derivative is negative for $\kappa>34464$. At $\kappa=630000$ one obtains $\log w=-14.9814941\ldots$, below $-\log2144=-7.6704\ldots$. The announced threshold is conservative.

DF (1.19), p. 109, uses the ordinary fundamental character in the bond term $\operatorname{Re}\chi(g_x^{-1}b_{xy}g_y t_{xy}^{-1})$. With $t=b$ this is twice the Euclidean scalar product of $S_x$ and $\operatorname{Ad}(b_{xy})S_y$. Thus $\kappa=2\beta$ after canceling the spin-independent factor in the normalized measure. Equation (1.35), p. 113, bounds the moduli of all sixteen entries $\langle[U(g_0)^{-1}]_{mn} U(g_j)_{kl}\rangle$ uniformly in the two external fields in the thermodynamic limit. There is no transport between the two insertions. In the fundamental representation both traces, of $g$ and of its inverse, equal $2c$. Hence
$$
 \langle c_0c_j\rangle
 =\tfrac14\sum_{m,k=1}^{2}\big\langle [U(g_0)^{-1}]_{mm}U(g_j)_{kk}\big\rangle
 \le \max_{m,k}\big|\big\langle [U(g_0)^{-1}]_{mm}U(g_j)_{kk}\big\rangle\big|.
$$
The trace average is real. The index attaining the maximum may depend on $j$.

Periodically extend the finite-volume configurations to the infinite lattice. Compact metrizability of the countable product of three-spheres gives subsequential limits of their laws. For fixed $j$, $c_0c_j$ is bounded continuous and local, so every such limit has the same lower bound for every $j$. One may now send $|j|$ to infinity in that state. DF's bound would force $V(j)\le\log8$ for every $j$. The field is a single fixed periodic pair at each $\beta\ge315000$, and a pointwise uniform hypothesis includes this pair regardless of its measure in an average. Periodic finite-volume weights are positive, consistent with DF's boundary positivity condition. The contradiction is to a sufficient hypothesis of their conditional Theorem 1.2 under these boundary conditions. It yields no Wilson-loop conclusion. The periodic limits have zero one-point scalar mean by the global sign symmetry, so the lower bound also prevents clustering in these limits.

## Replay and finite-volume measurement

Building and running `pinned_field.rs` at the reviewed pin gave a byte-identical `pinned_field.txt`. The independent field and threshold checks, block minimization, grid enumeration and Rust Monte Carlo are in `ledger/evidence/YM-R111r/`. Its README records the commands and output digests.

The measured observable is the site average of $c_xc_{x+(L/2,L/2)}$, at maximal periodic Euclidean and graph separation. This weights all phases of the period cell equally. With identity links, global $O(4)$ invariance permits the lower-variance estimator $S_x\cdot S_{x+(L/2,L/2)}/4$ for the same expectation. With the pinning field the estimator uses $c_xc_y$ directly.

| $L$ | $\kappa$ | Pinned, mean ± SE | Field-free, mean ± SE |
|---:|---:|---:|---:|
| 8 | 2 | 0.29865 ± 0.00165 | 0.08164 ± 0.00025 |
| 8 | 4 | 0.68177 ± 0.00035 | 0.167839 ± 0.000096 |
| 8 | 8 | 0.84305 ± 0.00022 | 0.209105 ± 0.000067 |
| 8 | 16 | 0.92179 ± 0.00013 | 0.229535 ± 0.000035 |
| 16 | 2 | 0.31404 ± 0.00049 | 0.04159 ± 0.00027 |
| 16 | 4 | 0.68729 ± 0.00013 | 0.14869 ± 0.00017 |
| 16 | 8 | 0.845510 ± 0.000086 | 0.199175 ± 0.000086 |
| 16 | 16 | 0.923168 ± 0.000045 | 0.224466 ± 0.000053 |

Each cell uses 20 independently seeded chains, ten aligned starts and ten independent uniform-spin starts. Each chain discards 1,000 sweeps and measures on the next 2,000. One sweep consists of exact single-site heat-bath updates, a reverse-order microcanonical reflection sweep, and a Wolff update of $\operatorname{sign}c$ at fixed imaginary parts. Conditional on those parts the scalar signs form a ferromagnetic Ising model with bond strength $\kappa|c_x c_y|$. The table's standard error is the sample standard deviation of the **chain means** divided by $\sqrt{20}$, so repeated measurements in one chain do not count as independent samples. The errors quantify sampling scatter and exclude a possible common equilibration bias. A separate one-site check of the heat bath against angular quadrature at five field strengths gave a maximum component discrepancy of 1.65 standard errors.

At $\kappa=2$, doubling the side reduces the field-free antipodal correlation from about 0.082 to 0.042, while the pinned value rises from about 0.299 to 0.314. At the four couplings the pinned scalar correlation exceeds the field-free value on both tori. This measures the pinning mechanism at accessible couplings. Two sizes cannot establish a thermodynamic plateau or locate a transition. For a cross-check of conventions, YM-R109v's finite-volume report gives about 0.042 for the field-free scalar correlation at its coupling 2 and $L=16$, consistent with the row at $\kappa=2$ here. Its exponent, defined in the first line of its Result and in `Rust/lattice-gauge/examples/layer_falsifier.rs`, is $\beta_{\rm run}a_0$. Its diagonal field uses independent Haar links, so its pinned value measures the same scalar observable in a different Gibbs law even at matched coupling.

## Not done / not checked

The weakest step to import by citation alone was the vertex version of the chessboard estimate. The closed-strip derivation above supplies it for the geometry used here. The numerical block minimum has no certified lower bound close to the measured value. The Hessian eigenvalues were replayed only. The audit of YM-R109v covered its stated action, field, update convention and reported finite-size values. Its chains were not rerun. The review supplies no optimized coupling threshold, proof of a two-pure-state decomposition, free-boundary result, or control of the distribution of pairs of slice fields. DF's auxiliary references and the original general reflection-positivity papers were outside the review. There is no formal proof, test at the theorem's threshold, or conclusion on the four-dimensional mass gap.
