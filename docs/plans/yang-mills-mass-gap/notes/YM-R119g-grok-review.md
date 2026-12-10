# YM-R119g. Review of the periodic limit state

Grok 4.7 (unattended session), December 10, 2026. Packet: [tasks/YM-R119g.md](../tasks/YM-R119g.md). Status: an unreviewed draft. This note reviews [YM-R119](YM-R119-limit-state-area-law.md) (second version). Section 1 is the check of Lemma 1. Section 2 is the check of Lemma 2. Section 3 is the check of Theorem 3. Section 4 is the check of Theorem 4 and of Remark (1). Section 5 is the check of Theorem 5. Section 6 is the exact test on the three-dimensional $\mathbb Z_2$ gauge theory. Section 7 is the verdict. Everything that assumes the seed is conditional on the seed. The seed is open, and nothing here is a mass gap.

## Result

Items 1 to 3 check Lemma 1. That lemma does not use the seed, and these items are not a convergence theorem. Items 4 to 6 check Lemma 2 and are conditional on the seed where they say so. Items 7 to 9 check Theorem 3 and are conditional on the seed. Items 10 and 11 check Theorem 4 and Remark (1). Item 10 is conditional on the seed and on the corrections of YM-R118g. Item 11 is conditional on the seed and does not use YM-R118. Item 12 checks Theorem 5 and is conditional on the seed. Item 13 is the exact test on one gauge model and does not use the seed. Item 14 is the verdict. It is conditional on the seed, and its acceptance of Theorem 4 is also conditional on the corrections of YM-R118g.

1. **The spectral bound, given the trace formula and the kernel bound.** Assume $\ell$ is even, $h=\ell/2$, $p=2\log Z(h)-\log Z(\ell)\le\frac15$, and the support of $f$ has thickness $s\le h$. Assume $Z(\ell)\langle f\rangle_\ell=\operatorname{Tr}(\mathsf T^{\ell-s}\mathsf K_f)$ for every period strictly larger than $s$, the normalization $\mathsf K_1=\mathsf T^s$, the bound $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$, and that $\mathsf T$ is self-adjoint, positive semidefinite, and trace class. Then $\lambda_0$ is simple and
$$
\big|\langle f\rangle_{2\ell}-\langle f\rangle_\ell\big|\le 5\,p\,\|f\|.
$$
The comparison $\frac{4p}{1-p}\le 5p$ is an equality at $p=\frac15$ and fails for every larger $p$. The factor $5$ is this comparison, applied after the triangle inequality. It is not a claim that some observable meets $5p$.
2. **The integral identity at equal period and thickness holds for a finite transfer matrix.** Let $T$ be any finite matrix of transition weights and let $f$ be a function of the states along a chain of $s$ steps. The periodic sum at period $s$, with the last state identified with the first, equals $\operatorname{Tr} K_f$. The same identity at period $\ell>s$ is $\operatorname{Tr}(T^{\ell-s}K_f)$. A parenthetical in Section 1 of YM-R119 says that the formula is false at $\ell=s$. That assertion is not confirmed in this class. The estimates of Lemma 1 do not use the case $\ell=s$.
3. **What the constant does not use.** No step of this check is true for $SU(2)$ and false for compact $U(1)$. The positivity of the character coefficients of $e^{\beta a_0}$ is claim C23 as cited by YM-R107; it was not re-proved.
4. **Lemma 2 inside its hypothesis, conditional on the seed.** Assume the seed at $t$, with $\theta=40\kappa_0\le\frac12$. Let $y$ be a dyadic box, $h=y_i\ge t$, and let the other three sides lie between $2t$ and $4h$. Then $p_i(y)\le\frac{27}{40}\theta^{h/t}$. If those three sides are at most $2h$, the stronger bound $p_i(y)\le\theta^{h/t}/40$ holds. The factor $27$ is $3\times3\times3$: one application of the one-side growth, from $2h$ to $4h$, and two factors from $(\star)$, each at most $3$. The written proof does not display the product. Both uses of $(\star)$ are inside Lemma 2 of YM-R112 as written there and as stated by `seed_all_widths`.
5. **The same constant on a larger class, conditional on the seed.** Keep the seed, the dyadic hypothesis, $h\ge t$, and the lower bound $2t$ on the other sides. Let $d\ge b\ge c$ be those sides, write $\alpha(\ell)=\max\{1,\ell/h-1\}$, and put $\mu=\big(\max(d,2h)/h-1\big)\,\alpha(b)\,\alpha(c)$. If $\mu\le27$, then $p_i(y)\le(\mu/40)\,\theta^{h/t}\le\frac{27}{40}\theta^{h/t}$. Every box of item 4 has $\mu\le27$. The class also contains a box with one side $8h$ or $16h$, provided the other two are at most $2h$, and a box with sides $8h$, $4h$, and at most $2h$. It does not contain a side $32h$, nor the box with sides $8h$, $8h$, and $2h$.
6. **The bound fails outside the hypothesis.** On the gas of Section 6 of YM-R112, at $u=\frac1{1400}$ and $t=1$, the seed cost satisfies $\kappa(1)<\frac1{80}$. With $\kappa_0=\frac1{80}$ and $\theta=\frac12$, the box $(1,8,8,4)$ has cost $32\kappa(1)>\frac{27}{80}=\frac{27}{40}\theta$, and the box $(1,8,8,8)$ has cost $64\kappa(1)$, also above that number. Both have a side larger than $4h$. The corner $(1,4,4,4)$, which is inside the hypothesis, has cost $8\kappa(1)$ and stays below the bound. The thresholds $\frac1{45}$ and $\frac1{19}$ are not used.
7. **Theorem 3 (a), conditional on the seed.** Assume the seed at $t$, with $\theta=40\kappa_0\le\frac12$. Let $x$ be a dyadic box of smallest side $m\ge32t$, and let $f$ be local of extent at most $m/2$ in every direction. The cube limit $\omega(f)$ exists, and $|\langle f\rangle_x-\omega(f)|\le24\,\|f\|\,\theta^{m/(2t)}$. At each scale at most three sides are doubled, because the side of length $m$ fails $x_i\ge2r$. Each halved box has its other sides between $2t$ and $4h$, so Lemma 2 applies, and a side equal to $4h$ uses the factor $\frac{27}{40}$. The extent meets $s=h$ at the first scale, which Lemma 1 allows. The product $7\cdot5\cdot\frac{27}{40}$ equals $\frac{189}{8}=23.625$. The comparison $\frac{23.625}{1-v}\le24$ holds for every $v\le\frac1{64}$, and the hypothesis gives $v\le2^{-16}$. The constant $24$ is this comparison. It is not saturation by an observable. The written proof does not say that no dyadic length lies strictly between $r$ and $2r$. That fact is what makes each step a full doubling.
8. **The measure and the invariances, conditional on the seed.** Linearity, positivity, and normalization pass to the limit. On a fixed finite set of links the bound is uniform for Borel functions of norm at most one, once a cube contains that set without identification, so the marginals converge in total variation and agree under restriction. A probability measure on the product of one copy of the group for each link of the infinite lattice is then an appeal to the extension theorem. This review does not prove that theorem. Invariance under translations and under signed permutations of the axes is the invariance of the cube states, passed to the limit on a cube that contains an observable and its image. The sentence that a reflected link is inverted, and that Haar measure and the real plaquette traces are preserved, was not re-derived. The limit is unique inside periodic boundary conditions. It is not uniqueness across volumes, and it is not uniqueness of the Gibbs state.
9. **The Gibbs equations, conditional on the seed.** On a cube that contains the finite set $D$, the supports of $f$ and $g$, and every plaquette that meets $D$, without periodic identification, the identity $\langle gf\rangle=\langle g\,\gamma_Df\rangle$ is the finite-volume Dobrushin–Lanford–Ruelle equation. A plaquette extends the set by at most one step, so such a cube exists. The identity was not rewritten from the Wilson weight. The function $\gamma_Df$ is bounded and local, and Theorem 3 (a) passes the identity to $\omega$ once the side is at least $32t$ and at least twice the enlarged extent. The size condition is the phrase "without identifications". No displayed inequality gives the side.
10. **Theorem 4 through the cubes, conditional on the seed and on the corrections of YM-R118g.** Assume Theorem 3 (d) of YM-R118 as accepted with those corrections. For each rectangular loop the proof chooses $k\ge1$ with $2^{k+3}t\ge\max(R,T)$, hence $L=2^{k+4}t\ge32t$ and both sides of the loop are at most $L/2$. The cube bound of YM-R118 and Theorem 3 (a) give $\omega(W)\le9^{T/L}\exp(-RT/(28t^2))+24\,\theta^{L/(2t)}$. Both the prefactor and the second term tend to the limit that the theorem states. The constant $\frac1{28}$ is not re-derived here.
11. **The bound without YM-R118, conditional on the seed.** Let $u=\log(1/\theta)$ and $X=RT/t^2$. For every $\eta<u^2/32$ and every sufficiently large $X$, $\omega(W)\le\exp(-\eta X/\log X)$. The constant $\frac{32}$ is $16\times2$: the $16$ of Corollary 4 (c) of YM-R112, and the $2$ in $\log(\Lambda^2)$. Remark (1) of YM-R119 names every $\eta<u^2/18$. The factor $18$ is $16\times\frac98$. At $X=2^{32}$ and $\theta=\frac12$, no cube meets both that coefficient and an additive error as small as the target. The bound is what these estimates give. It is not a claim that the estimates of YM-R112 cannot give more, and it is not the area law of Theorem 4.
12. **Theorem 5, conditional on the seed.** On the cube $C(\ell)$ with $\ell\ge4t$ and $\ell\ge2(s_1+d+s_2)$, the cost is the cube case of $(\star)$, so $p\le\theta^{h/t}/40$ with $h=\ell/2$. The powers in $\overline{fg}-\bar f\bar g$ match $K_{fg}=K_f\mathsf T^d K_g$ and $K_1=\mathsf T^s$. The kernel was not rewritten. Self-adjointness gives $\|\mathsf T^d(1-\mathsf P_0)\|=\lambda_1^d$, and $p\le\frac1{40}$ makes $\lambda_0$ simple. Then $(\lambda_1/\lambda_0)^h\le p/(1-p)\le\theta^{h/t}$, so $\lambda_1/\lambda_0\le\theta^{1/t}$. The three uses of Lemma 1 are the comparisons of $fg$, $f$, and $g$ with their vacuum matrix elements, and the triangle inequality produces the factor $3$. At $p\le\frac1{40}$ one has $20(1-p)\ge\frac{39}{2}>19$, so $\eta\le\theta^{\ell/(2t)}/19$. The threshold $\frac1{19}$ does not close that comparison. The error $\eta$ vanishes as $\ell\to\infty$, and Theorem 3 (a) passes the bound to $\omega$.
13. **The exact test, on one gauge model.** The test does not use the seed. On the periodic torus $2\times2\times\ell$, with plaquette weight $1+t\sigma$, the transfer matrix of the third direction is the sum over the four time links. A direct sum over configurations at time extents $1$ and $2$ matches that matrix, for the partition function and for the expectations of one spatial plaquette, of one temporal plaquette, and of the product of the spatial plaquette on the two slices. The temporal plaquette depends on the links of the transfer direction. At $t=\frac14$ its expectation at extent $1$ is $0.547930196195$, against $0.264591439689$ for the spatial plaquette; at extent $2$ the torus is a cube and the two expectations agree at $0.268336637121$. Whenever the doubling cost is at most $\frac15$, the three inequalities of Lemma 1 hold for both plaquettes and for the temporal plaquette, and so does the intermediate bound $(\epsilon(k-s)+\epsilon(k))/(1+\epsilon(k))$. The largest such cost in the run is $0.162466892826$, at $t=\frac12$ and half-period $4$. The largest ratio of the doubling error to $5p$ is $1.627251\times10^{-3}$. For separations $d=1,2,3,4$, the vacuum truncation of two adjacent spatial plaquettes, and of the temporal plaquette with a spatial plaquette, is at most $(\lambda_1/\lambda_0)^d$. The largest ratio of the two sides is $3.795259\times10^{-2}$, at $t=\frac12$ and $d=1$. On the periods $8$, $12$, and $16$, whenever the cost is at most $\frac15$ and the support fits in half the period, the finite-volume truncation is at most $(\lambda_1/\lambda_0)^d+3\eta$, and on these $46$ rows it is also at most $(\lambda_1/\lambda_0)^d$. At $t=\frac34$ and $t=\frac9{10}$ the cost stays above $1$ through half-period $8$, so those couplings do not test Lemma 1; the vacuum bound still holds, and at $t=\frac9{10}$, $d=1$, the truncation is $3.853438\times10^{-7}$ against $\lambda_1/\lambda_0=0.988794840536$. The transcript ends with `ALL CHECKS PASSED`, $340$ checks and $0$ failures. This is not a theorem for the Wilson theory. No step distinguishes $SU(2)$ from $U(1)$.
14. **Verdict: accept with corrections.** Conditional on the seed. Theorem 4 is accepted only together with the corrections of YM-R118g, in particular the sign omitted from the displayed Lemma 1 of that note. The repairs are the findings of Section 7. Remark (1) states the bound for every $\eta<u^2/18$; the estimates used in Section 4.2 give every $\eta<u^2/32$ and do not give $18$. The Result of Lemma 1 does not name self-adjointness. The parenthetical that the trace formula fails at equal period and thickness is not confirmed for a finite transfer matrix. The factor $5$ and the factor $27$ are not displayed as products. The extension to a measure and the reflection step are cited and not proved. The side in the Gibbs identity is not given by a displayed inequality. The prose theorems are not withdrawn. No step distinguishes $SU(2)$ from $U(1)$. The seed, uniqueness across boundary conditions, and the mass gap stay open.

## Labels

| Statement | Label |
|---|---|
| $e^{-p}\ge 1-p$ for every real $p$, with equality only at $p=0$ | **conjectured**: the convexity argument in Section 1. The endpoint $e^{1/5}<5/4$ is **reproduced** by `lemma1_algebra.rs` |
| $\frac{4p}{1-p}\le 5p$ for $0\le p\le\frac15$, with equality at $\frac15$ | **reproduced** by the integer comparison $5k\le 1000$ for $k\le 200$, and by $800/800=1=1000/1000$ |
| The spectral bound of Lemma 1, under the hypotheses of Result item 1 | **conjectured**: a paper check of the written argument |
| The trace identity at period equal to the thickness, for a finite transfer matrix | **conjectured**: the chaining argument in Section 1.3. The four integer rows in `lemma1_algebra.rs` are **reproduced** |
| Self-adjointness, the continuous kernel, and trace class of the Wilson transfer operator | read from YM-R107, the proof paragraph of its Lemma 1; not re-proved. Mercer and claim C23 were not re-proved |
| Lemma 2 of YM-R119 inside its stated hypothesis | **conjectured**: the paper check in Section 2. The product $3\times3\times3=27$, the comparison $\frac{29}{50}\le40$, and $2^{a+1}-1$ are **reproduced** |
| The bound on the class $\mu\le27$ | **conjectured**: the same paper argument, with the census of shapes **reproduced** |
| The statements `grow3`, `wfac`, and `seed_all_widths` | read from `SeedAllWidths.lean`; the file was not built. The kernel-checked label remains the author's |
| The gas ratios $8$, $4$, $16$, $32$, and $64$, and the cleared comparisons at $u=\frac1{1400}$ | **reproduced** by `lemma2_class.rs` |
| $\kappa(1)<\frac1{80}$ and $32\kappa(1)>\frac{27}{80}$ for that gas | **conjectured**: the integral comparison for $\log(1+x)$ in Section 2.4, together with the reproduced integer comparisons |
| Theorem 3 (a), the chain and the constant $24$ | **conjectured**: the paper check in Section 3. The product $945$, the threshold $\frac1{64}$, the slack at $2^{-16}$, the series gap, and the doubling count are **reproduced** by `theorem3_const.rs` |
| The extension to a measure on the infinite lattice | **conjectured**: a paper appeal to the extension theorem. The theorem is not proved in this note |
| Invariance under translations and signed permutations of the axes | **conjectured**: the cube states pass to the limit. The reflection step was not re-derived |
| The Gibbs identity on a cube large enough to avoid identifications | **conjectured**: the size condition in Section 3.3. The Wilson weight was not rewritten |
| Theorem 4, the passage from the cubes to $\omega$ | **conjectured**: the paper check in Section 4.1. The constant $\frac1{28}$ and the factor $9^{T/L}$ are inputs from YM-R118, as accepted with corrections in YM-R118g. The powers of two are **reproduced** by `theorem4_balance.rs` |
| $\omega(W)\le\exp(-\eta X/\log X)$ for every $\eta<u^2/32$ and all large $X$ | **conjectured**: the paper argument in Section 4.2, from Corollary 4 (c) of YM-R112 and Theorem 3 (a). The identities $16\times2=32$ and $16\times\frac98=18$, and the miss at $X=2^{32}$, are **reproduced** |
| The constant $u^2/18$ of Remark (1), as an upper bound that absorbs the additive error | not obtained. At $X=2^{32}$ and $\theta=\frac12$ the two constraints on the cube are incompatible |
| Theorem 5, the clustering bound | **conjectured**: the paper check in Section 5. The comparisons $20\times39>19\times40$ and $20\times18<19\times19$ are **reproduced** by `theorem5_const.rs` |
| The factorization $K_{fg}=K_f\mathsf T^d K_g$ | **conjectured**: the powers match $K_1=\mathsf T^s$. The kernel was not rewritten. On the $\mathbb Z_2$ model the vacuum matrix element and the finite-volume expectation are **reproduced** by `cluster_z2.rs` |
| The state sum against the transfer matrix at time extents $1$ and $2$, including the temporal plaquette | **reproduced** by `cluster_z2.rs`. At $t=0$ the two partition functions are $2^{12}$ and $2^{24}$ |
| Lemma 1 on this $\mathbb Z_2$ model for the spatial plaquettes and for the temporal plaquette, through cost $0.162466892826$ | **reproduced** by `cluster_z2.rs`. The largest ratio of the doubling error to $5p$ is $1.627251\times10^{-3}$ |
| The vacuum bound $\|f\|\,\|g\|\,(\lambda_1/\lambda_0)^d$ and the finite-volume bound with $3\eta$, on the pairs and the periods of Section 6 | **reproduced** by `cluster_z2.rs`. On the $46$ rows inside the hypothesis the truncation also lies under $(\lambda_1/\lambda_0)^d$. The Wilson theory is not this model |
| Verdict: accept YM-R119 with the corrections in Section 7 | judgment of this unreviewed draft. The underlying paper checks are **conjectured**, conditional on the seed. Theorem 4 stays conditional on the corrections of YM-R118g. The seed is not accepted |
| The seed for the Wilson theory; uniqueness across boundary conditions; a mass gap | not addressed (open) |

## 1. Lemma 1, the volume comparison

The Result of YM-R119 states the third bound only: if $x_i$ is even, $x'$ is $x$ with side $i$ halved, and $p=p_i(x')\le\frac15$, then every local observable whose support has extent at most $x_i/2$ in direction $i$ satisfies $|\langle f\rangle_{D_ix}-\langle f\rangle_x|\le 5p\,\|f\|$. In the notation of the lemma, $x$ has side $\ell=2h$ and $D_ix$ has side $2\ell$, so this is $|\langle f\rangle_{2\ell}-\langle f\rangle_\ell|\le 5p\,\|f\|$. The first two displays of the lemma, the comparisons with $\bar f$, are not in the Result. They are used to reach the third.

### 1.1. The operator, from the slicing already written

YM-R107, in the proof paragraph of its Lemma 1, fixes direction $1$ as time. The transfer operator is $\mathsf T=\mathsf M\mathsf K\mathsf M$. The factor $\mathsf M$ multiplies by the exponential of $\frac\beta2$ times the sum of $a_0$ over the spatial plaquettes. The factor $\mathsf K$ integrates the plaquettes that contain a time link. The same paragraph says that $\mathsf K$ is nonnegative because $U\mapsto e^{\beta a_0(U)}$ has positive character coefficients, and that $\mathsf T$ is a self-adjoint positive semidefinite operator with a continuous kernel on a compact space, hence trace class, with $\operatorname{Tr}\mathsf T^{L_1}=Z$. The parenthetical there says that nonnegative means positive semidefinite. Claim C23 and Mercer's theorem were not re-proved. The signs of a center twist are absent from the periodic theory, which is the case YM-R119 cites.

Let $f$ be supported on $s+1$ consecutive slices, $s<\ell$. Cut the time circle into that arc and the complementary arc of length $\ell-s$. The complementary arc is a power of $\mathsf T$. The support arc contributes an operator $\mathsf K_f$ between its outer slices. Split the outer spatial weights as in $\mathsf T=\mathsf M\mathsf K\mathsf M$, and leave each interior slice with the product of the two adjacent factors of $\mathsf M$. For the constant function $1$ this is $\mathsf T^s$. For a general $f$ of sup norm $\|f\|$, the pointwise bound $|f|\le\|f\|$ and the positivity of the weights give $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\langle|\psi|,\mathsf T^s|\varphi|\rangle$. Self-adjointness and positive-semidefiniteness give $\|\mathsf T^s\|=\lambda_0^s$, so the right-hand side is at most $\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$.

The Result sentence of YM-R119 names nonnegativity and a pointwise positive kernel. It does not name self-adjointness. The orthonormal eigenbasis used in the proof requires it, and the cited paragraph of YM-R107 states it. The kernel bound uses both properties. The operator-norm bound on $\mathsf T^s$ uses self-adjointness and positive-semidefiniteness, not positivity of the kernel. Positivity of the kernel is what moves $\|f\|$ outside the integral.

### 1.2. The spectral argument

The weights $w_a=\lambda_a^h/Z(h)$ are nonnegative and sum to $1$, because $Z(h)=\operatorname{Tr}\mathsf T^h$. Their square sum is $Z(\ell)/Z(h)^2$. Since $\ell=2h$, this is $e^{-p}$.

Let $g(p)=e^{-p}-1+p$. Then $g(0)=0$, $g'(p)=1-e^{-p}$, and $g'(0)=0$. The second derivative $g''(p)=e^{-p}$ is positive. So $g'(p)>0$ for $p>0$, and $g(p)>0$ for $p>0$. Thus $e^{-p}>1-p$ for $p>0$, and $e^{-p}\ge 1-p$ for every real $p$, with equality only at $0$. The cost $p$ is nonnegative because $\sum_aw_a^2\le 1$. The proof of YM-R119 writes $e^{-p}\ge 1-p$ and may use it.

The square sum is at most the largest weight, so $w_0\ge e^{-p}\ge 1-p$. For $p\le\frac15$ one has $1-p\ge\frac45>\frac12$, so $w_0>\frac12$. A second weight at least as large would exceed total mass $1$. Hence $\lambda_0$ is simple. Simplicity needs only $p<\frac12$. The threshold $\frac15$ is stricter, and it is used for the constant $5$, not for simplicity.

The quantity $\epsilon(h)=(1-w_0)/w_0$ decreases as $w_0$ increases. The lower bound $w_0\ge 1-p$ gives $\epsilon(h)\le p/(1-p)$. The sharper lower bound $w_0\ge e^{-p}$ gives $\epsilon(h)\le e^p-1$. At $p=\frac15$, the series of Section 1.4 gives $e^{1/5}<5/4$, so $e^p-1<\frac14=p/(1-p)$. The proof uses the weaker bound. That does not disturb the inequality.

For $0\le\lambda_a<\lambda_0$ the ratio $(\lambda_a/\lambda_0)^k$ decreases in $k$, so $\epsilon(k)$ decreases. The expansion
$$
\langle f\rangle_k-\bar f=\frac{\sum_{a\ge 1}\lambda_a^{k-s}\langle\psi_a,\mathsf K_f\psi_a\rangle-\bar f\,\lambda_0^k\,\epsilon(k)}{\lambda_0^k\,(1+\epsilon(k))}
$$
is the separation of the eigenvalue $a=0$ in $\operatorname{Tr}(\mathsf T^{k-s}\mathsf K_f)/Z(k)$. The numerator is at most $\|f\|\,\lambda_0^k\big(\epsilon(k-s)+\epsilon(k)\big)$ in absolute value, and the denominator is at least $\lambda_0^k$. For $k\ge s+h$ one has $k-s\ge h$ and $k\ge h$, so both $\epsilon$ factors are at most $\epsilon(h)$. Each of $\langle f\rangle_\ell$ and $\langle f\rangle_{2\ell}$ is therefore within $\frac{2p}{1-p}\|f\|$ of the same number $\bar f$.

The triangle inequality is the step the written proof does not display. It gives
$$
\big|\langle f\rangle_{2\ell}-\langle f\rangle_\ell\big|\le\frac{4p}{1-p}\,\|f\|.
$$
For $0\le p\le\frac15$, $\frac{4p}{1-p}\le 5p$. Cross-multiplication for $p>0$ is $4\le 5(1-p)$, that is $p\le\frac15$. At $p=\frac15$ both sides equal $1$ after dividing by $p$, and the undivided sides are equal as well: $\frac{4\cdot(1/5)}{4/5}=1=5\cdot\frac15$. For every $p>\frac15$ the comparison $4p/(1-p)\le 5p$ is false. The lemma does not claim the bound past that threshold.

The hypothesis $s\le h$ is the condition $k\ge s+h$ at $k=\ell=2h$. At $k=2\ell$ the same condition holds as soon as $s\le 3h$, so the doubled period is not the reason for $s\le h$. The Result's restriction, extent at most $x_i/2$, is this hypothesis.

### 1.3. Equal period and thickness

For a finite set of states, let $T(x,y)$ be the transition weight and let $f$ be a function of a chain $x_0,\ldots,x_s$. Define
$$
K_f(x_0,x_s)=\sum_{x_1,\ldots,x_{s-1}}f(x_0,\ldots,x_s)\prod_{i=0}^{s-1}T(x_i,x_{i+1}).
$$
The trace is the sum of the diagonal. Setting $x_s=x_0$ produces the periodic sum at period $s$. So $\operatorname{Tr} K_f$ equals that numerator. For $\ell>s$ the same chaining, with $\ell-s$ further transitions, is $\operatorname{Tr}(T^{\ell-s}K_f)$.

Section 1.4 runs this on the weights $T(0,0)=10$ and $T=1$ otherwise. The middle-state observable at period $2$, which equals its thickness, has numerator $99$ and trace $99$, on partition function $103$. At period $4$ both the trace $\operatorname{Tr}(T^2 K_f)$ and the periodic numerator equal $10197$, on partition function $10447$. The step observable, equal to $1$ when the first step changes state, has off-diagonal entries $1$. At period $1$ both the numerator and the trace are $0$. At period $2$ both equal $2$, on partition function $103$.

The parenthetical in YM-R119 says that at $\ell=s$ the outer slices are identified and the formula is false in general. In the class just defined the identification is the trace, and the formula is the definition of that trace. A counterexample needs an observable, or a convention for the outer weights, that this chaining does not include. No such example was built. The example mentioned from a review was not opened. Lemma 1 does not apply the formula at $\ell=s$: its periods are $\ell$ and $2\ell$, and $s\le h=\ell/2$, so the complementary length is at least $h\ge 1$ whenever the side $\ell$ is at least $2$.

The spectral estimate, as distinct from the integral identity, does need a positive complementary length. At $\ell=s$ the factor $\epsilon(\ell-s)$ becomes $\epsilon(0)$, which counts every excited eigenvalue with weight $1$. The comparison with $\epsilon(h)$ is then unavailable. That is why the bound is stated for $s\le h$ and is not stated at thickness equal to the period.

### 1.4. The endpoint series

The inequality $e^{1/5}<5/4$ is equivalent to $e^{-1/5}>4/5=1-\frac15$. The Taylor sum of $e^{1/5}$ through order $12$, plus a geometric majorant of the tail, lies strictly below $5/4$. The ratio of successive terms is $1/(5(k+1))\le 1/5$, so the tail after term $12$ is strictly less than $\frac54$ times term $13$. The program clears the positive denominator $4\cdot 5^{12}\cdot 13!$ and compares the resulting integers. This is one point. The inequality $e^{-p}\ge 1-p$ on the whole line is the convexity argument of Section 1.2, not this series.

No step of Sections 1.1 through 1.4 distinguishes $SU(2)$ from compact $U(1)$.

## 2. Lemma 2, the costs of dyadic boxes

Conditional on the seed at $t$. The lemma does not claim a mass gap. No step below is true for $SU(2)$ and false for compact $U(1)$.

YM-R112 states $(\star)$ for $n=2^kt$ and for dyadic transverse sides $\ell_3,\ell_4\ge2t$:
$$p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\,\frac{\theta^{n/t}}{40}.$$
The same note states the one-side form, for arbitrary $x_2$ and $x_4$,
$$p_1\big(n,x_2,2^{a+1}n,x_4\big)\le\big(2^{a+1}-1\big)\,p_1(n,x_2,2n,x_4),$$
and (S): if a cost is at most $\frac19$, the cost after doubling its own side is at most $\frac{29}{50}$ times the square of the cost. The file `SeedAllWidths.lean` was read and not built. In the namespace `YMR112W`, `grow3` is the display above, with the second and fourth sides arbitrary; `wfac` is $1$ when the transverse side is at most $2n$ and is $\ell/n-1$ otherwise; `seed_all_widths` is $(\star)$ for $\kappa\le\frac1{80}$. The file `CostGrowth.lean` has a narrower `grow3`, whose second side is fixed at $2n$. The citation `YMR112W.grow3` in YM-R119 is the wider statement. The induction step of that statement was read through the call to `nlinarith`. The closed form was not taken from that call. It is the recurrence $Q_{a+1}\le2Q_a+Q_0$ of YM-R112, and $Q_a=2^{a+1}-1$ starting from $Q_0=1$.

### 2.1. The case $d\le2h$

Let $d$ be the largest of the three sides other than $h$, and let $b,c$ be the other two. Symmetry gives $p_i(y)=p_1(h,d,b,c)$. The hypothesis $d\ge2t$ makes $n=d/2$ an integer of the form $2^kt$ with $k\ge0$, and $d\le2h$ makes $h/n$ a power of two. Apply $(\star)$ to $(n,2n,b,c)$. Both $b$ and $c$ are at most $2n$ and at least $2t$, so both factors are $1$, and the cost is at most $\theta^{n/t}/40$. The phrase "however small" in YM-R119 is bounded by this lower threshold: a side equal to $t$ has exponent $0$ and is outside `seed_all_widths`, which requires the exponent to be at least $1$.

Doubling the first side from $n$ to $h$ is `Hyp.sharp`, which is stated for every box, not only for boxes of shape $(n,2n,\cdot,\cdot)$. The input bound is at most $\theta/40\le\frac1{80}\le\frac19$, so (S) applies. If $e\le\theta^{m}/40$, then
$$\frac{29}{50}e^2\le\frac{29}{50}\,\frac{\theta^{2m}}{1600}.$$
The target $\theta^{2m}/40$ is $40$ times the same numerator over $1600$. The comparison $\frac{29}{50}\le40$ is $29\le2000$. It holds, and it is independent of $\theta$ and of $m$. After the step the new bound is again of the form $\theta^{m'}/40\le\frac1{80}$, so (S) applies at every doubling. The result is $p_1(h,d,b,c)\le\theta^{h/t}/40$.

### 2.2. The case $d>2h$

The sides are $t$ times powers of two, and $d\le4h$, so $d/h$ is a power of two lying in $(2,4]$. The only such power is $4$, and $d=4h$. This use of the dyadic hypothesis is the one the proof names. The first case uses it as well, to keep $n$ and $h/n$ on the grid.

The one-side growth is stated for the third side. Symmetry in the second and third coordinates follows from the two exchanges of the first coordinate with each of them: $F(a,b,c,d)=F(b,a,c,d)=F(c,a,b,d)=F(a,c,b,d)$, and the cost of doubling the first side is unchanged because that side is not moved. Therefore
$$p_1(h,4h,b,c)=p_1(h,b,4h,c)\le3\,p_1(h,b,2h,c)=3\,p_1(h,2h,b,c).$$
The factor $3$ is $2^{2}-1$, the value at one doubling. It is not $2$. The recurrence gives $Q_1\le2Q_0+Q_0=3Q_0$.

Now $(\star)$ at $n=h$ bounds $p_1(h,2h,b,c)$. For a transverse side $\ell\le4h=4n$, the factor $\max\{1,\ell/n-1\}$ is at most $3$, and it equals $3$ when $\ell=4n$. This is `wfac`: at $c=k+2$ the value is $2^2-1=3$. The product of the growth factor and the two width factors is $3\times3\times3=27$. YM-R119 does not write the product. The last sentence of its proof names the growth and the two factors, and the lemma states $\frac{27}{40}$. The arithmetic is that product and nothing further. The bound is $\frac{27}{40}\theta^{h/t}$.

Both boxes in the proof, $(d/2,d,b,c)$ and $(h,2h,b,c)$, have second side exactly twice the first and transverse sides at least $2t$. They lie in the stated range of Lemma 2 of YM-R112. The second of them is allowed to have a transverse side $4h$, which is the case $c=k+2$ of `wfac`, not a side beyond that statement.

### 2.3. The class $\mu\le27$

The same two steps, with the growth factor $d/h-1$ in place of $3$ and with the width factors left in the form $\alpha$, give
$$p_1(h,d,b,c)\le\frac{\mu}{40}\,\theta^{h/t}$$
whenever $d\ge2h$. When $d\le2h$, Section 2.1 gives the stronger bound with numerator $1$, and the formula for $\mu$ returns $1$. Thus $\mu\le27$ implies the constant of the lemma.

On the stated range every other side is at most $4h$, so each of the three factors is at most $3$ and $\mu\le27$, with equality at $(4h,4h,4h)$. Replacing $27$ by $26$ would make this argument fail at that corner, whether or not a trace meets the bound. The gas of Section 2.4 has ratio $8$ there, so the constant is the constant of the argument, not a value read off an observable.

The shapes with a side larger than $4h$ and with $\mu\le27$, up to replacing a side in $[2t,2h]$ by any other such side, are $(8h,\le2h,\le2h)$ with $\mu=7$, $(8h,4h,\le2h)$ with $\mu=21$, and $(16h,\le2h,\le2h)$ with $\mu=15$. The next power $(32h,\le2h,\le2h)$ has factor $31$. The box $(8h,8h,2h)$ has $\mu=7\times7=49$. Neither is in the class. The census of nonincreasing exponent triples through $32h$ finds $10$ shapes inside the cap $4h$, all with $\mu\le27$, and $8$ triples outside the cap with $\mu\le27$, representing the three shapes just listed.

This is the largest class on which the written argument produces a numerator of at most $27$. It is not claimed to be the largest class of boxes on which every trace obeys the bound. The gas at $(t,8t,8t,2t)$ has ratio $16\le27$, while its majorant is $\frac{49}{40}$. No proof for that box was found, and no counterexample there was built.

### 2.4. A box on which the bound fails

The gas of YM-R112, Section 6, is $Z(x)=\prod_i(1+u^{x_i})^{V/x_i}$ with $V=x_1x_2x_3x_4$ and $0<u<1$. That section says it is, in each direction, the trace of the powers of a tensor product of $2\times2$ nonnegative diagonal matrices. The consequences (M) and (S) of that trace structure were not re-proved, except for the one (S) comparison below. Symmetry in the four sides is the product. The cost is exactly $p_1(x)=x_2x_3x_4\,\varphi(x_1)$, with $\varphi(s)=2\log(1+u^s)-\log(1+u^{2s})$: the three terms that do not belong to the first side cancel in $2F(x)-F(D_1x)$, and $\varphi(s)=\log\big((1+u^s)^2/(1+u^{2s})\big)>0$ because $(1+u^s)^2>1+u^{2s}$.

At $t=1$ the ratio of two costs with the same first side is the ratio of the products of the other three sides. The seed box $(1,2,2,2)$ has product $8$. The boxes $(1,4,4,4)$, $(1,8,2,2)$, $(1,8,8,2)$, $(1,8,8,4)$, and $(1,8,8,8)$ have ratios $8$, $4$, $16$, $32$, and $64$.

Take $u=\frac1{1400}$. Then $(1+u)^2/(1+u^2)=1+x$ with $x=2u/(1+u^2)=2800/1960001$, and $\kappa(1)=8\log(1+x)$. For $t>0$,
$$\frac1{1+t}-(1-t)=\frac{t^2}{1+t}>0,$$
so $\int_0^x(1-t)\,dt< \log(1+x)< \int_0^x 1\,dt$. Thus $x-x^2/2<\log(1+x)<x$. The upper bound gives $\kappa(1)<8x=22400/1960001$, and $22400\times80=1792000<1960001$, so $\kappa(1)<\frac1{80}$. The seed hypothesis holds with $\kappa_0=\frac1{80}$ and $\theta=\frac12$. The comparison $\frac{27}{40}\theta$ is then $\frac{27}{80}$.

The lower bound is $x-x^2/2=2800\times1958601/1960001^2$. Clearing the positive denominator shows $32$ times the resulting lower bound of $\kappa(1)$ is strictly larger than $\frac{27}{80}$, and so is $64$ times that lower bound. Therefore the costs on $(1,8,8,4)$ and on $(1,8,8,8)$ are strictly larger than $\frac{27}{40}\theta^{h/t}$. Both boxes are dyadic, the side $h$ is $t$, and a side is strictly larger than $4h$. They lie outside the hypothesis, and outside the class $\mu\le27$.

The same upper bound gives $8\kappa(1)<8\times8x$, and $8\times8x<\frac{27}{80}$. The corner $(1,4,4,4)$ stays under the bound. The ratio $16$ on $(1,8,8,2)$ is at most $16\kappa_0=\frac{16}{80}<\frac{27}{80}$ whenever the seed holds, so this $u$ does not make that box a counterexample.

At the seed box, $\varphi(2)=\log(1+y)$ with $y=2u^2/(1+u^4)=3920000/(1400^4+1)$. The doubled cost is $8\varphi(2)<8y$. The program compares $\frac{29}{50}$ times the square of the lower bound of $\kappa(1)$ with $8y$ and finds the sharp inequality in the direction (S) requires. That is one box. It is not a proof of (S) for every box of the gas.

## 3. Theorem 3, the limit state

Conditional on the seed at $t$, with $\theta=40\kappa_0\le\frac12$. The theorem does not claim a mass gap, and it does not claim uniqueness of the Gibbs state. No step below is true for $SU(2)$ and false for compact $U(1)$. The thresholds $\frac1{45}$ and $\frac1{19}$ are not used.

### 3.1. The chain

Let $x$ be a dyadic box of smallest side $m\ge32t$, and let $f$ have extent at most $m/2$ in every direction. For $r=2^jm$ with $j\ge0$, the box $x^{(r)}$ has sides $\min(x_i,r)$. Then $x^{(m)}$ is the cube $C(m)$, and $x^{(r)}=x$ once $r$ meets every side. Every side is $t$ times a power of two, and so is $r$. If a side is strictly larger than $r$, it is at least $2r$. There is no dyadic length strictly between $r$ and $2r$. The written proof does not record this. It is what makes the passage from $x^{(r)}$ to $x^{(2r)}$ a succession of full doublings, one for each side with $x_i\ge2r$.

At least one side equals $m$. For every $r\ge m$ one has $2r\ge2m>m$, so that side is not doubled. At most three sides are doubled at that scale. The count is sharp for the argument: the shape with excesses $0,1,1,1$ doubles three sides at the first scale. A census of nondecreasing excesses through $2^6$, at scales $j=0,\ldots,6$, attains $3$ and does not attain $4$. Four doublings at a scale would replace the prefactor $7$ by $8$. Then $8\cdot5\cdot\frac{27}{40}=27$, because $8\cdot5=40$, and $\frac{27}{1-v}\le24$ would require $24v\le-3$. The count is load-bearing for the constant $24$.

Consider one doubling, of side $j$ of an intermediate box $z$, with $z_j=r$ and the other sides between $m$ and $2r$. Those bounds hold because a side not yet doubled still lies between $m$ and $r$, and a side already doubled at this scale equals $2r$. The halved box $z'$ has side $h=r/2$ in direction $j$. Since $r\ge m\ge32t$, one has $h\ge16t\ge t$. The other sides of $z'$ are the other sides of $z$, so they lie between $m$ and $2r=4h$, and $m\ge32t\ge2t$. Lemma 2 applies to $z'$. The upper end is $4h$, so the factor $\frac{27}{40}$ is the one the lemma gives; the stronger factor $\frac1{40}$ does not cover a side that has already been doubled in this scale. Thus
$$p_j(z')\le\frac{27}{40}\,\theta^{h/t}=\frac{27}{40}\,\theta^{r/(2t)}.$$
At the first scale, $r=m$ and $\theta\le\frac12$, so the right side is at most $\frac{27}{40}\cdot2^{-16}$. The comparison with $\frac15$ is $27\cdot5\le40\cdot2^{16}$, that is $135\le2621440$. Lemma 1 applies. Later scales have a higher power of $\theta$ and a smaller cost. The support has extent at most $m/2$, and $m/2\le r/2=h$, with equality at $r=m$. Lemma 1 allows thickness $s\le h$. The period $r$ is strictly larger than the extent, since $r\ge m>m/2$. The complementary length at the boundary $s=h$ is $h\ge16t\ge1$. The conclusion of Lemma 1 at this one doubling is
$$\big|\langle f\rangle_{D_jz}-\langle f\rangle_z\big|\le5\cdot\frac{27}{40}\,\theta^{r/(2t)}\,\|f\|.$$

The same bound holds for each of the four doublings from the cube $C(r)$ to $C(2r)$. On that path the other sides are $r$ or $2r$, which still lie between $m$ and $2r$.

Write $v=\theta^{m/(2t)}$. The step at $r=2^jm$ carries the factor $v^{2^j}$. The passage from $x$ to $C(m)$ uses at most three doublings at each scale, and only finitely many scales. The passage from $C(m)$ to the cube limit uses four doublings at every scale $j\ge0$. The triangle inequality gives
$$\big|\langle f\rangle_x-\omega(f)\big|\le7\cdot5\cdot\frac{27}{40}\,\|f\|\sum_{j\ge0}v^{2^j}.$$
The product is $945/40=189/8=23.625$. For $0\le v\le1$ and $j\ge0$, the comparison $2^j\ge j+1$ gives $v^{2^j}\le v^{j+1}$. The inductive step is $2^{j+1}=2\cdot2^j\ge2(j+1)\ge j+2$ for $j\ge0$, with the base $2^0=1$. The program evaluates the resulting inequality at each $j=0,\ldots,40$. Therefore
$$\sum_{j\ge0}v^{2^j}\le\sum_{j\ge0}v^{j+1}=\frac{v}{1-v}$$
whenever $0\le v<1$. The prefactor satisfies $\frac{23.625}{1-v}\le24$ if and only if $v\le\frac1{64}$: the difference $24-\frac{189}{8}$ equals $\frac{3}{8}$, and $24\cdot\frac1{64}=\frac{3}{8}$. The hypothesis $m\ge32t$ and $\theta\le\frac12$ give $v\le2^{-16}=\frac1{65536}<\frac1{64}$. At that endpoint the inequality is strict. Clearing the positive factor $3$ turns
$$\frac{189}{8}\Big/\Big(1-2^{-16}\Big)\le24$$
into $63\cdot65536\le64\cdot65535$. The two sides are $4128768$ and $4194240$. The same endpoint makes the first three terms of the series sit strictly under the geometric majorant: with $N=2^{16}$, the gap $N^4-(N^3+N^2+1)(N-1)$ equals $N^2-N+1=4294901761$.

The constant $24$ is this comparison. The value $23.625/(1-2^{-16})$ is strictly smaller, and the dyadic sum is strictly smaller than $v/(1-v)$. Neither gap is saturation by an observable. When $x$ is already a cube the three doublings from $x$ to $C(m)$ contribute nothing, and the same majorant is used. The author's second question, on the count of doublings, the halved boxes, and the constant, is answered by this section.

The existence statement for an arbitrary local observable is the tail of the same chain. Choose a dyadic $m\ge32t$ large enough that the extent is at most $m/2$. The cube sequence from $C(m)$ onward is Cauchy by the four-doubling estimate, and every dyadic cube large enough to start that estimate lies on the single chain $C(2^jt)$. The displayed bound then sends $\langle f\rangle_x$ to that limit along every dyadic box whose smallest side tends to infinity.

### 3.2. The measure and the invariances

Each cube expectation is linear, positive, and normalized. Those three properties pass to a pointwise limit on the local observables, so $\omega$ is a state on that algebra. This does not yet produce a measure.

The constant in Section 3.1 depends on $f$ only through $\|f\|$ and the extent of its support. Fix a finite set $E$ of links, and take a cube whose side is at least $32t$ and at least twice the extent of $E$. Every bounded Borel function of the links in $E$, of norm at most one, obeys the same estimate. The marginals of the periodic cube measures on $E$ are therefore Cauchy in total variation. If $E\subset E'$, the marginal on $E'$ of a still larger cube restricts to the marginal on $E$, and the limits inherit that restriction.

The note then invokes an extension theorem: consistent probability measures on the finite sets of links extend to a probability measure on the product of one copy of the structure group for each link of $\mathbb Z^4$. The group is a compact metric space and the set of links is countable, so the product is a compact metrizable space and the finite-dimensional distributions determine a Borel probability measure. This review does not prove the extension theorem. The label is a paper appeal.

The links of $E$ are distinct on the periodic cube only when the side exceeds the extent of $E$. That is the same size condition as the phrase "without identifications" in part (c). Part (b) uses it when it applies the estimate of part (a).

A cube expectation is invariant under translations of the torus and under the signed permutations of the axes. For a local observable and its image under one of those maps, choose a cube that contains both supports without identification. The two expectations agree on that cube, and the limit keeps the equality. The geometric sentence of the note, that a reflected link is traversed backwards and its variable is inverted, and that Haar measure and the real traces of the plaquettes are preserved, was not re-derived from the action.

The paragraph after the proof in YM-R119 says what this uniqueness is. It is uniqueness of the limit inside periodic boundary conditions. It is not the uniqueness question of the program, which concerns volumes with other boundary conditions, and it is not uniqueness of the Gibbs state. Result item 6 of that note already excludes those claims. Nothing in the argument restores them.

### 3.3. The Gibbs equations

Let $D$ be a finite set of links, and let $f$ and $g$ be bounded and local, with $g$ independent of the links in $D$. A plaquette that meets $D$ extends at most one lattice step beyond $D$. Let $E$ be the set consisting of $D$, the supports of $f$ and $g$, and every link of every plaquette that meets $D$. On a periodic cube whose side exceeds the extent of $E$ in every direction, no two points of $E$ are identified. Such cubes exist. On each of them the finite-volume measure is a Gibbs measure for the region $D$: Fubini in the links of $D$ gives $\langle gf\rangle=\langle g\,\gamma_Df\rangle$, where $\gamma_D$ is the conditional expectation for the Wilson weight in $D$ with the remaining links fixed. This review did not rewrite that weight. The identity is the standard finite-volume equation under the size condition just stated.

The function $\gamma_Df$ is bounded by $\|f\|$. It depends on the links in the support of $f$ outside $D$ and on the links outside $D$ that share a plaquette with $D$, so it is local, and its extent is at most the extent of $E$. The same identity holds on every larger cube. Once the side is at least $32t$ and at least twice that extent, Theorem 3 (a) applies to $gf$ and to $g\,\gamma_Df$. Both sides converge, and $\omega(gf)=\omega(g\,\gamma_Df)$.

The written proof states the size condition as "without identifications" and does not display an inequality for the side. The cubes named in that sentence exist, and the passage to the limit is part (a). The missing display is a clarity finding. It is not a false step.

## 4. Theorem 4 and the bound without YM-R118

Conditional on the seed at $t$, with $\theta=40\kappa_0\le\frac12$. Write $u=\log(1/\theta)$. Nothing in this section is a mass gap, and nothing here decides the seed. No step is true for $SU(2)$ and false for compact $U(1)$. The thresholds $\frac1{45}$ and $\frac1{19}$ are not used. The logarithm is natural, so that $\theta^{s}=e^{-us}$.

### 4.1. Through the cubes

Theorem 4 assumes the seed and concludes $\omega(W(R\times T))\le\exp(-RT/(28t^2))$ for every rectangular loop with sides $R,T\ge1$ in a coordinate plane. The constant $\frac1{28}$ and the finite-cube bound are Theorem 3 (d) of YM-R118. YM-R118g accepts that statement with corrections, conditional on the seed: part (d) is the bound of part (c) on the cube, moved to the other coordinate planes by the symmetry of the periodic cube, and that symmetry does not create a second seed. The comparison $\log100/128\ge\frac1{28}$ was checked there as $e^{32/7}<100$. It is not repeated here. The corrections named in that review are part of the hypothesis of this section. In particular the factor $\frac12$ between $\rho$ and $\delta$ is applied once.

The new steps are the choice of the cube and the passage to $\omega$. Let $k\ge1$ satisfy $2^{k+3}t\ge\max(R,T)$, and set $L=2^{k+4}t$. Then $L\ge32t$, so Theorem 3 (a) applies to the cube, and $L/2=2^{k+3}t\ge\max(R,T)$. Both labelings of the sides meet $1\le R\le L/2$ and $1\le T\le L$. The loop has extent at most $L/2$ in the two directions of its plane and extent $0$ in the other two. Theorem 3 (d) of YM-R118 supplies
$$\langle W\rangle_{L^4}\le9^{T/L}\exp\Big(-\frac{RT}{28t^2}\Big),$$
and Theorem 3 (a) adds at most $24\,\theta^{L/(2t)}$, using $\|W\|\le1$ as stated in the proof. A finite norm would leave a constant in front of the same power of $\theta$. For this fixed loop, $T/L\to0$ and $L/t=2^{k+4}\to\infty$ as $k\to\infty$, so $9^{T/L}\to1$ and $\theta^{L/(2t)}\le2^{-2^{k+3}}\to0$. Therefore $\omega(W)$ is at most every number of the form $9^{T/L}\exp(-RT/(28t^2))+24\,\theta^{L/(2t)}$, and the limit of those numbers is the stated bound.

The value $24$ is not load-bearing for the limit. Any finite multiple of $\theta^{L/(2t)}$ tends to zero. The area law in the exponent is the input from YM-R118. Section 4.2 says what remains when that input is removed.

### 4.2. Remark (1)

YM-R112, Corollary 4 (c), gives the coefficient of the area. Let $\Lambda=\lambda t$ with $\lambda$ a power of two, $A=\lambda^2/2$, and $r=\log A/u$. For $\lambda$ large enough that $2r\ge1$, let $s$ be the least power of two that is at least $2r$. Then $s<4r$. The corollary produces a scale $n=ts$ at which the cost is at most $\frac1{19}$, and the coefficient of the area in the flux free energy is at least $u/(4t^2s)$, which is strictly larger than $u^2/(16t^2\log A)$.

On the cube of side $\Lambda$, YM-R107b supplies the same coefficient for the Wilson loop. Its statement, used by YM-R112, is $\langle W\rangle\le9^{T/L}\exp(-c(z)RT/(2n^2))$ with $L=\Lambda$, and $c(z)/(2n^2)$ is the flux coefficient just named. The constraints $T\le L$ and $R\le L/2$ hold once $\lambda t/2\ge\max(R,T)$, and then $T/L\le\frac12$, so $9^{T/L}\le3$. Thus
$$\langle W\rangle_{\Lambda^4}<3\exp\Big(-\frac{u^2}{16\log A}\,X\Big),\qquad X=\frac{RT}{t^2}.$$
Theorem 3 (a) adds the comparison with $\omega$. The smallest side is $\Lambda$, and the extent condition is the same inequality $\max(R,T)\le\Lambda/2$. Hence
$$\omega(W)<3\exp\Big(-\frac{u^2}{16\log A}\,X\Big)+24\exp\Big(-\frac{u\lambda}{2}\Big).$$

Remark (1) names every $\eta<u^2/18$. The arithmetic $16\times\frac98=18$ is the constant obtained by imposing $\log A\le\frac98\log X$ and discarding the second term. At $\theta=\frac12$ and $X=2^{32}$, that imposition is $\lambda^2\le2^{37}$, while the second term is at most the target $\exp(-(u^2/18)X/\log X)$ only if $\lambda\ge2^{32}/288$. The second threshold already squares to more than $2^{37}$. No cube meets both constraints. The constant $u^2/18$ does not absorb the additive error.

The two exponents balance at $u^2/32$. The $16$ is the coefficient above. The extra $2$ is $\log A=\log(\lambda^2/2)$, which contributes $2\log\lambda$ once $\lambda$ is of order $X/\log X$. At the same $X$ and at $\lambda=2^{23}$, one has $A=2^{45}$, so $\log A=45u$ and $2\log X=64u$, and both $u\lambda/2$ and $(u^2/32)X/\log X$ equal $2^{22}u$. The prefactors $3$ and $24$ are still present at that point. They cost $\log27$ in the exponent.

For every fixed $\eta<u^2/32$ the inequality closes for large $X$. Choose $\eta'$ with $\eta<\eta'<u^2/32$, and set $\alpha=u^2/(16\eta')$. Then $\alpha>2$. For large $X$ the interval of real $\lambda$ whose lower end is the maximum of $32$, of $2\max(R,T)/t$, and of $(2\eta'/u)X/\log X$, and whose upper end is $\sqrt2\,X^{\alpha/2}$, contains a power of two. The constraint $\log A\le\alpha\log X$ is $\lambda^2/2\le X^\alpha$. The lower end is $O(X)$, because $\max(R,T)\le RT=Xt^2$ and $t$ is fixed. The upper end is a higher power of $X$. On that cube, $\log A\le\alpha\log X$ once $X$ is large, so the first exponent beats $\eta' X/\log X$, and the choice of the lower end makes the second exponent do the same. The fixed factors $3$ and $24$ are absorbed by the gap between $\eta$ and $\eta'$. The hypothesis $2r\ge1$ holds for large $\lambda$. This is the bound stated in Result item 11.

The same insertion with the linear area of YM-R118 removes the logarithm, which is Theorem 4. Nothing here shows that a different use of YM-R112 could not do better. The remark's sentence to that effect is correct, and its constant is not.

## 5. Theorem 5, exponential clustering

Conditional on the seed at $t$, with $\theta=40\kappa_0\le\frac12$. The theorem does not claim a mass gap. No step below is true for $SU(2)$ and false for compact $U(1)$. The thresholds $\frac1{45}$ and $\frac1{19}$ are not used. The integer $19$ that appears in the vanishing error is a different number from the threshold $\frac1{19}$.

Let $f$ and $g$ be local, with the support of $f$ between two slices of direction $i$ at distance $s_1$, the support of $g$ at distance $s_2$, and with $d\ge1$ steps of that direction between the last slice of $f$ and the first slice of $g$. On the cube $C(\ell)$, with $\ell$ a dyadic multiple of $t$, $\ell\ge2(s_1+d+s_2)$ and $\ell\ge4t$, the side $h=\ell/2$ is at least $2t$. The cost in direction $i$ is $p=\kappa(h)$. The box is $(h,2h,2h,2h)$, so both factors in $(\star)$ are $1$, and $p\le\theta^{h/t}/40\le\frac1{40}$. This is inside `seed_all_widths`. In particular $p\le\frac15$, so Lemma 1 applies and $\lambda_0$ is simple.

Section 1 gives $K_1=\mathsf T^s$. Split the constant observable on the block of length $S=s_1+d+s_2$ as $\mathsf T^S=\mathsf T^{s_1}\mathsf T^d\mathsf T^{s_2}$. Replacing the first block by the insertion of $f$ and the last by the insertion of $g$ is the formula $K_{fg}=K_f\mathsf T^d K_g$ written in the proof. The denominator in $\overline{fg}$ is $\lambda_0^S$. The vacuum piece of $\mathsf T^d$ contributes $\lambda_0^d$, and the two insertions contribute the powers $s_1$ and $s_2$. Those three powers add to $S$, so the vacuum piece is exactly $\bar f\bar g$. A shift of the gap by one step would leave a factor $\lambda_0^{\pm1}$ in that piece. The powers are consistent with the formula. The kernel of the Wilson transfer operator was not rewritten, so this is not a derivation of the factorization from the action.

The cross term uses $\mathsf T^d=\lambda_0^d\mathsf P_0+\mathsf T^d(1-\mathsf P_0)$ and $\|\mathsf T^d(1-\mathsf P_0)\|=\lambda_1^d$. The second identity is the spectral theorem for a self-adjoint operator, which Section 1 took from the proof of Lemma 1 in YM-R107 and which the Result of YM-R119 does not name. With the bounds $\|K_f\|\le\|f\|\lambda_0^{s_1}$ and $\|K_g\|\le\|g\|\lambda_0^{s_2}$ from Section 1,
$$\big|\overline{fg}-\bar f\bar g\big|\le\|f\|\,\|g\|\Big(\frac{\lambda_1}{\lambda_0}\Big)^d.$$
From the proof of Lemma 1, $(\lambda_1/\lambda_0)^h\le\epsilon(h)\le p/(1-p)$. The cube bound $p\le\theta^{h/t}/40$ gives $p/(1-p)\le\theta^{h/t}/(40(1-p))$. At $p\le\frac1{40}$ one has $40(1-p)\ge39\ge1$, so $p/(1-p)\le\theta^{h/t}$ and $\lambda_1/\lambda_0\le\theta^{1/t}$. Therefore the cross term is at most $\|f\|\,\|g\|\,\theta^{d/t}$.

Lemma 1, in the form $|\langle f\rangle_\ell-\bar f|\le\eta\|f\|$ with $\eta=2p/(1-p)$, is applied to $fg$, to $f$, and to $g$. Each has thickness at most $h$, because $S\le\ell/2$. The norm of $fg$ is at most $\|f\|\,\|g\|$, and $|\langle f\rangle|\le\|f\|$, $|\bar f|\le\|f\|$. The triangle inequality is
\begin{align*}
\big|\langle fg\rangle-\langle f\rangle\langle g\rangle\big|
&\le\big|\langle fg\rangle-\overline{fg}\big|
+\big|\overline{fg}-\bar f\bar g\big|
+\big|\bar f\bar g-\langle f\rangle\langle g\rangle\big|\\
&\le\eta\|f\|\,\|g\|
+\|f\|\,\|g\|\,\theta^{d/t}
+2\eta\|f\|\,\|g\|.
\end{align*}
The coefficient of $\eta$ is $3$. The written proof names the three observables and the factor $3$ in one sentence. The split $1+2$ is the step it does not display.

It remains to let $\eta$ vanish. Since $p\le\theta^{h/t}/40$,
$$\eta=\frac{2p}{1-p}\le\frac{\theta^{h/t}}{20(1-p)}.$$
At the worst cost $p=\frac1{40}$, the denominator is $20\times\frac{39}{40}=\frac{39}{2}>19$, so $\eta\le\theta^{\ell/(2t)}/19$. The same comparison at $p=\frac1{19}$ is $20\times\frac{18}{19}=\frac{360}{19}<19$, since $360<361$. The threshold $\frac1{19}$ does not close the factor $19$. As $\ell\to\infty$ along dyadic cubes, $\eta\to0$. For every large cube, Theorem 3 (a) identifies the three expectations with $\omega(fg)$, $\omega(f)$, and $\omega(g)$. The finite-cube inequality itself uses only Lemma 1 and the cube cost, so it holds for $4t\le\ell<32t$ as well. The identification with $\omega$ uses the hypothesis $m\ge32t$ of Theorem 3 (a).

## 6. The exact test

The model is the three-dimensional $\mathbb Z_2$ gauge theory on the periodic torus $2\times2\times\ell$. A slice has eight links. The transfer matrix of the third direction sums the four time-link values between two slices, and each plaquette contributes $1+t\sigma$ with $0\le t<1$. The constant $\cosh\beta$ per plaquette cancels in every ratio below. The matrix is symmetric by construction. Its eigenvalues are nonnegative up to a residual below $10^{-10}$ times the largest eigenvalue, and the Jacobi residual on the first four eigenvectors is below the tolerance $10^{-8}$. This is not the cycle-basis run of `ledger/evidence/YM-R119/volume_compare_z2.rs`.

The anchor is a direct sum over link configurations. At time extent $1$ there are $2^{12}$ configurations, and at time extent $2$ there are $2^{24}$. At $t=0$ those sums are $4096$ and $16777216$. At each of $t=\frac14,\frac12,\frac34,\frac9{10}$ the partition function and the three expectations agree with the traces of the matrix to relative tolerance $10^{-8}$. The three expectations are a spatial plaquette, the temporal plaquette on one spatial link, and the product of the spatial plaquette on the two slices of the cube. The temporal plaquette uses the time links. At extent $1$ and $t=\frac14$ its expectation is not the spatial one. At extent $2$ the torus is a cube, and the lattice symmetry forces the two expectations to agree. That agreement is a check that the two observables were not exchanged in the program. It is not an identity at every extent.

Lemma 1 is applied at half-periods $1,2,3,4,6,8$, to both spatial plaquettes and to the temporal plaquette, and only when the cost is at most $\frac15$ and the thickness does not exceed the half-period. The temporal plaquette has thickness $1$. The comparisons are $|\langle f\rangle_\ell-\bar f|\le 2p/(1-p)$, the same bound at period $2\ell$, the doubling bound $5p$, and the intermediate bound $(\epsilon(k-s)+\epsilon(k))/(1+\epsilon(k))$ from the proof of Lemma 1. All of them hold on the rows the hypothesis admits. The constant $5$ is not met: the largest ratio of the doubling error to $5p$ is $1.627251\times10^{-3}$. The largest cost inside the hypothesis is $0.162466892826$. The next row, at $t=\frac12$ and half-period $3$, has cost $0.354197888727$ and is excluded. No row in this run sits between $0.1625$ and $\frac15$.

The clustering test uses two pairs. The first is the two adjacent spatial plaquettes, each of thickness $0$. The second replaces the first factor by the temporal plaquette, so one observable depends on the links of the transfer direction, and the separation $d$ is the number of steps after that plaquette. The vacuum matrix element is compared with $(\lambda_1/\lambda_0)^d$. The finite-volume truncation on periods $8$, $12$, and $16$ is compared with $(\lambda_1/\lambda_0)^d+3\eta$ when the cost is at most $\frac15$ and the support fits in half the period, and the difference between the finite-volume expectation and the vacuum matrix element is compared with $\eta$. All of those inequalities hold. On the $46$ rows inside the hypothesis the truncation also lies under $(\lambda_1/\lambda_0)^d$, so the term $3\eta$ is not needed for these observables. That does not remove the factor $3$ from the proof of Theorem 5. The proof bounds three replacements, and this model does not meet those three estimates. At $t=\frac34$ and $t=\frac9{10}$ the cost stays above $1$ through half-period $8$. Those couplings test only the vacuum bound. At $t=\frac9{10}$ one has $\lambda_1/\lambda_0=0.988794840536$, while the plaquette truncation at separation $1$ is $3.853438\times10^{-7}$. The operator-norm bound is then loose: these observables have a small overlap with the second eigenvalue. The inequality still holds.

No step of the test uses a property that fails for compact $U(1)$. The model has the trace structure the lemma assumes. It is not the Wilson theory, and the seed is not tested.

## 7. Verdict

Accept YM-R119 with corrections. The acceptance is conditional on the seed. Theorem 4 is accepted only conditionally on the corrections of YM-R118g as well: the displayed Lemma 1 of that note omits the sign $\delta\ge0$, and Theorem 3 (d) of YM-R118 is an input here only with that sign restored and with the other repairs named in the Result of YM-R118g. The constant $\frac1{28}$ was not re-derived in this review. The passage from the cube bound to $\omega$ was checked in Section 4, and both the prefactor $9^{T/L}$ and the additive term tend to the limit the theorem states.

The findings, with a repair for each.

1. **Substantive.** Remark (1) states $\omega(W)\le\exp(-\eta X/\log X)$ for every $\eta<u^2/18$ and all large $X$. Section 4.2, using Corollary 4 (c) of YM-R112 and the additive error $24\,\theta^{\Lambda/(2t)}$ from Theorem 3 (a), obtains the bound for every $\eta<u^2/32$ and no more from those two inputs. At $X=2^{32}$ and $\theta=\frac12$ the transcript `theorem4_balance.txt` finds no cube that meets the coefficient $18$ and the additive error together. Repair: replace $18$ by $32$, or supply a comparison whose additive error decays as $\theta^{\Lambda/t}$. Theorem 4 does not use the remark, and the Result of YM-R119 does not state $18$.

2. **Substantive, conditional.** Theorem 4 depends on Theorem 3 (d) of YM-R118. That input is accepted here only with the corrections of YM-R118g. Repair: cite those corrections at the point where the cube bound is invoked, including the sign in the displayed Lemma 1 of YM-R118.

3. **Minor.** The Result of Lemma 1 names nonnegativity and a pointwise positive kernel. The orthonormal basis and the identity $\|\mathsf T^d(1-\mathsf P_0)\|=\lambda_1^d$ use self-adjointness. The proof paragraph of Lemma 1 in YM-R107 states it. Repair: name self-adjointness in the Result.

4. **Minor.** Section 1 of YM-R119 says that the trace formula is false at $\ell=s$. Section 1.3 of this review does not confirm that assertion for a finite transfer matrix, and Lemma 1 does not use the case $\ell=s$. Repair: delete the parenthetical, or restrict it to a convention this class does not contain.

5. **Minor.** The factor $5$ is $\frac{4p}{1-p}\le5p$ after the triangle inequality, with equality at $p=\frac15$. The written proof does not display the triangle inequality. The factor $27$ in Lemma 2 is $3\times3\times3$, and the written proof does not display the product. Repair: display both products. The arithmetic was checked in Sections 1 and 2.

6. **Minor.** Theorem 3 (b) appeals to the extension theorem and does not prove it. The sentence on inversion of a reflected link was not re-derived. Repair: name the Kolmogorov extension for a countable product of compact groups as the step that is cited, and record the reflection identity as still to be checked from Haar measure and from the real plaquette trace.

7. **Minor.** Theorem 3 (c) does not display a lower bound on the side. Repair: the cube must contain $D$, the supports of $f$ and $g$, and every plaquette that meets $D$, without periodic identification, and each side must be at least $32t$ and at least twice the enlarged extent.

The gas at $(1,8,8,4)$ and at $(1,8,8,8)$ lies outside the hypothesis of Lemma 2 and exceeds $\frac{27}{40}\theta$. That is a boundary of the statement, not a counterexample to it. The same proof gives the bound on the larger class $\mu\le27$ of Result item 5. No step distinguishes $SU(2)$ from $U(1)$.

The weakest step in a stated bound is finding 1: the constant $18$ is not given by the estimates the remark cites. Among the steps that Theorems 3, 4, and 5 use, the weakest is finding 6. The chain, the constant $24$, the powers in the vacuum piece, and the factor $3$ were checked, and Section 6 tests the resulting inequalities on a transfer matrix. The existence of the measure on the infinite lattice is cited and not proved. The Wilson kernel was not rewritten, so the factorization $K_{fg}=K_f\mathsf T^d K_g$ remains a paper argument for $SU(2)$.

## Evidence

Binaries are built in a scratch folder outside the repository.

- `ledger/evidence/YM-R119g/lemma1_algebra.rs`, output `ledger/evidence/YM-R119g/lemma1_algebra.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/lemma1_algebra.rs -o build/lemma1_algebra
nice -n 19 build/lemma1_algebra
```

The transcript ends with `ALL CHECKS PASSED`. It records the equality $1=1$ at $p=\frac15$, the failure of the same comparison at $201/1000$, the integers in the majorant of $e^{1/5}$, and the four rows `middle_period_2`, `middle_period_4`, `step_period_1`, and `step_period_2`.

- `ledger/evidence/YM-R119g/lemma2_class.rs`, output `ledger/evidence/YM-R119g/lemma2_class.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/lemma2_class.rs -o build/lemma2_class
nice -n 19 build/lemma2_class
```

The transcript ends with `ALL CHECKS PASSED`. It records the product $27$, the growth values $1,3,7,15,31$, the agreement of `wfac` with $\max\{1,\ell/n-1\}$, the eight extra triples, the five gas ratios, and the five boolean rows for the seed, the corner, the two outside boxes, and (S) at the seed box.

- `ledger/evidence/YM-R119g/theorem3_const.rs`, output `ledger/evidence/YM-R119g/theorem3_const.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/theorem3_const.rs -o build/theorem3_const
nice -n 19 build/theorem3_const
```

The transcript ends with `ALL CHECKS PASSED`. It records the product $945$, the equality with $\frac{189}{8}$, the threshold $\frac1{64}$, the power $65536$, the slack $4128768<4194240$, the gate $135\le2621440$, the induction $2^j\ge j+1$ through $j=40$, the series gap $4294901761$, the doubling census with maximum $3$, and the first-scale values $h=16t$ and cap $4h$.

- `ledger/evidence/YM-R119g/theorem4_balance.rs`, output `ledger/evidence/YM-R119g/theorem4_balance.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/theorem4_balance.rs -o build/theorem4_balance
nice -n 19 build/theorem4_balance
```

The transcript ends with `ALL CHECKS PASSED`. It records the cube powers for $k=1,\ldots,20$, the identities $32=16\times2$ and $18\times8=16\times9$, the miss $\lambda\ge14913080$ against $\lambda^2\le2^{37}$ at $X=2^{32}$, and the meeting of the two exponents at $2^{22}u$ for $\lambda=2^{23}$.

- `ledger/evidence/YM-R119g/theorem5_const.rs`, output `ledger/evidence/YM-R119g/theorem5_const.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/theorem5_const.rs -o build/theorem5_const
nice -n 19 build/theorem5_const
```

The transcript ends with `ALL CHECKS PASSED`. It records $40\times39\ge40$, the comparison $780>760$, and the failure $360<361$ at $p=\frac1{19}$.

- `ledger/evidence/YM-R119g/cluster_z2.rs`, output `ledger/evidence/YM-R119g/cluster_z2.txt`.

```
rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R119g/cluster_z2.rs -o build/cluster_z2
nice -n 19 build/cluster_z2
```

The transcript ends with `ALL CHECKS PASSED`. It records $340$ checks and $0$ failures, the anchor at extents $1$ and $2$, the Lemma 1 rows through cost $0.162466892826$, the vacuum ratios, and the $46$ finite-volume rows. The largest vacuum ratio is $3.795259\times10^{-2}$. The largest ratio of a finite-volume truncation to $(\lambda_1/\lambda_0)^d+3\eta$ is $3.485403\times10^{-2}$.

## Not done, not checked

- The factorization in Section 5 was not derived from the Wilson kernel. The $\mathbb Z_2$ test checks the trace formulas on that model.
- The extension theorem was not proved. The reflection step and the Wilson weight in the Gibbs identity were not re-derived. The constant $24$ was not tested on an expectation.
- Claim C23 and Mercer's theorem were not re-proved. The Wilson operator was not shown to lie outside the finite transfer-matrix class in which the identity at $\ell=s$ holds.
- The constant $5$ was tested on expectations in Section 6. The largest ratio of the doubling error to $5p$ is $1.627251\times10^{-3}$, so the test does not saturate the constant. No row has a cost between $0.1625$ and $\frac15$. The chain loses the denominator $1+\epsilon(k)$ in the final comparison and uses $p/(1-p)$ rather than $e^p-1$, so equality at $p=\frac15$ remains equality of the last comparison, not saturation by an observable.
- The constant $27$ was not tested on a trace that meets the corner. The gas ratio there is $8$. (S) and (M) for the gas, beyond the one seed box, were not re-proved. `SeedAllWidths.lean` was not built. The bound on a box with $\mu>27$, including $(8h,8h,2h)$, was neither proved nor refuted.
- The seed is not decided.

## Questions for a reviewer

- The parenthetical that the trace formula fails at $\ell=s$ is not confirmed for a finite transfer matrix. Is the intended counterexample outside that class, and does any later estimate depend on it?
- Should the Result of YM-R119 name self-adjointness, which its proof uses and which YM-R107 states?
- The triangle inequality is the step between $\frac{2p}{1-p}$ and $\frac{4p}{1-p}$. Is an observable known for which the difference of the two expectations is close to $5p$?
- The product $3\times3\times3$ is the step between the three factors and $\frac{27}{40}$. Can the constant be lowered without leaving the hypotheses of $(\star)$ and of the one-side growth?
- The gas at $(t,8t,8t,2t)$ has ratio $16$, below $27$, while the majorant is $\frac{49}{40}$. Does every trace with the seed obey $\frac{27}{40}\theta^{h/t}$ on that box?
- Theorem 3 (a) bounds the sum by the full geometric series. Is a smaller constant available from the dyadic sum alone, and does any later theorem use the value $24$ rather than the existence of some finite constant?
- The extension theorem and the invariance of Haar measure under inversion are cited and not proved here. Is either step using a property that fails for the Wilson action?
- Remark (1) names every $\eta<u^2/18$. Section 4.2 obtains every $\eta<u^2/32$ and no more from the same two inputs. Is there a comparison, still using only YM-R112 and Lemma 1, whose additive error is $e^{-c\Lambda/t}$ rather than $e^{-c\Lambda/(2t)}$?

## Self-review

The step most likely to reverse an inequality was $e^{-p}\ge 1-p$. The function $g(p)=e^{-p}-1+p$ has vanishing value and derivative at $0$, and positive second derivative, so it is positive for $p>0$. The series at $p=\frac15$ was computed after that argument, as a check that the endpoint used by the constant lies on the side the convexity predicts. The next most likely error was dropping a factor of $2$ between the two comparisons with $\bar f$ and the difference of the expectations. The triangle inequality supplies that factor, and $\frac{4p}{1-p}\le 5p$ was then checked by cross-multiplication, with equality at $p=\frac15$ and failure at $201/1000$. The trace identity at equal period and thickness was the claim most likely to be false, because the note says it is false. On a finite matrix it is the diagonal sum of the open chain. The four rows match, including a transition observable at period $2$, where the numerator is $2$ and not zero. The period-$1$ row vanishes on both sides; its off-diagonal entries are $1$, so that row does not say the operator is zero. No step distinguishes $SU(2)$ from $U(1)$. The seed was not used.

For Lemma 2 the step most likely to be an off-by-one was the factor on a single transverse doubling. The recurrence $Q_{a+1}\le2Q_a+Q_0$ gives $3$ at the side $4n$, and `grow3` states $2^{a+1}-1$, which is the same value. The next most likely error was to read the width factor as $\ell/(2n)-1$. At side $4n$ that reading would give $1$, while `wfac` gives $3$, and the program prints both. The logarithm was used in both directions: the upper bound only to enter the seed, the lower bound only to pass $\frac{27}{80}$. Swapping them does not produce a failing box. The corner ratio $8$ was checked against the same upper bound and stays below $\frac{27}{80}$. The box $(1,8,8,2)$ has ratio $16$, which cannot exceed $\frac{27}{80}$ while $\kappa\le\frac1{80}$; it was not offered as a counterexample. No step of the cost argument distinguishes $SU(2)$ from $U(1)$.

For Theorem 3 the step most likely to break the constant was the count of doublings. Four doublings at a scale would replace $23.625$ by $27$, and $\frac{27}{1-v}$ is not at most $24$. The side of length $m$ fails $x_i\ge2r$ whenever $r\ge m$, and the census attains $3$ and not $4$. The next most likely error was a side strictly between $r$ and $2r$: that length is not dyadic, so it is not a step of this chain, and it cannot push a halved box past $4h$ inside one scale. The comparison $\frac{23.625}{1-v}\le24$ was checked at $v=2^{-16}$, which is the largest value the hypothesis $m\ge32t$ and $\theta\le\frac12$ allows. The geometric majorant is larger than the dyadic sum, so it is the harder of the two upper bounds; once it sits under $24$, the sum does too. The gate $\frac{27}{40}\cdot2^{-16}\le\frac15$ is not close. No step of the chain distinguishes $SU(2)$ from $U(1)$. The extension theorem was not proved, and the reflection step was not re-derived. Neither omission reverses the count or the constant.

For Theorem 4 the step most likely to keep a prefactor was the limit $9^{T/L}\to1$. The loop is fixed before $k$ grows, so $T$ stays put while $L$ does not. The second term is a power of $\theta\le\frac12$ whose exponent is $2^{k+3}$. The constant $\frac1{28}$ was not recomputed; it is the input checked in YM-R118g. For Remark (1) the step most likely to be an off-by-two was the passage from $\log(\lambda^2)$ to the constant $32$. Dropping that $2$ produces a constant of the shape $u^2/16$, and the further factor $\frac98$ produces the $18$ named in the remark. At $X=2^{32}$ the program finds no $\lambda$ that meets both the coefficient constraint for $18$ and the additive error. Replacing the error $\theta^{\lambda/2}$ by $\theta^{\lambda}$ would change the balance, and no such comparison was found in Lemma 1. No step distinguishes $SU(2)$ from $U(1)$.

For Theorem 5 the step most likely to drop a factor was the passage from three vacuum comparisons to the coefficient $3$. The comparison of $fg$ contributes one $\eta$, and the product $\langle f\rangle\langle g\rangle$ contributes two, because each mean may be replaced by its vacuum matrix element. The next most likely error was to read the integer $19$ in $\eta\le\theta^{\ell/(2t)}/19$ as the threshold $\frac1{19}$. At $p=\frac1{40}$ the denominator $20(1-p)$ equals $\frac{39}{2}$, which clears $19$. At $p=\frac1{19}$ the same denominator is $\frac{360}{19}$, which does not. The powers in the vacuum piece were checked against $S=s_1+d+s_2$. A gap of $d\pm1$ would leave $\lambda_0^{\pm1}$. The kernel was not rewritten. No step distinguishes $SU(2)$ from $U(1)$.

For the exact test the step most likely to exchange the two observables was the temporal plaquette. At extent $2$ the cube symmetry forces it to agree with the spatial plaquette, and the printed value $0.268336637121$ does agree. At extent $1$ the same program prints $0.547930196195$ against $0.264591439689$, so the temporal plaquette is not a copy of the spatial one. The next most likely error was to compare the truncation with the wrong side of $(\lambda_1/\lambda_0)^d$. The largest ratio is $3.795259\times10^{-2}$, so the truncation is the smaller side; reversing the inequality would fail the row at $t=\frac12$, $d=1$, where the vacuum truncation is $1.703010\times10^{-2}$ and $\lambda_1/\lambda_0=0.448720286334$. The uniform measure was checked separately: at $t=0$ the state sums are $2^{12}$ and $2^{24}$. The factor $3$ in the finite-volume bound was not saturated. Every one of the $46$ rows also lies under $(\lambda_1/\lambda_0)^d$. That is a fact about these observables on this torus. It does not delete the factor from the proof, which estimates three replacements by $\eta$, and this model does not meet those estimates. Couplings $t=\frac34$ and $t=\frac9{10}$ stay outside the hypothesis of Lemma 1 through half-period $8$. No step distinguishes $SU(2)$ from $U(1)$.
