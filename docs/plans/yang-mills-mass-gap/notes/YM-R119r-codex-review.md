# YM-R119r. Independent review of the periodic limit state

**Verdict — accept with corrections.** The Wilson volume comparison holds in the range used, including for bounded measurable observables of the temporal links. Both dyadic cost estimates and all four numerical constants in the limit theorem survive review. The cube marginals converge in total variation and determine one invariant probability measure. **Theorem 4 is accepted conditional on YM-R118 Theorem 3(c)** and on the seed at the specified coupling. An independent link calculation reproduced five finite-group reference rows. The most fragile step is the asserted trace identity for a slab that fills the period. It has an explicit counterexample outside the range of Lemma 1.

Reviewer `codex-r119r`, December 10, 2026. Text reviewed at `ab0b762c`.

## Labels

| Claim | Program label and evidence |
|---|---|
| Wilson Lemmas 1–3, Theorem 3 and the additional paper deductions below | **conjectured** under the README truth standard. Cross-family paper review and independent derivations follow. |
| Abstract dyadic inequalities used from YM-R112 | **kernel-checked** in the reported scope of `YMR112W.seed_all_widths`, `grow3`, `grow4` and `mono_iter`. The declarations were read in this review. |
| YM-R118 Theorem 3(c) | **source-claims**, a stated input here. The Wilson conclusion of YM-R119 Theorem 4 remains **conjectured**. |
| Finite-group computations | **verified** for the original numerical receipt by cross-family replay. Five rows **reproduced** from link sums. Commands and the independent results are in `ledger/evidence/YM-R119r/`. |

## Findings and disposition of the Result

**Fatal.** None for the numbered estimates with their stated hypotheses.

**Substantive.**

1. In §1, `YM-R119-limit-state-area-law.md:41` admits $\ell=s$ in the trace identity for all bounded measurable $f$. The period then identifies the two outer slices. A kernel as an $L^2$ operator need not remember the values on that diagonal. Require $\ell>s$ and treat $s=0$ as multiplication. Lemma 1 always has $\ell-s\ge h\ge1$.
2. In Theorem 3(b), compactness gives a representing measure for the restriction to continuous observables. Its agreement with the prescribed functional on **all bounded Borel cylinders** needs a further argument. Use uniformity over the unit ball on each finite link set and completeness in total variation.
3. The title and the summary phrase “along the dyadic tori” admit an unrestricted reading. The printed Theorem 3(c) has an aspect-ratio hypothesis. Cite its exact condition in the headline, or include the dyadic exhaustion argument below, which supports the unrestricted reading when the minimum side tends to infinity. The word “one” concerns the limit of periodic states. A numerical lower bound on tension is naturally a lower bound on the limiting inferior of the area exponent.
4. In §4, Remark (1), the single-logarithm estimate is attainable. Its asserted necessity goes beyond the inequalities used. State a guaranteed upper bound on the loop and distinguish the transverse scale needed to match a true area exponential from the smaller scale sufficient for the logarithmic estimate. The calculation below quantifies this distinction.

**Minor.** In Result 1 name both spectral nonnegativity and positivity of the path weights. In Theorem 4 impose the support threshold separately from $k\ge2$. In Result 3 and item 5 use the displayed aspect condition, which even admits some exponentially growing ratios. Under the README rule a cross-family paper review alone does not promote a new Wilson theorem to **verified**. The original count of 636 includes 159 norm checks alongside 477 inequalities.

| Item in YM-R119 | Disposition |
|---|---|
| Title | Supported for the stated class, conditional on the seed and, for the area law, YM-R118 Theorem 3(c). The stronger dyadic scope has a separate argument below. |
| 1 | Accept all three inequalities and simplicity. Correct the preparatory trace statement and the description of positivity. No seed is needed. |
| 2 | Accept both cases and the unified estimate on the specified grid. |
| 3(a), (b), (c) | Accept the rates, lattice symmetries and measure, with the measurable-cylinder justification below. |
| 4 | Accept conditionally for fixed rectangular loops in every coordinate plane. With spacing $a_{\rm lat}$ and $a_{\rm lat}t=\ell_s$, the lower bound in physical area units is $1/(28\ell_s^2)$ at a spacing where the seed holds. Existence of such a trajectory or of a separately defined tension limit would require additional evidence. |
| 5 | The exclusions concerning other boundary conditions, nondyadic exhaustions, a mass gap and the continuum stand. The exact scope of the printed aspect estimate is Result 3(c). |

## Evidence and derivations

### 1. The Wilson slab and the common cylinder expectation

Use normalized Haar measure, one variable per positively oriented link, and the unshifted plaquette weight $b(g)=\exp(\beta\,\mathrm{Re}\operatorname{Tr}(g)/2)$. An extensive action constant cancels from all costs and normalized expectations. At fixed transverse torus let $U=(U_e)$ denote its spatial links and $V_x$ the forward time link at vertex $x$. Put $X=SU(2)^{E_{\rm sp}}$, $\mathcal H=L^2(X)$ and $M(U)=\prod_{p\ {\rm spatial}} b(U_p)^{1/2}$. Following each temporal plaquette around its boundary gives

$$
D(U,V,U')=M(U)M(U')\prod_{e=(x,y)} b(U_e V_y {U'_e}^{-1} V_x^{-1}),
\qquad T(U,U')=\int D(U,V,U')\,dV .
$$

Each spatial plaquette receives two half weights when slabs are joined. Each temporal plaquette and temporal link belongs to exactly one step, including on short periodic sides when cells are counted with their orientations. Thus the cyclic integral is $Z(k)=\operatorname{Tr}T^k$. The kernel is continuous and strictly positive. For spectral positivity, let $C$ be product convolution by $b$ and $P$ the Haar average of the vertex gauge action on $X$. Cyclically moving $V_x^{-1}$ around the trace changes $U_e$ into $V_x^{-1}U_eV_y$, so $T=MPCPM$. Centrality of $b$ gives $CP=PC$. The power series of $b$ for $SU(2)$ is a sum with nonnegative coefficients of characters of tensor powers of the fundamental representation. Hence $C\ge0$ by character orthogonality, and $T\ge0$. The positive semidefinite continuous kernel on compact $X$ is trace class by Mercer's theorem, with trace given by its diagonal integral. This also gives the cyclic formula at $k=1$. Compare YM-R107, §4, Lemma 1, and YM-R107b, §3, in particular its displayed gauge averaging construction.

For $s\ge1$ hold $U_0,U_s$ fixed and integrate

$$
K_f(U_0,U_s)=\int f(U_0,V_0,U_1,\ldots,V_{s-1},U_s)
 \prod_{j=0}^{s-1}D(U_j,V_j,U_{j+1})
 \prod_{j=1}^{s-1}dU_j\prod_{j=0}^{s-1}dV_j .
$$

This retains the temporal links until after insertion of $f$. In particular, prematurely integrating those links out of the action would lose temporal-link observables. The formula gives $K_1=T^s$ and $|K_f(U,U')|\le\|f\|T^s(U,U')$. A signed or complex $K_f$ may itself take either sign or complex values. For $s=0$ take $K_f$ to be multiplication by $f$. In both cases,

$$
|\langle\psi,K_f\phi\rangle|
\le\|f\|\langle|\psi|,T^s|\phi|\rangle
\le\|f\|\lambda_0^s\|\psi\|_2\|\phi\|_2 ,
\qquad \lambda_0=\|T\|>0 .
$$

For $k>s\ge1$, closing through $k-s$ empty slabs gives $Z(k)\langle f\rangle_k=\operatorname{Tr}(T^{k-s}K_f)$ by Fubini and the trace formula for a product of two Hilbert–Schmidt kernels. For $s=0$ the trace is $\int f(U)T^k(U,U)\,dU$, also valid for bounded measurable $f$ by the positive spectral expansion. At $k=s\ge1$, take $f$ to indicate equality of one spatial link in the two outer slices. Its kernel vanishes almost everywhere in product Haar measure, hence $K_f=0$ as an operator. On closing the period the indicator equals one identically. This disproves the extra endpoint under the natural periodic interpretation.

The path domination and the spectral sign are separate requirements. The matrix with rows $(1,2)$ and $(2,1)$ has a strictly positive kernel and eigenvalues $3,-1$. At $h=1$ its purported cost is $\log(4/10)<0$. Conversely the gauge projection of the Wilson theory can annihilate many vectors. In the spectral sums one can list the positive eigenvalues and append an orthonormal basis of the nullspace separately. Every null mode has zero weight for the positive closing powers used here. No invariance of $f$ under gauge transformations or commutation of $K_f$ with $P$ is necessary.

Write $w_a=\lambda_a^h/Z(h)$ and $p=2\log Z(h)-\log Z(2h)$. Then $\sum w_a=1$ and

$$
1-p\le e^{-p}=\sum_a w_a^2\le w_0 .
$$

In particular $p\ge0$. For $p\le1/5$, $w_0>1/2$, so a second eigenvector at the top is impossible. With $r_a=\lambda_a/\lambda_0$ one obtains $\epsilon(h)=\sum_{a>0}r_a^h=w_0^{-1}-1\le e^p-1\le p/(1-p)$. Here and below $a>0$ indexes the complement of the top vector. Set $A_f=K_f/\lambda_0^s$, $\bar f=\langle\psi_0,A_f\psi_0\rangle$. For $k-s\ge h$,

$$
\langle f\rangle_k-\bar f=
\frac{\sum_{a>0}r_a^{\,k-s}\langle\psi_a,A_f\psi_a\rangle-\bar f\,\epsilon(k)}
     {1+\epsilon(k)} .
$$

The absolute value is at most $\|f\|[\epsilon(k-s)+\epsilon(k)]\le2\|f\|\epsilon(h)$. Both $2h$ and $4h$ have the same transverse operator, insertion and $\bar f$. The two errors are each at most $2p\|f\|/(1-p)$, and their sum is at most $5p\|f\|$. This is the torus-to-cylinder comparison of YM-R04, §3.3.3(d),(e), `YM-R04-n3-gap-and-uniqueness.md:469` and `:471`. The gauge theory adds the vertex Haar average, the temporal-link insertion and a nullspace. The spectral estimate is identical. The identification of limits across different shapes is a further step in both settings.

### 2. The two dyadic cost estimates

Write $F=\log Z$, $p_i(y)=2F(y)-F(D_i y)$. Permuting axes permutes Haar variables and plaquettes, giving (P), $p_{\pi i}(\pi y)=p_i(y)$. Monotonicity (M) applies in the **cost's own side** with the other three held fixed. It also follows from $3\log Z(2h)\le2\log Z(h)+\log Z(4h)$ by trace log-convexity.

In YM-R112, §2, the one-side bound holds with arbitrary untouched sides. In `ledger/evidence/YM-R112/SeedAllWidths.lean`, `Hyp` at line 69 supplies the transpositions, nonnegative costs, own-side monotonicity and conditional squaring. At lines 96, 107 and 124, `mono_iter` compares $2^k n$ with $n$ in slot 1, `grow3` compares $2^{j+1}n$ with $2n$ in slot 3, and `grow4` makes the same comparison in slot 4. At line 343, `seed_all_widths` takes $n=2^kt$, widths $2^{c_3}t,2^{c_4}t$ with $c_3,c_4\ge1$. Its two `wfac` factors (line 284) are $\max(1,2^{c_i}t/n-1)$, including equality at $2n$. These are exactly $(\star)$ of YM-R112, §3, line 80. Here $t$ is a positive integer and $0\le\theta=40\kappa_0\le1/2$.

Permute to $p_1(h,a,b,c)$ with $2t\le a\le b\le c$ and $h\ge t$.

* If $a\le2h$, put $n=a/2\ge t$. Both $n/t$ and $h/n$ are nonnegative integral powers of two. (M) iterated gives $p_1(h,a,b,c)\le p_1(n,2n,b,c)$. Here $n$ is the short side of the comparison box and $b,c$ are dyadic and at least $a=2n\ge2t$. Formula $(\star)$ gives $\max(1,2b/a-1)\max(1,2c/a-1)\theta^{a/(2t)}/40$. In the original box $h$ can exceed $a$.
* If $a\ge4h$, write $a=2^{j+1}h$, $j\ge1$. Interchange slots 2 and 3 by (P), apply `grow3` to $(h,b,a,c)$, then interchange back. This bounds the cost by $(a/h-1)p_1(h,2h,b,c)$. The short side now is $n=h$. Both remaining widths are dyadic multiples of $t$, at least $4h\ge2t$. The resulting bound is $(a/h-1)(b/h-1)(c/h-1)\theta^{h/t}/40$. The slot-4 version gives the same result after relabeling.

The ratio $a/h$ is a power of two, so the open interval $(2,4)$ is empty on this grid. Write $m=\min(h,a)$, $M=\max(h,c)$. The first case has at most two factors bounded by $2M/m$ and exponent $a/(2t)\ge m/(2t)$. The second has $h=m$, three factors at most $M/m$ and exponent $m/t$. Both give $(2M/m)^3\theta^{m/(2t)}/40$.

### 3. One doubling, the cube rate and the state

For $0<\theta\le1/2$, $B(m,M)=(2M/m)^3\theta^{m/(2t)}/40$ increases with $M$ and decreases with $m$ since both $m^{-3}$ and $\theta^{m/(2t)}$ decrease. At $\theta=0$ the estimate is immediate. Halving the side to be doubled in $z$ puts its half-side box in $[m/2,M]^4$ with $m/2\ge4t$. The required cost is at most $B(m/2,M)=\varepsilon(m,M)$. Lemma 1 applies when this is at most $1/5$ and the directional slab thickness satisfies $s\le m/2\le z_j/2$.

* **Cube chain.** Double the four distinct sides in sequence. Every intermediate side is $\ell$ or $2\ell$. Write $v=\theta^{\ell/(4t)}\le2^{-8}$ for $\ell\ge32t$. Then $\varepsilon(\ell,2\ell)=8^3v/40=12.8v\le1/20$. The four errors total at most $4\cdot5\cdot12.8v=256v$ times $\|f\|$. The later scales contribute a series with $\sum_{r\ge0}v^{2^r}\le v/(1-v)\le(256/255)v$. Thus $256(256/255)<260$. Support fitting at the first cube suffices at every later scale.
* **General box.** Write $x_j=2^{q_j}m$. One $q_j$ vanishes, so exactly $\sum q_j\le3\log_2(M/m)$ single doublings lead from $C(m)$ to $x$. Every intermediate side is in $[m,M]$. Each slab comparison has the same observable, up to translation, with directional extent at most $m/2$. The accumulated error is at most $3\cdot5\cdot4^3/40=24$ times $\|f\|(M/m)^3\log_2(M/m)\theta^{m/(4t)}$. Add the cube tail. This also covers $M=m$, where the path is empty.

Writing $q=M/m$, the condition $q^3\log q\,\theta^{m/(4t)}\to0$ implies the one-step smallness eventually (split $q=1$ and $q\ge2$). Subexponential $q$ suffices. Even $q$ of order $\exp(\alpha m)$ is allowed when $0<3\alpha<\log(1/\theta)/(4t)$. This explains why the word “precisely” in the Result should point to the formula.

To identify the limit on configurations, fix a finite set $E$ of oriented positive links. For large cubes, embed $E$ without identifications. The cube tail estimate is uniform for **all** Borel functions of $E$ bounded by one. The finite marginals are Cauchy in total variation. Their limits are countably additive probability measures by completeness of finite signed measures in variation norm. Restriction is contractive, hence these marginals are consistent. The countable product of standard Borel link spaces admits the corresponding unique product-space probability law by the extension theorem. It integrates every $f$ in the stated domain to $\omega(f)$. Linearity, positivity, normalization and boundedness pass directly to the limit.

Translations and signed permutations act on geometric oriented links. When a reflected positive link is traversed backwards its variable is inverted, with its base point shifted to the other endpoint. Haar measure is preserved by relabeling and inversion. Each plaquette maps to a plaquette up to cyclic change of base point and possibly inversion, both preserving the real trace. Every cube expectation is therefore invariant under the induced pullback. For each fixed local observation and its image, take cubes containing both to pass invariance to $\omega$. The same change of variables gives invariance under vertex gauge transformations.

#### An unrestricted dyadic exhaustion, if intended by the title

There is a short repair that also covers arbitrarily large aspect ratios. At scale $r=2^j m$ enlarge a side only from $r$ to $2r$. Complete all enlargements at this scale before proceeding. Equivalently the boxes at whole scales have sides $\min(x_j,r)$. At each individual comparison put $h=r/2$ in its half-side box. All three other sides are between $m$ and $2r=4h$. This time single out their **largest** side $d$, and denote the remaining two by $b,c$.

If $d\le2h$, start at $(d/2,d,b,c)$. All widths $b,c$ are at least $2t$ and at most $d$. Both factors in $(\star)$ are one, even if a width is much smaller than $d$. Thus the cost at $n=d/2$ is at most $\theta^{n/t}/40$. In the same transverse box, apply (S) of YM-R112, §1, successively in the first side from $n$ to $h$. A bound $p\le\theta^{n/t}/40\le1/9$ propagates to $p'\le(29/50)p^2\le\theta^{2n/t}/40$. Hence $p_1(h,d,b,c)\le\theta^{h/t}/40$. The only other possibility is $d=4h$. One-side growth in $d$ costs a factor of three to compare with $(h,2h,b,c)$. Both width factors in $(\star)$ are at most three, so $p_1(h,d,b,c)\le27\theta^{h/t}/40$.

For $m\ge32t$ this last bound is below $1/5$ at every scale. There are at most three comparisons per scale from $C(m)$ to $x$ and at most four on the infinite cube chain from $C(m)$. Each has error at most $(5\cdot27/40)\|f\|\theta^{r/(2t)}$ for extent at most $m/2$. Writing $v=\theta^{m/(2t)}\le2^{-16}$ gives the uniform paper estimate

$$
|\langle f\rangle_x-\omega(f)|
\le \frac{7\cdot5\cdot27}{40(1-v)}\|f\|v
\le24\|f\|\theta^{m/(2t)} .
$$

This argument uses the full width range in $(\star)$ and own-side squaring. The printed proof of Theorem 3(c) uses the coarser bound in terms of $M/m$.

### 4. Conditional passage to the Wilson loop

Use only the statement of YM-R118 Theorem 3(c) (line 131) on the boxes of its Corollary 4 (line 135). There $m=16\cdot2^kt$ and $M/m=2^{k+1}$. For $k\ge2$ the worst-case value of $\varepsilon$ is bounded by $(512/40)8^k2^{-4\cdot2^k}$. At $k=2$ this is $1/80$ and consecutive bounds have ratio $8\cdot2^{-4\cdot2^k}<1$. At $k=1$ the worst-case bound is $2/5$. For a fixed rectangle take

$$
k\ge \max\!\left(2,\left\lceil\log_2\frac{\max(R,T)}{8t}\right\rceil\right).
$$

Now $m/2\ge\max(R,T)$, covering both the support assumption of this note and $R\le m/2$, $T\le m$ of the input. For normalized $W$, $\|W\|\le1$. The error from Theorem 3(c) of YM-R119 is at most $2^{-4\cdot2^k}[260+24\,8^{k+1}(k+1)]\to0$. The finite-volume prefactor $9^{T/m}$ tends to one. Thus the stated input yields $\omega(W)\le e^{-RT/(28t^2)}$. A translation and an axis permutation carry the reference rectangle to any coordinate plane, and reversal of its orientation preserves its real trace. This proves the passage for each fixed rectangle with a single common state. It gives a lower bound on the area exponent (using the usual nonnegativity of rectangular expectations from the positive charged transfer, YM-R107b, §5). The limit as the volume grows comes before any limit in the loop size.

### 5. What the direct comparison gives without YM-R118

Here $t$ is fixed, $u=\log(1/\theta)>0$, $X=RT/t^2$, and all logarithms are natural. An upper seed bound with $\theta>0$ can always be chosen. Take a dyadic cube of side $L=tY\ge\max(32t,2R,2T)$. For $s=2^j$, $n=ts$, require $2s\le Y$, so $L=2^{b+1}n$ for an integer $b\ge0$. Put

$$
U=\max(1,Y/s-1)^2 e^{-us}/40.
$$

If $U\le1/19$, YM-R112 Theorem 3 and its §4 estimate $c(z)\ge\log(1/z)$ at $0<z=p_1(n,2n,L,L)\le U$ give a loop term $9^{T/L}\exp[-X\log(1/U)/(2s^2)]$. Adding the cube error gives an explicit bound, valid for each such pair $(Y,s)$. The scale of YM-R112 Corollary 4(c) already gives a coefficient proportional to $1/\log Y$.

One can retain a uniform constant by choosing $D=2\log Y$ and taking the least dyadic $s$ with $us\ge3D/2$. For sufficiently large $Y$, $2s\le Y$ and $a=us/D$ belongs to $[3/2,3)$. Now $U\le e^{D-us}/40\le1/19$. Since $(a-1)/a^2\ge2/9$ on this interval,

$$
\frac{\log(1/U)}{2s^2}\ge \frac{u^2}{2D}\frac{a-1}{a^2}
\ge \frac{u^2}{18\log Y}.
$$

Take $Y$ to be the least dyadic value above or equal to $\max(32,2R/t,2T/t,uX/\log(2+X))$. Then $\log Y\le\log X+O_{t,u}(1)$ as $X\to\infty$, uniformly in the shape ($R,T\ge1$). The two errors give

$$
\omega(W)\le 3e^{-u^2X/(18\log Y)}+260e^{-uY/4}
\le e^{-\eta X/\log X}
\quad\text{eventually for every }0<\eta<u^2/18 .
$$

For square loops this choice has $L/t$ of order $X/\log X$. A side of order $X$ would be sufficient to put the **comparison error** below a true area exponential. It need not be that large to establish the weaker result. For long thin loops the separate support condition in the displayed choice matters.

There is also a precise limitation of this substitution. If $s<\sqrt Y$, the width factor forces $us\ge\log Y-O(1)$ for $U\le1/19$. If $s\ge\sqrt Y$, then already $s\gg\log Y$. The explicit $c$ of YM-R112, §4, has $c(U)\le\log(2/U)\le us+\log80$. Thus inserting the majorant $U$ guarantees at most order $1/\log Y$ for $c(U)/(2s^2)$ on these cubes. This establishes the order for the direct use of this majorant. An upper bound on $z$ supplies no converse bound on the actual tension, and it cannot establish optimality among all consequences of the seed.

### 6. An independent finite-group test in link coordinates

On a $2\times2$ periodic spatial slice of the three-dimensional $\mathbb Z_2$ gauge model, assign eight link signs. Fix three spanning-tree links to $+1$. Each of the 32 representatives has eight configurations in its orbit since a constant vertex transformation acts trivially. For each ordered pair of representatives sum the Wilson weight over all 16 assignments to the four temporal links, with both spatial half weights and normalization $1/(32\cdot16)$. This quotient computes gauge-invariant insertions with the uniform orbit measure. The author's basis consists of cycles in the character expansion. The independent code powers the link matrix directly and uses normalized power iteration only for its Perron vector.

$P$ is a spatial plaquette, $PP$ its product with the spatial neighbor, and $Q$ a temporal plaquette based on a specified spatial edge. For $Q$ the program inserts the plaquette sign **inside** the temporal-link sum. Multiplying $h$ such signed kernels inserts a $1\times h$ temporal strip, since adjoining spatial signs cancel. This probes both outer slices, temporal links, and the limiting thickness $s=h$. Each observable has norm one. These are exhaustive finite sums evaluated in double precision.

Write $d_1=|E_{2h}-\bar f|$, $d_2=|E_{4h}-\bar f|$, $d_{12}=|E_{4h}-E_{2h}|$, $B=2p/(1-p)$. The entries for the three reference observables are $(d_1,d_{12})$. All eight numeric fields in each row agree with the archived fields at the reported precision.

| $\beta$ | $h$ | $p$ | $B$ | $P$ | $PP$ | $Q$ |
|---:|---:|---:|---:|---|---|---|
| 0.20 | 2 | 0.01242859 | 0.02517001 | 6.191e-7, 6.191e-7 | 1.352e-6, 1.352e-6 | 1.206e-5, 1.206e-5 |
| 0.35 | 2 | 0.1229204 | 0.2802948 | 2.642e-4, 2.641e-4 | 4.151e-4, 4.149e-4 | 7.891e-4, 7.887e-4 |
| 0.35 | 4 | 0.002244921 | 0.004499943 | 1.518e-7, 1.518e-7 | 2.459e-7, 2.459e-7 | 3.617e-7, 3.617e-7 |
| 0.50 | 4 | 0.06900643 | 0.1482426 | 1.503e-4, 1.502e-4 | 2.130e-4, 2.130e-4 | 2.695e-4, 2.694e-4 |
| 0.65 | 8 | 0.09225620 | 0.2032649 | 1.215e-4, 1.215e-4 | 1.636e-4, 1.635e-4 | 2.795e-4, 2.793e-4 |

At $\beta=0.3918$, $h=2$, the cost is $0.1997509902$. The two cylinder bounds are $0.4992220865$ and the doubling bound is $0.9987549509$.

| Insertion | $s$ | $d_1$ | $d_2$ | $d_{12}$ |
|---|---:|---:|---:|---:|
| $P$ | 0 | 8.643603e-4 | 1.418156e-6 | 8.629422e-4 |
| $PP$ | 0 | 1.299824e-3 | 2.176103e-6 | 1.297648e-3 |
| $Q$ | 1 | 2.040372e-3 | 2.905133e-6 | 2.037467e-3 |
| Temporal strip | 2 | 4.891971e-3 | 6.718098e-6 | 4.885253e-3 |
| Supremum over the unit ball, separately per column | 2 | 4.253227e-2 | 5.670182e-5 | 4.247580e-2 |

For the last row, put $S=T/\lambda_0$ in the orbit basis with normalized Perron vector $v$. With outer orbits $i,j$ the endpoint masses are $(S^h)_{ij}(S^{k-h})_{ji}/\operatorname{Tr}S^k$ on a period $k$, and $v_i(S^h)_{ij}v_j$ on the cylinder. The exterior changes only this endpoint weight. For fixed endpoints the interior law is common to all three, and gauge averaging makes the closing weight constant within each pair of orbits. Thus the sum of absolute endpoint mass differences is the supremum of the error over every observable of slab thickness $h$ with $|f|\le1$. The sign of the difference attains it. At the near-threshold cost even this worst doubling error is only $0.0424758$ against $5p=0.998755$.

All 72 inequalities for the four specified observables and all 18 supremum comparisons passed. The original program separately reproduced its entire 636-check transcript byte for byte. Its nine printed zero costs are at the resolution of that computation. The independent comparison uses nonzero, resolved rows. Exact commands, tolerances and output digests are in `ledger/evidence/YM-R119r/README.md`.

### 7. Local Gibbs equations and clustering

**Gibbs equations.** Fix a finite set $D$ of links. The Wilson conditional distribution $\gamma_D$ resamples those links from product Haar measure with density proportional to the product of the plaquette weights touching $D$, with exterior links held fixed. Its normalizer is finite and positive. For bounded local Borel $f$, $\gamma_D f$ is bounded and local, depending outside $D$ only on the exterior links read by $f$ and the incident plaquettes. For a bounded local exterior test $g$, Fubini on any cube containing these sets without identifications gives $\langle gf\rangle=\langle g\,\gamma_D f\rangle$. Taking the cube limit gives the same identity for $\omega$. The monotone class theorem extends it from cylinders to the product sigma fields, first for exterior $g$ and then for $f$. These are the Dobrushin–Lanford–Ruelle equations for this state. The finite-range specification supplies the argument once the local limit exists. Gibbs uniqueness and boundary-uniform convergence would require additional control.

**Clustering.** The scalar one-observable convergence estimate needs one further operator step to bound a covariance. Here that step follows from the cube seed costs. On a spatial slice $(2h)^3$, $h=2^jt$, the half-period cost is exactly $\kappa(h)$. By $(\star)$ with widths $2h,2h$ it is at most $\theta^{h/t}/40$. For $S=T/\lambda_0$ and the rank-one ground projection $P_0$, the spectral calculation gives

$$
\|S-P_0\|^h\le\epsilon(h)\le\frac{\kappa(h)}{1-\kappa(h)}
\le\frac{\theta^{h/t}}{39}.
$$

Thus $\|S^d-P_0\|\le\theta^{d/t}$ for positive integers $d$, uniformly in these slices. On the infinite cylinder with this fixed slice, two local observables $F,G$ in ordered slabs separated by $d$ empty transfer steps have joint expectation $\langle\psi_0,A_F S^d A_G\psi_0\rangle$. This follows by composing the two inserted slabs and dividing by the corresponding power of $\lambda_0$. Replacing $S^d$ by $P_0$ gives the product of the two cylinder means. Their covariance is therefore bounded in absolute value by $\|F\|\|G\|\theta^{d/t}$. For each fixed pair and separation, the joint support fits the half-period for all sufficiently large $h$. Lemma 1 compares its cylinder expectation and each separate expectation to those on $C(2h)$ with vanishing error. The same covariance bound holds in $\omega$. Axis symmetry applies it in every coordinate direction, giving exponential clustering for translates of fixed bounded local observables. The rate here is in lattice units at the specified coupling. The argument is the slab factorization described in YM-R04, §3.3.3(f), line 475.

## Not done / not checked

YM-R118 Theorem 3(c) was assumed. Its proof, numerical evidence and separate review are outside this packet. The abstract YM-R112 Lean statements were read without a build. The October comparison was checked against the specified YM-R04 digest. The numerical tests concern three-dimensional $\mathbb Z_2$ gauge theory. This review supplies no verification of the physical seed, nondyadic limits, uniqueness over boundary conditions, a continuum mass gap, or priority in the literature.
