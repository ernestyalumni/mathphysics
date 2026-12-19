# YM-AM1. Averaging block maps for the averaged route: the map, the substitute for the gauge device, the crossover step, a first lemma

Claude Fable 5.2 (tracker name `claude-fable52-am1`), December 18, 2026. Assigned by the acting PI. Paper, with one exact computation registered before its program existed ([registration.md](../ledger/evidence/YM-AM1/registration.md), commit `65075e11`). It follows the notes YM-SYN1 and YM-L1 of this shift, which are on other branches and are named here without pins. Sources: Hexagon 2610.00341v7 (`main.tex:line`, printed numbers), read at the cited lines; the notes [YM-R529](YM-R529-smooth-averaged-fiber.md) and [YM-R529r](YM-R529r-averaged-fiber-and-tail-audit.md) on master.

## Result

1. **The source has already treated this question at length, and I had not used it.** It proves that the straight-path map does not compose across scales (its Proposition 350), which is the deterministic form of the heuristic of YM-L1, E6; it constructs two averaging maps, the cut-off average $V^\sharp$ and the projected average $\widehat V$; and it lists what its own route with them still needs (`main.tex:33625–33675`, `:48860` onward). That route aims at the supremum condition (D). This note reads those results for the averaged route.
2. **Choice of map: the projected average $\widehat V$** (Definition 438). It is the only one of the candidates for which every fiber has a global chart: the equation $\widehat V_k=c_k$ has exactly one solution in the path link at every field (Theorem 441), so the fine field is a diffeomorphic image of (block variables, remaining links) with a local Jacobian (Proposition 444). For $V^\sharp$ the fiber folds. The map of YM-R529 is of the same kind and adds a variant compatible with time reflection, which the chain does not need.
3. **Its induced law** has density $Z(c)=\int e^{-\beta S(\Gamma(c,z))}\prod_kJ_k^{-1}\,dz$ with respect to Haar measure. That it stays close to a gauge law at the running coupling is proved only in the quadratic approximation, where the effective form of the $k$-fold averages lies between the coarse plaquette form and $256$ times it with a local kernel, uniformly in $k$ (source), and deterministically for one step with a constant near $2700$ (source). For SU(2) and more than one step it is open; the source says so for the one-step expansion (Remark 630). The exact free-field numbers computed here: the variance of the coarse plaquette angle is $0.47$, $0.34$, $0.31$, $0.30$ times that of the fine plaquette after one to four block averages, and $2.7$, $6.5$, $14.3$, $30.2$ times it for straight paths of the same lengths.
4. **The substitute for Lemma 116 exists, and it is not enough.** Proposition 444 is the nonlinear form of the device: the block variable replaces the path link as a coordinate, and the law in the new coordinates is a field of range two blocks. What is lost is the smallness: the Jacobian couples the coordinates with constants that do not vanish with $\beta$, so no single-coordinate argument applies at any coupling, and at $\beta=0$ the fiber law is no longer a product. At weak coupling the substitute is the source's chart around a small-field background (convexity, a Poincaré inequality with constant $60/\lambda$, decay at the rate $\alpha_G$), valid on the chart only.
5. **An observation on what "averaged" buys.** Hypothesis (F) of Theorem 114 is equivalent to a Poincaré inequality in the fiber for almost every coarse field, with one constant (Lemma B). So (F) is uniform in the coarse field, and large coarse fields cannot be discarded there. The split inequality itself is a statement in the mean; a proof of it that does not pass through (F) is the only way the averaged route could treat large fields in the mean.
6. **The crossover step.** With an averaging map the tower stays informative, and its top must sit at a physical scale where the coupling is strong. Between the last level where small-field methods apply and the first where a product-like law is available there are a few levels, with cubes of a few sites and couplings of order one. The inequality needed there is the split inequality (CR-S) below. It is not implied by the block Poincaré inequality at any level, and together with (H1) it implies the block Poincaré inequality at the weak edge. The alternative (CR-D) starts the tower at the weak edge and asks for a finite-box condition there, stable on a neighborhood of laws; it trades the crossover for a statement about the induced laws.
7. **First lemma.** The base case $\beta=0$ for the projected average (Lemma T): the split inequality for Haar measure. For the straight path it is the source's Theorem 110 and costs nothing; for $\widehat V$ it is open, has finite range, no small or large parameter, and isolates what the map itself costs. A first statable fact is proved here: Theorem 114 makes sense and its algebra holds for block-spin maps of any range (Lemma A, conjectured).

## Labels

- **source-claims**: every statement attributed to the source, read in its statement; no proof of the source was read for this note.
- **conjectured**: Lemmas A and B and the comparisons of E4 (mine, short, no second reader). Lemma T is **open**; nothing in it was attempted beyond the structure described.
- **reproduced**: the free-field numbers of E2 (exact momentum sums, one program of mine, four registered predictions, all held).
- **heuristic**: the description of the crossover in E4 where it speaks of the running coupling.

## Evidence

### E1. The maps, and what the source proves

Notation of the source (`main.tex:26176–26192`): periodic lattice of side $2L$, blocks $B(y)=2y+\{0,1\}^4$, the block tree gauge with fifteen tree links per block equal to $I$, 49 active links per block; $Q(U)=\sum_p\delta(U_p,I)^2$ and $Q_1$ the same on the coarse lattice; $P_x$, $x\in B(y)$, the sixteen paths of the pair $(y,\mu)$.

| map | definition | proved in the source | not available |
|---|---|---|---|
| straight path $V^{\rm p}$ | product along the straight path between block roots | fibers $G^{45\mathcal B}$ with Haar reference; coercivity for every field (Theorem 347, `:26226`) | "does not compose across scales": fields with $Q(U)/Q_k(V^{{\rm p},k}(U))=s\sin^2\frac\pi{2s}\le\frac{\pi^2}{4s}$, $s=2^k$ (Proposition 350, `:26331–26339`) |
| symmetric continuous average | — | none exists: for a continuous covariant normalized map the winding matrices of the positions add up to the identity (Proposition 351, `:26380–26394`) | — |
| cut-off average $V^\sharp$ (Bałaban's average with a cut-off) | $P_{2y}\exp(\frac1{16}\sum_x\log(P_{2y}^{-1}P_x))$ at small fields | continuous, covariant, normalized; first order equal to the block average; $Q_1(V^\sharp(U))\le2956\,Q(U)$ for every field (Theorem 353, `:26519–26545`); composition on torus-valued fields of small curvature (Theorem 355, `:26729`) | the equation $V^\sharp_k=c_k$ has two solutions over an open set (`:32638`; `:48901–48903`) |
| projected average $\widehat V$ | $P_{2y}\exp A$, $A=\frac1{16}\sum_x\Pi_{\mathfrak g}(P_{2y}^{-1}P_x)$ (`:32939–32946`) | real-analytic, covariant, normalized; equal to $V^\sharp$ to second order where the sixteen paths agree; the four energy bounds with constants $896$, $56$, $1344$, $2696$ (Proposition 440, `:32990–33008`); one solution of $\widehat V_k=c_k$ at every field, contraction $\frac78$, $\frac1{512}\le J\le\frac{3375}{512}$ (`:33059–33090`); global chart and law of the fiber (`:33354–33372`); the small-field chart, its Poincaré inequality and its decay with $\alpha_G=2.5\cdot10^{-4}$ (`:33504–33524`) | composition across scales; the energy bounds on coarse defects; labels, islands, the one-step and multiscale results (`:33595–33623`) |
| YM-R529 | a distinguished crossing with positive weight and a convex average of the others | global inverse, product chart, finite-range Jacobian, a coercive stationary center at small coarse curvature; a variant compatible with time reflection | same-family audit only (YM-R529r, conjectured); one step |

**The induced law of $\widehat V$ at one level** (from Proposition 444). The map $\Psi(U)=(\widehat V(U),z)$ from the active links to $\mathrm{SU}(2)^{4\mathcal B}\times\mathrm{SU}(2)^{45\mathcal B}$ is an analytic diffeomorphism with Jacobian $\prod_kJ_k$ and inverse $\Gamma$. Hence the Wilson law in the tree gauge is, in the coordinates $(c,z)$,
$$\frac1Z\,e^{-\beta S(\Gamma(c,z))}\prod_kJ_k(c_k;z)^{-1}\,dc\,dz,$$
the law of the block variables is $Z(c)\,dc/Z$ with $Z(c)=\int e^{-\beta S(\Gamma(c,z))}\prod_kJ_k^{-1}\,dz$, and the law of $z$ given $c$ is the normalized integrand. "The factor of a plaquette depends on $c$ and on links of $z$ based in blocks at $\ell^\infty$ distance at most two from the block of its base point, and $J_k$ on $c_k$ and on links of $z$ based in the two blocks of $k$" (`:33369–33372`).

**In what sense it stays close to a gauge law.** Three statements of decreasing strength are available, and none reaches SU(2) at more than one step.

- *Quadratic approximation, every scale* (for the linear block average $V$, to which $V^\sharp$ and $\widehat V$ are tangent). $16\,(dV(\varphi))_P$ is the sum of the curvatures of the sixteen translates of the square of side two, so $Q_k(V^{(k)}(\varphi))\le Q(\varphi)$ (`:25388–25397`); the effective form $S_k(w)=\inf\{Q(\varphi):V^{(k)}(\varphi)=w\}$ satisfies $Q_k\le S_k\le256\,Q_k$ for every $k$ (`:25600–25606`) and has an exponentially decaying kernel with constants independent of $k$ (`:25699–25717`). In that approximation the induced law is Gaussian with a local gauge-invariant form comparable to the plaquette form at the same coupling.
- *One step, every field, deterministic.* $Q_1(\widehat V(U))\le2696\,Q(U)$. Iterated it gives $2696^k$.
- *Several steps, nonlinear.* For $V^\sharp$ on torus-valued fields whose curvature is small at every scale (`:26729–26745`). For $\widehat V$ not proved (`:33611`).

What is not proved, in the source's words: "A one-step expansion of the calm weight $Z_\emptyset(c)$ of $\mathrm{SU}(2)$ as a Gaussian factor times a polymer remainder with the same properties is not proved here" (`:46470–46472`), and for the route with $\widehat V$ "the effective action at every scale with summable one-step errors" (`:33639`). For the linear model the one-step statement is exact: $\int e^{-\lambda q}=Z_qe^{-\lambda q'(\gamma)}$ with rare rough sets (`:46213–46235`).

### E2. The free field: straight paths against block averages

Exact momentum sums on periodic boxes ([`ym_am1_plaquette_flow.rs`](../../../../Rust/exact-transfer/examples/ym_am1_plaquette_flow.rs), `ledger/evidence/YM-AM1/plaquette-flow-output.txt`). One real component with weight $\exp(-\frac\kappa2\sum_pF_p^2)$; the variance of a closed current is $I/\kappa$; for linearized SU(2), $\kappa=\beta/4$ and $1-\langle\frac12\operatorname{tr}W\rangle\approx1.5\,I/\beta$. $I_{\rm s}(b)$: the boundary of the $b\times b$ square. $I_{\rm a}(b)$: its uniform average over the $b^4$ translates in a block, which is the coarse plaquette of the $k$-fold block average, $b=2^k$, by the identity quoted above. Box of side 64:

| $b$ | 1 | 2 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|
| $I_{\rm s}(b)$ | 0.5000 | 1.3693 | 3.2615 | 7.1677 | 15.113 | 31.101 |
| $I_{\rm s}(b)/b$ | 0.500 | 0.685 | 0.815 | 0.896 | 0.945 | 0.972 |
| $I_{\rm a}(b)$ | 0.5000 | 0.2348 | 0.1721 | 0.1554 | 0.1490 | (0.105) |
| $I_{\rm a}(b)/I(1)$ | 1 | 0.470 | 0.344 | 0.311 | 0.298 | (0.209) |

The entry in brackets has $b$ equal to half the box and is a finite-size value; at $b=16$ on the box of side 32 the same happens ($0.106$). For $b\le8$ the two boxes agree to $1.4\%$.

- *Straight paths.* $I_{\rm s}(b)/b$ increases toward the perimeter value $4\times0.2527=1.011$ (four sides, each with the self-energy of a static line). The angle of the coarse plaquette has variance of order $b/\kappa$. For SU(2) at $\beta=2.3$ the lowest-order deficit $1.5\,I/\beta$ is already $0.89$ at $b=2$ and $2.1$ at $b=4$: the coarse plaquette is disordered after one or two steps. This is the free-field form of the source's Proposition 350, and it confirms the coefficient that YM-L1 quoted from memory ($\exp(-1.5\,b/\beta)$).
- *Block averages.* $I_{\rm a}(b)$ decreases and converges (successive differences $0.063$, $0.017$, $0.006$), to about $0.145$, three tenths of the fine value. The averaged coarse plaquette is smoother than the fine one, at every scale; at $b=16$ its variance is one hundredth of that of the straight path.

All four registered predictions held.

### E3. The substitute for the device of Lemma 116

Lemma 116 gives three things for the straight path: (a) the block variable is a coordinate, with unit Jacobian; (b) in those coordinates the law is the Wilson specification, each coordinate coupled to eighteen others with coefficient at most $\beta/4$; (c) hence every conditional law given part of the block variables is a specification to which a single-link argument applies when $18\beta/4<1$.

**For $\widehat V$.**

- (a') holds: Proposition 444. The topological statement (`:26380–26394`) says where: a continuous covariant normalized map carries total winding one, and both $V^\sharp$ and $\widehat V$ put it on the straight-path position (`:26540–26542`, `:33007–33010`), so that link can be solved for. The block variable replaces the path link of each pair.
- (b') holds with range two blocks and many-body terms: the law of $(c,z)$ is $e^{-\beta S(\Gamma(c,z))}\prod J_k^{-1}$.
- (c') fails as a source of smallness. The path link $G(c_k;z,u,w)$ moves with Lipschitz constants $1$ in each of the seven non-path links and $\frac12$ in the inside links, "with no dependence on $\beta_W$" (`:33188–33199`); the response of the private links of a pair to an inside link is bounded by $24\beta_W+180.5$ (`:33245`). The constants $1$, $\frac12$, $180.5$ come from the Jacobian and the constraint and stay at $\beta=0$. In the coordinates in which conditioning on $c$ is explicit, the couplings are of order one at every coupling. In particular at $\beta=0$ the law of $z$ given $c$, with density $\prod_kJ_k(c_k;z)^{-1}$, is not a product, and the block variables need not be independent (two pairs that share a block share its inside links; I did not compute their covariance).

**So there are three layers, and their status.**

| layer | what it gives | status for $\widehat V$ |
|---|---|---|
| locality (B1) | the hypotheses (F), (X), ($\bar{\mathrm X}$), (D), (S), (L) and Theorem 114 can be stated (Lemma A) | holds |
| a global chart with local Jacobian | conditional laws given block variables are explicit local densities | proved in the source (Theorem 441, Proposition 444) |
| a small-field chart | convexity of the fiber action around a background, a Poincaré inequality $\operatorname{Var}(f)\le\frac{60}\lambda\int\lvert\nabla f\rvert^2$ for the fiber law conditioned on the chart, decay of covariances at the rate $\alpha_G$ (`:27338–27365`, `:27721` onward) | proved in the source on the chart, for backgrounds with plaquettes below about $10^{-12}$, with $\lambda\ge5.6\cdot10^{16}$ for SU(2) (`:27654–27655`) |
| the large-field remainder | the mass of the fiber law off the chart; a bound for every coarse field | not proved (`:27644–27645`; items (ii) to (iv) of `:48860` onward) |

**Lemma A (the chain can be stated for a block-spin map of any range).** Let $c$ be a block-spin map of range $r$ with blocks of side $b$ and put $T(x')=\{e:c_e\text{ is not }\mathcal F_{x'}\text{-measurable}\}$. Then $\sigma(c_{E\setminus T(x')})\subset\mathcal F_{x'}\subset\mathcal H_{x'}=\mathcal F_{x'}\vee\sigma(c)$, the two identities of the source's Proposition 109 hold for every gauge-invariant $\mu'$, and Theorem 114 holds with this $T$, provided the fine cubes are large enough that $T(x')$ contains the links of a coarse cube of side $n$ for the positions used in its last step.

*Proof.* Proposition 109 (i) is the orthogonal decomposition along $\mathcal F_{x'}\subset\mathcal H_{x'}$ followed by the contraction $\Pi_{\sigma(c)}$; (ii) is $\Pi_{\sigma(c_{E\setminus T})}(F\circ c)=(P_TF)\circ c$ and the Pythagorean identity along $\sigma(c_{E\setminus T})\subset\mathcal F_{x'}$. Neither uses the form of $c$. In the proof of Theorem 114 the map enters through these identities, through $w_{x'}(g)=(I-Q)\Pi_{\mathcal F_{x'}}(g\circ c)$, and in the last step through $\mu^c((F-P_{T(x')}F)^2)\ge\mu^c((F-P^c_yF)^2)$, which holds when $T(x')$ contains the links of the coarse cube at $y$, since then $P_{T(x')}$ conditions on less. $\square$ (I did not re-read the proof of Theorem 114 line by line for this; YM-HEX7 did for the straight path.)

For $\widehat V$ the range is one: $\widehat V_{y,\mu}$ depends on the links based in $B(y)\cup B(y+e_\mu)$ (`main.tex:7820–7830` for the cut-off average; the same paths).

**Lemma B ((F) is uniform in the coarse field).** For any block-spin map, (F) holds with constant $C_F$ if and only if, for $\mu^c$-almost every $c$ and every real gauge-invariant $h$,
$$\operatorname{Var}(h\mid c)\le\frac{C_F}{n'^4}\sum_{x'}\mathbb E\bigl[\operatorname{Var}(h\mid\mathcal H_{x'})\bigm|c\bigr].$$

*Proof.* Apply (F) to $f=(\psi\circ c)\,h$ with $\psi$ bounded, coarse and gauge invariant. Since $\sigma(c)\subset\mathcal H_{x'}$, both sides carry the factor $\psi(c)^2$ inside the integral over $c$. As $\psi$ is arbitrary the integrand is non-positive almost everywhere; a countable dense family of $h$ gives the statement. The converse is integration. $\square$

The right side is the Dirichlet form of the dynamics that resamples cubes inside the fiber. So (F) asks for a spectral gap of that dynamics in every fiber, with one constant: it is a statement for every coarse field, as the supremum condition (D) of the source is. The hypothesis (A) of the source, $\mu'(\operatorname{Var}(f\mid c))\le C_A\mathcal E'_{n'}(f)$, and the split inequality are in the mean, because $\mathcal F_{x'}$ does not contain $\sigma(c)$ and a function of $c$ does not factor out of $\mathcal E'_{n'}$. Theorem 114 proves the split inequality through (F), and so inherits the uniformity. Two consequences for the route: the large-field problem is fully present in (F); and the only place where "in the mean" could help is a proof of the split inequality, or of (A) and (B), that does not pass through (F). The source's bounds in the mean over the coarse field (`:48950–48963`) are of the second kind and are not yet inequalities for every $f$.

**(S) and (L) for $\widehat V$.** (S) asks how much the fine exterior of a cube knows about the block variables of an inner cube beyond the coarse exterior. In the chart the fine links are $\Gamma(c,z)$: a link outside the cube depends on $c_k$ only for pairs within two blocks, and on distant ones through the law of $z$. So with a collar of three blocks or more, (S) is a decay statement for the fiber law, which the source has on the small-field chart at the rate $\alpha_G$, and nowhere else. (L) concerns the law $Z(c)\,dc$ alone. In the quadratic approximation it is a Gaussian law with the local form $S_k$, and the reduction of YM-D1 to one-particle correlations applies; I did not compute them. For SU(2) it needs the effective action, which is the open item of E1.

### E4. The crossover step

**Where it is.** With an averaging map the levels of a tower carry gauge-like laws whose coupling runs. For the conclusion of Theorem 66 to be a gap of the physical size, the block Poincaré constant must be of order one, which fixes the physical cube $\ell$ at the scale where the coupling is strong. So the top of the tower is at strong coupling and its bottom at weak coupling, and the tower crosses the window of couplings in which neither the small-field chart nor a product-like law is available. In that window the cubes of the tower have few sites: $n_j=2n_{j-1}+\mathrm{const}$ with $n_0$ of the order of the correlation length at the top. This paragraph is a heuristic about the running; the statements below do not depend on it.

**(CR-S), the split inequality across the window.** Let $j_{\rm s}<j_{\rm w}$ be the levels at the strong and the weak edge. For $j_{\rm s}<j\le j_{\rm w}$, all tori of the tower and every real gauge-invariant $f$ of the level-$j$ field,
$$\frac{\mu_j(\operatorname{Var}(f\mid c_j))}{C_{A}}+\frac{\mathcal E^{\mu_{j-1}}_{n_{j-1}}(F_f)}{C_{B,j}}\le\mathcal E^{\mu_j}_{n_j}(f),\qquad\prod_{j_{\rm s}<j\le j_{\rm w}}C_{B,j}\le\Gamma_{\rm cr},$$
with $c_j$ the projected average on the lattice of level $j$ and $\mu_j$ the image of the Wilson measure at the finest level.

**How it compares** (source's Theorems 94 and 100, valid for every block-spin map).

- $\mathrm{BP}$ at level $j$ implies $\mathrm{BP}$ at level $j-1$ with the constant multiplied by $(n_j/(2n_{j-1}))^4$ (descent), and implies (A) at level $j$ with $C_A=1/\varpi_j$. It does not imply (B), the bound of the coarse Dirichlet form of the conditional mean by the fine one, which is where ($\bar{\mathrm X}$) enters.
- (CR-S) and $\mathrm{BP}$ at level $j_{\rm s}$ imply $\mathrm{BP}$ at level $j_{\rm w}$ with $\varpi\ge\min(\varpi_{j_{\rm s}},1/C_A)/\Gamma_{\rm cr}$.
- So (CR-S) is not implied by the block Poincaré inequality at any level, and with (H1) placed at the strong edge it is at least as strong as the block Poincaré inequality at the weak edge: a spectral gap for the resampling of cubes of physical size $\ell$ in a law at a coupling of order one, on a lattice whose spacing is a fraction of $\ell$.
- (H1) at the strong edge is a statement about a law that should be close to a product. For the straight path that closeness is perimeter decay and the product is Haar. For $\widehat V$ the base case is not trivial even at $\beta=0$ (E3), which is Lemma T.

**(CR-D), the alternative: start the tower at the weak edge.** There are $n_{\rm w}$, $\alpha<1$ and a neighborhood $\mathcal N$ of a reference law at the weak edge, in a metric on specifications of cubes of side $n_{\rm w}$ that is uniform in the exterior, such that the finite-box Dobrushin–Shlosman condition $D^0_L(n_{\rm w},\alpha)$ of the source (`main.tex:6133–6138`) holds for every law in $\mathcal N$ (a condition of Dobrushin–Shlosman type on one box, which the source defines for the Wilson measure); and the level-$j_{\rm w}$ laws of the towers lie in $\mathcal N$ for every depth. Then $\mathrm{BP}$ holds at the weak edge (the source's Proposition 67), and the tower needs the split inequality only below it, at weak coupling. The first half is a finite computation in principle, at one coupling and one box; it is the subject of the parallel packet DS1 and I do not develop it. The second half is closeness of the induced laws to a fixed law in a strong metric: the effective action at every scale with summable errors, which is item (c) of the source's own list.

Either way the crossover costs one statement that no present method reaches, and (CR-D) at least separates a finite problem from an analytic one.

### E5. A first lemma

**Lemma T (the base case $\beta=0$ for the projected average; open).** Let $\lambda$ be Haar measure on the links of $\Lambda_{2L}$ and $c=\widehat V$. There are $C_F$, $C_X$ and $n_*$, independent of the torus, such that for $n'\ge n_*$ and every real gauge-invariant $f$ and coarse $F$:
$$\lambda(\operatorname{Var}(f\mid c))\le C_F\,\Phi(f),\qquad\sum_{x'}\bigl\lVert\Pi_{\mathcal F_{x'}}\bigl((F-P_{T(x')}F)\circ c\bigr)\bigr\rVert^2\le\frac{C_X}{n'}\sum_{x'}\lVert F-P_{T(x')}F\rVert^2 ,$$
and hence the split inequality $\mathrm S(n',n;C_A,C_B)$ with $C_B\le1+C/n'$.

*Why this one.* For the straight path it is the source's Theorem 110 with $\rho=0$ and $C_A=1$, because the fibers of Haar measure are products. It is the statement that the strong end of any tower with $\widehat V$ needs before a coupling enters. It has no small and no large parameter, so it measures what the map itself costs.

*Why it can be attacked.* Under Haar measure the groups of links "inside links of a block" and "private links of a pair" are independent, and $c_k$ is a function of three of them: the private links of $k$ and the inside links of its two blocks. So the coarse field is a factor of independent cells with dependence at distance one, the fine exterior of a cube is independent of the cells inside it, and only pairs within one block of the boundary of the cube link the two. This is the situation of Theorem A of YM-AX1 with one more layer, and its counting lemma is the tool to try for the second inequality. For the first, the law of the seven non-path links of a pair given $c_k$ and the inside links has density $J^{-1}$ between $\frac1{512}$ and $\frac{3375}{512}$ with respect to Haar measure, so each pair has a Poincaré constant within a factor $3375$ of the Haar one; what has to be shown is that the inside links, each shared by eight pairs, do not destroy it.

*What a finite box can test.* Under Haar measure the links can be sampled independently, with no Markov chain. On a box of $4^4$ blocks one can estimate the covariance of neighboring block variables and the one-plaquette ratio of ($\bar{\mathrm X}$). I did not write that sampler: it is not exact, and the packet asked for an exact control, which is E2.

**Two further candidates, not chosen.** (i) In the free field with the linear block average, the constants of (S), (L) and ($\bar{\mathrm X}$) for linear functionals are exact linear algebra of the kind of YM-LEM7 and YM-D1, to be compared with the straight-path values $0.44$, $0.28$, $0.16$; it is a computation and decides whether the boundary-over-volume scaling survives the change of map. (ii) A bound in the mean on the coarse plaquette of $\widehat V$ under the Wilson measure with a constant close to the free-field value of E2 in place of $2696$; it is the first quantitative form of "stays close to a gauge law" and I see no proof.

## Not done / not checked

- I read the source at the cited lines, statements only. Its treatment of averaging maps runs over more than twenty thousand lines; the table of E1 follows its own summaries (`:33595–33675`, `:48860` onward) and may miss results that bear on the averaged route.
- No reader of another family for Lemmas A and B or for the comparisons of E4. Lemma A rests on an inspection of where the map enters the proof of Theorem 114, not on a rereading of that proof.
- Lemma T was not attempted.
- The free-field computation is for the linear block average of the quadratic approximation, not for $\widehat V$; the last column of its table is affected by the size of the box.
- The running of the coupling under an averaging map, on which the picture of the crossover rests, is not proved anywhere I know of in the form needed.
- YM-R529 was read in its summary and its audit only.

## Questions for the PI

1. The note YM-L1 should cite the source's Proposition 350 for its E6; I will add a bullet there if you agree, since that branch is logged at a fixed commit.
2. Lemma B changes what "averaged" means for the route: only the split inequality is in the mean. Should the next packet look for a proof of the split inequality, or of (A) and (B), that does not pass through (F)?
3. Lemma T or the free-field constants for the block average (candidate (i)): which first? The second is a day of computation with the existing program; the first is a proof.

## Resume here

The shortest next steps: (1) Lemma T, starting from the independence structure described in E5; (2) the free-field constants of (S), (L), ($\bar{\mathrm X}$) for the linear block average; (3) a reading of the source's Sections on islands and labels for statements in the mean that could feed (A) and (B) directly.
