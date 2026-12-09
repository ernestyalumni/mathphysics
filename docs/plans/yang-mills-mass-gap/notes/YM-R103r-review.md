# YM-R103r. Independent review of YM-R103 (physical rotor gap by a gauge-invariant slab expansion)

Reviewed object: commit `4f62b30`, note `notes/YM-R103-physical-rotor-gap.md` (cited below as R103:line), evidence `ledger/evidence/YM-R103/`. Reviewer: Claude Opus 5.5 (session `claude-r103r`); the author is Codex, so this is the cross-family review. Method: rederivation of every step on paper, replay of the committed controls, and an independent exact check in Rust (`ledger/evidence/YM-R103r/check/`).

## Result

**Verdict: accept with changes.** No mathematical error was found. Every step of the finite-volume chain holds as written, two counting constants are lossy but valid, and the limit $B\Delta\to6$ holds. Required changes: finding 1 (the note cites an "independent cross-family review" that exists only as a text-only draft), finding 3 (side $L\ge4$ is necessary, and the theorem is false at $L=3$), and findings 4, 6, 7 and 10 (precision of statement, dependence on YM-R98c, section order).

Strongest surviving statement (**conjectured**, a paper proof now reviewed by rederivation). Consider the SU(2) continuous-time Hamiltonian $H=-\sum_e\Delta_{S^3,e}/(2B)-b\sum_p\operatorname{Tr}U_p/2$ on a periodic cubic spatial lattice with fixed mesh and side $L\ge4$. If $u=3T/(2B)>15\ln2$ and $e^{bT}-1\le e^{-4u}$, then the gauge-invariant gap satisfies $B\Delta_L\ge6(1-15\ln2/u)$, uniformly in $L$. Such a $T$ exists if and only if $bB<c^*=\log_2(1+2^{-60})/10\in[1.25133847805270,\,1.25133847805271]\times10^{-19}$. Equivalently, $B\Delta_L\ge6(1-60/p)$ whenever $bB\le c(p)=6\ln(1+2^{-p})/(p\ln2)$ with $p>60$. Hence $\lim_{bB\downarrow0}\inf_{L\ge4}B\Delta_L=6$ without any infinite-volume input. If YM-R98c is granted, the same bound and limit hold in its infinite-volume physical reconstruction.

What it does not give. The theory is the continuous-time Kogut–Susskind-type rotor Hamiltonian at fixed spatial mesh, obtained in YM-R98 as a limit of anisotropic Wilson transfers ($\beta_t=B/h\to\infty$, $\beta_s=bh\to0$). The window lies at astronomically strong spatial coupling. The certified gap approaches $6/B$ only logarithmically: $(6-B\Delta_{\rm cert})\ln(1/bB)\to360\ln2\approx249.5$. The result says nothing about the isotropic Wilson theory at any $\beta$, the tuned trajectory, the spatial continuum, growing physical volume, or the seed.

## Labels

- Finite-volume theorem (2) for $L\ge4$, uniform in $L$, and $\lim_{bB\downarrow0}\inf_{L\ge4}B\Delta_L=6$: **conjectured** (paper proof, rederived here step by step; no error found).
- Infinite-space clause of (2) and the limit (3) for the YM-R98c reconstruction: **conjectured**, and conditional on YM-R98c (itself conjectured, under separate review).
- Window endpoint $c^*\approx1.25134\times10^{-19}$, the cluster constants $(d+1)S\le33/388<1$, and $d=14$: **verified**. The author computed them, and this review recomputed them with exact rational enclosures in a different model family (`ledger/evidence/YM-R103r/check.txt`).
- Exact trade-off table $c(p)$, the girth and animal counts, and the non-abelian invariant dimensions for Q8 and 2T: **reproduced** (new computations of this review, exact arithmetic, single run).
- Failure of the statement at $L=3$: **conjectured** (a paper argument, finding 3, resting on the exact girth-3 count in check D).
- Replay of the author's controls: **reproduced** (byte-identical outputs).

## Evidence

### 1. The theory and its normalization

R103:5 takes the Hamiltonian of YM-R98 (`4f62b30:docs/plans/yang-mills-mass-gap/notes/YM-R98-time-columns-hamiltonian.md:57-59`), in which $\tau(U)=\operatorname{Tr}U/2=\cos\theta$ (same file, lines 17 and 61) and the Laplacian has eigenvalue $-(d^2-1)$ on dimension $d$. A fundamental link therefore costs $e=3/(2B)$, an elementary fundamental plaquette costs $4e=6/B$, and $BH=-\sum\Delta/2-bB\sum\tau$ depends on $bB$ alone (R103:18). The perturbation $-b\sum_p\operatorname{Tr}U_p/2$ of R103:5 is the same as the $-b\sum_p\tau(U_p)$ of YM-R98c (`4f62b30:.../notes/YM-R98c-infinite-space-rotor.md:5`). All checked; consistent.

### 2. Rederivation, step by step

| Step | Location | Verdict |
|---|---|---|
| Dyson grouping by the set $M$ of used plaquettes: $\sum_{k_p\ge1}\prod_p(bT)^{k_p}/k_p!=\prod_p(e^{bT}-1)=z^{\lvert M\rvert}$, using $\lVert\tau\rVert\le1$ and contractive heat factors | R103:26 | holds as written |
| Tensor factorization for link-disjoint subsets, by shuffling the two time-ordered words | R103:26, R103:74 | holds as written |
| $P/Q$ insertion: an untouched link keeps $PP$ (factor $P$) or $QQ$ (norm $w=e^{-eT}$, since $e$ is the first nonzero eigenvalue) | R103:28 | holds as written |
| Cell graph of maximum degree $d=12+2=14$ | R103:28 | holds for every $L\ge3$ (check C: every link has exactly 12 equal-time co-plaquette neighbors for $L=3,\dots,6$; 10 at $L=2$) |
| Every occupied cell is paid by $w$ (untouched $QQ$), by a marked hull ($w^{h_i}$), or by a plaquette ($z\le w^4$ by (1), with at most four distinct cells), so a pattern on $m$ cells weighs at most $w^m$ | R103:30 | holds as written |
| Exact hard-core polymer representation with incompatibility meaning intersection or adjacency: the occupied set decomposes uniquely into components that are link-disjoint at each time and separated along each link by a $P$ label | R103:34 | holds as written |
| $\lvert a(A)\rvert\le(32w)^m$: at most $m$ magnetic candidates, at most $2m$ boundary bits, four mark choices, and $4\cdot8^m\le32^m$ | R103:36 | holds; lossy (finding 5) |
| Gauge-averaging lemma: a gauge-invariant vector whose $Q$ set has a degree-one site vanishes, because the site average acts on one nonconstant link factor and is $P$ there | R103:36 | holds as written (check D, exact for Q8 and 2T) |
| Every occupied unmarked slab of a nonzero isolated pattern has at least four cells | R103:36 | holds exactly when $L\ge4$ (girth 4); fails at $L\le3$ (finding 3) |
| Connected supports of size $k$ through a cell number at most $d^{2(k-1)}$ (depth-first walk of length $2(k-1)$) | R103:40 | holds (check C: 1, 14, 233, 4160, 77260, 1472050 for $k=1..6$, far below $196^{k-1}$) |
| $S=x/(1-d^2x)$ with $x=32e/D$, and $(d+1)S<1$; hence $\sum_{A'\not\sim A}v(A')e^{\lvert A'\rvert}\le\lvert A\rvert$ | R103:42-45 | holds (check B: $(d+1)S\le8.30066\times10^{-2}$ with the rational upper bound of $e$; $33/388$ with $e<11/4$) |
| Rooted tree-graph bound, giving at most $S$ for the tilted connected sum through a cell (Kotecký–Preiss with $a(A)=\lvert A\rvert$; Penrose tree bound; both standard, cited from memory, unverified) | R103:45-50 | holds as written |
| (4): a cluster depending on both marks spans the $n-1$ unmarked slabs between them; each such slab carries at least four cells of one polymer, so $\sum_j\lvert A_j\rvert\ge4(n-1)$; Cauchy estimate on the polydisk $\lvert\lambda_i\rvert\le r_i$ | R103:52-56 | holds as written |
| Finite-volume spectral gap: the Laplace transform at the times $nT$ excludes spectral mass of $(O-\langle O\rangle)\psi$ in $(0,g)$; $\psi$ is continuous and strictly positive, hence bounded below, so the vectors $O\psi$ are dense in the physical space; the whole torus may serve as the hull | R103:61 | holds as written |
| Infinite space: the finite-volume gap applies to the reflection-form vectors of centered gauge-invariant words, whose norms are at most $4\lVert F\rVert_\infty^2$; the inequality passes to the YM-R98c limit; centered words are dense | R103:63 | holds, given YM-R98c (findings 6, 7) |
| Lower half of (3): with $T=\log(1/\epsilon)/(8e)$, (1) holds once $\epsilon<D^{-8}=2^{-120}$, and $g\to4e$ | R103:65 | holds (eventually means $\epsilon<2^{-120}$) |
| Upper half of (3): $C_0(s)=e^{-4es}/4$ (each fundamental matrix element decays like $e^{-es}$, and $\int\chi_2^2=1$); local convergence as $b\downarrow0$ uses the YM-R98c comparison, whose constants (block $4B$, 32, $17/16$, rate $\log2/(4B)$) are uniform for $bB$ in any $[0,c_0]$ with $c_0<1/256$ (YM-R98c lines 19-29); and $C(s+h)\le e^{-h\Delta}C(s)$ | R103:65 | holds, given YM-R98c |
| Window: with $u=eT$, (1) reads $u>\ln D$ and $b/e\le\ln(1+e^{-4u})/u$; the right side strictly decreases in $u$, so the window is the open interval $bB<c^*$ | R103:76 | holds; $c^*=\log_2(1+2^{-60})/10$ exactly |

### 3. Replay of the committed evidence

From `ledger/evidence/YM-R103` at `4f62b30`, single thread, `nice -n 19`, behind the shared lock:

    python3 support_gas.py     -> output identical to support-gas.txt (diff empty)
    python3 electric_square.py -> output identical to electric-square.txt (diff empty)

What these test. `support_gas.py` is a $\mathbb Z_2$ model on two plaquettes over four slabs. It confirms that the hard-core polymer gas reproduces the transfer exactly and that separated sources give a zero mixed derivative. Its assertion `active.bit_count() >= 4` holds trivially, because every $\mathbb Z_2$ cycle in that geometry has at least four links. `electric_square.py` checks the normalization $6$ on an isolated square, a single-plaquette graph rather than the lattice. Its gap $6+7b^2/120+\dots$ increases with $b$, unlike the lattice band of YM-R100. Neither tests the non-abelian lemma, as R103:76 itself says.

### 4. Independent check (Rust, exact)

    cd ledger/evidence/YM-R103r/check
    CARGO_TARGET_DIR=<private> flock <lock> nice -n 19 cargo build --offline -j 1 --release
    flock <lock> nice -n 19 <private>/release/ym-r103r-check > ../check.txt   # 4.8 s, all assertions pass

Decisive outputs (`ledger/evidence/YM-R103r/check.txt`):

- **A (window).** $\ln2$ is enclosed to 30 digits by the artanh(1/3) series with a tail bound, and $\ln(1+x)\in[x-x^2/2,\,x-x^2/2+x^3/3]$. The endpoint is $c^*\in[1.25133847805270,1.25133847805271]\times10^{-19}$, which rounds to the note's $1.25134\times10^{-19}$, and $c^*<1/256$. A certified interior point: $u=15\ln2_{\rm hi}+10^{-7}$ satisfies (1) for $bB\le1.25133796548\times10^{-19}$, within relative $4.1\times10^{-7}$ of $c^*$; there $Bg\le5.771\times10^{-8}$. Exact trade-off $c(p)$, where $Bg=6(1-60/p)$:

  | $p$ | $Bg$ | $c(p)$ | remark |
  |---:|---:|---|---|
  | 60 | 0 | $1.2513384\times10^{-19}$ | window end |
  | 62 | 0.1935 | $3.0274318\times10^{-20}$ | above YM-R98 $\log2/6$ and YM-R98c $\log2/4$ |
  | 80 | 1.5 | $8.9502702\times10^{-26}$ | free single-edge rate |
  | 120 | 3.0 | $5.4268155\times10^{-38}$ | half the free plaquette value |
  | 240 | 4.5 | $2.0413411\times10^{-74}$ | $g$ exceeds $3e$ beyond this point (finding 3) |
  | 6000 | 5.94 | $9.5323626\times10^{-1810}$ | |

- **B (cluster constants).** $e\in[2.718281828459045235360287,\ \ldots288]$; $d^2x=5.20297\times10^{-1}$, $S\le5.53378\times10^{-3}$, $(d+1)S\le8.30066\times10^{-2}$. With $e<11/4$ the value is exactly the author's $33/388$.
- **C (geometry).** Co-plaquette degree 12 for $L\ge3$ (10 at $L=2$). Spatial girth 2, 3, 4, 4, 4 for $L=2,\dots,6$. Animal counts as in the table of section 2.
- **D (gauge-averaging lemma, non-abelian).** Q8 and the binary tetrahedral group 2T are built explicitly as unit quaternions; closure is checked and the classes computed (2T: sizes 1, 1, 6, 4, 4, 4, 4). By the character formula, the invariant dimension on $\bigotimes_{e\in E}L^2_0(G)$ is $\lvert G\rvert^{-\lvert V\rvert}\sum_{c}\prod_v\lvert K_{c_v}\rvert\prod_{(s,t)}([c_s=c_t]\lvert G\rvert/\lvert K_{c_s}\rvert-1)$, an exact integer. The leaf identity $\sum_c\lvert K_c\rvert([c=c']\lvert G\rvert/\lvert K_c\rvert-1)=0$ holds for every class: this is the finite-group form of the statement that the site average is $P$ on the only excited link. Exhaustively over all connected link sets of size at most 4 through a fixed link (1011 sets at $L=4$, of which 905 have size four), no set with a degree-one site carries an invariant vector. The smallest supporting size equals the girth: 4 at $L=4,5$ (the four plaquettes, plus the winding line at $L=4$; dimensions 1, 4, 6 for Z2, Q8, 2T), 3 at $L=3$ (the winding triangle), 2 at $L=2$. Named sets on $L=6$, with dimensions (Z2, Q8, 2T): two plaquettes sharing a link with all 7 links excited (0, 15, 57); all 12 edges of a cube (0, 1437, 392697); plaquette with a dangling link (0, 0, 0). The binary control therefore admits a different family of supports from any non-abelian group.

### 5. Findings

1. **Unsupported review statements (required).** R103:20 says "Independent cross-family review rebuilt the finite-volume theorem and recovered (3) using YM-R98c", and R103:76 says "R90 independently recomputed the connected estimates, both finite controls, and both sides of (3)". The pin's commit subject calls this "the independent four-link audit". No note, evidence path or commit of such a review exists on any branch of this repository or on `master` (searched December 8 and again December 9). The PI's note of December 8 on the tracker (item 13) states that the text-only drafts of December 7 are not reviews, and protocol §5 requires that a citation be opened. "R90" also collides with the unrelated packet YM-R90. Delete both sentences, or replace them with a reference to this review. This is the same defect the companion reviews YM-R98br and YM-R84cr reported in their packets.
2. **No non-abelian evidence for the four-link lemma at the pin (recommended).** The only control is $\mathbb Z_2$, which cannot test it (R103:69, 76). Check D supplies an exact non-abelian test. The note may cite it or add its own.
3. **$L\ge4$ is necessary, not only sufficient (required).** At $L=3$ the length-three Polyakov line is a gauge-invariant state of free energy $3e=9/(2B)$, so the physical gap at fixed $L=3$ tends to $3e$ as $b\to0$. But $g(T)>3e$ whenever $eT>4\ln D$, which (1) permits for $bB<c(240)\approx2.04\times10^{-74}$. The bound (2) would therefore be false at $L=3$. The proof fails exactly at the four-cell step, since the girth is 3 (checks C and D). R103:5 should say that the hypothesis is sharp. For non-cubic boxes, every side must be at least four.
4. **Precision of the statement (required, minor).** "Physical excitation energy" (R103:10) should read $\inf\sigma(H|_{\mathcal H_{\rm phys}\ominus\psi})-E_0$. The best bound is the supremum over admissible $T$, namely $B\Delta_L\ge6(1-15\ln2/u_{\max}(bB))$; the closed form $c^*=\log_2(1+2^{-60})/10$ may replace the decimal.
5. **Lossy constants (optional).** A $Q$ label on a boundary lies between two occupied cells of the same link, so at most $m$ boundary bits occur, not $2m$ (R103:36). This gives $\lvert a(A)\rvert\le4(4w)^m\le(16w)^m$. The Kotecký–Preiss condition closes for $D\ge16e(d^2+d+1)\approx9.18\times10^3$ (check B), instead of $D=32768$. By a floating estimate this enlarges the window about 185-fold, to about $2.3\times10^{-17}$. No conclusion changes.
6. **Word class (required, minor).** R103:63 applies the bound to "bounded" words. The YM-R98c reconstruction is built from bounded **continuous** gauge-invariant words (YM-R98c line 54). The step is unaffected, since YM-R98c gives total-variation convergence of finite-time marginals (line 41), but the wording should match.
7. **Dependence on YM-R98c (required).** The infinite-space clause of (2) and both halves of (3) use YM-R98c: uniqueness of the limit, local convergence, and $b$-uniform boundary constants. YM-R98c is itself conjectured and under separate review. R103:14 should say so. The self-contained statement deserves to be stated in its own right: for every $L\ge4$, $B\Delta_L\ge Bg(T)$, and $\lim_{bB\downarrow0}\inf_{L\ge4}B\Delta_L=6$. The upper half follows at fixed $L=4$ from continuity of the eigenvalues of $H_0+bV$ with $V$ bounded, together with $\Delta_4(0)=4e$.
8. **Quantitative content (recommended).** "Extremely conservative" (R103:69) should carry numbers. The certified value exceeds the YM-R98c rate $\log2/(4B)$ only for $bB\lesssim3\times10^{-20}$, the free single-edge rate $3/(2B)$ only for $bB\le8.95\times10^{-26}$, and half of $6/B$ only for $bB\le5.43\times10^{-38}$. The deficit decays like $250/\ln(1/bB)$.
9. **YM-R100 coefficient.** R103 does not use the coefficient $6-(71/840)(bB)^2$ of YM-R100 (no occurrence in the note or its evidence), and it says nothing about it. The two agree at zeroth order. YM-R100 excludes $L=4$ because of winding lines degenerate with the band; R103 includes $L=4$, which is consistent, since (2) lies strictly below $4e$. No change is needed.
10. **Section order (required, minor).** Protocol §5 asks for Result, Labels, Evidence, Not done, Questions. The note has instead "Statement and status", derivation sections, and "Evidence and outstanding work", with the labels inside the statement.

## Not done / not checked

- I did not compute the YM-R100 coefficient $71/840$; R103 does not depend on it.
- I did not re-review YM-R98c itself; its uniqueness, local convergence and $b$-uniform constants are taken as stated (review YM-R98cr is separate). I read the lines cited above and checked that the constants R103 uses are $b$-uniform as claimed.
- I did not open sources for the Kotecký–Preiss criterion or the Penrose tree-graph bound in this session (from memory, unverified). The rederivation used them in their standard form.
- The finite-group check uses Q8 and 2T, not SU(2) itself. The lemma is group-independent, and the leaf identity is the exact finite-group form of the Haar argument. I did not test larger link sets exhaustively beyond size 4, only the named configurations.
- No Lean formalization was attempted.
- The 185-fold window enlargement in finding 5 is a floating estimate.

## Questions for the PI

1. Should R103 be asked to state the self-contained finite-volume limit (finding 7) as its main result, with the infinite-space clause marked conditional on YM-R98c?
2. The pin's commit subject records an "independent four-link audit" that does not exist in the repository. Commit messages cannot be changed without rewriting the branch. Is a correcting sentence in the note enough, or should the board record it?
