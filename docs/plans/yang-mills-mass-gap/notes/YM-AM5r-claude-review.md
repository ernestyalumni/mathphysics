# YM-AM5r. Cross-family review of the local projected renormalization group near Haar (YM-AM5a, YM-AM5b, YM-AM5c)

Claude Opus 5.5 (tracker name `claude-opus55-rrev2`), December 19, 2026. Reviewed (Codex): [YM-AM5a](YM-AM5a-linearized-projected-map.md) at `374294bc`, [YM-AM5b](YM-AM5b-local-interaction-map.md) at `d3b8dd67`, [YM-AM5c](YM-AM5c-periodic-projected-comparison.md) at `426bb087`, all ancestors of this branch, on top of YM-AM3 (`faa5024b`). AM5c composes with YM-AM6 and YM-AM4, which are **not** on this branch; their tips are on the tracker, and I reviewed AM6 separately (YM-AM6r). Source: Hexagon 2610.00341v7, `main.tex:line`, printed numbers.

## Result

**Verdicts.** AM5a: **ACCEPT** (no change required). AM5b: **ACCEPT WITH CHANGES** (no error found in the steps I followed; sizes and scope to be stated; several limits followed only in outline). AM5c: **ACCEPT WITH CHANGES** (protocol: its two dependencies are off the branch; scope sentence). All three stay **conjectured**.

1. **AM5a, one-cell annihilation, verified by hand and by an independent computation.** For a pair $(y,\mu)$ the active-type crossings $\ell_a$ (some $a_\nu=1$, $\nu>\mu$) enter $\widehat V_{y,\mu}$ only through $u_a\ell_a$ and $\ell_aw_a$, and $(\ell_a,u_a\ell_a,\ell_aw_a)$ are independent Haar, so $\ell_a$ is independent of $c_{y,\mu}$; covariance of the line specification and the transitivity of the gauge group on an open line make the law of the crossing vector given all coarse links a function of $c_{y,\mu}$ only. The tree-type edges of a one-cell box form the spanning tree "raise the highest zero coordinate" of $\{0,1\}^S$, $2^{\lvert S\rvert}-1$ edges, so $Tf$ is a gauge-invariant function on a tree, hence constant. A registered Monte Carlo that computes the projected average from **raw, not gauge-fixed** Haar links with the source's block-tree paths (so it does not use AM5a's chart reasoning) finds all 168 correlations of the 24 corner plaquettes with seven coarse functions, including coarse rectangles that reach the neighboring links on both lines, consistent with zero (max $\lvert z\rvert=2.56$ at $1.5\times10^6$ samples per plane, standard error $8\times10^{-4}$), while the $1\times2$ and $2\times1$ fine rectangles, boxes one unit wider, correlate with the coarse plaquette at $0.084$–$0.088$ ($z\approx100$) and $0.040$–$0.043$ ($z\approx50$) (E3).
2. **AM5b, nonlinear map.** I followed the weighted hereditary comparison (4)–(7) with the constants (5) (the base part is $\frac{2C_0}\ell e^{\lambda(\ell+2)}=0.6429<\frac23$), the three-function bound (9), the derivative formulas (14) (rederived), the insertion decomposition (13), the mixed-difference representation (18) and its two bounds, the interpolation (21) ($\lambda''=\frac54\gamma>\gamma$), the box Möbius inversion (22)–(24) and the iteration (25). No error found.
3. **AM5c, periodic comparison and tower.** I followed (2), (3), (6), (7) and the oscillation count giving (1), and checked the composition of Section 5 against AM4's density-transfer lemma, which I rederived ((8)–(12) of AM4 hold as written), and against the AM6 split (reviewed). No error found.

**The decisive question: what regime the tower covers.** It covers a **fixed** bare law in an astronomically small neighborhood of product Haar: the SU(2) Wilson action at a fixed $\beta_W\le\beta_0$, or any translation-invariant, gauge-invariant, exponentially local perturbation of Haar of norm at most $p_*$, at every depth and on every large torus. $p_*$ is not computed in AM5b; the AM6 split alone needs $p\lesssim4\times10^{-37}$ ($\beta_W\lesssim9\times10^{-39}$), and the proof of AM5b (25) allows a transient growth of the intermediate norms by up to $M_0^{s_0}$, $M_0\approx16$, $s_0=24$ from AM5a (5) at $\gamma=1.06\times10^{-5}$, so the radius the proof certifies for the finest law is far smaller still: with the bounds as written, every level stays inside AM6's neighborhood only if the finest norm is below about $4\times10^{-37}/16^{24}\approx6\times10^{-66}$ (the factor 16 is a counting bound and probably far from sharp, but it is what the proof gives). It **does not reach any coupling that grows with the cutoff**: the Wilson action at $\beta$ has norm $48e^\gamma\beta$, so any $\beta_k\to\infty$ leaves the neighborhood at the first $k$ with $\beta_k>\beta_0$. Along the tower the induced interactions contract to zero: the flow runs to the infinite-temperature fixed point, the opposite end from the physical flow, which starts at weak coupling at the finest scale. For the Wilson law in this range, the conclusion $\mathrm{BP}(n_k,\varpi)$ is already the source's Corollary 74 ($\lvert\beta_W\rvert<\frac29$, every $n$, every torus, `main.tex:6440–6452`), and at fixed bare coupling with $a_k\to0$ the correlation length in physical units tends to zero, so Theorem 66 (`main.tex:6109–6125`), which yields a gap only for a nontrivial limit, gives nothing here (this last point is standard reasoning, not a theorem of the source). What is new is the mechanism: the split inequality for the **non-Wilson induced laws** of the projected map (link 8 of YM-SYN1; listed as not proved at `main.tex:9662–9665`), in a neighborhood of Haar. It could serve as the infrared end of a physical tower only if a separate argument brought the induced law into this neighborhood at some scale; that crossover is a confinement statement and is open.

Changes requested:

- AM5b (a): state $\gamma=\log(4/3)/(2(\ell+8))=1.06\times10^{-5}$ in the Result, that $s_0=24$ suffices by AM5a (5) and that $\lVert\mathcal T\rVert\le16$ is the one-step bound, so the radius must absorb $M_0^{s_0}$ (with AM6's neighborhood, about $6\times10^{-66}$ in norm); say that $p_*$ is not computed.
- AM5b (b): Section 7 says the norms "decay toward Haar"; say in the Result that this is the high-temperature fixed point and that the neighborhood is fixed independently of the cutoff.
- AM5c (a) (protocol §5): the tower conclusion depends on YM-AM6 and YM-AM4, neither of which is an ancestor of `426bb087`; a reader of this branch cannot find them. Rebase onto (or gather with) those branches before the note is relied on.
- AM5c (b): add the regime paragraph above (Wilson range, no growing coupling, consequence already in Corollary 74 for the Wilson law).

## Labels

- **conjectured**: AM5a Sections 1–5, AM5b Sections 1–7, AM5c Sections 1–5 (natural-language proofs; now read by a second family).
- **reproduced**: the identity $\mathbb E[\operatorname{tr}U_p\,G(c)]=0$ for the 24 corner plaquettes and seven coarse functions, within Monte Carlo error, by a computation independent of AM5a's chart argument (E3); and $\mathbb E\,G(c)=0$ (Haar coarse marginal on an open region, AM5a Section 1).
- **source-claims**: Definition 438, the block tree, Proposition 444, the paths $P_x$ (`main.tex:32939`, `25091–25110`, `33354–33401`, `26449–26458`), Theorems 100–101, Corollary 74; Lemma 668 (`main.tex:49683–49700`), which AM5b adapts.

## Claims checked

| # | Claim | Status |
|---|---|---|
| a1 | Infinite projected Haar coarse law is product Haar; lines independent (AM5a §1) | verified (gauge transitivity on open lines; tree-gauge factorization); T4 of E3 consistent |
| a2 | Law of a pair's crossing vector given all coarse links depends on $c_{y,\mu}$ only; active-type crossings independent Haar given $c$ (AM5a §2) | verified (E2.1); reproduced in E3 for neighbors on both lines |
| a3 | Tree-type edges of a one-cell box form a spanning tree with $2^{\lvert S\rvert}-1$ edges; $Tf$ constant (AM5a §4) | verified (E2.2); reproduced (E3, T1) |
| a4 | $\lVert\mathcal T^k\rVert_{\gamma\to\gamma}\le2^{4k}\sup_{D>2^{k-1}}e^{\gamma(\lceil D/2^k\rceil-D)}\to0$ (AM5a §5) | verified; $s_0=24$ at $\gamma=1.06\times10^{-5}$ |
| b1 | Chart norm (3); hereditary weighted condition (6) with (5); response bound (7); maximal correlation (8) (AM5b §1–2) | verified (same mechanism as AM6, E2.3) |
| b2 | Three-function bound (9) and the volume-free sums (10), (11) (AM5b §3) | verified in outline (the two bounds of (9) and the shell sums; I did not write every polynomial) |
| b3 | Derivative formulas (14); insertion decomposition (13); $\lvert\partial_t^2\Delta_iH_t\rvert\le Kp^2$ (15) (AM5b §4) | verified (E2.4) |
| b4 | Mixed difference (18); (19), (20); interpolation (21) (AM5b §5) | verified (E2.5) |
| b5 | Möbius box decomposition (22), (23), (24); gauge averaging (AM5b §6) | verified (E2.6) |
| b6 | Iteration (25) (AM5b §7) | verified |
| b7 | Infinite-volume limits of pressure ratios, cocycle and continuity (AM5b §4, §6) | not checked beyond the outline given |
| c1 | Local comparison torus vs infinite chart law on $S$, (2), (3) (AM5c §2) | verified |
| c2 | Single-edge differences (6), (7); oscillation $\le4L^4Ce^{-\kappa L}$, hence (1) (AM5c §3) | verified |
| c3 | Uniqueness and identification of the infinite pushforward (AM5c §4) | verified in outline |
| c4 | Tower composition (8), (9); AM4 density-transfer lemma; charge condition; constants $A_j=2A^\nu_je^{2\sigma_j}$, $B_j=B^\nu_j(1+\varepsilon_j)e^{2\sigma_j}$ (AM5c §5) | verified (E2.7), conditional on AM6 (YM-AM6r: accept with changes) |

## Evidence

### E1. Source locations opened

- Block tree, `main.tex:25091–25110`: $(x,\mu)$ is a tree link iff $o_\mu=0$ and $o_\nu=0$ for every $\nu>\mu$. This is exactly AM5a's "tree-fixed iff $a_\nu=0$ for $\nu>\mu$".
- Paths, `main.tex:26449–26458`: $P_x=U_{x,\mu}U_{x+e_\mu,\mu}$ in the tree gauge, "the parallel transport from $2y$ to $2y+2e_\mu$ through $x$ and $x+2e_\mu$". Definition 438, `:32939–32956`.
- Proposition 444, `:33354–33401` (chart, Jacobian, which blocks each factor sees).
- Theorems 100–101, `:8160–8228`; Corollary 102, `:8234`; the list of what is not proved, `:9662–9672`; Corollary 74, `:6440–6452`.
- Lemma 668, `:49683–49700` (finite-range weight $e^{\lambda\rho_n}$; AM5b's version puts the weight inside the column sum).

### E2. Derivations I redid

1. *Crossing vector given all coarse links.* With $p_a=u_a\ell_a$, $q_a=\ell_aw_a$ for active-type $a$, the triple $(\ell_a,p_a,q_a)$ is iid Haar and $c_{y,\mu}$ depends on $\ell_a$ only through $(p_a,q_a)$; so the active-type crossings are independent of $(c_{y,\mu},g,\ell_b)$. The inside links $u_a$ also enter $c_{y-e_\mu,\mu}$, so independence of the whole coarse field needs the gauge step: the line specification is covariant under $u\mapsto h_iuh_i^{-1}$, $\ell\mapsto h_i\ell h_{i+1}^{-1}$, $c_i\mapsto h_ic_ih_{i+1}^{-1}$ ($J$ is invariant since left and right translations are isometries of the bi-invariant metric), and with $h=I$ at the left vertex of the pair, $h_{i+1}=c_i$, the crossing vector is $\ell'c_i$ with $\ell'$ drawn from the law at coarse identity. For finitely many conditioned coarse links on an open segment this needs no infinite-volume uniqueness at all.
2. *The tree.* For $\mu\in S$ the box has $\mu$-coordinates $\{2k+1,2k+2\}$, so its $\mu$-links are crossings of a single pair; at the lower coarse vertex of a crossed direction $\nu>\mu$ the offset is $a_\nu=1$ (active type). An edge in direction $\mu$ survives only if $v_\nu=1$ for all $\nu\in S$, $\nu>\mu$, i.e. $\mu$ is the highest zero of $v$; each vertex other than the top has exactly one such edge; $2^{\lvert S\rvert}-1$ edges, connected, a tree.
3. *AM5b (4)–(6).* $\lambda(\ell+2)=\frac78\log\frac43\cdot\frac{\ell+2}{\ell+8}<0.2517$, $e^{0.2517}=1.2862$, times $2C_0/\ell=0.49985$ gives $0.6429$. $K_{\rm near}$, $K_{\rm far}$ as displayed (the far bound counts $(\ell+D+1)^4$ cubes per factor with weight $e^{\lambda(\ell+D)}$, absorbed by $\lambda_a-\lambda=\frac18\gamma$).
4. *AM5b (14), (15).* $\partial_t\mathbb E_tX=\mathbb E_tX'-\operatorname{Cov}_t(X,P)$ and $\partial_t\operatorname{Cov}_t(A,P)=\operatorname{Cov}_t(A',P)-\kappa_t(A,P,P)$, which give (14). With (13): $\mathbb E A'=O(p)$, $\operatorname{Cov}(A,P)\le\sum_R\lVert A_R\rVert K_5p(1+R)^4=O(p)$, $\mathbb E A''$, $\operatorname{Cov}(A',P)$, $\kappa(A,P,P)=O(p^2)$; $\partial_t^2(-\log\mathbb E A)=-\mathbb E''/\mathbb E+(\mathbb E'/\mathbb E)^2=O(p^2)$.
5. *AM5b (18)–(21).* $Z(c^{ij})/Z(c)=\mathbb E[ABe^{-D_{ij}}]$ since $V(c^{ij})-V(c)=D_i+D_j+D_{ij}$; the base part of $D_{ij}$ vanishes because $J_k$ depends on $c_k$ only among coarse links. With $f(t)=\Delta_j\Delta_iH_t$, $\Delta_j\Delta_iR=f(1)-f(0)-f'(0)$; the $\log(1+X)$ part is at most $2\sup\lvert X'/(1+X)\rvert\le Kpe^{-\lambda'd}$, and the $E_{ij}$ part is $E_{ij}(1)-E_{ij}'(0)$ because $E_{ij}(0)=0$, each bounded by $\lVert D_{ij}\rVert\le Kpe^{-\lambda_ad}$. $\min(u,v)\le u^\tau v^{1-\tau}$ with $\tau=\frac16$.
6. *AM5b (22)–(24).* One-dimensional Möbius inversion on intervals, $f[a,b]=\sum_{[a',b']\subset[a,b]}\psi[a',b']$ with $\psi[a,b]=f[a,b]-f[a+1,b]-f[a,b-1]+f[a+1,b-1]$, in each axis; in the longest axis the two face deletions remove link sets whose bases are $D-1$ apart; at most $K(1+D)^6$ single mixed differences; $(D+1)^8$ boxes of width $D$ through a vertex. Gauge averaging over the full gauge group preserves the represented differences because $R(gc')-R(gc)=R(c')-R(c)$.
7. *AM4 lemma, used by AM5c.* $a_\mu\le Ma_\lambda$, $\mathcal E'_\mu\ge m\mathcal E'_\lambda$, $e_{\mu^c}\le Me_\nu$; $F_\mu-F_\lambda=\mathbb E_\lambda[(w-1)(f-F_\lambda)\mid c]/\bar w$, so $\lVert F_\mu-F_\lambda\rVert^2_{\mu^c}\le\varepsilon^2a_\lambda/m$; $e(H)\le(L/n)^4\lVert H\rVert^2$; Young with $s=\varepsilon$. With $M=e^{\sigma}$, $m=e^{-\sigma}$: $A'=2Ae^{2\sigma}$, $B'=(1+\varepsilon)Be^{2\sigma}$, charge $(L/n)^4\varepsilon/B\le1/(2A)$. AM5c's recursion $\sigma_{j-1}=\sigma_j+E_{L_{j-1}}$ and (9) follow.

### E3. Independent computation: the one-cell annihilation from raw links

Registration `57811342` and program `Rust/exact-transfer/examples/ym_am5r_annihilation_mc.rs` at `4ed1f4da`, both committed before the run; output [output.txt](../ledger/evidence/YM-AM5r/output.txt). One core at nice 19, RSS under 3 MB, 540 s ($1.5\times10^6$ samples per plane, six planes, seed 20261219). A 20000-sample smoke run with seed 7 preceded it, only to check that the program runs; its numbers are not used. The projected average is computed from iid Haar links that are **not** gauge fixed, with paths $P_x=T(2z\to x)U_{x,\rho}U_{x+e_\rho,\rho}T(2z+2e_\rho\to x+2e_\rho)^{-1}$ along the source's block tree; in the tree gauge this is Definition 438, and all tested quantities are gauge invariant. Each coarse link depends only on the links of its two blocks, so the finite region gives the infinite-lattice expectations exactly.

- T0: gauge covariance $\widehat V(gU)=g_{2z}\widehat V(U)g^{-1}_{2z+2e_\rho}$ and invariance of all traces, 200 configurations per plane: max deviation $1.9\times10^{-14}$ (registered $<10^{-12}$). PASS.
- T1 (primary): 6 planes $\times$ 4 corner plaquettes $\times$ 7 coarse functions ($\chi_{1/2},\chi_1,\chi_{3/2}$ of the coarse plaquette; traces of the four coarse $2\times1$ rectangles reaching the neighbors on the $\mu$- and $\nu$-lines): max $\lvert z\rvert=2.56$ over 168 estimates (registered $<4.5$). PASS.
- T2 (sensitivity): the $2\times2$ straight-path square against $\operatorname{tr}C$: $\mathbb E=0.869$–$0.915$, min $z=1101$ (registered $>10$). PASS.
- T3 (exploratory): the $1\times2$ fine rectangle against $\operatorname{tr}C$: $\mathbb E=0.0836$–$0.0879$ ($z=102$–$108$); the $2\times1$ rectangle: $0.0403$–$0.0428$ ($z=49$–$52$); both against the other six coarse functions: max $\lvert z\rvert=2.68$. As registered, boxes one unit wider than a cell already see the coarse plaquette at the $10^{-2}$ level, which T1 would have detected at $z\approx50$–$100$.
- T4 (Haar coarse marginal on an open region): 42 means, max $\lvert z\rvert=2.12$ (registered $<4.5$). PASS.

All registered predictions held. Sampling supports, and does not prove, the exact identity.

## Conditions under which the claims hold

AM5a: product Haar on the infinite lattice (exact for local observables), SU(2), the source's block tree. AM5b: translation-invariant, gauge-invariant, continuous vertex-box interactions with $\lVert\Phi\rVert_\gamma\le p_*$ at $\gamma=\log(4/3)/(2(\ell+8))$; $p_*$ not computed. AM5c: in addition, coarse torus sides $L\ge L_0$ with $L_0$ large; cube sides $n_j=2^j(n_0+1)-1$ above AM6's thresholds; the conclusion is conditional on AM6 and AM4. Everything is at fixed bare law; nothing depends on, or permits, a coupling that varies with the cutoff.

## Not done / not checked

- AM5b: the infinite-volume existence of the pressure-ratio cocycle, its continuity, and the identity $\sum_Q\Psi_Q(c')-\Psi_Q(c)=R(c')-R(c)$ for infinite configurations were followed only in the outline the note gives; the polynomial factors in (10), (11) were not all written out.
- No explicit value of $p_*$ in AM5b or of the tower radius.
- AM4 beyond the density-transfer lemma (its line-density bound (3) was not rechecked).
- The newer commits on the AM5 branch after `426bb087` (AM5e and later) are not reviewed.
- W5 was not reviewed in this session.

## Resume here

Done for AM5a–c at the cited tips. The next step for the route is not inside this neighborhood: it is either a controlled neighborhood that reaches the crossover, or the split at weak coupling for the finest Wilson levels, where every link of the chain is open.
