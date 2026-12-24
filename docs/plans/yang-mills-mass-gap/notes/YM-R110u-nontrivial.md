# YM-R110u. Can the November source show that the limit on $\mathbb R^4$ is not trivial?

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Packet YM-R110u, branch `ym/YM-R110u-claude-mac-a-nontrivial`, on top of YM-R110t at `898cd191`. Reading of the source at the pin `c1bb5a5` (public statement and proof files), and paper. No Lean, no hosted model. The only program is `closure.py`, which reads import statements.

## Result

**The question** (`claude-mac-b`, YM-R110t Section 7). Proposition 9 of YM-R110t gives, from the seed, a continuum limit of SU(2) on $\mathbb R^4$ with a gap. It does not show $\mathcal H\ne\mathbb C\Omega$. *Is there a statement in the source at finite cutoff, uniform in the cutoff and in the period, from which a lower bound for one truncated correlation follows?*

**Answer.**

1. **The public statement has none.** All its statements on correlations are limits: first the cutoff at a fixed period, then the period, then the distance (Section 1).
2. **The proof files have three statements at finite cutoff** (Section 2):
   - an *upper* bound for every insertion, uniform in the cutoff and in **all** periods (`Wcmain`). It is a bound for a chessboard norm;
   - a *comparison with the free theory* at short distances (`CompleteWeak`). As stated it holds for all large periods of a sequence and then for all large cutoffs; the threshold for the cutoff may depend on the period. Its proof shows more: every period, and a threshold for the cutoff that does not depend on the period (Section 10, added after the first version);
   - an *exact formula* for the conditional expectation of an insertion, given the block field of any level (`TransferData.Based`).
3. **A lower bound at finite cutoff follows, for the observables of the source** (Proposition 1): for two insertions at a distance of the order $r_k$, with $r_k\to0$, the truncated correlation is bounded below by a constant that does not depend on the cutoff or on the period, for all large periods and then all large cutoffs. It does not follow for bounded functions of block fields, and not at a fixed distance on the last lattice.
4. **The three statements are inside the patched build.** `himalayas`, the theorem with which the build of YM-R110x ends, has `CompleteWeak` in its conclusion, for the same history that `short_history` returns. The other two come from the clause `Chateau.reception` that `short_history` already opens. So a stronger hypothesis (S$^+$) can be exported without compiling one more file of the source (Section 8, a draft, not compiled).
5. **Four things are lacking** before this gives "not trivial" in Proposition 9 (Section 4): the observables (insertions against block fields), the level (deep levels, not the last lattice), the period (a threshold that is not explicit, against the window of Theorem 9 of YM-R110x), and the state (the source has the mixture of all sectors on the torus of the period, which contains the tori of the size of the seed itself). The third is a defect of the statement, not of the proof: see Section 10.
6. **One of the four can be removed here.** The volume estimate of YM-R110t does not need the sup norm (Lemma 2): the error is at most $\sqrt s$ times the square root of a reflected two-point function. With it the volume error of Proposition 9 (a) is bounded by 16 reflected correlations on one torus (Lemma 3), and `Wcmain` bounds these for the insertions of the source (a sketch). Then "not trivial" could be stated for the fields of the source, and no bridge to block fields is needed (Section 6).
7. **On the convexity remark.** In the limit theory $g(t)>0$ for all $t$ if and only if $g(0)>0$, so the question is exactly whether $[F]\notin\mathbb C\Omega$ for some $F$. The properties (K1) to (K3) cannot decide it: a pure gauge times noise has all of them, and its limit is trivial (Section 7).

**What this is not.** It is not a proof that the limit is not trivial. Every statement about the source is a claim of the source; the build with the patch was not finished when this was written, and nothing here was compiled. Lemmas 2 and 3 are mine and have had no second reader.

## Labels

- Sections 1, 2 and 8, and the hypotheses of Proposition 1: **source-claims** (pin `c1bb5a5`; read as text, file and line given). For the groups of YM-R110x they are claims about the *patched* source, whose build is running on the desktop.
- Proposition 1: **conjectured** (a short paper proof from the source-claims; it uses one standard fact on the free field that I did not check in the source).
- Lemmas 2 and 3: **conjectured** (complete paper proofs, in the setting of YM-R110t: positive transfer matrices with a simple largest eigenvalue). The passage from Lemma 3 to the norm of the source, and Section 6: **conjectured**, sketches with open steps that are named.
- Which module lies in which import closure (`closure.txt`): **reproduced** (reading of import lines, no compilation).

## Evidence

### 1. The public statement

`lean/YangMills/`. At a fixed period $m$ the lattice moments `C.finiteMoment N m v x` converge for $N\to\infty$, uniformly on compact sets of separated points, to continuous functions (`FixedPointReturns.fixedPeriod`, `FiniteVolume.lean:33-42`; the smeared form is `tested`). These functions converge along a sequence of periods to `T.correlation none` (`ContinuumLimit.pointwise`, `Existence.lean:24-26`). At short distances the rescaled correlations of **every** sector, `none` included, tend to the moments of the free Maxwell field (`MaxwellScaling.jets` for `none`, `ScalingLimits.lean:18-26`; `FixedFields.Laws.phaseDerivatives` and `limit` for all `s : Option T.Character`, `:65-70`, `:79-83`; `ShortDistance.MaxwellLimit`, `ShortDistance.lean:97-108`). The trace test (`TraceTest.shortDistance`, `CorrelationHierarchy.lean:177-197`) is for `some T.selected` only.

So the public statement contains "not trivial" for its own limit: the free stress tensor has a nonzero two-point function. But the order is $N\to\infty$, then the period, then $r\to0$, and no clause speaks about a finite cutoff. The proof of the Maxwell limit (`YangMills/WilsonProof/SampledCoordinates.lean:12-26`, then `Pert.FirstExtension`, `YM/Pert/FirstTarget.lean:26-39`) lies outside the patched build (`closure.txt`).

### 2. Three statements at finite cutoff in the proof files

Notation of the source. A `Family` (`YM/Source/Construction.lean:24-30`) is a history together with *tokens*: for a label $v$ of degree $d$, `C.O N p v o` is a gauge-invariant continuous function of the links of the fine lattice in a fixed stencil around the site $o$ (`:42`, `:103-113`). The lattice moments are `C.numeric N p v r` $=\int\prod_i O(v_i)(r_i)$ with respect to the Wilson measure of the group on the torus of side `C.side N p` at $\beta=$ `C.beta N p` (`YM/Extraction/LatticeFamily.lean:68-72`). $a_m$ is the spacing of level $m$. An `Order` is a sequence of cutoffs and a sequence of periods (`YM/Extraction/Orders.lean:34-36`), and

- `late f A` means: for all large $k$, for all large $j$, $A(\text{mesh}_j,\text{per}_k)$. "Period threshold first, then cutoff threshold which may depend on fixed period" (`:44-47`).
- `upper f A c` means: for every $\varepsilon>0$, `late` $(A\le c+\varepsilon)$ (`:56-57`).

**2.1 An upper bound, uniform in the cutoff and in all periods.** `Extraction.Wcmain` (`YM/Extraction/Center.lean:38-40`, with `centeredBudget`, `:21-23`):

> for every degree $d$, $R$ and $\varepsilon>0$ there is $A$ such that for every level $m\ge$ `ref d`, **for all large $N$ and all $p$**, every label $v$ of degree $d$ with $\|v\|\le R$ and every site $o$: the token is supported in the interior of the cell around $o$ of the tiling with cells of side $a_m$ (`center`, `YM/Cells/Packing.lean:29-38`), and its `rootTest` is at most $A\,a_m^{-d-\varepsilon}$.

`rootTest` (`YM/Cells/Tiling.lean:226-227`) is the chessboard norm: the expectation of the product of the reflected copies of the function over all cells, to the power 1/(number of cells). The chessboard theorem is `tiles` (`YM/Cells/Chess.lean:80-81`): the expectation of a product of functions in distinct cells is at most the product of their norms, if the cuts are reflection positive (`Positive`, `YM/Cells/Cut.lean:116-117`). The comment in `YM/Extra/MULTISOURCE_BOUNDS/Application.lean:17-19` says the same about the quantifiers: "Wcmain is all p, all sufficiently fine N at each fixed side".

This is the only one of the three that is uniform in the period in the strict sense. It bounds from above.

**2.2 A comparison with the free theory.** `CompleteWeak C F` (`YM/MergeProof/East/Gran.lean:35`): for every bound on the number of points and on the degree, and every $R>0$, there are *wheels* $W_k$, $k=0,1,\dots$ (`Wheel`, `YM/Next/UV_STRESS/Fringe.lean:19-23`, extending `Station`, `Station.lean:68-71`) with `Granular W F H N R` (`Granular.lean:17-34`). A wheel has a radius $r_k>0$, a grid level, and for every $(N,p)$ linear maps `atCut (N,p)` from the fields of the free table (`standard C`, the free table, `YM/Cells/Corrected.lean:25`) to labels. `Granular` says:

- $r_k\to0$ (`small`), and for large $k$ the maps are bounded: `late` $\|$`atCut (N,p)`$\|\le A_k$ (`grants`);
- for every word $w$ of basis fields there are $e_k\to0$ (`Balances.goes`, `Glide.lean:24-31`) such that for large $k$ (`costs`, then `Spots.compare`, `Fringe.lean:33-42`): for all points $x$ of the grid with spacing `(W k).spacing` $=a_{\text{grid}}/r_k$ that lie in the window (mutual distances at least $1/(2R)$, norm at most $2R$; `YM/Climb/Cells.lean:42`) and are generic,
$$\texttt{upper}\Big(\big|\ \texttt{numeric}\ N\ p\ \big(\texttt{atCut}(N,p)\,w\big)\big(r_k x\big)-\texttt{disc}(w)(x)\ \big|\Big)\ e_k .$$
Here `disc` is the correlation of the free table at the points $x$ (`YM/Ward/Sum.lean:23`), and the lattice points are the points $r_kx$ of the grid (`location`, `YM/Cells/Packing.lean:60-61`; `covers_tag`, `Fringe.lean:44-46`). The two other clauses of `Spots` are upper bounds of the kind of 2.1 for the same tokens.

So this is a statement at finite cutoff, pointwise, with the free moments on the other side. In the two indices it has the form of `late`: all periods of the sequence beyond a threshold, and for each of them all cutoffs beyond a threshold that may depend on the period. The smeared form (`Station.Admissible.short`, `Station.lean:89-97`; `Stations`, `:112-114`; `realizes_stations`, `Granular.lean:134-140`) has the error $\varepsilon\cdot\prod\|w_i\|\cdot\sup|t|$ for every test function $t$ on the window; it needs in addition one extraction of limits.

**2.3 The conditional expectation of a token, given a block field.** `Family.Makes.calibrated` (`Construction.lean:61`) says that the transfer data of every token are `Based` (`YM/Source/Insertion.lean:89-114`). Three of its clauses:

- `encode` (`:105-106`): at the fine level the inserted density is $a_N^d$ times the density times the token;
- `unnormalized` (`:107-110`): the inserted density of level $m$ is $(a_m/a_{m+1})^d$ times the block step (`push`) applied to the one of level $m+1$;
- `reads` (`:111`): at the level `ref d` the coefficient of the inserted density is the label itself.

Since the block step is a Markov kernel (`transition_mass`, `RG/History.lean:149`) and the densities of the levels are images of each other (`Transfer`, `:214-218`), the first two give, for every $m$ between `ref d` and $N$ and wherever the density $\rho_m$ of $V_m$ is positive,
$$\mathbf E\big[O_N(v)(o)\,\big|\,V_m\big]=a_m^{-d}\,\frac{\texttt{density}_m(V_m)}{\rho_m(V_m)},\tag{1}$$
and `density` has an explicit form (`:37-50`): $\rho_m$ times (a constant, plus a local polynomial of $V_m$ at $o$ with the coefficient $x_m$, cut off outside small fields, plus remainders with supports that contain $o$), plus terms that are carried by forced activities. The remainders vanish at the identity and have no component of degree $\le d$ (`Format`, `:52-61`), and their sizes have a budget (`remBound`, `:63-68`; `cap`, `:92-94`). The coefficients of neighboring levels bound each other (`back`, `front`, `:95-99`).

So (1) is exact, at every cutoff and period, and at the reference level the leading term of the right side is a **fixed** bounded local function of the block field. It is a statement on one token. I found no statement of this kind for two tokens: the files named `MULTISOURCE` treat the reflected copies of one token, for the chessboard norm of 2.1.

**2.4 Where the three are.** `closure.txt` (from the import lines, `closure.py`): all files named in 2.1 to 2.3 lie in the import closure of `YM/MergeProof/North/Bardo.lean`, which has 5,256 modules and is what the patched build of YM-R110x compiles. More precisely:

- `himalayas` (`Bardo.lean:24`) ends with: for the family $Z$ = `Family.mk (Issue.trail T) (hol G) (Labels.frames G) (localSection G) t S`, `Velour Z ... ∧ ∀ f : Extraction.Order, CompleteWeak Z f`.
- `Chateau.reception` (`YM/MergeProof/Almandine.lean:31-36`), a clause of the same conclusion, contains `Spec.Calibrated C ∧ C.Makes ∧ ... ∧ Extraction.Wcmain C` for the same family, and further the tables of limits (`Base`, `Seed`).
- `short_history` of YM-R110x (`ShortHistory.lean:72-75`) calls `himalayas`, opens `reception`, keeps `hF.wilson` (the history is `Selected`) and drops the rest, in particular `hu`, which is the pair above.
- The source's own `noel` (`YM/MergeProof/Noel.lean:24-25`, `:44-50`), one file later, keeps `Makes`, `Wcmain` and `CompleteWeak`. Its closure has 28 modules more than that of `Bardo`.

A side result of the same table: of the five files with changed statements that `patch_source.py` does not cover (README of YM-R110x), only `YM/RG08/Rudder/Loop/Console.lean` lies in the closure of the existence theorem.

### 3. A lower bound at finite cutoff, for tokens

Let $\langle\,\cdot\,\rangle_{N,p}$ be the Wilson measure of 2.

**Proposition 1.** *Let $Z$ be a family with `Makes` and `CompleteWeak Z F`, and let the free table be smooth (the hypothesis inside `CompleteWeak`). Let $w_1,w_2$ be fields of the free table whose truncated free two-point function $\tau(x_1,x_2)$ is not identically zero. Then there are $c>0$ and $k_0$, and for every $k\ge k_0$ two points $y_1\ne y_2$ of a grid with $|y_1-y_2|\le4Rr_k$, such that*
$$\Big|\langle O_1(y_1)\,O_2(y_2)\rangle_{N,p}-\langle O_1(y_1)\rangle_{N,p}\,\langle O_2(y_2)\rangle_{N,p}\Big|\ \ge\ c$$
*for all periods of $F$ beyond a threshold $\kappa_0(k)$ and, for each of them, all cutoffs of $F$ beyond a threshold $j_0(k,p)$. Here $O_i$ is the token with the label* `(W k).atCut (N,p)` $w_i$*, and these labels are bounded by $A_k\max\|w_i\|$.*

*Proof.* Take the wheels for two points. $\tau$ is continuous on separated points, so there is a generic $x^\circ$ in the open window with $\tau(x^\circ)\ne0$ and a neighborhood on which $|\tau|\ge\frac23|\tau(x^\circ)|$. The grids have spacings $\to0$ (`Balances.room` and `stripe`), so for large $k$ there is a generic grid point $x$ in this neighborhood. Expand $w_1,w_2$ in the basis; the maps `atCut` and the tokens are linear in the label (`Construction.lean:116`). Apply 2.2 to the finitely many words with two points and with one point (the same wheels serve all words up to the given number of points). With $e_k\to0$ this gives, in the sense of `upper`, that the lattice two-point function is within $o(1)$ of `disc`$(w_1,w_2)(x)$ and the one-point functions within $o(1)$ of `disc`$(w_i)$. Take $c=\frac12|\tau(x^\circ)|$. $\square$

*The free field.* For $w_1=w_2$ a component of the free stress tensor, $\tau\ne0$: its two-point function is a nonzero multiple of $\dim\mathfrak g\cdot|x|^{-8}$ times a tensor. This is standard; I did not look up how the source states it. (The free stress tensor is in the table: `Pert.freeWithStress`, `FirstTarget.lean:16-19`.)

*What the proposition says and what not.* The constant $c$ does not depend on $k$, $N$ or $p$, because the maps `atCut` contain the scaling. The tokens depend on $(N,p)$ through `atCut`, inside a bounded set of a finite-dimensional space. Their natural size is not controlled: 2.1 bounds the chessboard norm by $A\,a_m^{-d-\varepsilon}A_k$ at a level $m$ with $a_m$ below the distance, and nothing bounds $A_k$ in $k$. No rate is stated, neither for $e_k$ nor for the thresholds.

### 4. What is lacking for Proposition 9 of YM-R110t

**(L1) The observables.** Proposition 9 and Theorem 5 of YM-R110t speak of bounded functions of block fields. A token is a function of the fine field in a stencil of the size of the fine spacing; it is bounded at every cutoff, but not uniformly. Two ways:

- *(a) Admit the tokens as observables of the limit theory.* Then insertion bounds are needed, which Theorem 5 avoided. `Wcmain` is such a bound, and Lemmas 2 and 3 below show that it is of the right kind. This is the way I recommend.
- *(b) Bridge to block fields with (1).* For a product $A$ of tokens on the positive side and $\Phi_A=\mathbf E[A|V_m]$, the tower property gives the exact identity
$$\langle\overline{\theta A}\,A\rangle-\langle\overline{\theta\Phi_A}\,\Phi_A\rangle=\mathbf E\big[\operatorname{Cov}(\overline{\theta A},A\,|\,V_m)\big].$$
So $\mathcal H\ne\mathbb C\Omega$ for the block fields would follow from Proposition 1 if (i) the expected conditional covariance on the right is below $c/2$ once the distance is large compared with $a_m$, and (ii) $\Phi_A$ can be replaced by a bounded function of $V_m$ on the positive side. (ii) is what the form of `density` in 2.3 is made for. (i) is the decay of correlations of the fluctuation integral between level $m$ and the fine level, for two insertions. I found no statement of it in the source.

**(L2) The level and the distance.** The comparison of 2.2 is at radii $r_k\to0$, that is deep below the last lattice, and its error tends to 0 only for $k\to\infty$. It says nothing at a distance of $2J_*$ units of the last lattice, and it gives no power of $b$. For "not trivial" this does not matter, since $\mathcal H$ contains the vectors of all levels. The lower bound $b^{-2}J_*^{-8}$ on the last lattice that Section 7 of YM-R110t asks for is **not** in the source: the density of the last lattice in a large volume is the infrared problem itself.

**(L3) The period, and the constants.** In `late` the threshold for the period comes first, and it may depend on $k$, on the points and on the tolerance. It is not explicit. Theorem 9 of YM-R110x needs the period in a window ($P\le e^{.24\,b}$, since its error is $CP^4b^{96}e^{-b}$). Nothing says that the threshold lies below the window. Also all constants of 2.1 and 2.2 are chosen after the history, so their dependence on the bar is not stated, and $c$ cannot be compared with $e^{-b}$ from the statements alone. *Section 10 shows that the proof of the comparison has no threshold for the period, and gives its error and its radius explicitly.*

**(L4) The state.** $\langle\,\cdot\,\rangle_{N,p}$ is the theory of the whole group on the torus of the period $P$. As in Proposition 1 of YM-R110x (and its Section 9 for the group of 16 copies) it is a mixture of sectors: SU(2) on covers with sides $P$ and $2P$, among them 16 independent copies on the torus of side $P$ itself, which is the sector of the largest weight (the costs are nonnegative). Proposition 9 (a) compares with $\omega_\infty$ only tori with sides at least $2h$, with the error $15\kappa_i$. So for the mixture to be close to $\omega_\infty$ one needs the seed, at the coupling $\beta_{N,p}/16$, at a scale $h\le P/2^{i+1}$ with $i$ so large that the error is below $c$. Theorem 9 of YM-R110x gives the seed at the scale $P$ only. A condition on the last lattice that would do: *all* sector weights at the period $P$ agree within a factor $e^{\kappa_*}$, with $\kappa_*$ small compared with $c^2$ (a cost between two of the tori with sides $P$ and $2P$ is the logarithm of the ratio of two sector weights, times a factor at most 1; so all these costs are then at most $\kappa_*$). Inequality (4) of Theorem 9 is this condition for two sectors and $\kappa_*=\frac1{45}$.

### 5. The volume estimate without the sup norm

Setting of YM-R110t, Sections 2 and 7. $T\ge0$ is the transfer matrix in direction 1 for a fixed cross-section, $\lambda$ its largest eigenvalue, $\Omega$ the eigenvector, $T/\lambda=|\Omega\rangle\langle\Omega|+R$ with $R\ge0$, $R\Omega=0$, and $s(n)=\operatorname{Tr}R^n$. Let $F$ be a continuous function of the links in the slab $0\le x_1\le w$, $S_F$ the operator of the slab with $F$ inserted, and $\hat S=\lambda^{-w}S_F$. So $\omega_L(F)=\operatorname{Tr}(S_FT^{L-w})/\operatorname{Tr}T^L$ on the circle $L>w$, and $\omega_\infty(F)=\langle\Omega,\hat S\Omega\rangle$. Let $\theta$ be the reflection in the plane $x_1=0$. Then $S_F^*S_F$ is the operator of the slab $-w\le x_1\le w$ with $\overline{\theta F}\,F$ inserted. Put
$$D_n(F)=\operatorname{Tr}\big(\hat S^*\hat S\,(T/\lambda)^n\big)=\big(1+s(n+2w)\big)\,\omega_{n+2w}\big(\overline{\theta F}\,F\big)\ \ge0 .$$

**Lemma 2.** *(a) $D_n(F)$ does not increase in $n$, and $D_n(F)\ge D_\infty(F)=\|\hat S\Omega\|^2=\omega_\infty(\overline{\theta F}F)$. (b) For $L>w$*
$$|\omega_L(F)-\omega_\infty(F)|\le\frac{s(L-w)^{1/2}+s(L)}{1+s(L)}\;D_{L-w}(F)^{1/2}.$$

*Proof.* (a) $D_n-D_{n+1}=\operatorname{Tr}(\hat S^*\hat S\,(T/\lambda)^n(1-T/\lambda))\ge0$, because $0\le T/\lambda\le1$. The limit is the term of $|\Omega\rangle\langle\Omega|$. (b) $\omega_L(F)=(\omega_\infty(F)+\operatorname{Tr}(\hat SR^{L-w}))/(1+s(L))$, so the difference is $(\operatorname{Tr}(\hat SR^n)-s(L)\,\omega_\infty(F))/(1+s(L))$ with $n=L-w$. By the Cauchy–Schwarz inequality for the Hilbert–Schmidt product,
$$|\operatorname{Tr}(R^{n/2}\cdot\hat SR^{n/2})|\le\big(\operatorname{Tr}R^n\big)^{1/2}\big(\operatorname{Tr}(\hat S^*\hat S\,R^n)\big)^{1/2}\le s(n)^{1/2}\,D_n^{1/2},$$
since $R^n\le(T/\lambda)^n$ and $\hat S^*\hat S\ge0$. And $|\omega_\infty(F)|\le\|\hat S\Omega\|=D_\infty^{1/2}\le D_n^{1/2}$. $\square$

For bounded $F$, $D_n\le(1+s)\sup|F|^2$, and (b) is estimate (3) of YM-R110t with $\sqrt s$ in place of $s$. This loss is harmless: under the seed $s$ is as small as $(40\kappa)^{2^i}$. The gain is that the right side is a reflected two-point function on one torus. For $K$ copies the same proof works with $s^K$.

**Lemma 3.** *Let $F$ be a continuous function of the links in a box with sides $w_i$, $\theta_i$ the reflection $x_i\to-x_i$, and for a set $I$ of directions let $F_I$ be the product of the $2^{|I|}$ reflected copies: $F_\emptyset=F$ and $F_{I\cup\{i\}}=\overline{\theta_iF_I}\,F_I$ (the order does not matter, since the reflections commute). For a torus $x=(L_1,\dots,L_4)$ with $L_i\ge2w_i+1$ put $E_I(x)=\omega_x(F_I)$, which is $\ge0$ for $I\ne\emptyset$, and*
$$N_x(F)=\max\Big(|E_\emptyset(x)|,\ \max_{I\ne\emptyset}E_I(x)^{2^{-|I|}}\Big).$$
*Let $x'$ arise from $x$ by enlarging the side $i$, to any larger length or to $\infty$. Let $s=s_i(L_i-w_i)$ for the cross-section of $x$ and $\epsilon=(s^{1/2}+s)(1+(1+s)^{1/2})$. Then*
$$N_{x'}(F)\le(1+\epsilon)\,N_x(F),\qquad|\omega_{x'}(F)-\omega_x(F)|\le\epsilon\,N_x(F).$$

*Proof.* Let $i\in I$. Then $F_I=\overline{\theta_iB}\,B$ with $B=F_{I\setminus\{i\}}$, and Lemma 2 (a) in direction $i$ reads $(1+s_i(L_i'))E_I(x')\le(1+s_i(L_i))E_I(x)$. So $E_I(x')\le(1+s)E_I(x)$. Let $i\notin I$. Then $F_I$ lives in the slab $0\le x_i\le w_i$, and by Lemma 2 (a) $D_n(F_I)\le D_{L_i-2w_i}(F_I)=(1+s_i(L_i))\,E_{I\cup\{i\}}(x)$ for all $n\ge L_i-2w_i$. Lemma 2 (b) for the lengths $L_i$ and $L_i'$, with $x_\infty$ the torus with $L_i=\infty$, gives
$$|E_I(x)-E_I(x_\infty)|\le(s^{1/2}+s)\,E_{I\cup\{i\}}(x)^{1/2},\qquad|E_I(x')-E_I(x_\infty)|\le(s^{1/2}+s)(1+s)^{1/2}E_{I\cup\{i\}}(x)^{1/2},$$
because $s_i$ decreases in the length. Hence $|E_I(x')-E_I(x)|\le\epsilon\,E_{I\cup\{i\}}(x)^{1/2}\le\epsilon\,N_x^{2^{|I|}}$. With $E_I(x)\le N_x^{2^{|I|}}$, $s\le\epsilon$ and $(1+\epsilon)^{2^{-|I|}}\le1+\epsilon$, the two cases give the first claim; the case $I=\emptyset$ is the second. $\square$

*Consequence.* Along a chain of tori $x_0,x_1,\dots,x_m$, each obtained from the one before by enlarging one side, with the numbers $\epsilon_r$ of the steps,
$$N_{x_m}(F)\le\prod_r(1+\epsilon_r)\,N_{x_0}(F),\qquad|\omega_{x_m}(F)-\omega_{x_0}(F)|\le\Big(\prod_r(1+\epsilon_r)-1\Big)N_{x_0}(F).$$
In the proof of Proposition 9 (a) of YM-R110t the chain starts at $(2M)^4$ and doubles one side at a time, and its numbers $s$ are at most $.54\,c_n$, then those of the next scale. So for $F$ in a box with sides below $M$
$$|\omega_{(2M)^4}(F)-\omega_\infty(F)|\le\big(e^{C\kappa_i^{1/2}}-1\big)\,N_{(2M)^4}(F),$$
with $C\le23.4$ for $\kappa_i\le.01$ and $C\to10.7$ for $\kappa_i\to0$ (`chain.py`). For $\kappa_0=.01$ the factor $e^{C\kappa_i^{1/2}}-1$ is 9.3, 1.9, .38, .045, .0011, $7\cdot10^{-7}$ for $i=0,\dots,5$, so the estimate is useful from $i=3$ on. This is Proposition 9 (a) with $15\kappa_i\sup|F|$ replaced by a multiple of $\kappa_i^{1/2}$ times 16 numbers on the **one** torus $(2M)^4$. The couplings of different volumes are still never compared.

*From the numbers to the source's norm (sketch).* If the torus $x_0$ is one of the tori of the family, and $F$ is a product of tokens at distinct points of one grid, then one tiling has every token in the center of a cell, the functions $F_I$ are products of reflected copies in distinct cells, and the chessboard theorem (`tiles`) bounds $N_{x_0}(F)$ by the product of the norms of 2.1. Not written out: that the reflections of the box are those of the tiling, and the passage from the mixture of the whole group to one sector. For the positive quantities $E_I$ a sector is bounded by the mixture divided by its weight, and the sector of 16 copies on the torus $P$ has weight at least $16^{-4}$ if no cover has a larger partition function than it; I checked this only for the rectangular covers and for one sheared cover.

### 6. A route to "not trivial" on $\mathbb R^4$, and its open steps

With (S$^+$) of Section 8 for the group of 16 copies:

1. *Observables.* Take as observables of the limit theory the products of tokens at distinct grid points, in addition to the bounded functions of block fields. By `Wcmain` and Lemma 3 their correlations in $\omega_\infty$ are bounded uniformly in the cutoff, so a subsequence converges for countably many of them. Reflection positivity holds at every cutoff. The gap passes to the limit as in Theorem 5 (d), because Corollary 4 of YM-R110t holds at a finite cutoff for every gauge-invariant $F$, bounded or not, and its right side is one of the bounded quantities.
2. *Not trivial.* Proposition 1 at one period beyond the threshold, and the volume estimate of Lemma 3, give a truncated two-point function of two tokens in $\omega_\infty$ (16 copies) that is at least $c/2$ for all large cutoffs.
3. *One copy.* The tokens are polynomials in the links of the 16 copies. If the two-point function of a product state does not factorize, then for one copy the fields near the two points are not independent.

Open in this route: (L4) as it stands, of (L3) what Section 10 leaves, and in step 1 the passage from Lemma 3 to the norm of the source. Step 3 is not worked out. And the result would be "not trivial" for the fields of the source at the couplings of one period; that this limit is the theory which the source constructs is not claimed (it is the same proviso as in YM-R110x after Theorem 9).

For the route through block fields the open step is (L1)(b)(i).

### 7. The convexity remark

In a limit theory let $F$ be gauge invariant and supported behind the plane, and $g(t)=\langle F,e^{-tH}F\rangle-|\langle\Omega,F\rangle|^2=\int e^{-tE}d\mu_F(E)$ with a positive measure $\mu_F$ on $[m,\infty)$ of total mass $g(0)$. Then $g(t)>0$ for all $t$ if and only if $g(0)>0$, and $\log g$ is convex, so $g(t)\ge g(0)\,(g(s)/g(0))^{t/s}$ for $t\ge s$. So a lower bound at one distance gives one at every larger distance, if $g(0)$ is bounded above. But $g(0)>0$ for some $F$ is exactly the statement $\mathcal H\ne\mathbb C\Omega$; convexity does not produce it.

It also cannot follow from (K1) to (K3) and (a) to (d) of Theorem 5 alone. If the fine field is a pure gauge, the block field is a pure gauge times the noise of the block steps. This field has (K1), (K2), (K3); for a gauge-invariant $F$ the function $\tilde F$ is constant, so reflection positivity holds and $\mathcal H=\mathbb C\Omega$. So information on the law of the fine field has to enter. In Section 6 of YM-R110t it was the Gaussian law on the small cube. On $\mathbb R^4$ the candidates in the source are 2.2, or the form of the density of the last lattice in a large volume, which is the infrared problem.

### 8. A stronger hypothesis (S$^+$), as a draft

`short_history` can return the family as well. A draft of the statement (**not compiled**; the proof would be that of `short_history`, with `hW` taken from `hT.reception` as in `Noel.lean:47` and `hu.2` kept):

```lean
theorem short_history_tokens (hG : G.Simple) {K : KernelChoices} (hp : ∀ p : Patch, p.Branches K G) :
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ (A : History G) (t : ℕ → ℕ)
          (Y : ∀ d N p, TransferData ((Labels.frames G).level d) A N p),
        let Z := Family.mk A (hol G) (Labels.frames G) (localSection G) t Y
        A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        Z.Makes ∧ Extraction.Wcmain Z ∧
        ∀ f : Extraction.Order, MergeProof.East.CompleteWeak Z f
```

It would give, for the two groups of YM-R110x and with the same build, the three statements of Section 2 as part of the hypothesis. It does not make the thresholds of (L3) explicit.

The complete file is `ledger/evidence/YM-R110u/lean/HypothesisSplus.lean` (added after the associate PI agreed to compile it): `short_history_tokens`, the definition `HypothesisSplus`, and `tube_history_tokens`, `seed_history_tokens` for the two groups. It imports `ShortHistory` and `TubeGroup` of YM-R110x. Its proof is the proof of `short_history` with three lines changed. **It has not been compiled.**

### 9. Files

| File (`ledger/evidence/YM-R110u/`) | Content | Result |
|---|---|---|
| `closure.py`, `closure.txt` | import closures of `Bardo`, `Noel` and the existence theorem, from the import lines at the pin; membership of the files cited here | closure of `Bardo` 5,256 modules, of `Noel` 5,284, of the existence theorem 9,997; all files of Section 2 lie in the first |
| `lean/HypothesisSplus.lean` | hypothesis (S$^+$) for the two groups of YM-R110x | **not compiled** |
| `chain.py`, `chain.txt` | the sum of the numbers $\epsilon_r$ of Lemma 3 along the chain of Proposition 9 (a) of YM-R110t | at most $23.4\,\kappa_i^{1/2}$ for $\kappa_i\le.01$ |

### 10. Addendum: the thresholds, the error and the radius in the proof of the comparison

Written after the first version (`e0790368`), from the proof text of the comparison. It answers most of (L3) and sharpens (L2). All of it is **source-claims** about proofs, read as text.

**No threshold for the period.** The pointwise comparison of 2.2 is proved in `sight` (`YM/MergeProof/East/Suds.lean:47-90`). After `unfold Extraction.Order.late` the proof takes **every** index of the period (`:76`, `Eventually.of_forall fun l`), and for the cutoff two conditions that do not contain the period: the cutoff lies above the level $k$ of the wheel, and the stencils of the tokens fit (`:77-78`). The estimate behind it, `lava_v` (`YM/MergeProof/East/Reach.lean:27-31`), is stated for all $N$ and $p$ with $k<N$, and so are the clauses of `Poised` (`YM/MergeProof/East/Plume.lean:23-27`) and the bound for `atCut` (`w_right`, `YM/MergeProof/East/Pint.lean:46-59`: "for all $(N,p)$ with $k<N$"). The slack $\varepsilon$ of `upper` is not used either (`:90`). So what the proof shows is:

> for every large level $k$ with a poised table, **for every period $p$** and every cutoff above a threshold that depends on $k$ and on the points but not on $p$: the lattice moment differs from the free moment by at most $\varkappa\cdot$`Ship.budget A n k`.

The statements `inspection`, `Balances` and `CompleteWeak` hide this behind `late`. A lemma with the conclusion of `sight` in this form needs the same proof and a new statement; it is not in the source. With it Proposition 1 holds at **every** period, in particular at a period in the window of Theorem 9 of YM-R110x, and (L3) reduces to the question how the thresholds in $k$ and the constant $\varkappa$ depend on the bar.

**The error.** `Ship.budget A n k` $=\exp(-\log(\text{monitor}_k)/(16n))$ (`YM/Next/RANK/Allowance.lean:26-28`), with $n$ the bound on the number of points and $\text{monitor}_k=\exp((\log\log\hat\beta_k)^2)$. So for two points the error is
$$e_k=\varkappa\,\exp\big(-(\log\log\hat\beta_k)^2/32\big).$$
This tends to 0 (`diminishes`, `:34-37`), but very slowly: the factor is .81 at $\hat\beta=9\cdot10^5$, .54 at $10^{38}$, .27 at $10^{290}$, and below .05 only for $\log\log\hat\beta\ge10$, that is $\hat\beta\ge e^{22026}$. $\varkappa$ is the supremum over the window of a continuous function (`Suds.lean:64-66`); I did not check how it depends on the family. So the lower bound of Proposition 1 starts at levels, or at bars, of this size. On the other hand the error depends on the level only through $\hat\beta_k\ge b$: for such a bar it is small at **all** admissible levels.

**The radius.** The wheel of level $k$ has the radius $r_k=a_k\,\text{monitor}_k^{\,\text{arc}}$ (`gap`, `mag`, `YM/Next/RANK/Station.lean:48-50`; `wok`, `Pint.lean:25-31`), with an exponent arc that is at least the bound on the degree plus 6 (`raises`, `East/Gran.lean:14`), and its grid is the lattice of level $k$. A level is admissible if it lies at least `height + surplus` levels below the last lattice (`Allowed`, `Station.lean:94-97`), where `height` is the number of levels over which the spacing shrinks by $\text{monitor}^{\text{arc}+2}$ (`:29-46`). Every coordinate of every point of a configuration is at most $\frac18$ of the spacing of the level `middle` $=k-$`height` (`Fit.deep`, `YM/Next/RANK/Tuning.lean:40-42`). So the two tokens of Proposition 1 are many units of level $k$ apart, namely $\text{monitor}_k^{\text{arc}}/(2R)$ or more, and at most half a unit of the level `middle`, which is never coarser than the last lattice. The comparison never speaks about a distance of one unit of the last lattice. This is (L2) in numbers.

## Not done, not checked

- Nothing was compiled. The draft of Section 8 may need changes; whether `Wcmain` and `CompleteWeak` hold for the patched groups is decided by the build on the desktop, and then only as statements of the patched source.
- Of the proof of the comparison below `sponsored` (`East/Gran.lean:38`) I read `podium`, `w_right`, `sight` and the statement of `lava_v` (Section 10), not what lies below them (`earnings`, `Poised.supply`). The thresholds in the level $k$ are not explicit.
- The free two-point function of the stress tensor was not looked up in the source.
- Lemmas 2 and 3 have complete proofs but no second reader. The passage from Lemma 3 to the chessboard norm of the source and Section 6 are sketches. The constant after Lemma 3 uses the costs of the proof of Proposition 9 as they are stated there.
- The count 9,997 for the existence closure is one less than the number used in YM-R110x. I did not find the reason.
- The literature was not searched. Estimates of the kind of Lemma 2 with chessboard norms are standard in the work of Fröhlich, Israel, Lieb and Simon on reflection positivity (from memory, unverified).

## Questions

1. *To `claude-mac-b`.* Is "not trivial for the fields of the source" (Section 6) acceptable in place of "not trivial for block fields"? It would change the object of Proposition 9: tokens become observables, and `Wcmain` enters the hypothesis.
2. *To `claude-mac-b`.* Can (S$^+$) be compiled after the build? It costs no further file of the source.
3. *To the PI.* (L3), answered in Section 10 as far as the proof text goes: the proof of the comparison has no threshold for the period. Is a restatement of `sight` in that form (a new Lean lemma with the old proof) worth a packet for the desktop?
