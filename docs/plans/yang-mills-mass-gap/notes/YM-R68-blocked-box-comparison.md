# Blocked boxes and the cover comparison in the November construction

**Source-claims** for the declaration trace, from direct inspection of `LEAN2` at `c1bb5a5`. **Conjectured** for the proposed rectangular statements and for every estimate that the trace shows to be absent. The quantity is the ordinary periodic Wilson ratio at one bare coupling $\beta$,
$$\kappa=2\log Z(t;2t,2t,2t)-\log Z(2t;2t,2t,2t),\qquad t=L\cdot\mathrm{den}(N),$$
and the seed of R56 asks $\kappa\le 1/45$. Write $B_1$ for the short torus $t\times(2t)^3$ and $B_2=(2t)^4$ for its double time cover.

## Result

1. The November RG and lattice layers coincide with the October ones up to comments. Every object of the represented history is indexed by a single side $n$, so $B_1$ cannot be typed; the history blocks only the cubes $\mathrm{side}(m,p)=\mathrm{period}(p)\,\mathrm{den}(m)$.
2. `History.Selected` relates two boxes only through shared path data. The bare coupling $\beta_i=\beta(N,p,N)$ of an outer row $i=(N,p)$ is the per-cube shooting output with $\beta(N,p,0)=\bar\beta$. Neither small box has a representation at $\beta_i$. Vacuum scalars, activities, masks and level couplings of different boxes are unrelated.
3. Exact pushes preserve integrals, so $\kappa$ is unchanged by blocking at every depth. With representations on both boxes, $\kappa=\kappa^{\rm str}_m-D_m$: $D_m$ is a sum of one-step defects of the flat-field normalization, and $\kappa^{\rm str}_m$ is the comparison of the stripped level-$m$ integrals. Blocking moves $\kappa$ between these terms; it cannot make it small.
4. The only cover comparisons in the source are exact lift identities for local or periodized objects and the F933 period-limit estimates. The latter concern cubic $M$-fold covers, the Gaussian one-step determinant and its second derivatives only. The source excludes the zeroth-order term (the normalization) explicitly and has no estimate on the final integral.
5. The first declaration needing extension is `Lattice.Site`. The first places where the cube enters the meaning, not only the type, are `Nonwrapping`, `Activities.Valid.moves`, `PathData.inChannels` and `Calendar.Fits.sizeT`. Their rectangular statements are given in E7. Under the time double cover the class of lawful activities is not lift-stable as stated: supports of time extent in $[t/10,t/5)$ change status.
6. First unavailable estimates. At the first blocking step: an absolute cover bound for the one-step normalization defect $\delta_k$, decaying exponentially in the short side $t_k=L\,\mathrm{den}(k)$ measured in level-$k$ units, at a rate set by the conditional mass of the step. At the end: $\kappa^{\rm str}_0\le 1/45+D_0$ for the stripped level-0 integrals on $L\times(2L)^3$ and $(2L)^4$ at coupling $\bar\beta$. The second estimate is the seed itself up to the exponentially small $D_0$. It fails in any regime where the box Hamiltonian at scale $L$ has a state with $L\,\Delta E<3.79$.
7. No proof at any blocking depth $0\le m\le N$. The calendar's feasibility conditions end at level 0, and the source has no estimate at physical scales beyond the unit scale.
8. A single Gaussian blocking step was tested on the rectangular pair in four dimensions (scalar field, block 3, Bloch decomposition checked against dense Cholesky and the transfer matrix to $10^{-11}$). The defect $\delta$ is of order one when the short side is one or two blocks. It then decays exponentially, at about $0.2$, $0.9$ and $2.6$ per coarse unit for kernel stiffness $a=1,9,81$. Throughout, $\kappa^{\rm str}=\kappa+\delta$ while $\kappa$ stays at its continuum value. That value reaches $1/45$ only at $mL=6.99$.
9. *Correction (R-21).* The first version claimed $\tilde K(\mathrm{lift}\,U,\mathrm{lift}\,V)=K(U,V)^2$ "away from frame-tag ties" (E2, E7). As stated this is false, and ties are irrelevant. The block density is a sum over site-tag fields of site masses times edge factors, and bond tags sum out edge by edge. Hence $\tilde K=K^d$ holds on every cover of degree $d$ when every coarse site is on the minimizing branch (`usesMin`), with no hypothesis on `usesBest`. This case is kernel-checked for the source's cubic covers. More generally the identity holds when every closed walk in the graph of coupled fallback sites lifts to a closed walk of the cover. Both conditions are sufficient, not necessary. With two tags, one coupled cycle that does not lift breaks the identity, even with every connector on `usesBest`. With three tags such a cycle can still satisfy it. Exact witnesses and corrected bounds are in E9. Results 1–8 are unaffected.

## Labels

- 1, 2, 4: **source-claims** (direct inspection at the cited lines; `diff` for 1).
- 3: **conjectured** (elementary consequence of the source's `push_integral`, which is kernel-checked for cubes only; the rectangular case is new).
- 5: **source-claims** for the locations; **conjectured** for the proposed statements.
- 6: **conjectured** for the scaling of $\delta_k$; **conjectured** (paper inequality) for the bound $\kappa\ge\log(1+\sum_{n\ge1}(\lambda_n/\lambda_0)^t)$ and its consequence.
- 7: **source-claims** for the absence of estimates; the verdict is a reading, not a theorem.
- 8: **reproduced** (three independent computations agree; the fine $\kappa$ converges to the closed continuum formula). It is a model of one step, not a statement about the Wilson family.
- 9: **kernel-checked** for the factorization E9.1 and for the minimizing case of E9.2 on cubic covers $c\mid c'$ (`R68fix.density_factor`, `density_of_minimizing`, `fiber_card`, `density_lift_pow`, against the compiled November `YM.RG.Block`). **Conjectured** for the general case of E9.2 (coupling graph), for the rectangular time cover and for the bounds of E9.4; these have paper proofs. **Reproduced** for the finite witness and the scope examples of E9.2 (exact arithmetic, two methods). That results 1–8 are unaffected is a reading. Checker: **accept with changes**, all of wording. The check (`notes/YM-R68fix-check.md`, blob `73e0a40060ec`, commit `9cb4929`) is of the same model family, so the label "verified" is not claimed. Its changes 5, 7, 8 and 10 are applied in this revision.

## Evidence

### E1. Pin, identity of the RG layer, commands

```text
git -C <LEAN2> rev-parse HEAD                      -> c1bb5a5566b2bad9d593980d470439f815895317
diff <LEAN>/YM/<f> <LEAN2>/lean/YM/<f>             for f in RG/{History,Block,Activities,ActivityBounds,
                                                   Push,Masks,PathActions,Patch,Bounded}.lean,
                                                   Lattice/{Scale,Site}.lean, Source/Construction.lean
  -> ActivityBounds, Push, Bounded identical; the other nine differ in comment text only
grep -rn "partition_eq\b" lean --include=*.lean    -> 51 files call it, all with one (N,p) per statement
grep -rn "partition G.*partition G" lean/YM        -> 4 hits, each the same box (normalizations)
```

Thus R05's reading of the October history (3456e5e) applies verbatim; line numbers below are those of `LEAN2`. Membership in the existence closure was checked against the 9,997 compiled modules of the private replay: all 51 modules of `Further/PHYSICAL_PERIOD_LIMIT_F933`, and `RG/*`, `Lattice/Support`, `Shoot/Criteria`, `Source/Construction`, `Independent/ConstructionRun`, `FullVolume/Cross`, `PCalc/Chart`, `Vac/Shelter`, `SectorNext/VACUUM_NORMALIZATION/{Stripped,Depletion}` are in it. Rows marked † below are files of the repository outside that closure: `IterationFour/Vacuum/Step`, `Integration/ActualCoveredNormalization`, `Integration/LocalComparisonForcedCover`, `Integration/WilsonVacuumPreResetTorusCopies`, `Trace2/BareEstimate`.

### E2. Declaration trace of the actual Wilson family

| Declaration (`LEAN2@c1bb5a5:lean/…`) | Statement, unfolded | Bearing on the cover pair |
|---|---|---|
| `YM/Lattice/Site.lean:17–19` | `Side := ℕ+`, `Per n := ZMod n`, `Site n := Four (Per n)`; `Four R := Axis → R` (`YM/Space/Index.lean:21`) | One ring for all four axes: only cubes. |
| `YM/Wilson/Law.lean:24,29,55,58,74` | `Config G n := Links (Per n) G.El`; `energy` sums `price` over `Face (Per n)`; `prior` is product Haar; `partition G n β := ∫ bare β ∂prior` | $Z(B_2)$ is expressible, $Z(B_1)$ is not. |
| `YM/Lattice/Scale.lean:21–27,60,71` | `Schedule`: odd blocks $\ge3$, periods divisible by 4, strictly increasing; `side m p := period p * denominator m`; `oneStep` | Small boxes of physical size $L,2L$ are schedule sides only if $L$ or $2L$ is a period; $B_1$ never is. |
| `YM/Lattice/Subdivision.lean:18–20` | `Ratio c f`: `exact_size : f = c * count` | One count for all axes; the rectangular version is axis-wise (E7). |
| `YM/RG/Block.lean:17–20,66–74,153–158` | `StepData c f` with `sizes : f = c * patch.L`; `density β U V = Σ_t likelihood U t · noise β (prediction U t) V`; `push`; `IsKernel` (positive, total mass 1) | The kernel is built from local patch factors. It is a sum over site-tag fields of site masses times edge factors; bond tags sum out edge by edge (E9.1). With every coarse site on the minimizing branch it is a product of edge factors, and it carries over to rectangles. Off that branch it is a tag-model partition function, which senses winding cycles (E9). |
| `YM/RG/Push.lean:37–43` | `push_integral`: $\int \mathrm{push}\,F=\int F$ | The only fact used by `partition_eq`; it gives the invariance of E3. |
| `YM/RG/History.lean:55–64,70–76` | `Calendar`: `hatBeta m = bar + slope·scale m`, `coverSize m = ⌈(log hatBeta m)²⌉`, `threshold m = hatBeta^{-1/2}·exp((log log hatBeta)²)` | Level 0 is the unit scale with coupling $\bar\beta$. |
| `YM/RG/History.lean:88–109` | `Fits`: `delayed: 1 < hatBeta m`, `smallField: threshold m ≤ 1`, `sizeT: 100(coverSize m+1) ≤ side m p`, `fitsPatch` | Stated for $m\in\mathbb N$, level 0 coarsest. For the short box the correct `sizeT` uses the short side: $100(\mathrm{coverSize}\,0+1)\le L$. |
| `YM/RG/History.lean:111–119` | `BlockControl.symmetric`: kernel invariant under `pull s` for all signed coordinate maps `s` | On $B_1$ only the 96 signed maps preserving $(t,2t,2t,2t)$ act. |
| `YM/RG/History.lean:156–170` | `Rep`: `exponent U = v·|Site n| − path.inChannels … − activities.additive …`; `eval = exp(exponent)·gas` | One scalar $v$ per box. |
| `YM/RG/History.lean:192–197` | `History.rep (N p m) : Rep G (side m p)`; docstring: path kernels independent of period | Reps exist only for the schedule cubes. |
| `YM/RG/History.lean:204–218` | `Conv` (budget point, clip, `Lawful`, band $\beta\in[\hat\beta_m/2,2\hat\beta_m]$); `Transfer` (eval equals the push; one-loop drift bound) | Per box. |
| `YM/RG/History.lean:220–231` | `Running`: eventually in $m$, $|\beta(N,p,m)-\hat\beta_m|\le\varepsilon\,\mathrm{scale}(m)$; `Selected`: `path_shared`, `represents`, `starts` ($v=0$, eval = bare), `steps`, `reaches` ($\beta(N,p,0)=\bar\beta$), `running` | The only inter-box clause is `path_shared`. `reaches` tunes the bare coupling per cube. `Running` allows $|\beta(N,p,N)-\beta(N,q,N)|$ of size $2\varepsilon\,\mathrm{scale}(N)$, unbounded in absolute terms. |
| `YM/RG/History.lean:233–240` | `partition_eq`: $\int \mathrm{rep}(N,p,m).\mathrm{eval}=\mathrm{partition}(\mathrm{side}\,N\,p,\beta(N,p,N))$ | One box at a time (as R05 noted). |
| `YM/Shoot/Criteria.lean:51–57,88–106` | `Curve` (β and v continuous in the bare coupling, same addresses); `Recipe.Issues N p`: starter curve on band(N), `advances` while inputs stay in band | The shooting supplies reps for each cube along a curve of bare couplings. It gives none for another box at $\beta_i$, and no control that such a run stays in the bands. |
| `YM/Source/Construction.lean:24–61` | `Family`: `beta N p := path.β N p N`; `Makes.wilson : path.Selected`; `places`: stencils fit, $20(|x_i|+1)\le$ side | The outer row's coupling is `beta N p`. |
| `YM/Independent/ConstructionRun.lean:30–31`; `YM/FullVolume/Cross.lean:30–48` | `fundedRun := (constructionRun …).choose`; `Run` carries `makes`, `doors`, `carries` | The actual family is a chosen witness; no explicit $\bar\beta$ or bare couplings. |
| `YM/RG/Activities.lean:30–32,70–75` | `IsAffineDirection o u` uses `lift (e.1 − o)`; `RegularFamily.at_flat : E i 1 = 0`; `vanish` (affine log-Hessian zero) only for `Nonwrapping` supports | Torus-centered coordinates and a period-dependent exemption. |
| `YM/Lattice/Support.lean:69,78` | `coverNumber M X`: least number of $M$-balls with connected union covering $X$; `Nonwrapping X o := ∀ x ∈ X, 10·separation x o < n` | A support winding the short side has $\mathrm{coverNumber}\gtrsim t_m/(2B_m+1)$. `Nonwrapping` uses the single side. |
| `YM/RG/Activities.lean:87–111` | `Moves s b` for all signed `s`; `EBound` per anchor, `KBound` per site, with weight `mass P c = exp(supportExponent·coverNumber B P)·c` | Pointwise control of winding activities by $\mathrm{budget}\cdot e^{-\sigma\,\mathrm{coverNumber}}$; no control of an integral. |
| `YM/RG/Activities.lean:114–147` | `admissible`: disjoint forced supports exactly covering `flags`; `gas`; `gas_one` on flag-free fields | Exceptional set = flagged sites. |
| `YM/RG/Masks.lean:35–42,71–73,142–145` | `flags t U`: sites of plaquettes with chord $>t$; `Healthy`; `masked`; `dirBound` uses `separation` | Flags and masks are local, hence lift-compatible; `dirBound` is period dependent. |
| `YM/RG/PathActions.lean:197–229` | `kept` (chord $\le t\,e^{\mathrm{sep}/r}$ for all faces); `baseTerm`; `principal`; `inChannels` = average of `principal` over all `Signed` channels via `pull s 0 U` | `kept` is lift-compatible (base separation is the minimum over the two lifts). `inChannels` uses all 384 channels, undefined on $B_1$ as written. |
| `YM/RG/ActivityBounds.lean:12–31,56–82` | `Dominated`: summable bounds; `ESeries`, `gasSeries` | Qualitative envelopes (integrability); constants grow with volume. |
| `YM/SectorNext/VACUUM_NORMALIZATION/Stripped.lean:69–74`; `YM/Vac/Shelter.lean:98` | `flat_density`: `R.eval 1 = exp R.scalar`, `scalar = v·|Site n|` | The vacuum scalar is fixed by the density at the flat field. |
| `YM/IterationFour/Vacuum/Step.lean:65–70` † | `Coin.scalar`: equal evals on one box force equal $v$ | Same mechanism, one box. |
| `YM/SectorNext/VACUUM_NORMALIZATION/Depletion.lean:23–32` | header (a comment): an obstruction to omitting the vacuum scalar from normalization bounds, or bounding $v$ at fixed $m$ over finer depths; proved content: the product integral `paid` | No depth-uniform bound on $v_m$; only cross-box differences can be small. |
| `YM/Integration/ActualCoveredNormalization.lean:25–26` † | "No volume-dependent lower bound on Z is used." | The source works with normalized expectations. |
| `YM/Integration/LocalComparisonForcedCover.lean:6–12` † | integrating the forced-cover bound against the physical density uniformly in volume "remains a separate analytic obligation" | No volume-uniform integrated control of the exceptional set. |
| `YM/Trace2/BareEstimate.lean:198` † | $\log Z\ge -16\,N\,\mathrm{levy}(G,\beta)$ | Extensive bound; useless for an $O(1)$ difference. |

### E3. Blocking invariance and the splitting of $\kappa$

Let each box be blocked by its own sequence of mass-preserving kernels, $\rho^{B}_k=\mathrm{push}_k\,\rho^{B}_{k+1}$, with $\rho^B_N=\mathrm{bare}_\beta$. By `push_integral`, $\int\rho^B_m=Z(B)$ for all $m$. Hence, for every depth and for arbitrary (even incompatible) kernels,
$$\kappa=2\log\int\rho^{B_1}_m-\log\int\rho^{B_2}_m .$$
Write $\rho^B_m=\rho^B_m(1)\,s^B_m$ with $s^B_m(1)=1$; in the source's format $\rho(1)=e^{v|\Lambda|}$ (`flat_density`) and $s$ is `stripped`. Since $|\Lambda^{B_2}_m|=2|\Lambda^{B_1}_m|$ at every level,
$$\kappa=\kappa^{\rm str}_m-D_m,\qquad \kappa^{\rm str}_m=2\log\int s^{B_1}_m-\log\int s^{B_2}_m,\qquad -D_m=2|\Lambda^{B_1}_m|\,(v^{B_1}_m-v^{B_2}_m).$$
At $m=N$, $\mathrm{bare}(1)=1$ gives $D_N=0$ and $\kappa^{\rm str}_N=\kappa$. From $\rho_k(1)=\rho_{k+1}(1)\int K_k(U,1)\,s_{k+1}(U)\,dU$ one gets $D_m=\sum_{k=m}^{N-1}\delta_k$ with the one-step defect
$$\delta_k=\log\int \tilde K_k(\tilde U,1)\,\tilde s_{k+1}(\tilde U)\,d\tilde U-2\log\int K_k(U,1)\,s_{k+1}(U)\,dU ,$$
tildes denoting the cover $B_2$. This is the cover comparison of the flat-conditioned one-step integral. It is the zeroth-order (normalization) part of a blocking step.

### E4. Outer tuned row versus the integrated boxes

- The outer row $i=(N,p)$ fixes $\beta_i=\beta(N,p,N)$ by `Selected.reaches`: $\beta(N,p,0)=\bar\beta$ on the cube of side $\mathrm{period}(p)\,\mathrm{den}(N)$. The two boxes being integrated have sides $t=L\,\mathrm{den}(N)$ and $2t$, i.e. physical sizes $L$ and $2L$ in level-0 units. They are unrelated to $\mathrm{period}(p)$.
- Run on $B_1$ or $B_2$ at $\beta_i$, the RG would produce its own level couplings $\beta^{B}(k)$. Only the one-loop part $\mathrm{slope}\cdot\log\mathrm{block}$ of the drift is universal (`Transfer`). The source contains no bound on $\beta^{B}(0)-\bar\beta$ and no proof that these couplings stay in the bands that `Conv` and `Issues.advances` require. `Running` allows the tuned bare couplings of two periods to differ by $2\varepsilon\,\mathrm{scale}(N)$.
- Consequently every per-box statement of the history (`partition_eq`, `Lawful` bounds, `flat_density`) is available for the outer cube at $\beta_i$ only. Transferring any of them to $B_1$ or $B_2$ needs a construction of the corresponding history at $\beta_i$. This is the PI's warning that a statement on one finite torus needs an explicit argument before use on another.

### E5. The items the request names

- **Bulk normalization.** $v^B_m=|\Lambda^B_m|^{-1}\log\rho^B_m(1)$ is pinned (E2, `flat_density`). At fixed $m$ no bound on $v^B_m$ uniform in the depth $N$ is available. The `Depletion` header describes this as an obstruction, and the file proves the supporting product integral `paid`; heuristically $v^B_m|\Lambda^B_m|$ carries the fine free energy, of order $|\Lambda^B_N|$. Only the difference $v^{B_1}_m-v^{B_2}_m$ enters, and only through $-D_m$; the source contains no statement about this difference.
- **Reference gauge-field integral.** In the format of E3 this is $\int s_m$, the integral of the stripped density, i.e. of the principal action with its corrections. The source never evaluates it on a torus; it uses only `partition_eq` and normalized expectations. Bounds on $E$ and $K$ do not control $\int e^{-\mathrm{inChannels}}$ itself, which carries the comparison of E8.
- **Masks and exceptional sets.** `flags`, `Healthy` and `masked` are local; for a lifted configuration the cover's flags are the two preimages of the base flags. The forced gas on the cover is a polymer sum over admissible families on the cover. Families can cross the sheet seam or wind, so $\tilde G(\mathrm{lift}\,U)$ need not equal $G(U)^2$. Their comparison is a winding cluster estimate that the source does not make (it avoids $\log$ gas; `LocalComparisonForcedCover`).
- **Period-dependent labels.** `Nonwrapping`, `IsAffineDirection`, `dirBound` and `Moves` refer to the side $n$ and to torus-centered lifts. Under the time cover a base support with time extent $e\in[t/10,t/5)$ is wrapping on $B_1$, so exempt from `vanish`, but its lift is nonwrapping on $B_2$. A lawful base label therefore need not lift to a lawful cover label. Compatible local factors require one convention for both boxes, for instance thresholds fixed by the short side $t$.
- **Winding terms.** Winding activities are bounded pointwise by $\mathrm{budget}\cdot e^{-\sigma_m\,\mathrm{coverNumber}}$ with $\mathrm{coverNumber}\gtrsim t_m/(2B_m+1)$, $B_m=\mathrm{coverSize}\,m$. This is the only per-box control of terms that sense the period. It does not bound $\delta_k$ or $\kappa^{\rm str}_0$. The blocking kernel has winding terms of its own: off the minimizing branch its site-tag sum is a partition function on the fallback sites, and a coupled fallback cluster that winds the short side senses the period (E9.2, E9.5). The source contains no bound on such clusters.

### E6. Theorems in the source that compare a torus with a cover

| Declaration | Content | Limits |
|---|---|---|
| `YM/Further/PHYSICAL_PERIOD_LIMIT_F933/Macrame.lean:20,41–45,65` | `splitter : Site N →+ Site n` for $n\mid N$; `Window x y M` (translation-equivariant `cut`, fibers of size $M$); `normal` gives the $M^4$-fold cubic window | Cubic sites on both ends. |
| `…/Macrame.lean:88–135`; `YM/PCalc/Chart.lean:23–28` | Exact lift identities: `traveller`, `expansion`, `quadratic_price`, `unc`, `revenue`: `mainTerm (links U) = M · mainTerm U` (unclipped principal action, all channels) | Exact; uses only `rooted` and `fold`. |
| `YM/Integration/WilsonVacuumPreResetTorusCopies.lean:76–78` † | `original`: periodized Wilson tensor, `total F n (H ∘ pull W) = M • total F c H` | Exact, for periodized kernels. |
| `…/F933/Shingle.lean:90–95` | `deficit`: if $P\,\mathrm{seam}=\mathrm{seam}\,s$, fibers of size $M$ pairwise at separation $\ge N$, and $|P_{ij}|\le C\,e^{-d\,\mathrm{sep}}$, then $|M\,\mathrm{tr}\,s-\mathrm{tr}\,P|\le|\beta|\,C\,e^{-dN/2}\,\mathrm{space}(K,d/2)$ | Abstract covering, applies to any fold; traces of decaying matrices. |
| `…/F933/Loom.lean:4–9,64–73` | `spinning`: the same bound for the mixed second derivative of $\tfrac12\log\det F-y$; header: "not full intensive normalized determinant itself" | Second derivatives only, by design. |
| `…/F933/Fresco.lean:100–106`; `Paintings.lean:77–79,99–101`; `Patina.lean:47–51,101–103` | One-step Gaussian kinetic answer per coarse site, compared on side $c$ and its cubic cover $cM$: error $\le\mathrm{allowance}\cdot e^{-\mathrm{sights}\cdot c}$; Cauchy limit in the period | Cubic covers, Gaussian step, second derivatives at the zero field. |

This is the closest the source comes to the requested estimate: absolute control, with an exponential winding error, of the cover-sensing part of one blocking step. It covers the kinetic coefficient, not the normalization $\delta_k$, the non-Gaussian part, masks or gas, or the final integral.

### E7. First declaration needing extension, rectangular statements, single step

Type level. `YM.Lattice.Site` (`Site.lean:19`) is the root; everything in E2 inherits its single side. Proposed replacement, with $n:\mathrm{Axis}\to\mathrm{Side}$:
```text
RSite n            := ∀ i : Axis, ZMod (n i)
rlift x i          := valMinAbs (x i)                       -- per axis
RRatio c f         := { count : Side, odd, exact_size : ∀ i, f i = c i * count }
RStepData c f      := { patch, kernel, sizes : ∀ i, f i = c i * patch.L }
```
Semantic cube dependences, in order of first use in `History`:
```text
Fits.sizeT m B     : 100 * (coverSize m + 1) ≤ min_i (side m B) i
Nonwrapping X o    : ∀ x ∈ X, ∀ i, 10 * |rlift (x - o) i| < n i
Valid.moves        : ∀ s b with n ∘ s.perm = n, Nonempty (Moves s b)   -- 96 maps on t×(2t)^3
inChannels U       := (1/384) Σ_s Σ_x [local principal terms of pull s 0 (expandAt x U)]
                      -- all 384 channels through the periodic extension to ℤ^4; each term local,
                      -- so the same local functional on the cube, the short box and the cover
partition_eq (rect): ∫ rep(N,B,m).eval ∂prior = partition B β   (same proof: push_integral)
```
To compare two boxes the history needs a new clause in `Selected`, for a rectangular window $\pi:B_2\to B_1$ with fold 2: equal path data, clip, budget and level couplings at a common bare $\beta$, and activities of the cover equal to the lifts of the base ones on supports that do not wind the short side, under one labeling convention. Winding and convention-changing addresses on both sides need a summed bound $\le C\,|\Lambda_m|\,e^{-c\,t_m/B_m}$. The kernel needs the same split: its factors agree with the lifted ones on the minimizing branch and on coupled fallback clusters that do not wind (E9.2); fallback clusters that wind the short side need a summed bound of the same kind (E9.5). None of these fields exists.

One blocking step, analytically. `push_integral` needs only Fubini and `IsKernel.total`, so it holds for `RStepData` verbatim. The lift lemmas `traveller`, `expansion`, `quadratic_price`, `unc` and `revenue` use only `Window.rooted` and `Window.fold`, so they hold for the rectangular window $x\mapsto(x_0\bmod t,x_1,x_2,x_3)$ with $M=2$. *(Corrected in R-21; the first version said "away from frame-tag ties", which is the wrong qualifier.)* If every coarse site of $U$ is on the minimizing branch (`usesMin`), the kernel density is a product of edge factors and $\tilde K(\mathrm{lift}\,U,\mathrm{lift}\,V)=K(U,V)^2$ for every $V$, with no condition on `usesBest`. More generally the identity holds when no cycle of coupled fallback sites winds the time direction (E9.2). It fails in general on a winding fallback cycle, even with every connector on `usesBest` (E9.3), and E9.4 gives the corrected bounds. These identities hold only on lifted configurations. The cover integral runs over all of $\mathrm{Config}(B_2)$, and its comparison is $\delta_k$.

One blocking step, numerically. The model is a real scalar field with action $\tfrac12\phi(-\Delta+\mu^2)\phi$ on the fine boxes $3T\times(6T)^3$ and $(6T)^4$. The step is a mass-preserving Gaussian kernel $K(\phi,\psi)=(a/2\pi)^{n_c/2}e^{-\frac a2|\psi-C\phi|^2}$, where $C$ averages over $3^4$ sites; it is the analogue of the `noise` factor of `Block.lean:63–67`. The coarse boxes are $T\times(2T)^3$ and $(2T)^4$, and $\mu=mL/(3T)$ keeps $mL$ fixed. With $M=A+aC^{\mathsf T}C$ and $H=a-a^2CM^{-1}C^{\mathsf T}$, the three quantities of E3 are
$$\kappa=-\log\det A_1+\tfrac12\log\det A_2,\quad \delta=\log\det M_1-\tfrac12\log\det M_2,\quad \kappa^{\rm str}=-\log\det H_1+\tfrac12\log\det H_2 .$$
Method 1 uses Bloch decomposition over coarse momenta and the matrix determinant lemma (rank one per momentum). It also splits the cover's time momenta into periodic and antiperiodic ones, so $\delta$ is computed without cancellation of large sums. Method 2 is the fine transfer matrix, $\kappa=\sum_{\mathbf k}[-2\log(1-e^{-t\omega})+\log(1-e^{-2t\omega})]$ with $\cosh\omega=1+\tfrac12(\hat{\mathbf k}^2+\mu^2)$. Method 3 is dense Cholesky for $d=2$ ($T\le4$), $d=3$ ($T\le2$) and $d=4$ ($T=1$, 1296 fine sites). The three agree to $7\times10^{-12}$ absolute or better, and the dense values satisfy $|\kappa^{\rm str}-\delta-\kappa|\le10^{-11}$. Selected four-dimensional values ($a=1$):

| $mL$ | $T$ | $\kappa$ | $\delta$ | $\kappa^{\rm str}$ | continuum $\kappa$ |
|---|---|---|---|---|---|
| 1 | 1 | 2.770 | −2.712 | 0.058 | 1.626 |
| 1 | 4 | 1.671 | −1.108 | 0.563 | |
| 1 | 8 | 1.637 | −0.509 | 1.129 | |
| 4 | 1 | 0.811 | −0.807 | 0.0045 | 0.227 |
| 4 | 8 | 0.232 | −0.127 | 0.105 | |
| 8 | 8 | 0.0104 | −0.0071 | 0.0033 | 0.0096 |

The local decay rate $\log(\delta(T)/\delta(T+1))$ for $mL=1$ is about $0.2$ at $a=1$ ($T\le10$), $0.75$–$0.9$ at $a=9$, and $2.3$–$2.8$ at $a=81$. At $a=729$, $\delta$ alternates in sign while its modulus falls by a factor of about four per coarse unit. Values below $10^{-9}$ are at the rounding level. The continuum $\kappa$ equals $1/45$ at $mL^*=5.16$, $5.99$ and $6.99$ for $d=2,3,4$. The test confirms E3 numerically. Blocking moves $\kappa$ into $\delta$ when the short side is about one block, and into $\kappa^{\rm str}$ when it is many blocks; the total stays fixed by the infrared spectrum at scale $L$. It also shows that $\delta$ is not small when the short side is a few blocks. A cover bound for the normalization therefore needs $t_k$ large compared with the inverse conditional mass of the step.

Commands: `cargo build --release --offline` in the crate, then `ym-r68-blockstep all` (about 20 s, one thread, desktop CPU, build output outside the repository). [Source](../ledger/evidence/YM-R68/blockstep/src/main.rs) · [Output](../ledger/evidence/YM-R68/blockstep-output.txt).

### E8. First unavailable estimates and their scaling

(a) *First step, normalization.* Needed: an absolute bound $|\delta_k|\le C_k\,e^{-c\,t_k}$, with $t_k=L\,\mathrm{den}(k)$ the short side in level-$k$ units, $C_k$ at most polynomial in $|\Lambda^{B_1}_k|$, and $c$ the conditional mass of the step in coarse units. The model of E7 has exactly this form, with $c$ growing with the kernel stiffness. In the source the stiffness is $\beta\cdot$`penalty` (`Block.lean:48`), large at weak coupling. Since $t_k\ge L\ge100(\mathrm{coverSize}\,0+1)$ on the short box, the sum $D_0=\sum_k\delta_k$ would be dominated by $k=0$ and be negligible. The source proves the analogue for the second derivative under cubic covers only (E6). The zeroth-order version is the first estimate missing in a blocking proof. It must include the masks, the forced gas, and the kernel's own fallback-tag clusters that wind the short side (E9.5).

(b) *Final integral.* Needed: $\kappa^{\rm str}_0\le 1/45+D_0$, i.e. the comparison of the stripped level-0 integrals on $L\times(2L)^3$ and $(2L)^4$ at coupling $\bar\beta$. By E3 this equals $\kappa+D_0$, so it is the seed itself up to (a). The source has no estimate of this kind. Its estimates are all stated under `smallField` at couplings $\hat\beta_m\ge\bar\beta$, and level 0 is the last level.

(c) *Why (b) is not a weak-coupling estimate.* For $\beta\ge0$ let $\mathcal T\ge0$ be the transfer operator on the spatial $(2t)^3$ box, restricted to gauge-invariant states, with eigenvalues $\lambda_0\ge\lambda_1\ge\cdots$. Then $Z(B_1)=\mathrm{Tr}\,\mathcal T^t$ and $Z(B_2)=\mathrm{Tr}\,\mathcal T^{2t}$. Put $r_n=(\lambda_n/\lambda_0)^t$, $\sigma_1=\sum_{n\ge1}r_n$ and $\sigma_2=\sum_{n\ge1}r_n^2\le\sigma_1$. Then
$$\kappa=2\log(1+\sigma_1)-\log(1+\sigma_2)\ \ge\ \log(1+\sigma_1).$$
The seed therefore forces $\sigma_1\le e^{1/45}-1=0.02247$. In physical units every excited state must satisfy $L\,\Delta E\ge 3.79$, and the Boltzmann weights must sum, with multiplicity, to below $0.0225$. At weak coupling on the scale $L$ the free spectrum violates this. There are $78$ two-gluon color-singlet modes with $L\Delta E=2\pi$, which give $\sigma_1\approx0.15$ (heuristic count), and the zero-momentum sector lies lower. R51 gives a paper proof of $\kappa>1/45$ for the Wilson action whenever $n^2e_\beta\le1/64$. Hence (b) requires the level-0 theory to be gapped at scale $L$ in absolute terms. That is infrared input beyond the unit scale, where the calendar stops (`Fits.smallField`, `delayed`, `sizeT` are stated only for $m\in\mathbb N$).

### E9. Correction (R-21): the lift identity on winding cycles

The YM-R68b review (`notes/YM-R68b-claude-review.md`, blob `ee7628043d4a`, section "Comparison with the independent audit YM-R68") found that the sentence of E2 and E7 is false off the minimizing branches. It gave a winding tag example with lifted density $65/64$ against $(9/8)^2=81/64$. This section reconstructs that example and identifies the hypothesis that restores the identity. It also gives the corrected bounds and their consequences. Source lines are at `LEAN2@c1bb5a5`.

**E9.1. Factorization of the block density** (Block.lean:31–46, 63–67; Patch.lean:142–149, 165–173). Fix $U\in\mathrm{Config}(f)$ and $V\in\mathrm{Config}(c)$. For a coarse edge $e$ write $e_-=e.1$ and $e_+=e.1+\mathrm{step}\,e.2$. Write $m_x(a)$ for `frameMass` of the expansion at $x$ and tag $a$, and $Y_e(a,b)$ for the connector built with tag $a$ at $e_-$ and tag $b$ at $e_+$. Put $h_\beta=\mathrm{penaltyZ}^{-1}\,\mathrm{penaltyWeight}_\beta$. Then
$$K(U,V)=\sum_{s:\,\mathrm{Site}\,c\to\mathrm{FrameTag}}\ \prod_x m_x(s_x)\prod_e W_e(s_{e_-},s_{e_+};V_e),\qquad W_e(a,b;v)=\sum_{r}\mathrm{predictorMass}(Y_e(a,b),r)\,h_\beta\big(v\,\mathrm{predict}(Y_e(a,b),r)^{-1}\big).$$
Indeed `density` sums over pairs (site tags, bond tags). A bond tag $b_e$ enters `likelihood` and `noise` only through the factor of its own edge, so $\sum_b\prod_eF_e(b_e)=\prod_e\sum_rF_e(r)$. Bond tags therefore never couple two edges, whatever the `usesBest` branch. Only site tags can. This is the YM-R68b formula (1) with $H$ the set of all edges. It is kernel-checked as `R68fix.density_factor`; `edgeFactor` and `siteMass` in that file are the $W_e$ and $\prod_xm_x$ above, written with the source's own declarations. Each $W_e$ is a convex combination of values of $h_\beta$ (`predictorMass_sum`). Hence $W_e>0$, and its ratio over tag pairs is at most $\exp(|\beta|\cdot\mathrm{penalty}\cdot(\sup\mathrm{price}-\inf\mathrm{price}))$ (Block.lean:48).

**E9.2. Proposition (corrected lift identity).** Call a coarse site $x$ *effective* for $U$ if the frame $a\mapsto\mathrm{frame}(\mathrm{expand}_xU,a)$ is not constant on the tags of positive mass. On `usesMin` the frame is `selected` for every tag (Patch.lean:149), so the site is not effective. Call an edge *coupling* at $V$ if both endpoints are effective and $W_e(\cdot,\cdot;V_e)$ is not of product form $f(a)g(b)$ on those tags. Let $\Gamma(U,V)$ be the graph of effective sites and coupling edges. Let $\pi$ be a covering of coarse tori of degree $d$: the cubic reduction $\mathrm{Site}\,c'\to\mathrm{Site}\,c$ with $c\mid c'$, or the time reduction of the rectangular extension of E7. Use the same patch and kernel on both tori, and put $\tilde U=U\circ\pi_f$, $\tilde V=V\circ\pi_c$. No assumption on the total site masses is needed: a site that is not effective contributes its total mass once on the base and $d$ times on the cover.

*If every closed walk in $\Gamma(U,V)$ lifts to a closed walk of the cover, then $\tilde K(\tilde U,\tilde V)=K(U,V)^d$. In particular, if `usesMin` holds at every coarse site of $U$, then $K(U,\cdot)=\prod_eW_e$ and $\tilde K(\tilde U,\tilde V)=K(U,V)^d$ for every $V$ and every cover, with no hypothesis on `usesBest`.*

For the time double cover the hypothesis says that every closed walk of $\Gamma$ has even winding number in the time direction.

Proof.
1. Lift. Site masses, connectors and therefore edge factors at a lift equal those at the projection, as functions of the tags. This is kernel-checked in the review's `LiftKernel.lean` (blob `5f6f1ab07d5d`) as `frameMass_lift` and `connector_lift`; `predictorMass` and `predict` read only the connector. Effective sites and coupling edges of the cover are therefore the preimages of those of the base.
2. Sites that are not effective. Every factor at such a site takes the same value for all tags of positive mass, so its tag sums out and leaves its total mass as a constant factor.
3. Product-form edges. Each is a pair of site fields; it is absorbed into the site weights, and so are its lifts.
4. What remains is $K=C\prod_jZ_j$, a tag-free constant $C$ times one partition function $Z_j$ per component $\Gamma_j$ of $\Gamma$. On the cover the constant becomes $C^d$, since each factor has $d$ lifts. By hypothesis $\pi^{-1}(\Gamma_j)$ is $d$ disjoint copies of $\Gamma_j$, each mapped isomorphically by $\pi$ with the same weights. Hence $\tilde Z_j=Z_j^d$. ∎

*Kernel check of the minimizing case.* `ledger/evidence/YM-R68fix/LiftFactor.lean` was compiled offline in `ym-lean:4.32.0` against the verified November replay (`YM.RG.Block`), with `-DwarningAsError=true`, in 5 s. It proves
```text
theorem R68fix.density_lift_pow (β : ℝ) (U : Config G f) (V : Config G c)
    (hmin : ∀ x, S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) :
    (coverStep S c' f' hsz).density β (pullback hf U) (pullback hc V)
      = (S.density β U V) ^ degree hc
```
Unfolded, the objects are as follows.
- `coverStep S c' f' hsz` is the step with the same `patch` and `kernel` on the torus of coarse side $c'$, where $c\mid c'$ and $f'=c'L$.
- `pullback h U` composes a configuration with the coordinatewise reduction `reduce h : Site m →+ Site n`, built from `ZMod.castHom`.
- `degree hc` is the number of $x\in\mathrm{Site}\,c'$ with `reduce hc x = 0`. By `fiber_card`, every fiber of `reduce hc` has exactly this size, $(c'/c)^4$.

The hypothesis is the source's `usesMin` (Patch.lean:103) at every coarse site. There is no hypothesis on `usesBest` and no `Branches` hypothesis. The cover may be any divisor cover, so every closed loop winds when $c'=2c$. `density_of_minimizing` is the intermediate statement that the density equals $\prod_eW_e$ under the same hypothesis. Each of `density_factor`, `density_of_minimizing`, `fiber_card` and `density_lift_pow` depends only on propext, Classical.choice and Quot.sound. The cover machinery (`reduce`, `pullback`, `coverStep`, `expand_lift`, `frames_lift`, `connector_lift`) is adapted from the review's `LiftKernel.lean`. Command: `bash ledger/evidence/YM-R68fix/check.sh <packages> <november-replay>`; output in [LiftFactor-check.txt](../ledger/evidence/YM-R68fix/LiftFactor-check.txt). The source has no rectangular sites, so the time-only cover of $B_1$ remains on paper. The general case (coupling graph) is not formalized.

*Scope.* The hypothesis is sufficient, not necessary.
- For two tags it is necessary on a single coupled cycle whose lift is one cycle: there $K^2-\tilde K=2C^2\det M$ with $\det M=\prod_e\det(D_eA_e)\ne0$, since a coupling $2\times2$ table has nonzero determinant.
- For three tags it is not necessary. The positive tables $A=\mathrm{circ}(2,4,1)$ and $B=\begin{pmatrix}2&2&1\\2&1&1\\1&1&1\end{pmatrix}$ on a coupled time 2-cycle give $K=\mathrm{tr}\,AB=28$ and $\tilde K=\mathrm{tr}(AB)^2=784=K^2$ under the time double cover, because $e_2(AB)=0$. Under the time triple cover $\tilde K=21805\ne K^3=21952$.
- What matters is lifting, not winding as such. A coupled cycle of homology class $(2,1)$ on the $2\times5$ torus keeps the identity under the time double cover, where its time winding number 2 is even. It breaks the identity under the space double cover and under the time triple cover.

These examples are due to the independent check, and E9.3 recomputes them exactly.

The hypothesis concerns $\Gamma$, not the edge set: the whole coarse torus always winds. Applied to the marginal on a subgraph $H$ (YM-R68b formula (1)), the same argument weakens the zero-deck-displacement hypothesis on $H$ in YM-R68b (2) to the same hypothesis on the coupled part of $H$. It also shows that the review's sharpened sufficient condition (minimizing branch and `usesBest`) does not need `usesBest`.

**E9.3. Reconstruction and witness.** The example was reconstructed first, from the inputs stated in the review: fair site signs $t$, edge factors $1+\eta V_et_xt_y$, $\eta=1/2$, base 3-cycle, lifted 6-cycle. The witness program was written and run before the review's program was opened. The review's function `tag_cover_density` (`stack_check.rs`, blob `34b798823dc1`, line 417) computes the same model at $V\equiv1$, $n=3$, and gives the same three numbers. Commands: `cargo build --release --offline` in `ledger/evidence/YM-R68fix/winding`, then run `ym-r68fix-winding` (66 s, one thread, 3.7 MB, desktop CPU, build output outside the repository). [Source](../ledger/evidence/YM-R68fix/winding/src/main.rs) · [Output](../ledger/evidence/YM-R68fix/winding-output.txt). Decisive lines:
```text
n = 3, V = 1:  K = 9/8,  K^2 = 81/64,  connected double cover (6-cycle) K~ = 65/64,  trivial double cover K~ = 81/64
n = 3, V_C = -1: K = 7/8, K^2 = 49/64, K~(connected) = 65/64, K~(trivial) = K^2
checked for n = 3..8 and V_C = +1, -1: K = tr M, K~ = tr M^2, K^2 - K~ = 2 det M = 2 eta^n V_C
literal sum over (site tags, bond tags) = factored sum over site tags: 36 cases
B1 minimizing everywhere, no connector on usesBest     time / space / full cover: K~ = K^d at 4096/4096, 512/512, 512/512
B3 fallback on a spatial loop, all usesBest            time cover: equal 4096/4096; space cover: equal 0/512
B4 fallback on a time loop, all usesBest               time cover: equal 0/4096;    space cover: equal 512/512
B5 fallback on a time loop, no usesBest                time cover: equal 0/4096;    space cover: equal 512/512
B7 as B4 with one fallback site made inert             equal everywhere
B4: K^2 - K~ = 2 c^2 det M at all outputs; all three cycle edges couple at 4096 outputs, and K~ != K^2 at each
three tags, circ(2,4,1) and [[2,2,1],[2,1,1],[1,1,1]] on a time 2-cycle: K = 28; double cover K~ = 784 = K^2; triple cover K~ = 21805, K^3 = 21952
coupled (2,1) cycle on the 2x5 torus: time double cover equal 8/8; space double cover 0/8; time triple cover 0/8
```
Part D (added after the independent check) recomputes the check's scope examples of E9.2 exactly.
Part B models the source block literally: gauge group $\mathbb Z_2$, three patch points with uniform weight, two frame tags, `selected`/axial frames, connectors, `best`, `usesBest`, `predictorMass` and normalized noise $1+\eta v$. Its frames and transports are pseudo-random from a fixed seed, and the seed is chosen so that the loop's edges couple. The coarse torus is $3\times2$, with its time, space and full double covers. The literal density (sum over site and bond tags) equals the factored form of E9.1 in all 36 cases. The time-cover column is exhaustive over the $2^{12}$ base outputs; the 16-state covers use every eighth output. At every output where the coupling graph lifts trivially, the program asserts the identity. Where it winds, the identity failed at every tested output. In the bare toy model the defect is exactly $K^2-\tilde K=2\eta^nV_C$, the winding term.

**E9.4. Corrected bounds.** Let $\rho_e$ be the ratio of the largest to the smallest value of $W_e$ over tag pairs of positive mass.
(i) *Seam cut.* Let $F$ be a set of coupling edges such that $\Gamma\setminus F$ satisfies the hypothesis of E9.2; for the time double cover, the coupling edges crossing one time slice suffice. Then
$$|\log\tilde K(\tilde U,\tilde V)-d\log K(U,V)|\le d\sum_{e\in F}\log\rho_e .$$
To see this, replace $W_e$ by its minimum for $e\in F$. This moves $K$ by a factor in $[1,\prod_F\rho_e]$ and $\tilde K$ by a factor in $[1,\prod_F\rho_e^d]$, and the modified pair satisfies E9.2.
(ii) *One winding cycle.* Suppose $\Gamma$ is a single cycle $C$ whose lift under the double cover is one cycle of twice the length, with $k$ tags of positive mass per site. Put $r=\prod_{e\in C}(\rho_e-1)/(\rho_e+1)$. Then $\tilde K/K^2=\mathrm{tr}\,M^2/(\mathrm{tr}\,M)^2=(1+\sum_{i\ge1}q_i^2)/(1+\sum_{i\ge1}q_i)^2$, where $M$ is the transfer matrix around $C$, with eigenvalues $\lambda_0>|\lambda_1|\ge\cdots$, and $q_i=\lambda_i/\lambda_0$. For a matrix $A$ with positive entries put $\Delta(A)=\max_{i,j,p,q}\log\frac{A_{ip}A_{jq}}{A_{iq}A_{jp}}$ and $\tau(A)=\tanh(\Delta(A)/4)$. Two statements about positive matrices are needed. Both are cited from memory and unverified: G. Birkhoff, "Extensions of Jentzsch's theorem", Trans. AMS 85 (1957); E. Seneta, *Non-negative Matrices and Markov Chains*, 2nd ed., §3.4.
- (B1) $d_H(Ax,Ay)\le\tau(A)\,d_H(x,y)$ for positive vectors $x,y$, with $d_H$ Hilbert's projective metric. Hence $\tau(AB)\le\tau(A)\tau(B)$ and $\Delta(AB)\le\tau(A)\Delta(B)$.
- (B2) Every eigenvalue $\lambda\ne\lambda_0$, complex ones included, satisfies $|\lambda|\le\tau(A)\lambda_0$.

Two elementary facts complete the argument. Positive diagonal factors do not change $\Delta$. If the entries lie in $[m,\rho m]$, then $\Delta\le2\log\rho$ and $\tau\le(\rho-1)/(\rho+1)$. Together these give $|q_i|\le\tau(M)\le r$. For $k\ge3$, (B2) is needed for complex subdominant eigenvalues. If the numbers of tags differ along the cycle, $k$ is their minimum. Hence, for $k=2$,
$$\frac{1+r^2}{(1+r)^2}\le\frac{\tilde K}{K^2}\le\frac{1+r^2}{(1-r)^2},$$
and for general $k$ with $(k-1)r<1$ the same holds with $r^2,r$ replaced by $(k-1)r^2,(k-1)r$ and the lower numerator by $1-(k-1)r^2$. The toy attains the lower bound: $\rho=3$, $r=\eta^3=1/8$ and $\tilde K/K^2=65/81$. In the source $k$ is the number of eligible frame tags, which can be as large as $|\mathrm{Points}|\cdot|\mathrm{Order}|$, so the condition $(k-1)r<1$ is restrictive.
(iii) *One winding cycle, without (B2) and without $k$.* For each edge $e$ of $C$ let $M_e$ be the transfer matrix around $C$ written as a cyclic product whose rightmost factor is $D_eA_e$. Then
$$\Big|\log\frac{\tilde K}{K^2}\Big|\le\min_e\Delta(M_e)\le\min_e\,2\log\rho_e\prod_{f\ne e}\frac{\rho_f-1}{\rho_f+1}.$$
For the first inequality, $\mathrm{tr}\,M^2/(\mathrm{tr}\,M)^2$ does not depend on the rotation, so it suffices to compare it with $\Delta(M)$ for one rotation. Since $\mathrm{tr}\,M^2=\sum_{a,b}M_{ab}M_{ba}$ and $(\mathrm{tr}\,M)^2=\sum_{a,b}M_{aa}M_{bb}$, the comparison holds term by term: each ratio $M_{ab}M_{ba}/(M_{aa}M_{bb})$ is a cross ratio and lies in $[e^{-\Delta},e^{\Delta}]$. The second inequality uses (B1) and the two elementary facts. The rightmost factor matters: for a fixed rotation (B1) gives only $\Delta(M)\le\prod\tau\cdot\Delta(\text{rightmost factor})$. In the toy, $0.2201\le\Delta(M)=2\log(9/7)=0.5026\le 2\log3\cdot\tfrac14=0.5493$. This bound is **conjectured** under the same citation of (B1).

The defect is exponentially small in the length of the winding cycle, which on the time double cover of $B_1$ is at least $t_k$. The witness checks (i) exactly for every output of B4–B6. For B4 it checks $K=C\,\mathrm{tr}\,M$, $\tilde K=C^2\,\mathrm{tr}\,M^2$, $K^2-\tilde K=2C^2\det M$ and the cross-ratio inequality of (iii) for every rotation exactly, and (ii) and the second inequality of (iii) in floating point.

**E9.5. Consequences for a physical blocked Wilson action.**
- E3 uses only `push_integral`, so $\kappa=\kappa^{\rm str}_m-D_m$ and results 1–8 stand whatever the lift identity says. This agrees with the review. In addition, for a positive-dimensional gauge group such as $SU(N)$, the lifted configurations form a null set of $\mathrm{Config}(B_2)$ under product Haar for $d\ge2$, as YM-R68b also notes, so the lift identity enters no integral there. The source's `Gauge` is any closed subgroup of a unitary group (`Gauge/MatrixGroup.lean:27–30`), finite ones included. For a finite group the lifted configurations carry positive mass.
- On the event that every coarse site is on the minimizing branch, the kernel is a product of independent edge laws, and it lifts exactly to every cover. The source gives sufficient conditions for that event. `Push/STATIONARY_UNIFORM/FrameMin.lean:44,47` (`minimizing_used`, in the existence closure): if all patch route transports satisfy `ClosePaths` with $3r<$`frame_cut`, then `usesMin`. `OPE/Compatible/Minuet/Rotor.lean:136` (`approves` †, under `Branches`): small chords within a fixed distance give `usesMin` and `usesBest`. `Integration/WilsonRegisteredRectangleFrameHeat.lean:15,25–27` (`purchased` †) assumes `simple : G.Simple`, `gate : posted R` and the growth condition `slow` (block size at most $\log\Lambda_m$ for every $m$). Under these hypotheses it holds for all sufficiently large $m$. It bounds the probability, under the run's scene measure, that some site of a set of at most $\hat\beta_{m+1}^{\,d}$ sites leaves `usesMin`, by $\varepsilon\cdot\mathrm{regulator}^q\,\hat\beta_{m+1}^{-h}$. All three are stated for cubes.
- Off that event the kernel contains the tag model on $\Gamma$, on every cover configuration, lifted or not. A coupled fallback cluster winding the short side is a cover-sensing term of the kernel itself. A cover bound for $\delta_k$ (E8(a)) must control it, together with masks, forced gas and winding activities. By E9.1 the per-edge ratio is $\log\rho_e\le|\beta|\cdot\mathrm{penalty}\cdot(\sup\mathrm{price}-\inf\mathrm{price})$, which is large at weak coupling. The bound (i) is therefore useful only together with a bound on the probability of the event itself.
- GAP: no source estimate bounds the probability that the fallback set contains a cluster winding the short side. One would need a joint (not union) bound, $\le|\Lambda_{\rm slice}|\,(C\,p_k)^{t_k/(2J+7)}$, for fallback events at sites with disjoint patches. Here $p_k$ is the one-site fallback probability; `purchased` gives only the union bound. This scaling is **conjectured**.
- E8(b) and E8(c) concern the measure, not the kernel, and are unchanged.

**E9.6. Statements changed by this correction.** E2 (Block.lean row), E5 (winding terms), E7 (the lift sentence and the proposed `Selected` clause), E8(a), Result 9 and its label, the corresponding item of "Not done", and "Resume here". Nothing else in the first version used the identity.

The independent check (`notes/YM-R68fix-check.md`, blob `73e0a40060ec`) has the verdict **accept with changes**. Its commit `9cb4929` is not an ancestor of this branch, so whoever gathers the branches must replace that hash. The check reproduced the witness byte for byte and the Lean file's output. It recomputed the toy by three methods, and a probe showed that the hypothesis of `density_lift_pow` is satisfiable. It requested wording changes, all applied here:
- (5) the scope of E9.2 (sufficient, not necessary; the three-tag and $(2,1)$-cycle examples);
- (7) the Birkhoff statements (B1), (B2) and the $k$-free bound E9.4(iii);
- (8) the gauge-group condition for the null set and the hypotheses of `purchased`;
- (10) this record.

The examples of (5) and the bound of (7) were recomputed in the witness (parts C and D) before they were adopted. In (iii) the minimum over edges is taken over cyclic rotations, which the check's formula leaves implicit. No different-family review has been made.

## Not done / not checked

- The one-step model of E7 is Gaussian and scalar. It has no gauge zero modes, masks, flags or forced gas, and it uses a Gaussian kernel instead of the frame and predictor kernel of `Block.lean`.
- No Lean check: the rectangular statements of E7 are proposals on paper. The lift lemmas were read, not recompiled for a rectangular window.
- The internal F933 hypotheses (`Sealed`, `Shelter`, `Reserved` at the actual runs) were not traced to their producers. Whether their constants are uniform in the depth was not checked.
- Callers of the F933 results inside `PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP` and `MergeProof` were located but not read.
- (Replaced in R-21.) The first version left open whether the frame-tag tie set is null. That question is moot: `Patch.selected` and `Patch.best` are functions of the score and of the bond cost (review, `selected_congr`, `best_congr`), and the correct condition is the branch condition of E9.2.
- E9: only the factorization and the minimizing case on cubic covers are kernel-checked. The general proposition (coupling graph), the rectangular time cover and the bounds E9.4 are paper proofs. The review's own Lean file proves the per-site and per-edge lift identities but does not state the factorization or the sheet product. The Birkhoff statements (B1) and (B2) of E9.4 are cited from memory and were not opened in a source. The witness uses $\mathbb Z_2$ with three patch points, not a Lie group with the source's patch.
- E9.5: the probability of a winding fallback cluster under the Wilson measure is not estimated (GAP). The sufficient conditions and the union bound cited there are for cubes; `approves` and `purchased` lie outside the existence closure.
- The two-gluon multiplicity in E8(c) is a heuristic count; the zero-momentum sector was not analyzed.

## Questions for the strategist

1. Should the next step construct a cover-natural RG step (one labeling convention, rectangular windows) and prove (a) in the Gaussian part first, following `Shingle.deficit` at zeroth order? Or does E8(b) settle that the blocking route cannot carry the seed without an infrared argument at scale $L$?
2. E8(c) restates R51's obstruction as a spectral condition at scale $L$. Is the program's intended source of the seed a non-perturbative bound on the level-0 theory, for example a strong-coupling cluster expansion reached by further blocking below level 0?

## Resume here

Done: trace (E2), invariance and splitting (E3), source cover theorems (E6), rectangular statements and the one-step test (E7), estimates (E8), and the correction of the lift identity with its witness and bounds (E9, R-21). Next, if the strategist wants the blocking route kept alive: prove E8(a) for the Gaussian part of one actual step at zeroth order by `Shingle.deficit` applied to $\log M$ under a rectangular window. Then read the F933 producers (`Sealed`, `Shelter`) to see whether their decay constants are uniform in depth. For E9, the factorization and the minimizing case are kernel-checked. The next formal target is the general case of E9.2, through a finite graph-covering lemma for tag models with product-form edges removed. The analytic target is the probability of winding fallback clusters (the GAP of E9.5).
