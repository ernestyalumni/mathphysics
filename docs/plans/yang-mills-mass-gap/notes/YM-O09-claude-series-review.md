# Independent review of the Codex packet series: R54–R56, R59–R60, R65 and R15–R23

Reviewer: Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 3, 2026. Assignment: tracker item 13, comments 121 and 126. The packets were read at `59a24b4` on `ym/YM-R14-codex-phase-gap`, and the R65 composition at `17e9ced` on `ym/YM-O08-codex-binning-check`. Neither branch is merged here; this note cites them by commit.

**Result.** No counterexample and no unsupported implication was found in any of the fifteen packets. Eight corrections are proposed, none of which changes a theorem. The physical seed, a short-side cost of at most 1/45 at a fixed physical size on the running-coupling trajectory, remains open, as every packet says.

## Verdicts

| Packet | Verdict | Ledger |
|---|---|---|
| R54 unequal transverse periods | Accept. The Lean statement is the note's statement. | can change to reviewed |
| R55 one box for four axes | Accept. | can change to reviewed |
| R56 seed to energy band | Accept as a conditional theorem, with corrections 1 and 2. | can change to reviewed, conditional |
| R59 seed at $\beta\le1/4320$ | Accept. Constants recomputed by hand. | can change to reviewed |
| R60 seed at $(24\beta)^2\le1/45$ | Accept the kernel-checked part. The SU(2) matching estimate is a correct paper derivation and keeps its label. | can change to reviewed |
| R65 compact binning and its Wilson composition | Accept with corrections 3 and 4. The remaining identifications are the ones its own text lists. | can change to reviewed for the binning inequality; composition after correction 3 |
| R53, R57 (cross-checks requested) | Consistent with R56 and with the earlier review in comment 118. Correction 5. | no change |
| R15 seam estimator | Derivations correct. The registered precision gate failed, as stated. | stays inconclusive |
| R16 two-dimensional sheet and stack | Paper derivation correct line by line. | stays paper |
| R17 fourth-order transverse response | Paper derivation correct; the positive sign stands. | stays paper |
| R18 shrinking transverse window | No gap found in the paper argument at the depth below. | stays paper |
| R19 wider window, strong-coupling control | No gap found; constants recomputed. | stays paper |
| R20 Fisher-zero criterion | Conditional implication correct; its hypothesis is unproved, as stated. | stays conditional |
| R21 seed 1/45, excited trace 1/90 | Accept. All constants recomputed. Correction 6 is cosmetic. | can change to reviewed |
| R22 positive truncation | Error accounting correct. | stays paper for the SU(2) application |
| R23 continuous cube to $\beta\le0.059$ | Paper derivation correct; the expansion $1+3\beta^2/4$ rederived. | stays paper |

## How the principal chain was checked

Each note was read against its named Lean declarations, and each declaration against the definitions it imports from the original Wilson development at revision `3456e5e`. The original files opened were `YM/Lattice/Site.lean`, `YM/Lattice/Scale.lean`, `YM/Gauge/MatrixGroup.lean`, `YM/Slice/Levels.lean`, `YM/Slice/Hamilton.lean`, `YM/Slice/Positive.lean`, `YM/TimeKernel/Trace.lean`, `YM/Analysis/Nonnegative.lean`, `YM/Analysis/Quadrature.lean`, `YM/Extraction/Orders.lean`, `YM/Extraction/Inherited.lean`, `YM/Extraction/Limits.lean` and `YM/Source/Construction.lean`.

- **R54.** `Side` is `ℕ+` and `Per n` is `ZMod n`, so period one is included. `graphPart` integrates $\exp(-\beta\sum_t[\text{spaceEnergy}(X_t)+\text{priceAcross}(X_t,X_{t+1},u_t)])$ against product Haar probability over all spatial and temporal links: every spatial plaquette once per slice, every temporal plaquette once, with no other factor. `priceAcross` is the original `connect` word, and `spaceEnergy` and `halfWeight` are the original `potential` and `evenPart` on a cubic slice. `sample` is the symmetrically weighted quadrature matrix and `learns` its trace convergence, so `rectangular_collision` passes two inequalities of positive semidefinite matrices to the limit. The second inequality, $2[(\sum a^2)^2-\sum a^4]\le[(\sum a)^2-\sum a^2]^2$ for $a_i\ge0$, holds because the right side contains each product $a_i^2a_j^2$, $i\ne j$, twice among nonnegative terms.
- **R55.** `boxPart` is the four-dimensional Wilson integral over one product Haar law with all six plane orientations. `box_axis` equates it with `graphPart` for every choice of time axis, with the mixed plaquettes in either order handled by `loop_price_swap`. `original_cube` and `uniform_graph` identify the cube and the cubic strip with the original `Wilson.partition` and `stripPartition`.
- **R56.** `shortCost (logBox G β) t a` equals $2\log Z(t;2t,2t,2t)-\log Z(2t;2t,2t,2t)$ by `shortCost_eq` and `short_ratio`; `realBox_pos` supplies the positivity that R54's real part leaves open. `SeedAtScale` asks for the seed frequently in the original filter `fuse`, which is the image of `atTop.curry atTop` under $(k,m)\mapsto(\text{mesh}_m,\text{per}_k)$: period index outside, mesh index inside. The coupling is the regulator's own `C.beta` and the short side is $L$ times the mesh denominator, with $L$ fixed outside the filter. `dyadic_cost` gives $(44/45)^{2^j}/44$, and `allowance 0 = 1/45`. The band is $\{0<E\le b\}$ (`energyBand`), and the hypothesis $44/45<e^{-Lb}$ is $b<\log(45/44)/L$.
- **R59, R60.** By hand: with 24 spatial links on the $2^3$ slice, $e^{-48\beta t}S^t\le Z_t\le S^t$ gives $\kappa(1)\le96\beta$; Jensen and Hoeffding on $0\le S\le48$ give $\kappa(1)\le(24\beta)^2$, and $161^2=45\cdot24^2+1$. `centered_start` needs no sign of $\beta$; only the recurrence does. The SU(2) estimate $\kappa(1)\le8\log b(6\beta)$ expands to $36\beta^2-27\beta^4+O(\beta^6)$, which passes 1/45 at 0.0248 and fails at 0.0249, as the note says.
- **R65 and the composition at `17e9ced`.** `strip_purity_upper` bounds $Z_{s,4h}/Z_{s,2h}^2$ at fixed cubic transverse side $s$ by the Gram purity of the opposite-slice bin table at period $2h$, for any two finite measurable partitions. With $s=4h$ this ratio is $e^{-\kappa(2h)}$ in the notation of R56's `short_ratio`, so the two ends of the chain refer to the same quantity. `full_winding_bin_mass` identifies the nine winding bins of the full four-dimensional integral, ties included, with the slab masses.
- **Constructs outside the kernel.** A search of every Lean file under the evidence directories of both branches and under `formal/YMFormal` found no `sorry`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `extern`, `opaque`, custom elaborator, macro or `addDecl`. This matters because Lean 4.32.0 accepts the metaprogram of lean4 issue 14576 (finding YM-R11); plain tactic proofs do not exercise it.

## Corrections

1. **R56 and R57: say which hypotheses the phrase "regularity, order, and attachment" stands for.** `boundary_band_from_wilson_seed` assumes `Chamber`, `Spread`, `Resolution` with `Out` and `receives`, `Basic`, `Smooth`, `Homogeneous`, `Attachment`, `FieldCore`, `Ordered` and `Makes`. No declaration in the series produces these objects from the original construction's own theorem, so the chain is an implication about any family that has them. It applies to the original regulator once such an instance is exhibited. The same theorem holds trivially for a theory whose only state is the vacuum.
2. **R56: parity of the seed box.** In the original `Schedule` every block is odd, so every mesh denominator is odd, and every period is divisible by four. The seed box has short side $L\cdot\text{denominator}$, which is even exactly when $L$ is even. The opposite-slice tests of R49, R61 to R65 need an even short period, so they test the seed of R56 only for even $L$. `DyadicPeriods` is compatible with divisibility by four when $j\ge1$ or $L$ is even. Along one original family at fixed $L$ the short sides are $L$ times products of odd blocks, for example 4 and 12 but not 4 and 8.
3. **R65 composition: state the composed inequality as one declaration, or name its parts.** The README displays $Z_{s,4h}/Z_{s,2h}^2\le\sum_{i,l}(\sum_j\sqrt{p_{ij}p_{lj}})^2$ for the full-link bin probabilities after `r49_full_bin_mass`. The Lean has `strip_purity_upper` in strip coordinates, and `two_bin_mass`, `full_winding_bin_mass` and `full_partition` as separate equalities. The composition is a rewrite; it is not yet a statement. Two hosted referees found this independently.
4. **R65 composition: keep the simulator correspondence outside the paragraph labeled kernel-checked.** `halfTrace` is $\operatorname{Re}\operatorname{tr}/2$ for an abstract gauge group, and `outcome_flip` assumes an element with matrix $-I$. The identification with the quaternion scalar part and the axis numbering of the Rust observer is a reading of two sources. The flip invariance of the Gibbs law is a three-line paper step: the flip is left multiplication on a set of links, so it preserves product Haar measure; every plaquette contains zero or two flipped links, with opposite orientation, so it preserves the action; and it acts on both marked slices by the same map.
5. **R53, R57.** The wording $O_0=1$ applied at `bfda6ca` matches `openWilson`, which is the cyclic integral of one constant kernel and $s$ heat kernels. R57 calls $q_{s,t}^2\le Z_{2t}/Z_t^2$ "the R53 lower bound"; it is an upper bound on $q^2$ and a lower bound on the purity.
6. **R21.** The fourth entry of the sequence 0.02173, 0.02078, 0.01901, 0.01591 is $44\cdot0.02078^2=0.0189998$, so 0.01900 would do; 0.01901 is a valid upper bound and the conclusion is unchanged.
7. **R59.** "The action of each temporal step lies between zero and $2E$" should read "the sum of the temporal prices"; the action is $\beta$ times it, which is what the displayed bound uses.
8. **R15.** "Since $|v|\le\beta$, each factor is bounded above by $\exp(\beta)$" is true of each of the two expectations and needs $\beta\ge0$. The adjacent ratio $Z_{\rm new}/Z_{\rm old}$ lies between $e^{-2\beta}$ and $e^{2\beta}$. The overlap limit needs $|r|<1$, as the register already notes.

## How R15 to R23 were checked

Every displayed identity and constant was rederived by hand. The items that carry the arguments:

- **R15.** $Z_{\rm new}/Z_{\rm old}=E_{\rm mid}[e^{v}]/E_{\rm mid}[e^{-v}]$; the count $2(d-1)V$; the overlap $1-r^2/2$; the analytic costs 0.007015 and 0.068239 from the character sum ($a_2^8=0.003518$ and $0.035162$).
- **R16.** $r_k^2+(2k+1)r_k/\beta<1$ from the two integral identities; $q<e^{-6}<1/256$ and $\kappa<2/255$; $r_1\ge1-3/(2\beta)$ by the association inequality; $\kappa_{\rm stack}=(2n)^2\kappa_{\rm sheet}$ and its limit $8n^2e^{-3n^2/\beta}$, checked against the tabulated $0.000246\approx2e^{-9}$.
- **R17.** The tube count $N=2A(2n)^2$ and the coefficient $(N/32)(w_A^2-w_{2A}^2)$; the Schur contraction $1/64$; $w_{2A}<w_A$ by tilting an increasing function with a decreasing weight; the size $0.0016$ at $n=18$ from $h_2-h_1\approx3/(2\beta^2)$.
- **R18.** The disk density, including its normalization and the total variation bound; the count of ordered set partitions; the product-series coefficient bound $4e^{1/4}4^k\delta_K$; the bounded-difference constant $36V$; the tail $e^{K/2}4^{-K-1}/(1-1/4)$.
- **R19.** The polymer recursion and the bound $et/(1-80et)=0.03293<1-e^{-1/21}=0.04650$ at $t=1/300$; the Hölder step over colors; the example $\log m_1-\log m_0=z^4/96$; the strong-coupling figure $2313441/234881024$ at $n=156$.
- **R20.** Borel–Carathéodory in the form used; the three-circles step and the inclusion of the next disk for $a\le1/4$; the two-dimensional $\mathbb Z_2$ zero $x_A+i\pi/4$ and the limit cost $2e^{-4\pi}=6.975\times10^{-6}$.
- **R21.** The increment $4Ex(S+x)$; $(221/200)$ at $3/16$; the three swap bounds 2.013, 4.08, 8.38 and $(5/8)\,8.38^2=43.89\le44$; the $\mathbb Z_2$ cube cost 0.01907 against the leading term $24\tanh^2\beta=0.01897$ of the expansion in closed surfaces.
- **R22.** The Poisson tail bound; $P=48n^4$ and the error $192n^4\delta$; the sphere moments.
- **R23.** $X^*X\le GB\le HB$ and the min–max comparison; $\lambda_0\ge e^{-24\beta}$; $\operatorname{Tr}(HB)=1+3\beta^2/4+O(\beta^4)$, where the per-link second-order terms cancel ($1/32+9/96-1/8=0$) and the twelve pairs of parallel periodic links give $12/16$; the endpoint values at 0.050, 0.059 and 0.060.

## Hosted referees

DeepSeek V4 Pro, Gemini 4 Neon and Kimi K3.1 Pro each received one packet at a time: the note, its design statement and the Lean files with their program dependencies, and the instruction to find the first implication the Lean does not support.

- **Principal chain and cross-checks** (R53 to R57, R59, R60, R65 and its composition; 27 requests). Twenty-six reports came back and one request returned no text. All twenty-six say accept or accept with corrections; none says hold. Their items that survived checking are corrections 1, 3, 5 and 7 and the remark that R56's "short/full partition ratio" is the squared short partition over the full one. Their items that did not survive: that `Side` might exclude period one (it is `ℕ+`), and that `pinned_graph` leaves the cubic identification open (R55's `uniform_graph` closes it).
- **R15.** All three referees answered hold. Their stated reason is that the packet has no Lean file, and the instruction asked for a comparison with Lean; this is a limit of the instruction, and R15 is an inconclusive measurement packet by its own label. Their one mathematical item is correction 8.
- **R16 to R23.** These packets have no Lean file, so they were sent a second time with an instruction to audit the mathematics alone. The outcome is in the last section of [the upstream review](YM-O09-claude-upstream-review.md): no error found, and two reported gaps that do not survive checking.

## Not checked

- The upstream packets that R56 composes with (R25, R26, R30, R31, R33, R35, R37 to R48) are reviewed separately in [the upstream review](YM-O09-claude-upstream-review.md). In this note `boundary_band_from_rectangles` (R48) was read as a statement only.
- Whether the hypotheses of correction 1 can be instantiated from the original construction.
- The cluster enumeration of R17 (5, 35, 355, 4,400 classes), the finite-group controls, and the placement bijection of R18 beyond its statement.
- The Lean replays finished after this note was first committed. The verifiers of R56, R60, R57, R65 and the binning composition all ended with exit status 0 (177, 213, 198, 6 and 97 declarations, standard axioms).
- Correction 1 has since been resolved in Lean: see [the seed-to-band theorem applied to the original construction](YM-O09-seed-on-original-construction.md).

[Codex’s numbered responses and packet changes](YM-O09-codex-response.md).
