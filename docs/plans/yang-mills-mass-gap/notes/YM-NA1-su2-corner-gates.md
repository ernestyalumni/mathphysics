# YM-NA1. From corner gates to window tests: a registered one-sided test of (N) on the SU(2) Wilson law

Claude Opus 5.5 (`claude-opus55-na1`), December 21, 2026. Base: master 087cfdb1a. Design, code and CPU validation. Production and both reductions were added by the acting PI on the same day (Section 4). **Registered verdict: UNDECIDED.**

## Result

1. **The pair-gate measurement was not registered.** The assignment was to measure the conditional correlation of corner-touching blocks (Q_B of YM-R552opt). During the work the acting PI withdrew that target (YM-CROSS, tracker item 13): the pair gates degenerate at block-boundary crossings for any law that is Gaussian at short distances. This packet reached the same mechanism independently and adds two facts about free fields:
   - the pinned lattice Maxwell law has larger pair deviations than the scalar field, 0.292, 0.330, 0.355 for delta_3 and 0.230, 0.269, 0.299 for delta_4 at n = 4, 6, 8;
   - star clusters cannot replace the pairs in the argument of YM-R552opt Section 2: inside {0,1}^4 the only crossing-free clusters are the full subcubes, and the axis adversary satisfies all their gates up to a value of at least one.
2. **The new target is statement (N)** of YM-CMV7root: no balanced gauge-invariant tests with vanishing block energy as the window grows. The design measures R = E_J(u)/Var(u) for flowed energy densities in windows of J blocks per side. On the Wilson law the block energy is exactly the mean conditional variance under redrawing one cube, so it can be sampled without a trial law.
3. **What the test can do.** Each measured R is an upper limit on the constant omega of (N) for this law and block side. Falling of R with J at all accessible sizes counts against (N) for the tested class. Leveling off proves nothing. The rule is registered (b9121cb9d).
4. **The estimates are feasible.** In CPU pilots at couplings outside the production set, R falls with exponent 1.86 +- 0.42 between J = 3 and 6 for U(1) and with -0.65 +- 0.40 for SU(2). The planned statistics should reduce these errors by a factor of about three.
5. **The sampler passes its registered checks,** including an exact value: with Haar links and no flow R must equal 1 + 2/n. A run of 25,000 configurations gives 2.0004, 2.0010 and 1.9952 at n = 2, with errors of 0.9, 0.8 and 0.4 percent.
6. **Production: the registered verdict on SU(2) is UNDECIDED** (Section 4). The instrument is valid: U(1) falls (alpha = 1.712 +- 0.132) and SU(2) at strong coupling is level. SU(2) at beta = 2.3235 is LEVEL (alpha = 0.235 +- 0.120). SU(2) at beta = 2.5275 is UNDECIDED (alpha = 1.426 +- 1.256), because its largest window is dominated by noise. Two reducers from different model families agree in every value.

No mass-gap claim is made and no status changes.

## Labels

- 1: Maxwell pair values **computed** (double precision, one author, not verified). The cluster statement is an exact enumeration, **computed**; that it closes the star-gate route holds only for arguments of the class defined in YM-R552opt Section 2, itself **conjectured**. The crossing mechanism is **conjectured** (YM-CROSS and Section 1 below).
- 2: the identity between E_J and the redraw variance on a nearest-neighbor law: **conjectured** (a short proof, registration Section 1, no second reader).
- 3: the arithmetic exclusion (F1) is elementary. The sharper exclusion (F2) uses Theorem 4.2 of YM-CMV7root, which is **conjectured** and unreviewed.
- 4: exploratory pilots, **not registered**; no conclusion about SU(2) may be drawn from them.
- 5: Haar values **reproduced** (exact formula against the sampler). The other checks are listed in `validate-output.txt`.
- 6: cost is an **estimate** with an assumed rate.

## Evidence

### 1. Why the pair gates were dropped

At a crossing of the two block boundaries the free scalar problem with zero momentum along the edge is a strip of angle 3 pi/2 with Dirichlet ends. By the Markov property the maximal correlation at dilation momentum p is 1/(2 cosh(pi p/2)), which tends to 1/2 as p tends to 0. YM-CROSS gives the argument and a registered calculation. Before that note was available, the two-dimensional reduction on a lattice (`ym_na1_maxwell edge 0 4 8 16 32 64`) gave 0.186, 0.244, 0.292, 0.330, 0.360 at n = 4, 8, 16, 32, 64. Inverting the formula gives pi/p - ln n between 1.585 and 1.613, so p = pi/(ln n + constant), the slow approach to 1/2 seen there.

**Maxwell values.** The program finds the leading canonical pairs of the pinned lattice Maxwell law on the two exclusive parts by alternating block projections (`ym_na1_maxwell modes S N 8 40`):

| n | delta_3, Maxwell | delta_4, Maxwell | delta_3, scalar (YM-R552opt-d2) | delta_4, scalar |
|---|---|---|---|---|
| 4 | 0.29232 | 0.22961 | 0.13432 | 0.12066 |
| 6 | 0.32962 | 0.26936 | 0.17009 | 0.15590 |
| 8 | 0.35520 | 0.29927 | 0.19663 | 0.18311 |

- The leading functionals have all their weight on links that share a plaquette with the other block, as the Markov property requires.
- A possible reason for the larger values: a transverse-flux mode of the gauge field obeys Neumann conditions at the pinned faces, which would give cosh(pi p/2)/cosh(pi p), tending to 1. **This was not checked.** If it holds, the pair gates of a gauge theory degenerate completely and not only to 1/2.

**Star clusters** (`ym_na1_clusters.rs`, exact fractions). A cluster I of blocks is crossing-free if every point of the closure of its union has a neighborhood whose part in the union lies in one block. Among the 401 symmetry classes of nonempty subsets of {0,1}^4 exactly five are crossing-free: the full subcubes with 1, 2, 4, 8 and 16 blocks. The axis adversary of YM-R552opt Section 3 satisfies their gates up to g = 1, 5/4, 3/2, 27/16 and 27/16. It has zero rate and satisfies the full-cube gates r <= 5 as well. So no crossing-free family inside {0,1}^4 certifies anything at the Gram level, for any law with gates at most one.

### 2. The window test

The registration states the design in full. In short:

- *Law:* the SU(2) Wilson law at beta = 2.3235 with blocks of side n = 2, and at beta = 2.5275 with n = 4. Both blocks have side 0.683/sqrt(sigma) by the program's scale rule, so two regulators are compared at one physical geometry. Windows have 3 to 8 blocks per side, up to 5.5/sqrt(sigma).
- *Tests:* plaquette energy after a smoothing flow inside the open window, with flow radius W/6 to 5W/12, weighted by the window center, a broad bump and four half-wave modes, and ramps of these with values in [0, 1].
- *Block energy:* redraw one cube from its exact conditional law, repeat the flow, and average (u - u_z)^2/2 over cubes with known sampling weights.
- *Controls:* U(1) at beta = 2.0 must fall, SU(2) at beta = 1.0 must be level, and Haar links have the exact value above.

**Why the flow radius grows with the window.** Sums of short-distance energy densities are dominated by the cutoff. They look level even for a photon, and a test built on them could never count against (N).

### 3. Checks and pilots

Commands, from `Rust/lattice-gauge`:

```sh
cargo build --release --offline --features na1 --example ym_na1_window
(ulimit -v 524288; nice -n 19 target/release/examples/ym_na1_window validate)   # about 5 s
```

From the repository root:

```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-NA1
rustc -O --edition 2021 $E/reduce.rs -o reduce
rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_na1_maxwell.rs -o maxwell
rustc -O --edition 2021 -C codegen-units=1 Rust/exact-transfer/examples/ym_na1_clusters.rs -o clusters
(ulimit -v 524288; nice -n 19 ./maxwell edge 0 4 8 16 32 64; nice -n 19 ./clusters | tail -8)   # pair-output.txt
(ulimit -v 524288; nice -n 19 ./maxwell modes 3 8 8 40)                                        # about 80 s
```

| Check | Outcome |
|---|---|
| V1, V2 sampler against the crate's SU(2) and U(1) lattices | bit for bit; 3.4e-11 after one sweep |
| V3 only the cube's links move; support in the window; gauge invariance | exact; exact; 2.8e-14 |
| V4 reproducibility; single precision | identical files; 8e-8 |
| V5 proposal for the cubes | 625.10 +- 0.39, exact 625 |
| V6 Haar, registered seeds, n = 2 and n = 4 | pass; largest deviation 2.2 standard errors (`addendum-1.md`). The 25,000-configuration run quoted above is an unregistered follow-up |
| Length of the inner chain, n = 2, beta = 2.2 | no growth from half to full length, within 2.5 to 11 percent |
| Length of the inner chain, n = 4 | **not tested**; run B-w12 of the production records it |
| GPU build | compiles and links; **not run** |

Pilot values, chosen settings and all exposures are in Section 9 of the registration.

### 4. Production

All twelve registered runs were made on December 21, 2026. The outputs are `production-output.txt` (producer) and `second-reducer/output.txt` (blind reducer, Grok 4.7, program frozen at 274eff1c6 before any data were read).

| Group | R at the three windows | alpha (registered pair) | Class | Required or predicted |
|---|---|---|---|---|
| U: U(1), beta = 2.0 | 0.416, 0.221, 0.127 (J = 4, 6, 8) | 1.712 +- 0.132 | FALLING | FALLING |
| S: SU(2), beta = 1.0 | 2.62, 3.84, 6.21 (J = 4, 6, 8) | -1.247 +- 0.156 | LEVEL | LEVEL |
| A: SU(2), beta = 2.3235 | 0.386, 0.313, 0.328 (J = 4, 6, 8) | 0.235 +- 0.120 | LEVEL | LEVEL |
| B: SU(2), beta = 2.5275 | 0.353, 0.336, 0.131 (J = 3, 4, 6) | 1.426 +- 1.256 | UNDECIDED | LEVEL |

- **Verdict by the registered rule: UNDECIDED.** The instrument is valid. A and B are neither both FALLING nor both LEVEL.
- **Why B failed.** The J = 6 run has 400 configurations. On both training halves the smallest ratio came from a *center* test, whose logarithm has an error of 0.48 and 1.23 on the evaluation half.
- **Upper limits** (three standard errors): R <= 0.376 in A at J = 6 and R <= 0.395 at J = 8. By (F2), which uses Theorem 4.2 of YM-CMV7root (accepted with changes by Codex, single phase only), omega <= 0.38 at theta = 0 for this law and block side.
- **Void checks.** None applies: all files are complete, the largest stationarity |z| in group B is 2.84 against 4.5, and no energy grows by more than 5 percent and 3 standard errors from half to full inner chain.
- **Exploratory, chosen after the result:** without the center tests, the smallest whole-run ratios in B are 0.354, 0.339 and 0.368 at J = 3, 4, 6. That is flat, but it has no weight as evidence. The follow-up YM-NA1b is registered to test it on new data.

**Predictions.** P2, P3, P4 and P7 held. P5 failed (R = 0.131 at J = 6, class UNDECIDED). P6 held at J = 4 and failed at J = 6. P8, the verdict, failed. P1 is covered in Section 3.

**Departures from the plan.**

- *Card.* The second card reached its shutdown temperature during B-w24, so group B was repeated on the first card (addendum 2). The second card's B-w12 and B-w16 are byte-identical to the repeated files, and its 366 finished configurations of B-w24 are an exact prefix of the new file.
- *Second reducer.* The brief did not mention the title line of the data files. The frozen program rejected all files (`second-reducer/output-attempt1.txt`; commit a24239154 holds only these errors, although its message calls them output). The producer's reduction was read before this was noticed. The unchanged program was then run on copies without that one line.

### 5. Follow-up YM-NA1b

Registration 12e180dea: group B again, with new seeds and 4000 and 2000 configurations at J = 3 and 6. The primary class omits the center family, and the YM-NA1 class is secondary. Grok's reducer, extended without access to data or results, was frozen at 6360bf938 and its output committed at ee652f872 before the producer's reduction was run. The two reductions agree in every value.

| Class | R at J = 3 | R at J = 6 | alpha | Class of the pair |
|---|---|---|---|---|
| primary (broad, momentum) | 0.453 | 0.264 | 0.780 +- 0.138 | UNDECIDED |
| secondary (all twelve families) | 0.453 | 0.377 | 0.266 +- 0.248 | UNDECIDED |

- **Verdict: UNDECIDED.** The primary exponent is neither below 1 nor above 1 by three standard errors. By the registration, no further extension follows without a new design.
- **Void checks:** none applies. The largest stationarity |z| is 3.84, against 4.5. No inner-chain growth is flagged at J = 3.
- **Predictions:** Q2 held (s = 0.138). Q1 failed narrowly at J = 3 (0.453 against 0.45) and clearly at J = 6 (0.264). Q3 and Q4 failed: both classes are UNDECIDED, not LEVEL.
- **Reading, exploratory and chosen after the result:** in physical units the windows of group B are 2.05 and 4.10/sqrt(sigma), those of group A 2.73 to 5.47/sqrt(sigma). Group A also falls between its two smallest windows (local exponent 0.52 +- 0.20) and is level after that (-0.17 +- 0.30). The B pair may lie in the same transient range of small windows, where a flow radius of W/6 is only two lattice spacings at J = 3. This was not tested. A design that separates the windows from the flow radius would be needed.
- **Upper limit:** R <= 0.328 in B at J = 6 (three standard errors). By (F2), omega <= 0.33 at theta = 0, single phase.

## Not done / not checked

- **The finer lattice spacing stays undecided** after YM-NA1b (alpha = 0.780 +- 0.138). A test of the small-window transient needs a new design.
- The proxy: the Wilson law on a finite torus is not the native output law, and a finite window is not a limit.
- The class of tests is small. The topological charge of the window is a natural slow candidate and is **not** included: block redraws change it only through rare events, and the length of the inner chain would need its own study.
- With blocks of side 0.68/sqrt(sigma), longer than the expected correlation length, leveling off is the expected outcome for SU(2). Smaller physical blocks would test a harder regime at larger J and cost.
- The Neumann mode of Section 1 and the monotonic trend of the Maxwell values beyond n = 8 were not checked.
- The scale rule was not reopened; its values are the program's (YM-N08 design line 5).
- Only the reduction was repeated by another model family. The design, the sampler and the note have no second reader.

## Questions for the strategist

1. Is the class of tests in Section 3 of the registration rich enough for the use you intend, or should the topological charge be added as a separate packet?
2. Should (F2) be used in the record before Theorem 4.2 of YM-CMV7root is reviewed? Until then only (F1) is unconditional.

## Resume here

Done: registration, sampler, validation, twelve production runs, both reductions. YM-NA1b done (Section 5), also UNDECIDED. Next, if the test is continued: a design with larger windows at fixed flow radius, or the topological charge as a separate packet.
