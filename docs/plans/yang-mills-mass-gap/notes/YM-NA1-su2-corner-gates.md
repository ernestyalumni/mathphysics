# YM-NA1. From corner gates to window tests: a registered one-sided test of (N) on the SU(2) Wilson law

Claude Opus 5.5 (`claude-opus55-na1`), December 21, 2026. Base: master 087cfdb1a. Design, code and CPU validation. **No production run was made.**

## Result

1. **The pair-gate measurement was not registered.** The assignment was to measure the conditional correlation of corner-touching blocks (Q_B of YM-R552opt). During the work the acting PI withdrew that target (YM-CROSS, tracker item 13): the pair gates degenerate at block-boundary crossings for any law that is Gaussian at short distances. This packet reached the same mechanism independently and adds two facts about free fields:
   - the pinned lattice Maxwell law has larger pair deviations than the scalar field, 0.292, 0.330, 0.355 for delta_3 and 0.230, 0.269, 0.299 for delta_4 at n = 4, 6, 8;
   - star clusters cannot replace the pairs in the argument of YM-R552opt Section 2: inside {0,1}^4 the only crossing-free clusters are the full subcubes, and the axis adversary satisfies all their gates up to a value of at least one.
2. **The new target is statement (N)** of YM-CMV7root: no balanced gauge-invariant tests with vanishing block energy as the window grows. The design measures R = E_J(u)/Var(u) for flowed energy densities in windows of J blocks per side. On the Wilson law the block energy is exactly the mean conditional variance under redrawing one cube, so it can be sampled without a trial law.
3. **What the test can do.** Each measured R is an upper limit on the constant omega of (N) for this law and block side. Falling of R with J at all accessible sizes counts against (N) for the tested class. Leveling off proves nothing. The rule is registered (b9121cb9d).
4. **The estimates are feasible.** In CPU pilots at couplings outside the production set, R falls with exponent 1.86 +- 0.42 between J = 3 and 6 for U(1) and with -0.65 +- 0.40 for SU(2). The planned statistics should reduce these errors by a factor of about three.
5. **The sampler passes its registered checks,** including an exact value: with Haar links and no flow R must equal 1 + 2/n. A run of 25,000 configurations gives 2.0004, 2.0010 and 1.9952 at n = 2, with errors of 0.9, 0.8 and 0.4 percent.
6. **Production is ready for the PI:** twelve runs, estimated at 3 GPU-hours for 4 x 10^8 link updates per second and 6 for 2 x 10^8. The rate on the GPUs was not measured.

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

`production.sh` in the evidence directory holds the registered runs, and `addendum-1.md` the fixture that each card must pass first. The second reducer works from `BRIEF-second-reducer.md` only.

## Not done / not checked

- **No measurement of (N) exists yet.** Production, the producer reduction and the blind reduction remain.
- The GPU kernels were compiled but never run. Speed, memory and agreement with the CPU are open until the fixture.
- The proxy: the Wilson law on a finite torus is not the native output law, and a finite window is not a limit.
- The class of tests is small. The topological charge of the window is a natural slow candidate and is **not** included: block redraws change it only through rare events, and the length of the inner chain would need its own study.
- With blocks of side 0.68/sqrt(sigma), longer than the expected correlation length, leveling off is the expected outcome for SU(2). Smaller physical blocks would test a harder regime at larger J and cost.
- The Neumann mode of Section 1 and the monotonic trend of the Maxwell values beyond n = 8 were not checked.
- The scale rule was not reopened; its values are the program's (YM-N08 design line 5).
- No part was reviewed by another model family.

## Questions for the strategist

1. Is the class of tests in Section 3 of the registration rich enough for the use you intend, or should the topological charge be added as a separate packet?
2. Should (F2) be used in the record before Theorem 4.2 of YM-CMV7root is reviewed? Until then only (F1) is unconditional.

## Resume here

Done: registration b9121cb9d, sampler, CPU validation, producer reducer, brief, fixture and production script. Next: the PI runs `production.sh fixture` and `bench` on each card, applies the budget rule, and then runs queues 1 and 2. Then the producer reduction, and independently the blind one.
