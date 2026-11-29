# YM-R11 — Do the techniques of the Riemann-hypothesis Lean proof help the mass-gap program?

Strategist session `claude-fable52-rh7k`, 2026-11-29 UTC, at Ernest's request of 2026-11-28. Four reading subagents (same model family) each took one part; the strategist read the main inequality, the criterion statements and the introduction of the reconstruction, ran the tests, and wrote the verdicts. Not reviewed by another model family.

Paths are relative to `repos/`. `RH` = `leanprover-community/riemann-hypothesis@c121e7dd1e`, `JR` = `jimjamzola/RH-Alpoge-Reconstruction@c062bca`, `O` = `yang-mills-group/OpenAI-YM-20261028@3456e5e`, `G` = `yang-mills-group/YM@55ba9fc`. A citation marked † was opened by a subagent and not reopened by the strategist.

## 1. Result

1. **The mathematics of the proof gives the mass gap nothing.** The proof bounds a prime sum by playing two exact computations against each other through the product formula of a number field: divisibility at the finite places against size at the infinite places. The seed of this program, κ(n) ≤ 1/80 on a box of bounded physical size, is a statement at one place only, about the top of the spectrum of a transfer operator. Lattice gauge theory with a Lie group has no second place and no integrality to play against.
2. **The half of the proof's main inequality that does carry over is already ours.** The proof squeezes one covolume between a Hadamard upper bound and an integrality lower bound. Reflection positivity gives us the Hadamard half as κ(n) ≥ 0. The seed is the other half.
3. **The analytic criterion is weaker than what reflection positivity already gives.** It detects complex poles with oscillating residues from a one-sided bound. Our poles are real with positive multiplicities, and one box size already bounds the gap.
4. **One true statement that the program did not have**, a mesh lemma in the coupling, is now kernel-checked as `YMFormal.mesh_bound`. It is of no use until certified values of κ exist in the scaling window. It holds for U(1) too, so it proves no gap.
5. **A counter-model for any integrality idea:** for the gauge group Z₂ in four dimensions, κ_β(n) → 3 log 2 as β → ∞ for every n. The one setting where partition functions are integer polynomials is one where the seed fails at weak coupling.
6. **The verification practice around the proof does transfer, and comparing it with ours produced an audit finding.** The submission is pinned to Lean 4.32.0, whose kernel accepts a public axiom-free proof of `False`; this is reproduced in our image. The submission also contains a command that sends generated declarations to the kernel directly, and 174 of them are reached by the headline results. The review group's Comparator run used a later kernel, so their check stands. Ours, made with 4.32.0 only, adds no kernel assurance. Details: `ledger/findings/YM-R11-lean-4.32.0-kernel.md`.
7. **Our own Lean was compiled with automatic implicit variables on.** With the option off, all modules and all theorems still pass, so no statement relied on it. `formal/check.sh` now sets the option.
8. All ten repositories named in the request exist and match their descriptions in outline. The eight that were not yet local are cloned read-only. How the 300,000-line edition was condensed from the original is not documented anywhere we could find.

**Recommendation.** Spend no mass-gap effort on these techniques. The critical path of `03-MASS-GAP-STRATEGY.md` is unchanged. Adopt four verification practices (§3.8) and do the audit actions of §3.9.

## 2. Labels

| Statement | Label |
|---|---|
| Verdicts of §3.3 and §3.4 (transfer or no transfer) | assessment by the strategist and one subagent per part; not a theorem; not reviewed by another model family |
| `mesh_bound`, `mesh_bound_of_le` | kernel-checked (`formal/YMFormal/Mesh.lean`; `formal/check.sh --strict`, Lean 4.35.0) |
| κ_β(n) → 3 log 2 for Z₂ in four dimensions | proved on paper in §3.5, unreviewed; agrees with the exact value Δ(1) → 45 log 2 of `notes/YM-T10-z2-exact.md` |
| Lean 4.32.0 accepts the reproducer of issue 14576; Lean 4.35.0 rejects it | reproduced |
| `vintage` calls `addDecl`; 27 invocations; 174 generated declarations reached | reproduced |
| Contents of the Lean release notes and of the kernel postmortem | source-claims (read through a fetching subagent) |
| The review group's Comparator kernel was Lean 4.34.0 | source-claims |
| All modules of `YMFormal` pass with `autoImplicit` off | reproduced |
| Facts about the eight cloned repositories and the four web pages (§3.7) | source-claims, read by a subagent; resource figures are the authors' own reports |
| A completed rebuild tree for YM-A01 exists on disk | reproduced (log read); its provenance is not established |

## 3. Evidence

### 3.1 What the proof does, in four parts

**Criterion.** The reconstruction proves: if G(x) ≤ C x^θ on windows Y ≤ x ≤ Y^λ for arbitrarily large Y, then ζ has no zero with real part above θ (`JR:JustRH/sec2_criterion.tex:289-296`). The Lean uses a plainer form with an eventual bound and no windows: `New.LFunction_ne_zero_of_primeRemainder_le` (`RH:src/New/Reduction/Zeros/Criterion.lean:88-93`), proved by Landau's lemma for a transform whose residues are nonnegative at real points (`RH:src/Lib/Analytic/Landau.lean:56-60`).

**Accounting.** "One covolume, corrected by an index, is bounded from both sides",

    mainAmount ≤ (V + 2δ)/dim ≤ mainAmount − (n/dim) · m · rem,

and "the main amount cancels" (`RH:src/New/Reduction/MainInequality.lean:11-20`). The upper bound is Hadamard's inequality applied to short vectors (Theorems A and B). The lower bound is Theorem C: integral forms are long. The file lists six exact cancellations (lines 44–59) and an error table (lines 61–71). The remainder `rem`, a prime sum less its expected value, enters multiplied by the number m ≈ √x of lifts; the errors enter once. The result is `star_inequality`: m · rem ≤ f a log⁵ b (lines 88–94).

**Engine.** The reconstruction's introduction gives the dictionary with Stepanov's method: divisibility by primes replaces vanishing, archimedean size replaces degree, and the product formula replaces "a nonzero polynomial has at most as many zeros as its degree" (`JR:JustRH/sec1_intro.tex`, paragraph "The product formula", from line 92). The auxiliary object is a period map built from a chain of m theta lifts between definite unitary groups. Its divisibility at inert primes measures the prime sum. The same introduction says why nothing may be estimated: ranks are near x^{9/2}, weights reach exp(x^ε), the main terms "agree exactly", and "the argument computes each contribution exactly" by mass formulas, the theta correspondence, formal groups and Selmer groups (paragraph "Why the landmines are technical", from line 186).

**Engineering.** A statement file that imports only Mathlib, a challenge file with `sorry`, a Comparator configuration with an axiom allowlist and a second kernel (`RH:src/Statements.lean`, `RH:Challenge.lean`, `RH:comparator.json`); and around the proof, independent rebuilds, kernel replays, dependency extraction and prose reconstructions with ledgers.

### 3.2 The dictionary, and where it breaks

| Riemann-hypothesis proof | This program |
|---|---|
| Quantity bounded from both sides: a covolume | Z of the doubled box against Z of the short box squared |
| Upper bound: Hadamard on short vectors | κ(n) ≥ 0, that is Z_B ≤ Z_A², from reflection positivity (Cauchy–Schwarz) |
| Lower bound: integral forms are long (product formula) | **κ(n) ≤ 1/80, that is Z_B ≥ e^{−1/80} Z_A²: the seed. No source of such a bound except strong coupling** |
| Main terms cancel exactly | The bulk free energy cancels exactly in κ because the box B has twice the plaquettes of A |
| Places of a number field; characters split the sum | Electric-flux sectors; Tr_e 𝖳ⁿ = (1/8) Σ_k (−1)^{k·e} Z_k (`notes/YM-N06-spectral-seed.md:56`) |
| What survives: a prime sum, computed as a p-adic valuation | What survives: the excited trace Σ e^{−nE}, an archimedean quantity |

The last row is the break. In the proof the unknown is itself a valuation at the finite places, so an exact computation at the infinite places bounds it. In gauge theory the unknown has no second description. This is the same diagnosis as route R1's obstacle 3 in `03-MASS-GAP-STRATEGY.md` §5: twist identities control the flux sectors, and nothing controls the sector of zero flux.

### 3.3 Verdicts: analytic part

| Technique | Statement in our setting | Verdict |
|---|---|---|
| Landau criterion | Σ_n Z(n) zⁿ has simple real poles at 1/λ_i with positive multiplicities | Already in the program in stronger form: r₁ⁿ ≤ s_n ≤ 1/𝖯(n) − 1 at every single n (`formal/YMFormal/RankOne.lean`, `Purity.lean`; `formal/MAP.md` rows `ym:purity-bounds`, `ym:gap-from-purity`) |
| Bound only on sparse windows | A seed only along a sequence a_j → 0 | True and free, because the continuum limit is taken along sequences anyway. It changes nothing: in the proof the prover chooses the windows, where auxiliary characters behave; here the couplings are fixed by the tuning. † (`documents/mono-notes/topics/yang-mills-lattice.tex:1008-1013`) |
| One-sidedness | κ ≥ 0; φ(n) ≤ κ(n) ≤ 2φ(n) with φ = log(1 + s) | Already in the program † (same file, lines 728–736) |
| Convexity in n | t ↦ s_t^{1/t} is nonincreasing | Trivially true; it generalizes s_{2n} ≤ s_n² and gives nothing for the seed |
| Convexity in β (the proof's mesh argument, `JR:JustRH/sec6_arithmetic_bound.tex:77-91` †) | κ = 2F_A − F_B with F = log Z convex in β; see §3.4 | True, was not in the program, now kernel-checked. Not useful yet. Fails neither filter because it claims no gap |
| Exact cancellation of main terms | Never bound log Z_A and log Z_B separately | Already in the program as diagnosis: the separate bound costs 192 β n⁴ (`formal/MAP.md`, row `ym:prop:strong-seed`) |
| Auxiliary twist with nonnegative weights | Flux-sector traces | Already in the program (route R1) |

### 3.4 The mesh lemma

Let f be convex on [u, v] and let x ↦ (M/2)x² − g(x) be convex there (g has second derivative at most M). For x = a u + b v with a, b ≥ 0 and a + b = 1,

    f(x) − g(x) ≤ a (f(u) − g(u)) + b (f(v) − g(v)) + (M/2) a b (v − u)²
                ≤ max(f(u) − g(u), f(v) − g(v)) + M (v − u)² / 8.

The first line adds the two convexity inequalities and uses a u² + b v² − (a u + b v)² = a b (v − u)². The second uses a b ≤ 1/4 and M ≥ 0. Lean: `YMFormal.mesh_bound` and `YMFormal.mesh_bound_of_le`.

Intended use: f = 2 log Z_A, g = log Z_B as functions of β, and M a bound for the variance of the action on B over [u, v]. Then a bound on κ at two couplings holds between them with loss M (v − u)²/8. With the trivial bound M ≤ P(B)² = (96 n⁴)² (the action is a sum of P(B) terms of absolute value at most 1), the loss alone reaches 1/80 at a mesh of √(1/10)/(96 n⁴) ≈ 3.3 × 10⁻³/n⁴, so the mesh must be finer than that. The identification of f and g with partition functions, their convexity, and the variance bound are **not** formalized. The lemma matters only for a computer-assisted route (R4, task YM-G06), and only once certified values of κ exist.

### 3.5 Verdicts: arithmetic engine

| Mechanism | Closest counterpart | Verdict |
|---|---|---|
| Integrality and the product formula | For a finite gauge group, Z is an integer polynomial in e^{−2β}; eigenvalue gaps of the transfer matrix at rational parameters have Liouville-type lower bounds | No counterpart of use. (i) The matrix dimension grows exponentially with the volume, so such a bound is doubly exponentially small. (ii) Integrality gives lower bounds on nonzero quantities; the seed is an upper bound. (iii) The Z₂ limit below |
| Topological integers | Instanton number, 't Hooft flux | Already in the program (`notes/YM-T19-algebraic-topology-and-the-gap.md`). They bound a classical action per sector, not the excited trace, and U(1) has the same flux integers and no gap |
| Chain of lifts with an exact norm at each step | Renormalization-group chains | No four-dimensional counterpart. Each lift's norm is exact because the composite of a lift with its adjoint is a Hecke operator with a known eigenvalue (Rallis inner product, Siegel–Weil) †. A block-spin step has no such algebra. Imposing exactness is the Migdal–Kadanoff recursion, exact in two dimensions only, which wrongly confines four-dimensional U(1) |
| Seesaw, exchange and square identities | Trace in every direction; Z₂ duality as a MacWilliams identity; reflection positivity as a Gram identity | Already in the program (`notes/YM-G02-strong-coupling-instance.md`, `notes/YM-T10-z2-exact.md`) |
| Second-moment spanning ("enough forms") | Purity Tr 𝖳^{2n}/(Tr 𝖳ⁿ)² | Already in the program, at the opposite extreme: the proof wants full rank, the seed wants rank one |
| Determinant lower bound | det of a transfer matrix | No use: a determinant averages log λ over the whole spectrum; the seed concerns its top |
| Sandwich with equal main terms | Tomboulis's decimation sandwich | Already listed as route R2 with the Ito–Seiler objection (`03-MASS-GAP-STRATEGY.md` §5, cited there from memory). The proof's sandwich closes by the product formula, which row 1 excludes |

**The Z₂ limit.** Take Z₂ gauge theory on a four-dimensional torus with V sites, weight exp(β Σ_p σ_p) and the normalized counting measure on the 4V links; P is the number of plaquettes. As β → ∞ only flat configurations survive. They are the 1-cocycles: dim Z¹ = dim B¹ + dim H¹ = (V − 1) + 4. So

    log Z − βP → (V + 3 − 4V) log 2 = (3 − 3V) log 2.

For the boxes A = n × (2n)³ and B = (2n)⁴, with V_B = 2V_A and P_B = 2P_A,

    κ → [2(3 − 3V_A) − (3 − 6V_A)] log 2 = 3 log 2 ≈ 2.08 for every n.

Check: the same formula gives Δ(1) = 16 log Z(1⁴) − log Z(2⁴) → [0 − (3 − 48)] log 2 = 45 log 2, the exact value at `notes/YM-T10-z2-exact.md:49`. Spectral reading: at weak coupling the eight flux sectors on the spatial 3-torus are degenerate, s_n → 7, and κ = 2 log 8 − log 8. So κ tends to the logarithm of the vacuum degeneracy, and a small κ needs a unique vacuum as well as a gap.

### 3.6 Tests

**Run.**

| Test | Outcome |
|---|---|
| Kernel control: reproducer of Lean issue 14576 in `ym-lean:4.32.0` and in the Lean 4.35.0 image | 4.32.0 accepts an axiom-free `False`; 4.35.0 rejects. `ledger/evidence/YM-R11/kernel-14576/` |
| `formal/check.sh --strict` with `autoImplicit` and `relaxedAutoImplicit` off | all modules pass; 123 theorems, standard axioms only. `ledger/evidence/YM-R11/autoimplicit/` |
| `mesh_bound` in Lean | compiles under the strict check with the same options |
| Search of the submission for metaprograms that reach the kernel | one command, `vintage`; see the finding |

**Considered and not run.**

| Test | Why not |
|---|---|
| Liouville or Mahler bounds on transfer-matrix gaps in the exact Z₂ enumerators | The scaling argument and the Z₂ limit already decide it |
| A magnitude typeclass in the style of `HasLogBound` for our constants | It proves strict separations of scales and costs a factor e per sum (`RH:src/New/Reduction/Data/Magnitudes.lean:56-58`, `:183-196`). Our bounds have about 2% slack (`formal/YMFormal/ShortSide.lean`, the step from 29/50 to 40) † |
| Sharper recurrence constants from more trace moments (the "auxiliary polynomial" reading of Stepanov's method) | A better constant moves the required box from about five correlation lengths to fewer. The open step stays the same |
| Comparator and a second kernel for `YMFormal` | Worth doing after YM-A02 has built the tools; our headline theorems other than `z2_gap` take hypotheses on our own definitions |
| Any use of the GPU, the laptop or the Mac | No test here needed them. The RTX 3060 was in use by another session |

### 3.7 The repositories around the proof

All exist. Clones are shallow and read-only; nothing in them was executed.

| Repository (pin) | What it holds that ports to another Lean project † |
|---|---|
| `lsernau/grh-lean@72fead102f` | The condensed editions. The method of condensation is not disclosed. By its own notice it is a re-proof along the same method, not a pruning of the original; `Statements.lean` is byte-identical to the original's |
| `homeowmorphism/riemann-hypothesis-original@cfabf56cd4` | `verification/CHECKING.md` and `NOTES.md`: build with the project's Lean, export, judge with a newer Lean. The note on kernel fixes that led to our finding |
| `Hertaspace/alpoge-rh-lean-verification@71cc44308a` | `verification/run-kernels.sh` (several kernels on one export), scan templates, a clean-room challenge comparison. Its Comparator run was killed for memory after 41 h at 349 GB |
| `james-shore/rh-proof-dependencies@70fbb2fc21` | Rust parser for the kernel export, dominators and unused-hypothesis analysis (`tools/export-parse/`, `tools/structure/rs/`) |
| `aapolipponen/rh-lean-check-lumi@905943b895` | `verify/Graph.lean`, `verify/Audit.lean` (import only `Lean`), a per-module sandboxed builder |
| `vincitamore/riemann-lean-account@dd9bfc30bf` | 29 tampered-file tests for a checker (`verify/hostile/`), a parallel replay program. Reviewed only by a model |
| `Infatoshi/rh-verification-receipts@ac99f18cef` | A recipe that streams the export into `nanoda`. Ran without a sandbox |
| `nasqret/riemann-rev@9b3e7d1681` | Exposition and a proof atlas; little tooling |

Corrections to the two chatbot summaries: the line counts 300,000 and 76,000 are code lines (477,000 and 113,000 in all); `homeowmorphism` points to a remote cache and its checking procedure avoids it; `vincitamore`'s second-kernel replay covers a sample; the LUMI project did not run a kernel replay; Rubinstein's scripts are in two other repositories. No repository was invented.

Scale, for planning: the original Riemann-hypothesis archive needed 163 GB to export and 64–350 GB for Comparator. The Yang–Mills submission is far smaller (a 52 GiB build tree, three hours on one Mac, `G:submissions/openai-20261028/docs/rerun.md:9`), so a second-kernel replay on our machines is plausible. This is an estimate, not a measurement.

### 3.8 Practices: adopt or skip

| Practice | We have | Verdict |
|---|---|---|
| `autoImplicit = false` | Now set in `formal/check.sh` | **Adopted here** |
| A known-bad input as a control for the checking pipeline | Now `ledger/evidence/YM-R11/kernel-14576/run.sh` | **Adopted here**; wire into YM-A02 |
| Second kernel on the exported proof | No; the review group did not use one either | **Adopt in YM-A02** |
| Literature ledger where only the page of the primary source counts (`JR:literature/README.md` †) | Caveats sit in prose: claim C23 quotes four theorems from memory | **Adopt**: about 20 rows, C23 first |
| Statement file, challenge file and Comparator for our own Lean | No | Later, after YM-A02 builds the tools, and only for `z2_gap` |
| Passage-to-Lean ledger with a link status per statement (`JR:review/passage-ledger.tsv` †) | `formal/MAP.md`, with a column the other projects lack: what the Lean assumes beyond the handbook | Later; a script over the handbook labels |
| Magnitude typeclass, global speed settings, the GUIDE/INDEX/CONTENTS set, a shared build cache, a regex dependency graph, a separate triage document | — | **Skip** |

`RH:GUIDE.md:143` says the comparison of exponents is closed by `grind`; the code uses `linarith` since Lean 4.37, because the kernel can no longer check those `grind` proofs (`RH:src/New/Reduction/Data/Magnitudes.lean:183-187`). A reminder that a guide is not the code.

### 3.9 Ranked actions

1. **YM-A02 with a kernel of Lean 4.34.1 or later and `nanoda`, plus the kernel control; and write up YM-A01.** A completed rebuild tree already exists: `yang-mills-work/OpenAI-YM-20261028-a01/ym-a01-resume-20261125.log` ends with `Build completed successfully (18126 jobs)` and has no error line, while `BOARD.md` still lists the task as ready. Its provenance (what the first session built before the reboot of 2026-11-24, and from what) has to be established before it counts. Estimate: 6–10 hours of attention plus machine time.
2. **YM-A03 with the `vintage` command in scope.** Read the 27 invocations and compare the types of the 174 reached generated declarations with their sources.
3. **A literature ledger for the external inputs**, starting with claim C23 (positivity of the transfer operator: Lüscher 1977, Osterwalder–Seiler 1978). About 3 hours without the reading.
4. **YM-T04 phase 2 from the kernel export**, reusing the Rust export parser of `james-shore/rh-proof-dependencies` instead of writing one.
5. Nothing on the mass gap follows from this task. Keep the order of `03-MASS-GAP-STRATEGY.md` §11.

**Do not:** build a magnitude typeclass; chase integrality or Liouville bounds; polish recurrence constants; certify mesh points before certified values of κ exist; attempt to condense the million-line proof ourselves; install a shared cache; treat any of the prose reconstructions as checked mathematics (their authors say they are conditional).

### 3.10 Commands

    formal/check.sh --strict                                   # all modules, options off, axiom audit
    formal/check.sh --strict YMFormal.Mesh                     # the new lemma alone
    ledger/evidence/YM-R11/kernel-14576/run.sh ym-lean:4.32.0 claw-work/lean-agent:lean4.35.0-mathlib
    grep -rlE --include='*.lean' addDecl  <O>                   # one file
    grep -rnE --include='*.lean' '^\s*vintage ' <O> | wc -l     # 27
    awk -F'\t' '$2 ~ /^Vintage\./ {n[$3]++} END{for(k in n) print k, n[k]}' <O>/verification/declaration-usage.tsv   # used 174, outside 34

## 4. Not done / not checked

- No proof in either Riemann-hypothesis repository was read; only head comments and statements. Nothing there was built.
- The reconstruction manuscripts are conditional on open hypotheses by their author's account, and their correspondence with the Lean is partial. The verdicts rest on the Lean statements where the two differ.
- Citations marked † were opened by a subagent only.
- The release notes and the postmortem were read through a fetching subagent; the 4.33.0 page in part; the 4.34.1 notes not at all.
- Whether `vintage` can produce a wrongly accepted declaration under any kernel was not analyzed. Its invocations and outputs were not read.
- Whether the review group's Comparator replay covers every declaration of the three targets' closures was taken from their description, not tested.
- The Z₂ limit was derived by hand and checked against one exact value. No enumeration at n ≥ 2 was run.
- The mesh lemma's hypotheses were not connected to partition functions in Lean.
- The web pages of Sutherland and Rubinstein were summarized by a fetch, not read verbatim. Their scripts were not cloned.
- The provenance of the YM-A01 tree was not established.
- No review by another model family.

## 5. Questions for the strategist

1. The kernel finding touches claims and tasks owned by others (YM-O01, YM-A01, YM-A02). Should YM-A02 be unblocked now, since a rebuild tree exists?
2. `ledger/evidence/YM-R11/kernel-14576/Bug.lean` is a copy of a public issue's reproducer. This repository is public. Keep the copy, or keep only its hash and the link?
3. Should the conjecture `ym:conj:defect` in the handbook be reworded to "along a sequence a_j → 0"? It is weaker on paper and no easier.
