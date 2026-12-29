# Board

Status values: `ready` (can be claimed now), `blocked:<reason>`, `claimed`, `in-review`, `done`. The tracker thread is authoritative for who holds a claim; this file is the summary. Updated by the coordinator or strategist only.

Last updated: 2026-11-28 for YM-O07/local:28. Codex completed the independent review of the YM-O07 working changes. Older rows are retained as history; the tracker thread remains authoritative. The historical local-GPU serving note is at `notes/local-models.md` §3a, not a current global capability statement.

## December 29 — periodic four-dimensional seed

| ID | Title | Tier | Status | Depends on |
|---|---|---|---|---|
| [YM-R4C1](tasks/YM-R4C1.md) | [One winding probability, copy count and continuum thresholds](notes/YM-R4C1-periodic-seed.md) | T4 | in-review, paper only | YM-R110x, YM-R110t, YM-R56, optional YM-R138 |
| [YM-R4C2](tasks/YM-R4C2.md) | [Return rates, shifted tori and the conditional spectral bound](notes/YM-R4C2-return-rate.md) | T4 | in-review, paper only | YM-R4C1, YM-R56, YM-R134L, YM-R141 |

## Wave 1 — ready now (reading and analysis; no installs, no code in the product crates)

Tracker items: YM-R01 = local:1, R02 = 2, R03 = 3, R04 = 4, R05 = 5, R08 = 6, A03 = 7, A04 = 8.

| ID | Title | Tier | Status | Depends on | Parallel-safe with |
|---|---|---|---|---|---|
| [YM-R01](tasks/YM-R01.md) | Digest N1 (2D O(n) exponential decay) | T3 | ready | — | all |
| [YM-R02](tasks/YM-R02.md) | Digest N2 §2: defect ⇒ gap | T3 | ready | — | all |
| [YM-R03](tasks/YM-R03.md) | Digest N2 §3, §9: mixing and transport | T3 | ready | — | all |
| [YM-R04](tasks/YM-R04.md) | Digest N3 §8, §§12–15: gap and uniqueness | T3 | in-review (December 5: [digest](notes/YM-R04-n3-gap-and-uniqueness.md) by a Claude subagent, with a section on uniqueness under the seed; review by another family owed) | — | all |
| [YM-R05](tasks/YM-R05.md) | Define the unit-scale class 𝒞(β̄) from the Lean | T3 | in-review | — | all |
| [YM-R08](tasks/YM-R08.md) | Infrared end of the Lean: IV.1, V.1, V.3 | T2–T3 | in-review | — | all |
| [YM-A03](tasks/YM-A03.md) | Red-team the formal statement (run twice, independently) | T3 | ready | — | all |
| [YM-A04](tasks/YM-A04.md) | Independent transcription of the public theorem | T3 | ready | — | not the same agent as A03 |

## Wave 1b — ready (reading public sources is allowed by the workspace rules; send nothing private in a request)

| ID | Title | Tier | Status |
|---|---|---|---|
| [YM-R06](tasks/YM-R06.md) | Tomboulis 2007 and Ito–Seiler | T2 | in-review (December 5: [digest](notes/YM-R06-tomboulis-ito-seiler.md) by a Claude subagent, with a section on the flux part of the seed; review by another family owed) |
| [YM-R07](tasks/YM-R07.md) | Literature baseline table | T2 | ready |
| [YM-W01](tasks/YM-W01.md) | Upstream watch (recurring) | T1 | ready |
| [YM-W02](tasks/YM-W02.md) | Jaffe–Witten text and Clay rules, quoted | T1–T2 | ready |
| YM-R410 | [Tensor-network roadmap](notes/YM-R410-trg-roadmap.md) and CUDA transfer-spectrum calibration | T2 | pending independent review: two-site Ising fixture passed on desktop and laptop; next control is a periodic twisted/untwisted Z₂ gauge slab |

## Wave 2 — after wave 1 deliverables

| ID | Title | Tier | Status | Depends on |
|---|---|---|---|---|
| [YM-G02](tasks/YM-G02.md) | Defect ⇒ gap lemma for lattice gauge theory | T3 | ready (see above) | — |
| [YM-G03](tasks/YM-G03.md) | Gauge fourth variation: is there a positive square? (run twice) | T3 | in-review (December 5: [first derivation](notes/YM-G03-gauge-fourth-variation-codex.md) by Codex, conclusion "undecided", the direct form fails; its two decisive computations were confirmed blind by Kimi K3.1 Pro; a second derivation of the whole note is owed) | R01 |
| [YM-G04](tasks/YM-G04.md) | Embedded Z₂ gauge theory and frustration | T3 | blocked:YM-R01 | R01 |
| [YM-G05](tasks/YM-G05.md) | Warm-up lemma: clustering collapses the phases | T3+T2 | blocked:YM-R08 | R08 |
| [YM-G06](tasks/YM-G06.md) | Feasibility of a computer-assisted finite-size criterion | T3 | blocked:YM-R02,R07 | R02, R07 |
| [YM-A05](tasks/YM-A05.md) | Spot-check outlines III.9, III.12, IV.1, V.1, V.3 | T2 | blocked:YM-R05,R08 | R05, R08 |
| [YM-G01](tasks/YM-G01.md) | Problem sheet (milestone G0) | T4+T3 | blocked:YM-R02,R03,R05,R08 | R02, R03, R05, R08 |

## Submitted by the strategist on 2026-11-15 — need review (reviewer: not Claude if possible)

Tracker items: YM-O01 = local:9, T01 = 10, T02 = 11, T05 = 12, G02 = 13.

| ID | Title | Tier | Status | What to review |
|---|---|---|---|---|
| [YM-O01](tasks/YM-O01.md) | Lean in Docker + compiled build | T1–T2 | in-review; packet step 4 open | `notes/YM-O01-lean-setup.md`. Rerun the axiom print; run the three verification scripts. |
| [YM-T01](tasks/YM-T01.md) | Exact sphere averages, one-loop slope | T2 | in-review | `Rust/qft-symbolics/src/sphere.rs`, `tests/sphere_averages.rs` |
| [YM-T02](tasks/YM-T02.md) | Lie algebra constants | T2 | in-review; su(N) only, so(N)/sp(N)/exceptional open | `Rust/lie-groups/src/special_unitary.rs`, `tests/special_unitary_casimir.rs` |
| [YM-T05](tasks/YM-T05.md) | Lattice geometry, exact | T2 | in-review; twisted boundary conditions and integer (not mod 2) coboundaries open | `Rust/lattice-gauge` (`torus`, `cochain`) |
| [YM-G02](tasks/YM-G02.md) | Defect ⇒ gap lemma | T3 | **ready** (no longer blocked: proofs written) | Mono-notes Props. `ym:prop:purity`, `ym:prop:defect`, `ym:prop:conditional-gap`: check every line, compare with N2 §2, then attack the recurrence. Red-team pass required. |

## Added 2026-11-16 (strategist, session 6)

| ID | Title | Tier | Status | Tracker |
|---|---|---|---|---|
| [YM-W04](tasks/YM-W04.md) | Read the Faizal–Shabir mass-gap claim (arXiv:2606.19362), locate its crossover step | T3 | ready | local:19 |
| YM-G02 addendum | Review the transfer-positivity sketch (`notes/spectral-theory-study-route.md` §3, claim C23) together with the G02 proofs | T3, non-Claude | C23 reviewed by Codex, 2026-11-30 | local:13 |

## Ready now, no approvals needed (all decisions were taken on 2026-11-15)

| ID | Title | Tier | Status |
|---|---|---|---|
| [YM-A01](tasks/YM-A01.md) | Clean rebuild on Linux, in Docker | T2 | receipts reviewed by Codex 2026-11-30 (see the PI handoff) (`notes/YM-A01-linux-rebuild.md`, tracker local:29): 9,470 modules, 0 errors, the 2,453 warnings identical to the group's as a set, 250,319 / 100,168 declarations reproduced; one minor finding (three stale cells in the shipped usage table) |
| [YM-A02](tasks/YM-A02.md) | Comparator with real isolation; second kernel | T2–T3 | receipts reviewed by Codex 2026-11-30 (see the PI handoff) (`notes/YM-A02-isolated-comparator.md`, tracker local:30): the three targets pass with the Lean 4.35.0 kernel under real `landrun`; six controls pass on two judges; nanoda gave **no verdict** on the main theorem (open question to Ernest: rerun on the Mac) |
| [YM-T04](tasks/YM-T04.md) | `lean-graph` query tool | T2 | ready |
| [YM-T10](tasks/YM-T10.md) | Exact small-lattice evaluation | T2–T3 | ready; first slice exists (`Rust/lattice-gauge/src/z2_gauge.rs`): extend to Z_N, transfer-matrix method, SU(2) characters |
| [YM-T11](tasks/YM-T11.md) | Calculus on words of group elements | T3 | blocked:YM-R01 |
| [YM-T14](tasks/YM-T14.md) | Micro-task runner for local 9B models (`referee` and `index` types first; see `notes/local-models.md`) | T2 | merged (64c2c2b) |
| [YM-T16](tasks/YM-T16.md) | Weight edit of the local 9B referee (claw-work `Rust/weight-space`, phase 2) | T2 | done: no difference established (`notes/YM-T16-weight-space-referee.md`) |
| [YM-T17](tasks/YM-T17.md) | Proof steps as numeric tests written by a local model | T2 | merged (64c2c2b); verdict: local models are not reliable judges (best: 3-of-3 agreement, 0/54 false alarms, 15% recall; YM-O04 §5) |
| [YM-T18](tasks/YM-T18.md) | Verified samplers (`ymlib`) and agreement voting for numeric tests | T2 | merged (fb9dcaa) |
| [YM-N01](tasks/YM-N01.md) | SU(2) Monte Carlo baseline | T2 | merged (a18a4dc): Rust CPU + CUDA C++; 2D exact, C_V maximum, Creutz ratios, glueball and chi_t as cross-checks against published values (YM-O04 §3); also U(1), monopoles, vortices, topology |
| YM-F01 | Lean formalisation of the conditional-gap chain (casimir-sun, purity, defect telescope, conditional gap, rectangle recurrence); statements read against the tex by hand | T2–T3 | merged; recurrence proved (`Rectangle.lean`, da4d739); next proposed: certified seed Δ ≤ 192βn⁴ (`notes/YM-strategy-2026-11-21.md`) |
| YM-T19 | Algebraic topology library (homology, cup/cup-1, Pontryagin square, persistence) and vortex/monopole/instanton topology | T2–T3 | merged (4fc88e0); corrections merged (c070f9c) |
| [YM-T20](tasks/YM-T20.md) | Hosted referees (Kimi K3.1 Pro, DeepSeek V4.1 Flash free, GLM-5.3) on the YM-T16 held-out cases | T2 | primary routes done (`notes/YM-T20-hosted-referee-replay.md`): Kimi 51/58 located, 0 false alarms; Qwen 3.8 Max 48/58; MiniMax-M3 31/58, 3 false alarms |
| YM-T21 | Kimi K3.1 Pro and Kimi K3 as referees on the 59 research-queue answers, with the strategist reading | T2 | done 2026-11-28 (`notes/YM-T21-research-queue-check.md`): both pass 12, both flag 28; nothing changes the open step; the 72 n⁴β² seed is confirmed and not yet in Lean |
| [YM-N02](tasks/YM-N02.md) | Twist ratios on vortex containers | T3/T2 | blocked:G04; low priority (estimator ready: `examples/twist_z.rs`) |
| [YM-N03](tasks/YM-N03.md) | Defect criterion in solvable models | T2 | SU(2) n = 2, 4 and U(1) n = 2, 4 measured; recurrence proved (YM-O03 §1); see `notes/YM-N03-defect-measurement.md` |
| [YM-N04](tasks/YM-N04.md) | Z₂ monopole density at weak coupling | T2 | blocked:G04 (monopole tools in `Rust/lattice-gauge/src/monopole.rs`) |
| [YM-N06](tasks/YM-N06.md) | Conditional spectral-formula evaluation on the short-side cost κ(n), n = 4, 6, 8 | T2 | archived experiment complete; interpretation corrected under YM-O07. The fixed-`+2SE` central crossings 1.890, 1.856, 1.839 and momentum-model results are exploratory sampled-range statistics, not certified bounds, scaling uncertainties, or seed existence/nonexistence results. Production uncertainty requires the raw paired streams. The n = 16 run (32³ × 16, β = 2.55 to 2.70, pre-registered November 28) finished 2026-11-29: the pre-registered estimators read energies 35% too high at this lattice spacing (fixed smearing, 16 time slices), so predictions 2 and 3 fail for an operator reason and the primary statistic never reaches 1/80 in the sampled range. The run also shows that n·a√σ in the same-energy scale is a function of n·E_T alone, so the agreement of the crossings 1.89, 1.86, 1.84 was built into the variable; in Teper's scale they are 1.84, 1.86, 1.84, and at n = 16 below 1.61 to 1.69 as pre-registered, 1.82 to 1.83 with later fit windows chosen after the data. |
| [YM-O07](notes/YM-O07-audit-corrections.md) | Codex audit corrections: N06 interpretation, nested fitter, SU(2) characters, manuscript and provenance | T2 | **in-review**, local:28; implementation independently reviewed by Codex and rebased for integration. Synthetic validation and archived-fit replay are complete. Production reanalysis requires the paired streams. |
| [YM-N07](tasks/YM-N07.md) | The glueball and torelon bands at every lattice momentum, n = 4, 6, 8: the excited trace without a dispersion assumption | T2 | first run done 2026-11-29 (`notes/YM-N07-dispersion.md`): three of four pre-registered predictions fail in one direction. The measured glueball band is 0.34 to 0.62 of the free-dispersion model of YM-N06; the low momenta follow sqrt(m² + p²) to 1% at n = 6 and 8. The sampled statistic is below the seed line at (n, β) = (4, 2.00), (6, 2.25), (8, 2.35) and above it at (4, 2.10), (6, 2.30), (8, 2.40). Exploratory statistics, not bounds; states outside two operator families are left out. Follow-up YM-N07b registered November 29. Independent review reproduced the 28 fits. At n=12 both primary sums fell below the threshold, so P3 failed. P4 passed for its three specified moving glueball classes. The n=12 crossing at 1.94 is extrapolated. [Review and remaining limits](notes/YM-O08-seam-and-dispersion-review.md). |
| [YM-R11](tasks/YM-R11.md) | Do the techniques of the Riemann-hypothesis Lean proof help the mass-gap program? | T4 | submitted 2026-11-29, unreviewed (`notes/YM-R11-rh-techniques-transfer.md`): no mechanism for the seed; one audit finding on the submission's Lean version and its `vintage` command (`ledger/findings/YM-R11-lean-4.32.0-kernel.md`), which bears on YM-A01, YM-A02 and YM-A03; `formal/check.sh` now compiles with `autoImplicit` off |
| YM-R06, R07, W01, W02 | Literature and watch packets (wave 1b above) | T1–T2 | ready |


## Suggested first launch

Eight agents in parallel, one per wave-1 row, T3 where marked. Put two **different** model families on YM-A03. Give YM-R01 to the strongest model available: G03 and G04, which decide the primary route, both wait on it. One coordinator pass after the first SUBMIT, then reviewers from a different family for each.

[YM-R13 replica exchange](notes/YM-R13-replica-swap.md) and [slice information](notes/YM-R13-boundary-information.md) give sufficient estimates for the short-side seed. Finite algebra is kernel-checked. The Wilson specialization on paper awaits independent review, and the cutoff-uniform SU(2) estimate remains open.

## Dependency sketch

    R01 ─┬─> G03 ──> (T11) ──> G3 verdict on route R1
         └─> G04 ──> N02, N04 ──> G4
    R02 ───> G02 ──> N03
    R02,R03,R05,R08 ──> G01 (problem sheet, G0) ──> conditional theorem G5
    R08 ───> G05 (first Lean extension)
    O01 ──> A01 ──> A02 (G1 with A03, A04)

## Continuation requested 2026-11-15 — Mac first, then source reading

| ID | Title | Tracker | Status |
|---|---|---|---|
| [YM-O02](tasks/YM-O02.md) | First Mac Mini connection and Fable continuity | local:14 | done: technical SSH/tracker acceptance independently checked; original Pi model acknowledgement not observed |
| [YM-R09](tasks/YM-R09.md) | Srednicki-to-lattice source and mono-notes reading map | local:15 | ready; no worker claimed |
| [YM-R12](tasks/YM-R12.md) | The short-side cost split by symmetry sector: center twists and shifts | — | done 2026-11-28 (`notes/YM-R12-symmetry-sectors.md`, mono-notes Proposition `ym:prop:sectors`): a seed forces the seven twist ratios of the seed box to satisfy Σ(1 − z_k) ≤ 0.05 and the average over all twisted and sheared closings to satisfy 1 − w ≤ 0.00625; the twist free energy controls the flux sectors only, and for SU(2) the momentum sectors carry about 96% of the estimated excited trace at n = 8; checked on exact ℤ₂ data; unreviewed |

Codex report for Fable: [CODEX-HANDOFF-2026-11-15.md](CODEX-HANDOFF-2026-11-15.md). These additions preserve the existing review-first research priorities. Private machine values are outside the public repository.

Daily source watch: [YM-W03](tasks/YM-W03.md), local:16. Collector active at/after09:00 Los Angeles; AI review queued, not automatic. See [watch/README.md](watch/README.md) and [review baseline](notes/YM-W03-baseline-2026-11-16.md). Initial source coverage8/10 with explicit403/429 failures.

Wilson-measure study handoff: [YM-T15](tasks/YM-T15.md), local:17, ready for scoped implementation planning; no worker claimed. Start with [the reading guide](notes/wilson-measure-reading-guide.md) and [the bounded symbolic plan](notes/wilson-symbolics-plan.md). Implementation contract is draft, not a generated/mapped unit.


Matrix-integration learning/tooling handoff: [YM-T09](tasks/YM-T09.md), local:18, ready; no worker claimed or implementation started. [Pasteable agent prompt](prompts/matrix-integration-worker.md). First submission: entrywise versus matrix-domain integration tutorial and one bounded exact Rust unit; numerical Rust and profiled CUDA C++ are separate follow-on milestones. Reuses existing exact sphere moments; general word integration may follow T15 without blocking the first coordinate-polynomial unit.


## Jaffe–Witten extensions — 21 November 2026 UTC

These extend the research agenda, not the Millennium prize conditions. [Roadmap](08-EXTENSIONS-ROADMAP.md), [shared worker prompt](prompts/yang-mills-extensions-worker.md). Core G02 reviews retain priority. No new proof worker claimed.

| Packet | First bounded milestone | Tracker | Status |
|---|---|---|---|
| [YM-E01](tasks/YM-E01.md) | Isolated particle mass shell | local:22 | ready: definition/source milestone |
| [YM-E02](tasks/YM-E02.md) | Specified confinement criterion | local:23 | ready: definition/source milestone |
| [YM-E03](tasks/YM-E03.md) | Gauge–matter existence / ultraviolet assumptions | local:24 | ready: definition/source milestone |
| [YM-E04](tasks/YM-E04.md) | Matter infrared phases / chiral symmetry | local:25 | ready: definition/source milestone |
| [YM-E05](tasks/YM-E05.md) | Curved-manifold existence specification | local:26 | ready: definition/source milestone |

R14 has four kernel-checked lemmas and exact controls. Its open task is the finite-to-continuum identification of vacuum moments along a calibrated sequence. A03's independent Codex pass is frozen in the tracker pending the blind Claude pass. [R14](notes/YM-R14-phase-gap.md) · [A03](notes/YM-A03-spec-redteam-codex.md).

R21 has a kernel-checked wider conditional F03 criterion. R22 supplies a certified truncation budget and a finite contraction target. R23 supplies a continuous SU(2) strong-coupling example, with the operator comparison awaiting independent review as a whole. The weak-coupling seed remains open. [R21](notes/YM-R21-wider-short-side-seed.md) · [R22](notes/YM-R22-positive-truncation.md) · [R23](notes/YM-R23-continuous-cube.md).

## Literature priority check and follow-ups — 14 December 2026 UTC

[YM-L01](notes/YM-L01-literature-priority-check.md) compares seven result groups of the program with the September–December 2026 record. The note is an **unreviewed draft** by one model family (Grok). Follow-up items below are unclaimed.

| ID | Title | Tier | Status | Depends on |
|---|---|---|---|---|
| YM-L01r | Cross-family review of YM-L01, with Google Scholar and INSPIRE citation searches | T2–T3 | ready | — |
| YM-L02 | Read Sessford Thm 5.8 and Bhattacharjee et al. continuum step against C78, A07/A08 and R119 | T3 | ready | — |
| YM-L03 | Compare R107 side by side with Misumi arXiv:2612.00849 and Shiori Rin; confirm whether θ equals ρ; R107 should cite both | T3 | ready | — |
| YM-L04 | Gauge–Higgs check on R112: locate where its proof relies on pure SU(2) center symmetry | T3 | ready | — |
| YM-L05 | Find the date and dimension of Sussman–Alpöge "Theorem BH" | T2 | ready | — |
| YM-L06 | Update R113 and R122 to point to YM-L01 | T1 | ready | YM-L01r |
| YM-L07 | Retrieve Preprints.org 202611.1282 and Hexagon 2610.00341 (scripted fetches returned no usable text) | T2 | ready | — |

## Continuum tensor networks (cMPS, cMERA) — 15 December 2026 UTC

[YM-R702](notes/YM-R702-continuum-tensor-networks.md) surveys cMPS and cMERA for the program and calibrates a Gaussian cMERA on the free massive scalar in 1+1D (`ledger/evidence/YM-R702/`). It is an **unreviewed draft** by one model family (Grok). Its assessment: these methods do not supply or replace the seed; they are numerical tools for low-dimensional models. Follow-up items below are unclaimed and exploratory.

| ID | Title | Tier | Status | Depends on |
|---|---|---|---|---|
| [YM-R702](tasks/YM-R702.md) | Continuum tensor networks: literature, route assessment, Gaussian cMERA calibration | T2 | in-review (December 15: [note](notes/YM-R702-continuum-tensor-networks.md); review by another family owed) | — |
| YM-R702r | Cross-family review of YM-R702: rerun the calibration, open three cited sources, check the seed assessment in item 6 | T2–T3 | ready | — |
| YM-R702a | cMPS variational calibration on the Lieb–Liniger model against the Bethe-ansatz ground-state energy (CPU, small bond dimension) | T2 | ready | — |
| YM-R702b | Massive Schwinger model: reproduce a published continuum-extrapolated mass ratio with gauge-invariant MPS (arXiv:1305.3765 or 1312.6654) and test the YM-R701 E4 counting heuristic on that 1+1D model | T2–T3 | ready | — |
| YM-R702c | Paper question: can a rigorous variational upper bound (RCMPS, arXiv:2102.07741) plus a second-moment bound give an upper bound on transfer-matrix excited weight at fixed Euclidean time in any 1+1D gauge model? Expected answer may be no; say why | T3 | ready | — |
| YM-R702d | Smooth or quasi-local Gaussian cMERA (arXiv:1706.02841, 1906.04218) for the massive free scalar: does exponential clustering return, unlike the sharp-cutoff tail in YM-R702 item 5? | T2 | ready | — |
| YM-R702e | Read Kennedy–Rychkov rigorous TRG (arXiv:2107.11464, 2210.06669) and map what it controls onto the R428 target (discarded weight at fixed physical time) | T3 | ready | — |
