# YM-N22 registration draft (not yet registered)

**Status:** draft on `ym/YM-N22-longer-seed-design`. This file is **not** a registration. No N22 stream may be acquired until (1) this packet (or its successor) is committed with design, decision rule and predictions, (2) the sampler SHA below is frozen in that commit, (3) producer and blinded second-family reducers are frozen, and (4) a STATUS hardware claim follows `ym-mon -1`.

Design note: [`notes/YM-N22-longer-seed-design.md`](../../notes/YM-N22-longer-seed-design.md). Coupling table: [`format-extension.md`](format-extension.md). CPU fixtures: [`audit-fixtures.txt`](audit-fixtures.txt).

## Cell

N08 cell **G6**: $(n,\beta)=(6,2.3235)$, box $6\times12^3$, nominal $x=n\,a\sqrt{\sigma}\simeq 2.05$. Primary threshold $d=1/45$; $1/80$ descriptive only.

## Producer (working tree; cite commit SHA at registration)

- **Source.** `Rust/lattice-gauge/examples/joint_boundary_swap.rs`.
- **Working-tree SHA-256 (pre-commit).** `504e65678b972b77f92d686cf41541c3a606483924764644525a5abb8dc3a913`.
- **Change from N20 freeze `0cc7145a`.** Allowed couplings for $n=6$ are $\{0,2.3898,2.3235\}$; $n=8$ unchanged $\{0,2.4734\}$. N20v1 record layout unchanged.
- **Build.** `cuda` feature; run `joint_boundary_swap run 6 2.3235 SEED START WARM DRAWS STRIDE` (Haar uses `0`).
- **Audit.** `joint_boundary_swap audit` PASS on this tree (see `audit-fixtures.txt`). Re-run and record after the registration commit.
- **Streams.** Compress with `zstd -1`. Seal only when header, body length and update counters match; digest the compressed file. Incomplete chains stay separate and may restart from the same seed.

## Seeds and files

- **Seeds.** Seed $=6240000000+10^5 c+1000 s+j$, $c=1$ interacting / $0$ Haar. December 14 check: no collision with N20 (`62026…`/`62106…`), N20b (`6230…`) or N21 (`7214…`) generous stage ranges. Re-verify against sealed N17–N21 manifests before the first draw.
- **Files.** `s{s}-n6-c{c}-j{jjj}.zst` with $j$ zero-padded to three digits.
- **Starts.** Adjacent chains form pairs; even-numbered pairs hot on both chains, odd-numbered pairs cold.

## Stages (from the design)

| Stage | Coupling | Chains | Warm-up | Draws | Stride | Role |
|---|---|---:|---:|---:|---:|---|
| 1, interacting marginals | interacting | 8 | 4096 | 512 | 8 | freeze $m,u,v_s$ |
| 2, score training | interacting | 8 | 4096 | 512 | 8 | freeze joint and winding scores |
| 3, autocorrelation pilot | interacting | 8 | 4096 | 1024 | 8 | freeze $B$; eligibility |
| 4, fresh Haar null | Haar | 16 | 2 | 256 | 1 | null gates |
| 5, held-out production | interacting | **384** (192 pairs) | 4096 | 1024 | 8 | primary decision |

Pilot eligibility and $B\le 64$ as in N20b. Fixed $P=192$; no interim look; no extension. Commit marginals before stage 2; commit both fitted scores before stages 3–5.

## Operational definitions

Identical to N20b registration §§1–8 (pair statistics, score, window, pilot, estimates, nulls, hot–cold, precision gate), except:

- **Coupling.** Interacting production and product null use $\beta=2.3235$ and the **G6** frozen interacting marginals/scores from stages 1–2, not N20's $\beta=2.3898$ constants.
- **Haar.** $\beta=0$ is coupling-independent. Either (i) remeasure Haar marginals on an optional stage-1 Haar block and freeze them for this packet, or (ii) commit N20's Haar file `marginal-n6-c0.txt` by citation before stage 4. Stage 4 and the Haar null use whichever Haar constants were frozen. Fitted **scores** still come from G6 stage 2.
- **Descriptive transfer control.** Optionally evaluate N20 clipped $(a,b)=(3/2,1/8)$ with G6 interacting marginals on held-out streams; not primary.

## Decision

With every gate passed, interval mean $\pm 3.8\,\mathrm{SE}$ on the fitted joint instrument:

- upper endpoint $< e^{-1/45}$ → **EXCLUDES** $\kappa\le 1/45$ on this box under the statistical model;
- lower endpoint $> e^{-1/45}$ → **WITNESS_ABOVE**;
- overlap → **INCONCLUSIVE_INTERVAL**;
- gate failure → **INCONCLUSIVE_GATES**.

## Reducers

- **Producer reducer.** Working-tree [`reduce.rs`](reduce.rs): G6-only, seed $6240\ldots$, $\beta=2.3235$, stage-1 draws 512, held-out 384 chains, pilot $B\le 64$. Modes `marginal` / `fit` / `pilot` / `haar` / `held` / `audit`. Compiled (`rustc --edition 2021`) and `audit` fixtures PASS on this tree. Freeze its SHA in the registration commit before stage 1; do not treat this draft as frozen.
- **Second family.** Draft commission: [`BRIEF-second-reducer.md`](BRIEF-second-reducer.md). Another model family writes an independent reducer from a sealed directory (design, registration, format-extension, N20 layout excerpt, committed G6 marginal/fit files, brief) — after registration, before the sealed raw manifest is announced. Classifications committed before comparison. Still owed.

## Predictions

Re-commit Section 6 of the design note at registration time. Brief copy:

1. Heuristic-consistent: joint mean above N20b's $\approx 0.955$, nearer $e^{-1/45}\approx 0.978$; strong exclusion less likely than at $x\simeq 1.65$.
2. Precision gate passes at $P=192$.
3. N08 winding-sign necessary condition stays below the R63 line at $x=2.05$ (not re-litigated).
4. Descriptive N20-constant score is not assumed to beat the refitted joint.

## Explicit non-goals

No acquisition from this draft. No merge or deletion of tip branches. No continuum-seed or mass-gap claim. No primary use of N20 $\beta=2.3898$ marginals.
