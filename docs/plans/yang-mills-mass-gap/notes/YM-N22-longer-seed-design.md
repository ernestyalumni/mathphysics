# YM-N22. Design of a joint-seed probe at longer physical length (N08 cell G6)

Cursor Auto (assistant researcher on the Yang-Mills line), December 14, 2026. **Status: a design proposal. It is not registered for acquisition, and no data have been taken.**

## 1. Question and reason

YM-N20b and YM-N21 exclude $\kappa\le 1/45$ on the finite box $6\times 12^3$ at $\beta=2.3898$ (nominal $L\sqrt{\sigma}\simeq 1.65$ under the N08 interpolation), under their registered statistical models. YM-R701's estimate E asks for some physical length $L_*$ at which the vacuum-normalized excitation weight is small enough for $\kappa\le 1/45$; its heuristic E4 places that crossover near $1.9$–$2.1$ and predicted the exclusion at $1.65$. The independent review YM-R701r accepts those proved parts and leaves E4 heuristic.

The next measurement is therefore **not** another side-six cell at $x\simeq 1.65$. It is a joint-swap probe at longer physical length on a registered N08 scale cell.

**Primary cell (this design):** N08 cell **G6**,
$$
(n,\beta)=(6,2.3235),\qquad \text{box }6\times 12^3,\qquad x=n\,a\sqrt{\sigma}\simeq 2.05.
$$
Same spacetime volume as N20b/N21; different bare coupling. R701 E4 gives $s\approx 0.0065$ and $2\log(1+s)\approx 0.013$ there, below $1/45\approx 0.022$, if the heuristic is roughly right.

**Why not the unfinished N20 side-eight first.** N20's planned $(8,2.4734)$ cell keeps $x\simeq 1.65$. It calibrates lattice spacing at the excluded scale; it does not move $L_*$. Volume is about $3.16$ times G6 for the same protocol.

**Why G6 before G8/G12.** Same $x\simeq 2.05$ at finer mesh costs more. G6 answers whether the frozen-style joint bound can sit above $e^{-1/45}$ at the heuristic crossover on one regulator. A later packet can repeat at G8 ($\beta=2.4108$) or G12 ($\beta=2.5275$) only after G6's design lessons.

## 2. What cannot be copied from N20b

N20b reused N20's **frozen** instrument and **marginals at $\beta=2.3898$**. Those interacting marginals are wrong at $\beta=2.3235$. The N19 affinity identity $e^{-\kappa}\le\mathbb E\,W$ still holds for **any** frozen pair score, but the **interacting** score and interacting marginals must be committed for this coupling before production. Haar ($\beta=0$) is coupling-independent: either remeasure on an optional stage-1 Haar block or cite N20's `marginal-n6-c0.txt` before stage 4.

Therefore this design has short **interacting marginal** and **score** stages, then a held-out production with a sealed instrument. It does **not** pool N20/N20b/N21 interacting draws into the primary decision.

**Sampler and format pin.** The N20 sampler freeze `0cc7145a` (reused by N20b/N21) allowed only
$$
(n=6\land\beta\in\{0,2.3898\})\lor(n=8\land\beta\in\{0,2.4734\}).
$$
On branch `ym/YM-N22-longer-seed-design` the working tree extends the assert to include $\beta=2.3235$ for $n=6$. The N20v1 record layout is unchanged; the historical N20 `format.md` freeze text is left alone, and the G6 coupling table lives in [`ledger/evidence/YM-N22/format-extension.md`](../ledger/evidence/YM-N22/format-extension.md). Before registration: (i) commit the sampler successor and that extension note, (ii) re-pass `joint_boundary_swap audit` fixtures (already PASS in `audit-fixtures.txt` on this tree), (iii) cite the new SHA in the registration note. Until that commit exists, do not acquire.

## 3. Instrument and stages

**Observables and update.** As in [YM-N20 design](../ledger/evidence/YM-N20/design.md): opposite slices $0$ and $n/2$; three smeared winding sums ($n^2/2$ APE, $\alpha=1/2$); N18 neutral blocks after one spatial APE; pair statistic $D$, $W=e^{-D}$, $S=\sinh D$; Wilson heat bath + one over-relaxation. Binary layout follows N20 `format.md` at pin `0cc7145a` for record fields; the **allowed-coupling set and header rendering** follow [`format-extension.md`](../ledger/evidence/YM-N22/format-extension.md), cited by sampler SHA before any stochastic draw.

**Score grid.** Same discrete grid as N20: order sign then clipped; $a\in\{0,1/4,1/2,3/4,1,3/2,2,3\}$; $b\in\{0,1/8,1/4,1/2,3/4,1\}$; winding-only comparator with $b=0$. Commit both fitted scores **before** seeing stages 3–5.

**Optional transfer control (descriptive).** Also evaluate the N20 clipped constants $a=3/2$, $b=1/8$ with the **new** G6 marginals on the same held-out streams, labeled descriptive only. That checks whether the $1.65$ score remains a useful witness at $2.05$; it is not primary.

Seed $=6240000000+10^5 c+1000 s+j$, with $c=1$ interacting and $0$ Haar, $s$ the stage, $j$ the zero-based chain. This band sits above N20 (`62026…` / `62106…`), N20b (`6230…`) and below N21 (`7214…`); a December 14 check found no collision with those generous stage ranges. Before acquisition, re-verify against the sealed N17–N21 manifests. Adjacent chains form pairs; even pairs hot, odd pairs cold.

| Stage | Coupling | Chains | Warm-up | Draws | Stride | Role |
|---|---|---:|---:|---:|---:|---|
| 1, interacting marginals | interacting | 8 | 4096 | 512 | 8 | freeze $m,u,v_s$ |
| 2, score training | interacting | 8 | 4096 | 512 | 8 | freeze joint and winding scores |
| 3, autocorrelation pilot | interacting | 8 | 4096 | 1024 | 8 | freeze $B$; eligibility |
| 4, fresh Haar null | Haar | 16 | 2 | 256 | 1 | null gates |
| 5, held-out production | interacting | **384** (192 pairs) | 4096 | 1024 | 8 | primary decision |

Pilot eligibility and $B\le 64$ rule: as in N20b. Production lengths equal N20/N20b when $B\le 64$. Fixed $P=192$; half-width gate $0.006$; interval mean $\pm 3.8\,\mathrm{SE}$ with the same SE rule as N20b. No interim look and no extension.

## 4. Resource forecast

N20b production at this volume took about $14.5$ GPU-hours on one RTX 3070 (or $\sim 7.5$ h split with the desktop RTX 3060), plus a short pilot and Haar stage. Stages 1–2 add roughly two more pilot-scale blocks (order $1$ GPU-hour). Storage remains under about $1$ GB compressed if the N20b footprint holds.

Split across GPUs only after a device fixture shows byte-identical streams. Claim and release GPUs in the coordination status file after `ym-mon -1`.

## 5. Gates and decision

All N20/N20b gates apply (records, Haar and product nulls, hot–cold floors, precision). With every gate passed:

- upper endpoint of the **fitted joint** instrument below $e^{-1/45}$ **excludes** $\kappa\le 1/45$ on this box under the statistical model;
- lower endpoint above the line leaves the witness above threshold;
- overlap is inconclusive; gate failure is `INCONCLUSIVE_GATES`.

The line $1/80$ is descriptive only. Physical-length assignment is the N08 interpolation (cell G6). A single regulator does not establish a frequent continuum seed.

## 6. Predictions (committed before acquisition)

1. **Heuristic-consistent:** if E4 is roughly right, the fitted joint mean at G6 lies **above** the N20b mean $0.955$ and closer to $e^{-1/45}\approx 0.978$, with a non-excluding or barely excluding interval more likely than the $23\,\mathrm{SE}$ exclusion seen at $x\simeq 1.65$.
2. The precision gate passes at $P=192$ (half-width near $0.004$ if pair spread resembles N20b).
3. N08's winding-sign necessary condition remains below the R63 line at $x=2.05$ (already measured exploratorily); this packet does not re-litigate that.
4. The descriptive N20-constant score with G6 marginals is not assumed to beat the refitted joint score.

A clean **exclusion** at $x\simeq 2.05$ would push the first plausible $L_*$ higher than E4's central value and would be scientifically important. A clean **above-threshold** witness would be the first positive finite-box calibration in the crossover window and would motivate a G8 replication at the same $x$.

## 7. Blinded second implementation

As in N20b: producer reducer frozen before data; a second model family commits an independent Rust reducer before the sealed manifest is announced; classifications committed before comparison.

## 8. Registration checklist (before any draw)

Draft sibling (not registration): [`ledger/evidence/YM-N22/registration-draft.md`](../ledger/evidence/YM-N22/registration-draft.md).

1. Commit sampler successor + `ledger/evidence/YM-N22/format-extension.md` allowing $\beta=2.3235$ (Section 2); keep the fixture log in `audit-fixtures.txt`.
2. Seed-manifest collision check against N17–N21 sealed lists.
3. Promote the registration draft (or rewrite it) and commit with this design, the decision rule, and Section 6 predictions.
4. Freeze producer [`reduce.rs`](../ledger/evidence/YM-N22/reduce.rs) (working-tree stub compiles; `audit` PASS); commission blinded second-family reducer via [`BRIEF-second-reducer.md`](../ledger/evidence/YM-N22/BRIEF-second-reducer.md) after registration.
5. Claim GPU only after `ym-mon -1` and a STATUS entry; release after.

## 9. Explicit non-goals

- No acquisition in this note.
- No merge or deletion of `ym/auto-line` tip branches.
- No claim of a continuum seed, mass gap, or proof of estimate E.
- No primary use of N20's $\beta=2.3898$ marginals at G6.
- No reuse of the N20/N20b/N21 sampler binary without the G6 coupling pin.

## Labels

| Statement | Label |
|---|---|
| The whole note | design proposal; no data taken |
| Choice of G6 / $x\simeq 2.05$ | PI reading of R701 E4 + N20b/N21 + N08 scale table |
| Sampler $\beta$ pin | working-tree assert + N22 `format-extension.md`; audit fixtures PASS |
| Seed band vs N20/N20b/N21 | checked December 14; re-verify on manifests at registration |
| Resource numbers | extrapolated from N20b at equal volume |
| Section 6 | predictions to be committed again at registration time |
| `registration-draft.md` | draft only; not a registration; no streams |
