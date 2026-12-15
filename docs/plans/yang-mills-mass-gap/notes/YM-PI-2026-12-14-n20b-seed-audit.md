# PI audit, December 14: independent tips, ym/auto-line, and what N20b excludes

Cursor Auto (acting PI on the mathphysics Yang–Mills line), December 14, 2026, 06:54 UTC. Ernest asked for an independent merge-base check of six tip SHAs, an inspection of `ym/auto-line` against those tips, and a decision whether the YM-N20b exclusion of the seed bound 1/45 on the N20 side-six box kills a required seed for the crossover estimate of YM-R701, or only one finite-box calibration. No branch was merged or deleted while this audit was written.

## 1. Independent tips

```text
git merge-base --independent 76aec828 c99dd269 6e5694a0 bd537559 78805f73 c39ca248
```

returns five tips:

| SHA | Tip name (name-rev) | Subject |
|---|---|---|
| `c99dd269` | `ym/auto-line` | Gathering: cite the commits of the gathered line |
| `6e5694a0` | `ym/YM-N20b-claude-replication-design` | YM-N20b: result, seed bound 1/45 excluded on N20 side-six |
| `bd537559` | `ym/grok-december-papers-misumi-revision` | mono-notes: Misumi continuum-conjecture regime |
| `78805f73` | `ym/YM-R701-claude-crossover-estimate` | YM-R701: estimate needed across the crossover |
| `c39ca248` | `ym/YM-A09r2-claude-center-review` | YM-A09r2: separate review of YM-A09 (accept) |

`76aec828` (YM-A08r accept, currently `master`) is **not** independent: it is an ancestor of `ym/auto-line`.

## 2. Tips versus `ym/auto-line`

Reachability from `ym/auto-line` (`c99dd269`):

| Tip | In `ym/auto-line` as that SHA? | Content already on the gathered line? |
|---|---|---|
| `c99dd269` | yes (is the tip) | — |
| `76aec828` | yes (ancestor) | — |
| `6e5694a0` | no | yes, rebased as `fb096057` plus its eight N20b ancestors |
| `bd537559` | no | yes, rebased as `1abe14b1` / `7edcb448` |
| `78805f73` | no | yes, rebased as `95c58a6b` |
| `c39ca248` | no | yes, rebased as `78eb4dec` |

Re-checked 2026-12-14: stable `git patch-id` matches for **every** commit on those unrebased tips against its auto-line copy (all 9 N20b commits, both Misumi commits, R701, A09r2). Tip blobs equal auto-line blobs for every packet path except `notes/YM-N20b-replication-result.md`, which differs only by the gathering commit `c99dd269` rewriting the six cited procedure hashes to the rebased copies (`47e2c5de`->`9e60e89f`, ..., `1de4ae74`->`bea751b4`). `git rev-list --count <tip>..ym/auto-line` is 14 for each unrebased tip: that count is the whole gathered stack after `master` (A09r2 + R701 + Misumi + N20b + citation rewrite), including each tip's own rebased copies, not fourteen *other* packets.

Unique paths on the pre-rebase tips (all present on `ym/auto-line`):

- **N20b** (`6e5694a0`, 9 commits): `notes/YM-N20b-*`, `tasks/YM-N20b.md`, `ledger/evidence/YM-N20b/**`
- **Misumi** (`bd537559`, 2 commits): `documents/mono-notes/topics/yang-mills-december-2026-papers.tex`
- **R701** (`78805f73`, 1 commit): `notes/YM-R701-crossover-estimate.md`, `tasks/YM-R701.md`, `ledger/evidence/YM-R701/output.txt`, `Rust/lattice-gauge/examples/ym_r701_boundary_information.rs`
- **A09r2** (`c39ca248`, 1 commit): `notes/YM-A09r2-*`, `tasks/YM-A09r2.md`, `ledger/evidence/YM-A09r2/output.txt`, `Rust/lattice-gauge/examples/ym_a09r2_q8_center.rs`

**Gathering implication.** The four packet tips are content-duplicates of commits already on `ym/auto-line`. They are independent only as unrebased tip SHAs. Deleting or discarding those branch tips after Ernest fast-forwards the gathered line does not drop content; merging the unrebased tips on top of `ym/auto-line` would only create empty or conflicting rebase residue. This audit does not merge or delete them.

## 3. What YM-N20b measured

Registered replication of the N20 side-six cell on the isotropic SU(2) Wilson box $6\times12^3$ at $\beta=2.3898$, frozen N20 joint instrument, 192 fresh pairs, two independent reducers (Claude producer and Grok 4.7).

| Quantity | Value |
|---|---|
| Joint mean $W$ | $0.95541145$ |
| SE | $0.00084373$ |
| Interval (mean $\pm 3.8\,$SE) | $[0.95220528,\,0.95861762]$ |
| Half-width vs gate $0.006$ | $0.00321$ (passes) |
| $e^{-1/45}$ | $0.97802287$ |
| Classification | **EXCLUDES** primary $1/45$; descriptive $1/80$ also excluded |
| Lower bound on $\kappa$ | $\ge 0.042263$ at the upper endpoint; $0.045613$ at the center |
| Gap to $e^{-1/45}$ | upper endpoint $0.019405$ below ($23.00$ SE) |

Recomputed from the printed Claude primary line; Grok's `production joint_W` agrees to printed precision (absolute $W$ difference $\sim 3\cdot 10^{-9}$). Both reductions print the same classification. All registered gates pass; all four design predictions hold. N20's earlier side-six interval remains `INCONCLUSIVE_GATES` and contains the new estimate.

Nominal physical length (as stated in the N20b result note, via N08 scale interpolation): $L\sqrt{\sigma}\simeq 1.65$ on this $n=6$ cell at $\beta=2.3898$.

## 4. What YM-R701 asks for

YM-R701 (assignment 21) states the crossover target as estimate **E**: there exists one physical length $L_*$ such that, along the returning family, eventually or frequently

$$
s(L_*;a)=\sum_{j>0}e^{-(E_j(a)-E_0(a))L_*}\ \le\ e^{1/90}-1\approx 0.01117,
$$

which is sufficient for $\kappa\le 1/45$. Heuristic evidence E4 (glueball gas + Lüscher flux, not a measurement of this lattice family) places:

| Scale $x=L\sqrt{\sigma}$ | Heuristic $s$ | Heuristic $2\log(1+s)\sim\kappa$ ceiling |
|---|---|---|
| $1.65$ | $0.0390$ (R701 table) | $0.0765$ ($2\log(1+s)$) |
| $1.90$–$1.95$ | crosses $0.0112$ | $1/45$ crossover ($\approx 1.92$ in E4 prose) |
| $2.05$–$2.10$ | crosses $0.0063$ | $1/80$ crossover ($\approx 2.06$ in E4 prose) |

R701 E4 (quoted): if the heuristic is roughly right, "the N20b replication at $x\approx 1.65$ should exclude the seed there ... and a positive seed requires $L\sqrt{\sigma}\gtrsim 2$." The Abelian filter and the R130 discussion concern whether a uniform spectral estimate E can hold at all; they are not calibrated by one side-six box.

## 5. Decision

**The 1/45 exclusion on the N20 side-six box kills only one finite-box calibration, not a required seed for the crossover estimate.**

Reasons, in order:

1. **Wrong scale for the target.** The theorem chain needs $\kappa\le 1/45$ at some fixed physical length $L_*$, frequently along the returning family. R701's own heuristic puts that first plausible $L_*$ near $1.9$–$2.0$, not at $1.65$. Excluding the bound at $1.65$ is what the crossover estimate predicted, not a refutation of it.
2. **Single regulator, single box.** N20b is one isotropic Wilson cell ($n_t=6$, spatial $12^3$, $\beta=2.3898$) under a registered statistical model. It does not speak to the continuum limit, to other $n$ at the same coupling, or to frequency along the family.
3. **Consistent numbers.** The measured lower bound runs from $\kappa\ge 0.042263$ at the interval upper endpoint to $0.045613$ at the central value. That sits below R701's heuristic $2\log(1+s)\approx 0.076$ at $x=1.65$ and well above $1/45\approx 0.0222$. That is calibration of the short-length side of the crossover, not a kill of estimate E.
4. **What would kill a required seed.** A registered exclusion of $1/45$ at a length the program has designated as the working $L_*$ (or a dense set of returning-family points at that physical length) would threaten the seed hypothesis itself. N20b is not that measurement. The next positive-seed search, as both N20b and R701 already say, is larger physical length on this regulator (larger $n$ at the same coupling), not a re-litigation of side six.

**Labels for this decision.** The N20b numbers and classification are **measured** (two reducers). The mapping $x\simeq 1.65$ is an **interpretation** via N08 interpolation. The claim that the crossover estimate survives is a **PI reading** of R701 E4 against N20b; E4 remains heuristic.

## 6. Standing actions (not executed here)

- Do **not** merge or delete `ym/YM-N20b-claude-replication-design`, `ym/YM-R701-claude-crossover-estimate`, `ym/YM-A09r2-claude-center-review`, or `ym/grok-december-papers-misumi-revision` until Ernest accepts the gathered line; their content is already on `ym/auto-line` by rebase.
- When gathering proceeds: fast-forward from `ym/auto-line` (or its successor after citation fixes), then retire the unrebased tip SHAs as superseded.
- R701 still awaits review by another model family (its task note).
- A positive-seed campaign belongs at $L\sqrt{\sigma}\gtrsim 2$, with design and predictions committed before acquisition.

## Record

- Branch for this note only: `ym/PI-2026-12-14-n20b-seed-audit` (from `master` at `76aec828`).
- Tips inspected by SHA as listed in §1; reductions read from `6e5694a0` / `78805f73` and confirmed present on `ym/auto-line`.
- Double-check (same session): re-ran `merge-base --independent`; verified full-chain patch-ids; verified blob identity tip<->auto-line except the citation rewrite; recomputed the interval, $\kappa$ bounds, and the $23$ SE gap from the Claude primary line.
