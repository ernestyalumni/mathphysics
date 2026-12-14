# YM-N20b. Result: the seed bound 1/45 is excluded on the N20 side-six box

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 14, 2026. This is the registered replication of the N20 side-six cell, designed in [YM-N20b-replication-design](YM-N20b-replication-design.md). Acquisition was approved by Ernest Yeung on December 13.

## Result

On the isotropic SU(2) Wilson box $6\times12^3$ at $\beta=2.3898$, with N20's frozen joint instrument and 192 fresh independent pairs, every registered gate passes. The joint mean weight is
$$\bar W=0.95541145,\qquad \mathrm{SE}=0.00084373,\qquad[\,0.95220528,\ 0.95861762\,].$$
The upper endpoint lies $0.01941$ ($23$ SE) below $e^{-1/45}=0.97802287$.

**Classification: EXCLUDES** the seed bound $\kappa\le\frac1{45}$ on this finite box, under the statistical model; the descriptive $\frac1{80}$ line is also excluded. Since $e^{-\kappa}\le\mathbb E\,W$ for the frozen pair score, $\kappa\ge-\log0.95862=0.0423$ at the upper endpoint, and $0.0456$ at the central value.

Two independent reducers, written by different model families from the same registration, give identical numbers and the same classification. The N20 data keep their own verdict, INCONCLUSIVE_GATES. Its interval $[0.94219,0.96917]$ contains the new estimate.

## The committed predictions (design, Section 6)

| Prediction | Outcome |
|---|---|
| 1. Joint mean in $[0.94164,0.96972]$ | $0.95541$: **held** |
| 2. Precision gate passes, half-width near $0.0039$ | passes, half-width $0.00321$: **held** (the pair spread $0.0117$ was smaller than N20's $0.0142$) |
| 3. Excludes $\frac1{45}$, upper endpoint near $0.960$, about $0.018$ below the line | excludes; upper endpoint $0.9586$, $0.0194$ below: **held** |
| 4. Joint minus winding negative | $-0.00147$, interval $[-0.00203,-0.00091]$, entirely negative: **held** (N20's interval had just reached zero) |

## Gates (both reductions)

| Gate | Value | Result |
|---|---|---|
| Records (all 408 streams: header, length, counters, finite values) | at sealing and in both reducers | pass |
| Pilot | largest $\tau=2.522$, $B=32\le64$ | eligible |
| Haar null, joint | $\bar W=1.0602$ (SE $0.0111$), $\bar S=-0.0016$ (SE $0.0088$) | pass |
| Haar null, winding | $\bar W=1.0574$, $\bar S=-0.0006$ | pass |
| Haar crossed prevalence | $0.5098$ | pass |
| Product null, joint | $\bar W=1.0636$ (SE $0.0013$), $\bar S=+0.0001$ | pass |
| Product null, winding | $\bar W=1.0619$, $\bar S=-0.0003$ | pass |
| Product crossed prevalence | $0.5273$ | pass |
| Hot–cold (five contrasts) | largest $|\Delta|$: joint $W$, $0.00226$ against $0.008$ | pass |
| Precision | half-width $0.00321\le0.006$ | pass |

## Procedure and record

Every step was committed and pushed on `ym/YM-N20b-claude-replication-design` before the data it governs existed:

1. Design and predictions: `47e2c5de`.
2. Registration and the producer's frozen reducer, validated on N20: `83e3076c`.
3. Device fixture and pilot ($B=32$): `9453b96a`.
4. The independent reducer, written by Grok 4.7 in a sandbox from the public documents only, frozen unchanged: `8bc93e17`. Its N20 validation: `6d325acf`.
5. Production seal: `0493aed7`. The manifest has 384 streams.
6. Producer reduction: `6cb00b36`. Independent reduction: `1de4ae74`.

The device fixture gave byte-identical streams on the two GPUs and CUDA versions. Production ran from December 13, 20:09 UTC, to December 14, 00:36 UTC:

- the desktop RTX 3060 ran chains $0$–$289$, at $28.9$ s per chain;
- the laptop RTX 3070 ran chains $290$–$383$, at $170$ s per chain.

There were no failed or incomplete streams.

Outputs: [reduction-claude.txt](../ledger/evidence/YM-N20b/reduction-claude.txt), [grok/reduction-grok.txt](../ledger/evidence/YM-N20b/grok/reduction-grok.txt), [pilot.txt](../ledger/evidence/YM-N20b/pilot.txt), and the manifests [pilot-haar-manifest.sha256](../ledger/evidence/YM-N20b/pilot-haar-manifest.sha256) and [production-manifest.sha256](../ledger/evidence/YM-N20b/production-manifest.sha256).

One departure from the plan is recorded in the private run log. The Haar stage was started while the last desktop pilot chain was still running, so the two shared the RTX 3060 for about a minute. Streams depend only on their seeds, as the device fixture shows, so only timing was affected.

## What it means, and what it does not

**What it shows.**

- On this regulator, the seed bound $\kappa\le\frac1{45}$ fails at the nominal physical length $L\sqrt\sigma\simeq1.65$ (N08 interpolation). The register here is a finite box under the stated statistical model.
- This agrees with the heuristic location of the crossover in [YM-R701](YM-R701-crossover-estimate.md), near $L\sqrt\sigma\approx1.9$–$2.0$, and with its estimate $\kappa\lesssim0.076$ at $1.65$. The measured lower bound is $0.042$–$0.046$.

**Consequences.**

- A positive seed should be sought at longer physical lengths. On this regulator that means larger $n$ at the same coupling.
- The theorem chain needs the seed frequently along the returning family. One excluded box neither refutes nor establishes that: it fixes the scale at which the seed can first hold.

**What it does not show.** The physical-length assignment is interpolated. A single regulator says nothing about the continuum limit, and the statement concerns this box only.

## Labels

| Statement | Label |
|---|---|
| Classification and numbers | **measured** under the registered statistical model; reproduced by an independent reducer by another model family |
| Consequence for the physical length of the seed | an interpretation, with the interpolated length scale |
