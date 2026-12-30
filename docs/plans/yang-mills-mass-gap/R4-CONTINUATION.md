# Continue the periodic four-dimensional Yang–Mills work

Updated 2026-12-30 UTC. **The continuum mass gap remains open.**
Our current question is whether one winding loses memory at a bounded
physical scale in periodic SU(2). A second question is whether the
reconstructed continuum theory has any states besides the vacuum.
The small twisted torus in the general [handoff](HANDOFF.md) has a
different geometry and a kinematic gap.

## Start here

1. Read [YM-R4C2](notes/YM-R4C2-return-rate.md) §§1, 4, 6 and 9,
   especially (6a), (8) and (8a). Read [YM-R4C1](notes/YM-R4C1-periodic-seed.md)
   §§1–3 and 4c for the cover, conditional positivity and transport.
2. Check the [first review](ledger/evidence/YM-R4C1/review.md) and
   [second review](ledger/evidence/YM-R4C2/review.md). Both packets
   are **in review**. Treat the new deductions as **conjectured**
   under the [truth standard](README.md). Six Codex agents of one
   model family took part. No human sign-off or new Lean proof.
3. Follow the execution instructions below before starting a new packet.
   Ernest handles merges. Leave master and existing worktrees intact.

## What would advance the proof

Use the same bare SU(2) coupling β_N at all box sizes at cutoff N.
Fix integer reference lengths m_N eventually at least 128 with
m_N a_N = L > 0. Write n = j m_N. The ordinary periodic cost is

    K(n) = 2 log Z(n,2n,2n,2n) − log Z(2n,2n,2n,2n).

For even j use the auxiliary regular 16-copy group at coupling 16β_N
on the n-cube. Condition the **fine** component field on flatness.
Let H₄ be the fourth winding column in Γ = F₂⁴. For one fixed nonzero
linear functional w define

    f(j,N) = E[ (−1)^{w(H₄)} | flat ],
    e(n) = 16 Pr(H₄=0 | flat) − 1 = 15 f(j,N).

**First target.** Show limsup over N of f(j,N) is below 1/1500 for
one fixed even j on the intended physical family. It would also suffice
to show that these upper limits approach zero along a sequence of even j.
This is (6a) of YM-R4C2. The cutoff upper limit comes first. A small
value only at j(N) drifting to infinity is insufficient. Specify the
family and the physical units before using either test.

**Suggested first calculation.** In YM-R4C2 §6 take the spatial triple
of three basis vectors. Its span has eight elements and q=2. For
the time-n cylinder A on one connected spatial cover, explicitly
separate the eight inside-shift terms (Tr U_s A)² and eight outside
terms Tr A². Normalize the deficit 16(Tr A)² minus that sum by the
**common** denominator across all eight spatial shapes. Include the
rank-three multiplicity 2520. Try to bound this contribution from above
using a Wilson-specific comparison across lengths. In particular test
whether the shorter moment in (8a) admits a cutoff-uniform bound without
assuming the seed. A lower bound on a deficit, such as (8c), cannot
by itself prove smallness. Record any circular step or counterexample.
The other seven nonnegative contributions must be controlled along
the same sequence. The total normalized deficit is e, so a strict
upper bound below 1/100 on its cutoff limsup would suffice.

A useful independent review task is to attack the determinant example
in YM-R4C1 §4c and the half-period obstruction in YM-R4C2 §6.
One-period transfer positivity alone permits the extremizer. Excluding
exact equality across lengths still leaves near equality to control.
Do not assume that every tilted spatial cover is a rectangle or
normalize each shape separately.

## What the two packets supply

- **Fine law.** For m ≥ 128 and K(m) ≤ 1/45, YM-R4C2 gives
  e(2m) ≤ 24 K(m)². Combined with the reverse bound in (1), the
  capped cutoff upper limits in (6) have a common exponential rate R.
  This does not establish R > 0. Sections 7–8 cover triangular shifts
  with explicit volume and support conditions. Section 10 compares
  pressure in the small-seed regime.
- **Coarse alternative.** For a fixed history and period use the
  pushed law, which can depend on N. If survival J_N ≥ 0.9999 and
  the unconditioned coarse line returns with probability ≤ 0.0629,
  then K(n) ≤ 1/45. The return bound is unproved. Keep the survival
  error in §5. Its floor at fixed bar prevents transferring a fine
  decay rate for free. Do not substitute a fresh Wilson law at the bar.
- **Continuum.** YM-R4C2 §9 gives a conditional lower bound R/L
  under the reconstruction assumptions in [YM-R110t](notes/YM-R110t-continuum-limit.md)
  §§3–4 and Proposition 9. It is not an identification of a particle
  mass. A separate nontriviality target is a gauge-invariant block
  observable with a strictly positive limiting connected reflection
  correlation at positive physical separation. See [YM-R110p](notes/YM-R110p-pressure-and-mass.md)
  on why a pressure or spectral statement alone does not supply it.

## Reproduce and continue

Run from the repository root containing both packets. The paper commits
are `b72f8d1a9` and `2d7f91e1e`. If history has been rebased, locate the
current versions by path. The replay uses Python 3 and the standard
library, with no network, Docker or measurements.

```sh
(
  set -eu
  plan=docs/plans/yang-mills-mass-gap
  for id in YM-R4C1 YM-R4C2; do
    dir="$plan/ledger/evidence/$id"
    actual=$(mktemp)
    python3 "$dir/check.py" > "$actual"
    diff -u "$dir/output.txt" "$actual"
    printf '%s matched\n' "$id"
  done
)
```

Both matched on 2026-12-30 UTC. These test finite algebra, counts
and constants. They do not evaluate the physical Wilson expectation
or check a continuum proof.

- Read the repository AGENTS.md, [protocol](06-AGENT-PROTOCOL.md),
  [board](BOARD.md) and [strategy §9](03-MASS-GAP-STRATEGY.md).
  Check [PDD.md](../../../PDD.md) before managed code work.
- Use `docs/plans/yang-mills-mass-gap/bin/ym list`. Verify titles
  before relying on local numbers. Both previous claims were released.
  Use a fresh packet through the coordinator for a new investigation.
  Read its whole thread, claim and reread per §3. Work in a new
  branch and worktree per §4 from a base containing YM-R4C2.
- Keep pinned sources read-only. Lean goes through Docker and
  `bin/ym-lean`. For new measurements follow §9 registration,
  resource coordination and independent reduction before relying on data.
- Give separate readers the derivation, a counterexample search and
  a normalization and limits audit. Seek another model family when
  available. Record numbered objections, repair and recheck per §6.
  Report the first unsupported inequality even if the attempt fails.
- Commit the note, evidence and review record on the working branch.
  Include a resume section, post SUBMIT and RELEASE, and update
  [HANDOFF.md](HANDOFF.md) per §8. Leave merging and publishing to Ernest.
