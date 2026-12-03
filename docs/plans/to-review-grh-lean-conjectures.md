# To review: Grosswald's conjecture paper and the `conjectures` Lean repo

**Status:** not started. Saved 2026-12-02 for a later session. Nothing is implemented yet.

## Links

1. **arXiv:1508.05182** — McGown, Treviño, Trudgian, *Resolving Grosswald's
   conjecture on GRH* (math.NT, 2015, 10 pp.).
   <https://arxiv.org/abs/1508.05182>
   Assuming GRH, they prove that the least primitive root satisfies
   g(p) < √p − 2 for all p > 409. Under GRH they also prove ĝ(p) < √p − 2
   for p > 2791, where ĝ(p) is the least prime primitive root.

2. **ChatAndBuild/conjectures** — <https://github.com/ChatAndBuild/conjectures>
   A Lean 4 superproject (created 2026-11-24) with 17 submodule projects. Each
   formalises a consequence of RH or of GRH for Dirichlet L-functions. Its
   README says that a Lean proof of RH/GRH, released 2026-11-20, was certified
   by the Lean FRO and the Mathlib Initiative. On that basis it claims every row
   is now checked end to end. Grosswald's conjecture is one of the rows, so
   link 1 is probably the source paper for that row.

## What to look at

- Check the README's claims against primary sources: the Lean FRO blog post,
  the independent kernel checks it cites, and the pinned submodule commits.
  The claims have not been checked here.
- Read the Grosswald row next to the paper. Find where the Lean proof makes
  constants explicit, adds lemmas the paper leaves unproved, or uses finite
  checkers.
- Note any patterns worth reusing in our own Lean work, such as the proof-tier
  rules in its `AGENTS.md`, the proved-sound finite-range checkers, and the
  submodule pinning. See the `lean-proof` skill and
  `docs/intents/intent__lean-formalisation-of-load-bearing-steps-*`.
- Decide whether this has a place in mathphysics, or should only be read.
