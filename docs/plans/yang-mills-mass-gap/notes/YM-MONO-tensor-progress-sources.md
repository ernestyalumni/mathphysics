# Tensor-network progress in the mono-notes: source ledger

The subsection update to documents/mono-notes/topics/yang-mills-tensor-network.tex
is a Grok draft with a Codex mathematical and editorial review.
The chapter's bibliography already contains Meurice, Liu et al.,
Levin–Nave, and the Yang–Mills problem description.
The original finite bounds and numerical results are program
research records, not newly attributed literature theorems.

- Half-period identity: R24 on master, R428b e1eb28cf
  (YM-R428b-fixed-basis.md), and N23 at 1e75f050a.
  In the Grok draft an incorrect qualification on the small-cost
  implication was removed: the exact inequality
  log(1+s_n) <= kappa directly bounds the excited sum.
- Exact O(3) finite-width controls: R428 e892d009, with
  the signed finite degree-one extension e1eb28cf. The collapse
  argument in the latter remains a candidate general claim;
  the manuscript uses only its elementary conditional rank inequality.
- N23 final note and reviewed reductions at 1e75f050a. The
  Ising scale thresholds, finite O(2) results and defective
  fixed-chi O(3) convergence verdict are distinct results.
  Clarify that exact double degeneracy is a sufficient
  obstruction, without assuming an exactly degenerate finite
  periodic Ising transfer.
- Full-trace character approximation: R428c H 7f3a9214,
  independent source review 2afd7d715. Both trace weights and
  character cutoff evaluated on the same coupling. The marked
  operator positivity and two conditional averages supply H2.
- Strong-coupling Wilson certificate: R428c D a068e134 and
  end-to-end independent review 97495915b. All spins and
  center sectors on the stated finite boxes.
- Anisotropic full transfer: 6c64d601, d10328f4 and review
  60274e6f9; fixed two-cube geometry, first level in a winding
  sector.
- N20b replication at the same physical lattice box, final
  note YM-N20b-replication-result.md. The statistical interval
  concerns a score whose expectation is an upper bound on purity.
- Candidate open-cube trial estimate: YM-R428c-opencube-uniform.md
  at 5934cab2. Candidate block budget and split electric twist
  at that same tip. These are retained as conditional research
  directions awaiting full source reviews.
- Free fields and continuum ansatz: R702 on master; R702r
  1441924bc (continuum tensor-network audit and smooth free
  calibration). The elementary Rayleigh and residual-trace
  inequality follows directly from positivity, as in the
  manuscript. No claim of continuum novelty is made.

The first Grok tool-based editing attempt was stopped by an
unapproved shell operation. A second tool-free drafting pass
received only public-repository excerpts. Codex reviewed equations,
made the conditional and finite geometry explicit, defined the
coefficients in H, and retained the higher-order adaptive estimates
with their pending-review labels. The source ledger is separate
from the textbook-style chapter.

## Build receipt

Both manuscript editions compiled successfully. Letter edition:
670 pages, zero LaTeX warnings, 47 overfull boxes.
Screen edition: 357 pages, zero LaTeX warnings, 3 overfull boxes.
Comparing the reported overflow amounts to the existing build report
shows identical multisets in both editions. All PDF and input hashes
match the build report. Both updated PDFs are committed together.
The build report remains a local artifact.

- master.pdf SHA-256:
  e8eef6a4c3db2d8d5d826b6124b678df71d3254f83228210244e89be424d4042
- screen.pdf SHA-256:
  2178f29d60878b6fe133172ce11d89087738a00b2ace38c39997ab9480c5b0e1
