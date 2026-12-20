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

## December 20 assessment and conditional comparisons

The status page and tensor-network chapter have been extended from
the pinned research records below. These reference the content before
integration. If gathering rebases the source branches, use its hash
mapping to locate the corresponding content. The explanatory manuscript
uses mathematical names and explicit assumptions, rather than internal
packet numbers as its primary narrative.

- November construction and assessment: YM-O10 on master,
  LEAN2 at c1bb5a5566b2bad9d593980d470439f815895317, and
  SUBM at 923ac56. The jointExistence and perturbativeMatching
  statements and the limitations of the perturbative reference are
  source claims. YM-SUSY2r-november-ward at 1d0604965 traces
  ContinuedStress.implements, producer completion, compact-word
  operator Ward law, and the conditional smooth graph core.
- Short-side conditional witnesses: independent sealed-point reader
  3446e33fb and mathematical audit 492abbcb9. The empirical interval
  event has no asserted coverage; G6 uses beta 2.3235 and n=6.
  The independent reader's note explicitly requires comparison with
  the producer. This is a conditional finite result only.
- Two-ancestor variance identity: YM-N35-conditional-angle-tensor-certificate.md
  on master, e182cd11d, and audit d88235653; N35C independent Opus review
  is a separate branch. Use actual terminal and predecessor marginals,
  same periodic return, and the constant eigenvalue.
- N38/N38e: 777d42fbb and 6fec89fc6, all spins on one fixed open
  spatial corner, 47 primitive basis functions, 1838 polynomial
  terms. The independent 188 raw probes and 3384 Gram entries are
  95fb32566; initial Grok interface correction 1668176d4.
- N39b ea494071d and independent f0035bd88: 108 complete normalized
  polynomial pencils, 36 Haar Hellinger passes and 72 positive-coupling
  failures. The actual Wilson sign is separate. N39d final c928b4978
  and independent c73a1dedd: the full exponential magnetic Gram,
  350 directed local moments and 5640 directed Gram intervals, two RTX
  replays of 50760 residues; max rounded-up width 1.688e-22.
- N38g fa0c7454a and same-family review dfb406906:
  normalized full-electric row variance, actual return mixture,
  convex-mixture diameter bound and cap tail. N38h final 3529bed56
  and cross-family evidence ee3fb4f24: five global upper bounds and
  55 fixed-row passes. All 420 numeric endpoints pass only after a
  documented repeat restoring the registered union tail; original
  failed 410/420 endpoint comparison retained. The analytic N38g
  setup remains independently reviewed within a single family.
- N40 final 2a208e9e9, same-family review 7d4e52ebf and dfb406906.
  Full-slice weighted Dobrushin in narrow anisotropic regime.
  The six-link residual outside separate corner invariant algebras
  is the relevant gluing counterexample. The paper's separate
  analytic cross-family review remains outstanding.
- Physical block estimates: R552bi fcfc36dee, R552ir f8eb35c88,
  R552opt 2a2c4db50; the last two await another-family proof
  review. The seam variance claim is retained only for each fixed
  mass (the original uniform-in-mass lower claim is false).
  R552opt Theorem B and the Gaussian refinement are candidate
  finite-size calibrations; the original induced-law root
  inequality and defect control are missing.
- True conditional signed powers: Astra CA f27c8784b reviewed
  e8ba77ac3; CB 16110a56b newly delivered and awaiting review.
  Its uniform mean approximation error requires an eventual
  normalized short-time heat trace cap strictly below three strides.
  No actual running-coupling sign or cap proved.
- Stress route: Xu arXiv:2612.20720v2, Section 7 and Appendix E,
  plus SUSY2 b46fa6f0b and SUSY3 e9499423d, clarification 73fdbd7bf,
  and November source audit 1d0604965. The poly-band domain
  promotion b8a5146b3 is a conditional paper result pending review.
  The strict vacuum spectral scale uses Karateev arXiv:2012.08538,
  equations (3.49)--(3.53), (4.13), (5.15).
- Dobrushin comparison is established literature; cite Rebeschini
  and van Handel, J. Stat. Phys. 157 (2014), 234--281,
  arXiv:1308.4117. The specific lifted Wilson argument is separate.
- N39c cb2c51878: known classical 600-cell cubature rule,
  independent exact checks on all 1365 monomials through degree eleven.
  Cohn and Kumar, arXiv:math/0607446v2, Table 1 and Section 7,
  establish the relevant spherical design property. The proposed
  higher-order reciprocal contraction is still a design.

### December 20 build receipt

Both reading editions built in the isolated manuscript worktree.
Letter edition: 673 pages, zero LaTeX warnings, 47 overfull boxes.
Screen edition: 360 pages, zero LaTeX warnings, 3 overfull boxes.
The overflow axis/amount multisets agree with the available prior local
build report (whose PDF hashes predate the present master PDFs), and
the counts agree with the prior committed receipt above. Every current
source and PDF hash agrees with the new build report. Both editions
are committed together, while the machine-local build report is kept
outside the public commit.

- master.pdf SHA-256:
  7297f32eded7cfe21392d465e72a053fc523d10b16616a91687c206a7c48f0d1
- screen.pdf SHA-256:
  367c099e96752ffa42cce454bfe87ec9e4f79ed69f9e5dc17294fb9af330b741
