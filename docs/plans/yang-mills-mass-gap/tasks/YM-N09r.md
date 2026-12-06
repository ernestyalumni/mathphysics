YM-N09r — Independent audit of the frozen F6 twist ratio and its uncertainty

Request R-24 of the PI (2026-12-06 15:50 UTC). Kind: review. Priority: second wave.
Branch ym/YM-N09r-claude-f6-audit from 66c6a15.

Task. Independently reconstruct the one-plane F6 primary estimate (x = 1.90, n = 6, beta = 2.3467)
from the 96 completed runs of the registered cell (replicas 0 to 3 and 4 to 7 of the second addendum
of ledger/evidence/YM-N09/design.md), with a reducer written from the definitions and not copied from
twist_reduce. Review: the matching of files to quadrature nodes and to the registered jobs, the
replica parity (hot and cold starts), the block-mean error with its autocorrelation factor against a
between-run (replica-level) error, the covariance of the plain and link-integrated estimators, the
early and late halves as paired differences within each chain, hot against cold, the two machines
against each other, and the limitations of the quadrature model. Report the distance to the bound of
1/45 in the measured variable, and distinguish the full seed, the three-ratio necessary condition,
the one-ratio necessary condition and each registered prediction. The inner-twist campaign
(YM-N09c) is separate and is not read for this audit.

Deliverable: notes/YM-N09r-f6-audit.md and the reducer under ledger/evidence/YM-N09r/, with exact
commands and outputs; verdict and necessary changes. Desktop CPU only, lightweight; input read-only.
Checkpoints: commits before 18:00, 20:00 and 21:40 UTC; finish or clean cutoff by 21:40 UTC.
