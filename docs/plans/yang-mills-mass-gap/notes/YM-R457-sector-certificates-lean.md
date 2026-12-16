# YM-R457. Lean kernel for sector collision certificates

Lean 4.35.0 compiled the isolated finite-real-algebra kernel
`ledger/evidence/YM-R457/SectorCertificates.lean` at source pin
`9ca405ae`. The source digest in the offline transcript is
`3050776a7f849641991c09fc112f05c60b40d9193782fc91f0ffc82545e923de`.
The four printed theorem axiom sets contain `propext`,
`Classical.choice`, and `Quot.sound`. The successful check has no
`sorryAx`. The exact saturation example at purity \\(4/5\\) also
compiled.

The statements establish the additive collision refinement, its
normalization in a finite list of blocks, and the backward scalar
purity endpoint from an upper bound on normalized collision.
They take the block second-moment bounds, the lower collision score
in each block, positivity of the denominator, and the scalar purity
domain as explicit inputs. The Wilson trace identities and validity
of their numerical input intervals are independent obligations.

The first check found real noncomputability, argument-order, and
addition-side elaboration errors. The second found a term syntax error
in the product step. The successful third check follows the separately
committed corrections. A separate source review must connect the
formal hypotheses to the R449 and R452 uses.
