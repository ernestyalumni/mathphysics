# YM-R98br. Independent review of YM-R98b (necessary time-column response)

Reviewed object: YM-R98b at commit `21e8657`, note `notes/YM-R98b-necessary-column-response.md`, evidence `ledger/evidence/YM-R98b/`. Reviewer: Claude Opus 5.5 (cross-family; the author is Codex).

## Result

Verdict: **provisional** (checkpoint; the full review follows in a later commit on this branch).

Done so far: (1) both committed evidence programs replayed, outputs identical to the committed `row.txt` and `direct.txt`; (2) an independent Rust check with exact rationals and outward-rounded intervals (`ledger/evidence/YM-R98br/`) reproduces every decisive number by different methods: the isotropic crossing lies in [0.1798081093298, 0.1798081093305], inside the author's bracket; J(3,3) lies in [40.484290544434, 40.484290544435]; the W1 crossing lies in [0.2886128598014, 0.2886128598027]; the exhibited exterior is legal on periodic slices L = 3, 4, 5, 6 in exact Hurwitz arithmetic and fails, as it should, at L = 2. The paper rederivation is complete in draft and found no mathematical error so far.

## Labels

Pending the full review.

## Evidence

See `ledger/evidence/YM-R98br/check.txt`, `replay-row.txt`, `replay-direct.txt`.

## Not done / not checked

The written rederivation, the findings, and the statement of the class of methods covered are not yet in this file.
