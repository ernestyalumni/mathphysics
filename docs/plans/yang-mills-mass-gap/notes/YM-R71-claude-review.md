# YM-R71 review. Adversarial check of the temporal-slab cover bound

Review of `notes/YM-R71-temporal-slabs.md` at the proof revision 51e2ee2, with the later one-line clarification that both copies of a slab carry the same mark parameter. Reviewer: Claude Opus 5.5, a model family distinct from the author's.

**Status: preliminary verdict, 2026-12-06 07:00 UTC.** The final review replaces this section.

## Result

1. Preliminary verdict: **accept with minor changes**. No fatal flaw found. **conjectured** (paper proof, now followed line by line by a second model family; no kernel check).
2. The representation \(Z_n/a_0^{n|E|}=\operatorname{Tr}[(VK)^nP]=\mathbb E\prod_i(1+f_i)\) with a gauge projection at every slab end, independent cut links, vertex gauges and per-edge bridges was reconstructed and agrees with the paper. **conjectured** (paper check).
3. The cluster induction, the count \(D^{2(k-1)}\), the zero-free disk \(|z|\le2\) and the bound (4) were rederived. The tied-parameter factorization \(Z_{\mathrm{double}}|_{z_b=0}=(Z_{\mathrm{short}}|_{z_b=0})^2\) holds, and it needs the tie: zeroing one copy only leaves one open chain of \(2m-1\) slabs. **conjectured** (paper check).
4. Both finite programs replay exactly. **reproduced**.

## Labels

As stated per item above.

## Evidence

From `ledger/evidence/YM-R71`: `python3 -B slabs.py` and `python3 -B replica_check.py` (Python 3.10.12, standard library, no network); each output is identical to `control.txt` and `replica-control.txt` respectively under `diff`.

## Not done / not checked

Independent Rust checks, the novelty comparison with R16 to R20 and R67b, and the isotropic boundary follow in the final review.
