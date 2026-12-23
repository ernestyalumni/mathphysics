# GLUE7t exact finite-symbol certificate controls — result

## Result

All eight registered finite fixture results pass the exact primal/dual or impossibility verifier. All eight deliberately invalid certificates or laws were rejected. The tiny positive cost remains exactly 1/1000003. The common-locked pair costs exactly two even though its unconditioned terminal laws coincide and their collapsed-common transport costs zero. The rerouting control reaches the unique lower-cost assignment. There is no physical Wilson contraction result.

## Labels and evidence

Reproduced exact finite arithmetic by the frozen Codex-family source. The solver and separate verifier use different mathematical operations (integer residual-network optimization versus direct rational constraint and dual checks) but were authored in the same session. Independent publication-reader/cross-family review remains pending.

- Source and preregistration freeze `557807fb97bb15ecf9a08ca0925d30814e80995b`; source SHA256 `ce9f3f7f6a2af1ce555f25215e4cbd382375e00d2fe8500b03435d834466c8b5`; fixture SHA256 `c67ed0aa85c7ef31eff38d6d33ad018383d4dcf279153cd7e17ed5e73ecc65fa`; driver SHA256 `0e609ad1c0271af4bf64ea62674619348fa81406f43d10306c3f29e4d05e683b`.
- Registered command `timeout 60s nice -n 19 python3 -B finite_symbol_transport_controls.py finite_symbol_transport_fixtures.json OUTPUT` within `ulimit -v 102400`, timed using `/usr/bin/time -v`. Exit 0, wall 0.06 s, maximum RSS 14208 KiB. Fresh ym-mon sample and one-CPU claim/release were recorded. No GPU.
- All exact certificate JSON files, timed log, exit status and SHA256 manifest are preserved in the PI's local archive. The summary SHA256 is `845edb6ce942372db801955335cf8098886f3c7f0846180b909b57e90f90e4ba`.

| Fixture | Exact outcome | Verified within-common dual inequalities |
|---|---|---:|
| tiny-positive | optimal 1/1000003 | 2 |
| zero-duplicate-rows | optimal 0 | 4 |
| impossible-common-marginal | common a, 1/2 versus 1/3 | — |
| shared-common-locked | optimal 2 | 2 |
| rerouting | optimal 1 | 4 |
| unequal-slice-mass | optimal 1/2 | 4 |
| empty-terminal | optimal 0 | 1 |
| common-collapsed | optimal 0 | 4 |

The rerouting plan places exactly 1/2 on 010→011 and 1/2 on 100→000. This beats the naive first cheapest-edge completion of cost 2. The common-locked and unequal-slice-mass controls check common preservation and weighting by original joint masses. Every feasible certificate has equal primal cost and dual objective and satisfies the dual inequality on every compatible pair, with equality on each positive flow. The unequal-common witness recomputes the raw common marginal directly from both laws.

The eight verifier rejections were, respectively: false cost, altered marginal, changed common, infeasible dual, false impossibility, invalid normalization, inexact floating-point input, and unequal vector lengths. No failed registered run or correction occurred.

## Scope and next review

The reduced terminal law optimization and conditional history lift are described in `notes/YM-GLUE7t-finite-symbol-transport.md`. A reader may reproduce the small certificate files from the frozen source or directly check each supplied rational array. The GLUE7 approximate continuum lift depends on the paper's specified independent within-cell Haar factors and complete shared common symbols. There is no construction of the actual Wilson cell-history law, directed grid/row error budget, gauge-matching improvement, or all-start uniform numerical estimate in this evidence.
