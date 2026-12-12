# Independent blind reduction of the full-purity witness

**First two cells reproduced.** An independent Kimi K3.1 session received the public registration, the binary file layout, and the earlier N18 independent reducer. It had no tools, raw data, N19 producer implementation, frozen parameters, or outcome. The complete independent Rust program was frozen at `24cc3033` before compilation or local replay. The coordinating PI, who could see producer reports, performed the checksum verification and ran the returned source unchanged. This procedure blinds the author of the estimator; it does not blind the local operator.

All compressed streams matched their sealed SHA-256 manifests, 100 of 100 for side 4 and 84 of 84 for side 6. The code rechecked the header, start, update counters, stride, field sizes and finiteness, reconstructed centering and median from the raw training observations, fit the exponential weight on independent training chains, and selected the block sizes from the native pilots. It applied the exponential before the average over time origins. All registered null, start, prevalence, precision and pilot gates passed. The frozen standalone program is `ledger/evidence/YM-N19r-kimi/reduce.rs`, SHA-256 `59f7f2094fd3c5e770c84492094ff839ad257c90ce7923de41a7d93b4d11d6b5`. Its full outputs are beside it. Build with Rust 2021 and overflow checking, then invoke with the sealed raw directory and the integer side.

| Side and coupling | Independent fitted parameter and block | Simultaneous weight interval | At the primary 1/45 threshold | At the nested 1/80 threshold |
|---|---|---|---|---|
| 4, 2.3000 | 0.375, 32 | [0.9770278375, 0.9798314843] | Inconclusive | Excludes |
| 6, 2.3898 | 0.125, 64 | [0.9974178771, 0.9988333398] | Witness above | Witness above |

The intervals, choices and classifications agree with the author. The inferred lower estimates for the finite full-purity cost are 0.0203746769 and 0.0011673413, respectively. Statistical coverage depends on the chain equilibration and error model. A witness above either line gives no upper bound on the cost. The side-4 primary interval intersects its threshold, and its nested exclusion is descriptive. The side-8 cell was still acquiring data at this checkpoint. No continuum seed or physical mass is inferred.

## Final side-eight replay

After the final 84-stream manifest was sealed at producer revision `9f4fe3cc`, every compressed digest was rechecked. The independently written Kimi reducer frozen at `24cc3033` was run unchanged. It reselected \(\lambda=0.125\) and \(B=128\). The weight mean was 1.0010620503 and the interval was [1.0004447918, 1.0016793088]. All gates passed, both thresholds had the registered WITNESS_ABOVE classification, and the lower cost estimate was zero. The independent output is `ledger/evidence/YM-N19r-kimi/n8.txt`, SHA-256 `71cabb1a2a0cb3ba137f8a05c8ebb1fb5a0331c2055c78df8676f7d2aace2c8d`. The three Kimi reductions now account for 100, 84 and 84 sealed streams and agree with the producer at all three sizes. Claude independently obtained the same results, with its side-four exposure recorded in YM-N19r.
