# GLUE6q completed synthetic CUDA arithmetic packet

**PASS**, primary and independent exact replay, 594/594 records each. The laptop RTX 3070 synthetic validation completed a single scheduled build and launch, as documented at `9b659f88f` in `gpu-laptop-primary-result.md`. All hardware claims were released. The full primary exact replay is committed in `gpu-primary-verify.json` (SHA256 `c68aacee143ace3a2a7f6538e93e1edbee96f52986f3d1b8516cae1b396ece97`).

The independent output receipt is at `565f1362240adbc60fbfa6eb09341a4b1192e264` (`independent-gpu-output-receipt.md`, tracker 2833). Its exact report SHA256 is `615f643409b41f3e9618e8ad91b98eb67aa0706765b23f07abb360e5a541223f`. Independent input admission and output replay agreed on 17 datasets, 198 queries, 594 output keys, directed interval bounds, flags, coverage and the two underflow controls. Both readers accepted the same synthetic input, oracle and binary64 output. This was a separately authored same-model-family replay.

The independent report was located by its SHA256 and its `comparison.max_normal_loss` and `comparison.max_normal_excess` fractions were directly compared with the corresponding primary receipt fields. Both rational values agree exactly. Their decimal values are approximately 9.102422664642242e-16 and 7.630772713864002e-16, respectively. The independent narrative receipt printed e-14 exponents in error; the exact sealed fractions and the PASS verdict agree. Both maxima are below the registered 1e-12 tolerance.

The sanitized generic review table resides at `workspace2/Data/Reviews/YM-GLUE6q-gpu-synthetic-05288e82/results.tsv` (relative to the OpenClaw workspace). SHA256 `05288e8268be09fd94ba83f56045aca9f858a2ada16f60fb520b5a7be7ed716c`. Only synthetic case/query/block IDs, binary64 interval endpoints and flags are present.

Closeout is limited to synthetic arithmetic and compiled behavior on one toolchain and device. Physical Wilson table construction, continuum/net error and a native shell contraction remain open. No new build, GPU launch or measurement was required for this closeout.
