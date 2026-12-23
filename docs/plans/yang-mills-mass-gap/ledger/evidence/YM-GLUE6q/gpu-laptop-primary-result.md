# GLUE6q laptop CUDA synthetic primary validation receipt

## Result

The single scheduled synthetic CUDA diagnostic on the laptop RTX 3070 compiled and ran successfully. All 594 expected records returned, the remote/local TSV hashes matched, and the primary frozen exact CPU verifier accepted every interval, flag, and precision guard. The corrected flag behavior passes both targeted underflow controls at all three block sizes, including a positive aggregate lower with a per-row product rounded to zero. The invalid mass and invalid query controls fail closed. No physical Wilson table or local moment was evaluated.

## Source and data pins

- Amended directed kernel and synthetic harness/verification source freeze `6e458b274e41e29adc16a5ea010fc3d2308f3b23` and held laptop addendum/CPU oracle seal `bb63f5a2cfd98e6f73e7231d73b7c6229fe4e506`.
- Independent input admission reported PASS before scheduling; frozen independent GPU-output reader `46b794683` is separate from the primary verifier and its replay remains pending.
- input.txt SHA256 `268003807e122752b575582f6fc511cd6e8bda24b76be6275fc84274f4abfe7d`; oracle.json SHA256 `9fe91936b311d95cbe15dcc96ad0fb7acfa84d53b65b51d8cc1d5f1e1fb60fc9`. Only the generic synthetic input and two pinned CUDA source files were transferred by strict LAN SSH/SCP, with exact staging hashes matched. The oracle stayed on the desktop.
- CUDA 12.6.85, `nvcc --std=c++17 -O2 --threads 1 -arch=sm_86 --fmad=false --ftz=false`. The compile was the scheduled single attempt, 120s/2 GiB address-space cap, one niced laptop CPU. Exit 0, 1.87 s, maximum RSS 256512 KiB. Binary `harmonic_overlap_gpu_harness` SHA256 `03162f985793c17508d7c86526eeb7734c40d317387f2ac78c1d263b0228e61f`. Compile stage size 1130218 bytes. The compilation CPU claim was released before the GPU claim.
- Fresh laptop ym-mon identified physical GPU 0 RTX 3070 Laptop, 39 C idle with 15 MiB in use, 10.7 GiB available memory, no memory or swap stall, about 5.6 GiB free root disk (advisory). The explicit visible-device index was GPU0 with `CUDA_VISIBLE_DEVICES=0` and harness argument 0. `timeout 90s nice -n 19 ./harmonic_overlap_gpu_harness input.txt 0` ran once. Exit 0, 0.32 s, maximum host RSS 98496 KiB. Final stage size 1163038 bytes. All 594 records plus header returned. Both GPU and host CPU claims were released immediately. A later laptop ym-mon sample showed GPU idle again at 39 C/15 MiB and no running job. No restart or retry occurred.
- Returned results.tsv SHA256 `05288e8268be09fd94ba83f56045aca9f858a2ada16f60fb520b5a7be7ed716c`; exact remote/local hash check passed. A sanitized non-private review copy of the same generic TSV contains only case/query/block IDs, binary64 interval fields and flags, with all 594 keys and matching hash. Independent reader receives this seal. Full timing logs, compile diagnostics, run status and hash manifest are retained locally. No private artifact location is written here.

## Primary exact verification

One fresh desktop CPU claim, 60 s, 128 MiB address-space cap, `timeout 60s nice -n 19 python3 -B harmonic_overlap_gpu_verify.py ORACLE RESULTS RECEIPT`. The oracle and TSV SHA256 were checked before replay. Exit zero, wall 0.08 s, max RSS 14372 KiB, CPU released. The exact receipt is `gpu-primary-verify.json`, SHA256 `c68aacee143ace3a2a7f6538e93e1edbee96f52986f3d1b8516cae1b396ece97`. Its exact rational maxima imply normal lower loss and normal upper excess both strictly below 10^-14 (about 9.102e-16 and 7.631e-16, respectively), stronger than the registered 10^-12 guard. All 594 bounds and flag requirements passed. The verifier tested the returned binary64 values as exact rationals against the oracle; it did not rerun or silently replace a GPU record.

## Scope and independent gate

This is a synthetic compiled-behavior result on one laptop device and toolchain, with no Wilson F table, continuous net, shell moment or tensor integral. Cross-family mathematical review and the distinct independent GPU-output replay remain outside the primary receipt. Nothing was built on the desktop GPU, no GPU resource remains held, and no physical comparison or acquisition retry was performed. Independent output verification is required before the program relies on the compiled kernel.
