# YM-GLUE16r. Commands

`patch_step.rs` (this folder), `one_step.rs` and `independent_one_step.rs` (folder YM-GLUE16, unchanged), each built with `rustc -O --edition 2021 -C target-cpu=native`, run with `nice -n 19` on four threads. Registration: `registration.md` (commit `0b3d0513`; addendum in `70012aff`). December 24, 2026, 07:53 to 07:57 UTC; each run took between 5 and 30 seconds.

| Output | Program and arguments |
|---|---|
| `G0.txt` | `patch_step run bench 12 typical 40 16 2 71 4 1 plain 2 1` |
| `G1a.txt`, `G1b.txt` | `patch_step run bench 8 patch:8:0.3 60 32 2 72 4 1 plain 2 1`, the same with `patch:8:0.6` and seed 73 |
| `G2a.txt`, `G2b.txt`, `G2c.txt` | `patch_step run bench 12 patch:R:0 60 16 2 <seed> 4 1 plain 2 1` with R = 8, 6, 4 and seeds 74, 75, 76 |
| `G3.txt` | `patch_step run bench 12 patch:2:0 60 32 2 78 4 1 plain 2 1` |
| `V1.txt` | `one_step run 1.8 16 typical 40 16 2 77 4 1 plain 2 1` |
| `W_1.8.txt`, `W_bench.txt` | `independent_one_step 1.8 8 40 32 81 2 1` and `independent_one_step 2.3898 8 40 32 82 2 1` |
