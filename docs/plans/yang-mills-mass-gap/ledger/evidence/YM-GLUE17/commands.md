# YM-GLUE17. Commands

`block_step.rs`, built with `rustc -O --edition 2021 -C target-cpu=native`, run with `nice -n 19`. Arguments as for `one_step.rs` of YM-GLUE16, followed by the side of the cubes, the inner sweeps and the number of tilings. Registration `d672f2ee`, addenda in `0c2aa76b` and `bcbe56e4`. December 24, 2026, 08:10 to 08:46 UTC.

| Output | Arguments after `block_step run` |
|---|---|
| `X0_one_thread.txt` | `1.8 8 typical 60 32 2 42 1 1 plain 2 3 8 1 1` |
| `X0_four_threads.txt` | `1.8 8 typical 60 32 2 42 4 1 plain 2 3 8 1 1` |
| `X0_one_step_four_threads.txt` | the unchanged `one_step run 1.8 8 typical 60 32 2 42 4 1 plain 2 3` |
| `X1_B2_n<n>_beta2.0.txt`, n = 1, 2, 4, 8 | `2.0 8 typical 30 32 2 <100+n> 4 1 plain 2 3 2 <n> 2` |
| `X2_B2_n16_beta<..>.txt` | `<beta> 8 typical 16 32 2 <seed> 4 1 plain 2 3 2 16 2` with seeds 117, 116, 118, 119 for beta = 1.8, 2.0, 2.2, bench |
| `X1b_B4_n<n>_beta2.0.txt`, n = 4, 8, 16 | `2.0 8 typical 16 32 2 <200+n> 4 1 plain 2 3 4 <n> 2` |
| `X2_B4_n16_beta1.8.txt`, `..._beta2.2.txt` | `<beta> 8 typical 16 32 2 <221, 222> 4 1 plain 2 3 4 16 2` |
| `X3_B<B>_n16_beta2.0_<pins>.txt` | `2.0 8 <random or frustrated> 16 32 2 <301 for B = 2, 302 for B = 4> 4 1 plain 2 3 <B> 16 2` |
