# YM-GLUE11. Commands of the simulations

Program: `Rust/lattice-gauge/examples/ym_glue11_walls.rs`, built with `cargo build --release --example ym_glue11_walls` (target directory outside the repository), run with `nice -n 19` on at most four threads. Registration: `registration.md` (commit `7a238e8e`). All times UTC, December 24, 2026.

| Output file | Command (arguments of the example) | Started |
|---|---|---|
| `validate.txt` | `validate` (first run, 3000 iterations per chain) | 05:49 |
| `validate_long.txt` | `validate 40000` (same test with more iterations, run because the first difference was 2.3 standard errors) | 05:50 |
| `pilot.txt` | `pilot ...` for every geometry (timing only) | 05:51 |
| `sim1_box_s2_source.txt` | `cross box 2 source 1000000` | 05:52 |
| `sim1_box_s2_separator.txt` | `cross box 2 separator 1000000` | 05:54 |
| `sim1_box_s3_source.txt` | `cross box 3 source 300000` | 05:56 |
| `sim1_box_s3_separator.txt` | `cross box 3 separator 300000` | 06:02 |
| `sim1_box_s4_source.txt` | `cross box 4 source 100000` | 06:10 |
| `sim1_box_s4_separator.txt` | `cross box 4 separator 100000` | 06:19 |
| `sim1_per_h2_source.txt`, `..._h3_...`, `..._h4_...` | `cross per <h> source 100000` for h = 2, 3, 4 | 06:29 |
| `sim1_per_h5_source.txt`, `..._h6_...` | `cross per <h> source 60000` for h = 5, 6 | 06:39 |
| `sim2_s2.txt`, `sim2_s3.txt`, `sim2_s4.txt` | `cost 2 200000 4`, `cost 3 50000 4`, `cost 4 20000 4` | 06:53 |
| `sim3_F_b2.3898_L8.txt`, `..._L12.txt`, `..._L16.txt` | `wall F 2.3898 <L> 4 <iters> 4` with 20000, 12000, 8000 iterations for L = 8, 12, 16 | 07:02 |
| `sim3_T_b2.3898_L8.txt`, `..._L16.txt` | `wall T 2.3898 <L> 4 <iters> 4` with 20000 and 8000 iterations | 07:05 |
| `sim2_s5.txt` | `cost 5 10000 4` | 07:07 |
| `sim3_F_b3_L*.txt`, `sim3_F_b4_L*.txt`, `sim3_F_b6_L*.txt` | `wall F <beta> <L> 4 <iters> 4` for beta = 3, 4, 6, with 20000, 12000, 8000 iterations for L = 8, 12, 16 | 07:16 |
| `sim3_T_b6_L8.txt`, `sim3_T_b6_L16.txt` | `wall T 6 <L> 4 <iters> 4` with 20000 and 8000 iterations | 07:24 |
| `sim2b_s2.txt`, `sim2b_s3.txt` | `cost 2 200000 4 3` and `cost 3 50000 4 4` (addendum 1 of the registration, commit `8f5cbff8`; the optional last argument, the distance of the pinned layer, was added to the program for these runs and changes nothing when it is absent) | 07:26 |

The first validation run was made with the program before the optional argument of `validate` was added; nothing else in the program changed between that run and the commit of the program.
