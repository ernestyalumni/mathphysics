# YM-GLUE19r. Commands

All runs on the Mac mini (Apple M4 Pro), December 24, 2026, between 09:00 and 11:40 UTC, at most four threads, `nice -n 19`. The program is one file without dependencies:

    rustc -O -C target-cpu=native hyper_gap.rs -o hyper_gap

Three builds were used, because program text was added between runs and nothing that had run was changed: the text up to `fn final_eval` for the validations V1 to V3, the scans S1 to S3 and the annealing S4; with the modes `table`, `local`, `lag`, `lagcheck` (addendum 1) and `means` (addendum 2) for everything else. The file in this folder is the last one. Field files are in `fields/`; a field file has 32 lines of four numbers, links in the order: direction 0 to 3, then sites 0 to 15 with that bit clear. Outputs are in this folder under the names below. The commands were run in a scratch folder that held the field files; file names in the outputs are relative to it.

| step | command | output |
|---|---|---|
| V1 to V3 | `hyper_gap validate` | `validate.txt` |
| S1 to S3 | `hyper_gap scan 0.9 100000 8`, `hyper_gap scan 1.0 100000 8` | `S123_beta0.9.txt`, `S123_beta1.0.txt`, `fields/field_scan_beta*_NN.txt` |
| S4 | `hyper_gap anneal <beta> <start> <seed> 2000 25000 <out>` for beta .9 and 1.0, starts `field_scan_beta*_12`, `_15`, `_21` (seeds 1, 2, 3) and `random` (seeds 4, 5, 6) | `S4_beta*_from*.log.txt`, `S4_beta*_random*.log.txt`, fields of the same names |
| V4, V5 | `hyper_gap lagcheck` | `lagcheck.txt` |
| V7 | `hyper_gap means 1.0 zero 200000 8 1` | `V7_means_zero.txt` |
| S7 | `hyper_gap table <beta> 100000 8 S7_orient_*.txt S7_mf_*.txt` | `S7_beta0.9.txt`, `S7_beta1.0.txt` |
| B4 for C4 | `hyper_gap means 1.0 S7_orient_08.txt 400000 16 11`, the same at 0.9 with seed 12 | `B4_C4_beta*.txt` (also V6) |
| L for C4 | `hyper_gap lag 1.0 S7_orient_08.txt 200000 4000000 16 21`, the same at 0.9 with seed 22 | `L_C4_beta*.txt` |
| S9 | `hyper_gap table <beta> 100000 8 S9_nonab_0*.txt S7_orient_08.txt` | `S9_beta*.txt` |
| C1 | `hyper_gap table 1.0 200000 8 S7_orient_08.txt C1_c4_zero.txt C1_c4_negative.txt C1_c4_perpendicular.txt C1_zero.txt C1_zero_one_pin.txt` | `C1_beta1.0.txt` |
| M | `hyper_gap table 1.0 200000 8 S7_orient_08.txt M_c4_len2.75.txt M_c4_len2.50.txt` | `M_beta1.0.txt` |
| X | for beta in 1.02, 1.04, 1.05, 1.06, 1.08, 1.10: `hyper_gap means <beta> S7_orient_08.txt 400000 8 31` and `hyper_gap lag <beta> S7_orient_08.txt 200000 4000000 16 41` | `X_means_beta*.txt`, `X_lag_beta*.txt` |
| repeats | `hyper_gap lag 1.04 S7_orient_08.txt 200000 4000000 32 9104`, `hyper_gap means 1.04 S7_orient_08.txt 400000 8 9204`, and at 1.06 with seeds 9106, 9206 | `Xrep_*.txt` |
| S8 | `hyper_gap local <beta> <field> 50000 8 <out>` from `S7_orient_08.txt` at 1.0 and 0.9 and from `S9_nonab_03.txt` at 1.0 | `S8_*.log.txt`, fields `S8_*` |
| S5 | `hyper_gap final <beta> <field> 1000000 8 <seed>` for the ten best fields of S1 to S4 and C4; seed 4242 at 1.0, 4343 at 0.9 | `S5_beta*.txt` |
| S6 | `hyper_gap means <beta> S6_author_beta<beta>.txt 400000 8 <61, 63>` and `hyper_gap lag <beta> S6_author_beta<beta>.txt 200000 4000000 16 <62, 64>` | `S6_means_beta*.txt`, `S6_lag_beta*.txt` |

`pins_C4.txt` is a copy of `fields/S7_orient_08.txt`, the field called C4 in the note.

`S8_beta1.0_fromC4.interrupted.log.txt` is the first line of a local search that I stopped to free the threads (addendum 4); the run was repeated from the beginning.

## Fields made by small scripts that are not kept

- `S7_orient_NN.txt`: V_l = 3 s_l with s = (-1)^(sum of x_nu over nu < mu with (nu, mu) in E) for the link (x, mu); E runs over one set of planes for each of the 11 classes of graphs on four directions (the set is in the first line of each file).
- `S7_mf_NN.txt`: the first twenty classes of `scratch/enumflux.py` (sign patterns with the tree links at +1).
- `C1_*`, `M_*`: C4 with one pin changed, or with all lengths changed, as their first lines say.
- `S6_author_beta*.txt`: `pins-D4n2-beta*.txt` of YM-GLUE19 at `0f154da1`, whose links are in the order "sites 0 to 15, then directions with that bit clear", reordered to the order of this program. Both programs use the same product of quaternions and the same staples, so nothing else changes.

## Scratch programs (`scratch/`, exploration, not evidence)

Python with numpy. `mf.py`: mean field for fields of signs. `enumflux.py 0.18`: all 2^17 sign patterns with a uniform coupling. `nonab.py`, `nonab2.py 0.18 20000 12`: the quadratic form around general directions and its minimization from random starts; `hesscheck.py` compares the form with finite differences of the action. The version of `nonab.py` that produced the fields S9 had `+ s*cross(n)` where the file here has `- s*cross(n)` in the line that sets `Kup` (addendum 4); with the sign of the file here `hesscheck.py` reports a largest difference of 2.4e-8.
