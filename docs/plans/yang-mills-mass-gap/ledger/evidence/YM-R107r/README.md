# YM-R107r evidence

The review concerns the materials at `15f1904`. Run the following from the repository root with `OUT` set to an absolute private scratch directory, `PYTHON` to the supplied interpreter with mpmath, and `CPU_LOCK` to the shared CPU lock. `BUILD_CPU` defaults to CPU 0. The script contains the exact build, selection and replay commands. The resource sample before the reported run was obtained with `ym-mon -1`. It uses the offline Cargo cache and acquires the lock separately for each pair of single-threaded chains.

```sh
E=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107r
nice -n 19 bash "$E/replay.sh"
```

- `gaussian.rs` computes the determinant contributions by the time transfer polynomial and an odd power series. All intermediate values use 80-place fixed-point integers. `gaussian.txt` gives the resulting values to 30 places. The final two rows independently sum the finite-time Gaussian propagator for the winding-line effective mass. This method uses the cached Rust library num-bigint 0.4.6 (num-integer 0.1.46, num-traits 0.2.19, autocfg 1.5.1).
- `reduce.rs` integrates the two energy series using panel weights on the integer-indexed grid. `integral.txt` gives all eight published endpoints and the extrapolation, including its shared-sample statistical error. The comparison mode takes the two additional replay files and prints paired energies and their standardized differences.
- `replay.sh` runs both original Gaussian scripts and compares the interval report byte for byte. It builds the author's `twisted_tube` example in release mode, replays the ordered correlators at 64 and 8, and takes coupling indices 0, 8, …, 80 for each TI geometry with the original sweep counts and seeds. Numerical checks use nice 19 and build products stay in the designated scratch directory. The compact receipts accompanying the review derive from these commands.

For the effective masses, join every printed lag of the two runs to the corresponding block of the ordered-start report. Values in parentheses are the example's jackknife errors in the last quoted digits. Late-lag logarithms can be undefined.

```sh
A=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R107
nice -n 19 awk -f "$E/masses.awk" "$A/corr-ordered.report.txt" \
    "$OUT/cases/7001.txt" "$OUT/cases/7004.txt" > "$OUT/masses.txt"
```

The stochastic receipts are `energies.txt` (all 22 paired energy estimates) and `masses.txt` (48 effective-mass entries). The energy reducer sorts the comparisons by coupling and time extent. The energy difference is divided by the quadrature sum of the two reported errors. Shared seeds and a common update implementation preclude interpreting that column as an independent-chain hypothesis test.

The original reducer can also be checked against its committed report.

```sh
flock "$CPU_LOCK" nice -n 19 "$PYTHON" "$A/ti_reduce.py" "$A/ti_n2.lines.txt" \
    2,4,2,2 4,4,2,2 4.19928849799471 > "$OUT/author-integral.txt"
cmp "$OUT/author-integral.txt" "$A/ti_n2.reduced.txt"
```
