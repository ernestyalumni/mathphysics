# YM-NA1rp. Fork sampler instrument and Haar calibration

## Result

The fork prototype at f0cbebf1c80c9b012b07071e699d0123f3e4b8d4 builds
using both the serial C++17 and CUDA backends. The registered CPU
instrument fixture passed in SU(2) and U(1), in both single and double
precision. The t=0 fixture passed all 12 observed/fork component checks.
The single-heat-bath SU(2) Haar calibration at beta=0 passed all six
registered empirical tests on 3,000 configurations and 16 cube draws
per configuration. The producer, independently written Codex reader,
and Qwen-assisted reader agreed within the pre-data numerical tolerance.
This establishes an instrument calibration for the finite Wilson proxy.

## Labels

- **Verified computation:** serial instrument controls, exact finite-state
  and Gaussian arithmetic controls, t=0 file identity and signed reduction,
  GPU Haar calibration and three-reader numerical agreement.
- **Empirical:** point estimates and delete-block jackknife standard errors
  of the Haar ratios and paired gap. The registered threshold assigns no
  confidence coverage.
- **Scope:** fixed raw linear flowed NA1 tests at beta=0.

## Evidence

### Frozen source and execution

Design registration at 19e4f138691c9721880ae4073b84415fb8a23367;
evidence directory renamed and the signed fixture arithmetic corrected
before data at 5d9b7a0bfd0cfdfd56b2a9d19e6bcd5df7b14743.
The original note, mathematical bounds, and production NA1 inputs
are in the pinned source chain of this branch. The fork code adds two
research-only commands, retaining the legacy run/bench/validate paths.
The original observed configuration is re-extracted for each label batch.
The exterior-only predictors reset every link based in the selected cube
before updating. Each configuration, label and cube draw has a unique
replica identifier.

All three readers were frozen before data. One is the producer
(`ledger/evidence/YM-NA1rp/reduce.py`); one was independently written
by another Codex session. The third uses the six signed per-cube
numerator formulas generated offline by Qwen 9B without producer code
or data. Its initial aggregation and errors were flawed, so Codex
corrected configuration averaging, sample variance, and delete-block
jackknife before acquisition and added a separately written schema
parser. The Qwen-assisted replay thus supplies cross-family contribution
to the numerator formulas, with Codex repairs and parsing. The PI
holds the independent readers' frozen source and comparison record.

The following commands describe the execution, from the lattice-gauge
crate, with CARGO_TARGET_DIR set to external build directories. GPU
selection used the desktop RTX 3060 UUID, mapping to device zero.

```sh
cargo build --offline --release --features na1 --example ym_na1_window -j1
cargo build --offline --release --features na1,cuda --example ym_na1_window -j1
python3 independent_reduce.py --arithmetic-controls
CPU_BIN validate-forks
CPU_BIN forks --group su2 --beta 0 --n 2 --window 6 --side 10 --configs 4 --cubes 3 --therm 1 --separation 1 --outer-or 0 --inner 0 --inner-or 0 --half-check 0 --eps 0.25 --steps 0,2 --seed 7311000900 --real 8 --device 0 --out t0.txt
GPU_BIN forks --group su2 --beta 0 --n 2 --window 6 --side 10 --configs 3000 --cubes 16 --therm 1 --separation 1 --outer-or 0 --inner 1 --inner-or 0 --half-check 0 --eps 0.25 --steps 0,2 --seed 7311000900 --real 8 --device 0 --out haar.txt
python3 reduce.py t0.txt
python3 independent_reduce.py t0.txt
python3 reduce.py haar.txt
python3 independent_reduce.py haar.txt
```

CPU and CUDA builds took 12.36 s and 16.58 s, respectively.
Each job used a fresh ym-mon sample and had its own recorded CPU
or GPU claim and release, with nice 19 and bounded runtimes.
The instrument took 0.63 s (peak RSS 65,948 KiB).
The t=0 smoke took 0.2 s. Haar completed in 121.5 s with peak host RSS
100,848 KiB, measured in-run device memory 161 MiB (including other
device overhead), and sampled GPU temperatures 49 and 58 C. GPU
memory returned to 15 MiB with zero processes after release. The
producer and independent reductions took 8.65 s and 7.41 s.
All commands above exited successfully. An initial sandboxed monitor
call failed its GPU inventory lookup; a direct desktop sample was
obtained before any build or execution.

### Registered controls

The exact arithmetic reducer returned PASS for the slow two-bit and
cycle/reset examples, Gaussian quadratic, and signed weighted
arithmetic. The latter gives config-averaged lower, upper, gap, and
old values 9/4, -1, -13/4, and 5/8.

The four CPU instrument fixture combinations passed the full-cube
identity initialization (including sites outside the flow window),
exact restoration and frozen links, exterior-only independence under
an interior perturbation and identical noise, repeated measurements,
and distinct-stream checks.

The t=0 raw file contains 4 O rows and 48 Z rows (60 lines including
header and end marker). Independent readers verified the exact
equilibrium-start identity and equality of the two exterior-start
measurements across all 12 components. Lower and old estimates equal
zero, and the upper is the nonnegative weighted square. Across the
three reductions, all 264 mapped estimate/error fields agreed within
the frozen 1e-9 scaled tolerance; maximum scaled difference
7.733874131264249e-16.

### Haar result

The Haar raw file contains 3,000 O rows and 192,000 Z rows
(195,008 lines including header and end marker).
For the zero-flow center and broad tests, the ratios and errors
are the following (25 contiguous delete-block jackknife).

| Test | Lower / Var | Upper / Var | Paired gap / Var |
|---|---:|---:|---:|
| Center | 1.963781394 +/- 0.051831047 | 1.959920853 +/- 0.042520577 | -0.003860541 +/- 0.033788663 |
| Broad | 1.917765271 +/- 0.051302057 | 1.917665509 +/- 0.041381766 | -0.000099762 +/- 0.028953987 |

The exact target ratio is 2 for both tests. The registered comparison
uses the raw paired gap with empirical errors: center
-0.0940496602 +/- 0.821953381, broad -0.00395640818 +/- 1.14909865.
Both gap tests and all four endpoint tests pass at 3.5 jackknife
errors. The paired gap ratios also pass the same zero comparison.
All three readers returned these calibrations. Across all 12
components, 264 mapped estimate/error fields agreed within the frozen
1e-9 scaled tolerance; maximum scaled difference
9.684734538725028e-15 at component index 7 upper standard error.

Raw and reduction files are stored externally with retained stderr,
timing, monitor logs and SHA-256 manifests. The principal sealed
artifacts are:

| File | SHA-256 |
|---|---|
| CPU binary | 8eec8522f85b68c40b274eb81f747fece6a77651085e5638a9da7200ff90f58e |
| CUDA binary | ed9454ee59fb532e029d1315b30cfcd4d0dddaf3d33f74c019a74cea95170b04 |
| Independent reducer source | 73efdfea9bee4f711769fe6fd18c659b1b2ded3af8cd1fe16008212cfab6d0a2 |
| arithmetic.json | 0a6bd33d3c88a7d640c06a2c582c05ec598bf7743fc0f200db87cf4110b55903 |
| instrument.stdout | 12d7d42049cd2e09891a6ac00290f6ba50f89d189098461fb000073e2b96c044 |
| t0.txt | ec626fc77674f1fdbcb00fd1044792cafaa96e0e89479b1d0329f603f282db01 |
| t0-primary.json | 7fed7649447a045d51463e6c1c60ce88c2711ab75ffd6facf7279767c88d6295 |
| t0-independent.json | d402defe2c6cc2577d493266414c9035f6a941dba6a1ad29c35e8f304e0a5e8c |
| haar.txt | 38cad7a7a185c49d8ec3fcdf1d709dd55e03ac70623ddc41d2a93f8af82af257 |
| haar-primary.json | 2656e4b6855e622642af9f2e91345b3b5cf91a2da845b9dd0c58217f9057358d |
| haar-independent.json | 3e163048e1fbb0660603bc45ff5bc90d68d8a671395540df0df57257ec5302ef |

## Not done / not checked

The GPU calibration used only beta=0. The physical Wilson runs at
beta>0, error bounds for the equilibrium outer law, and a mathematical
confidence interval for the expectation brackets remain outstanding.
The CPU validation fixture includes a finite beta=2 deterministic
mechanical check of the update/reset path. It is not an acquired
equilibrium Wilson dataset. The original NA1 registered classification
remains UNDECIDED.

## Resume here

A separate PI-registered Wilson experiment would require its own
run table, fixed tests, seeds, outer equilibrium and cost assessment,
and pre-data decision procedure. The prototype source and beta=0
calibration deliver the present instrument-only packet.
