# YM-N14r replay receipt

The independent [review](../../../notes/YM-N14r-codex-review.md) gives the numerical tables and interprets the checks. `replay.rs` is a standalone Rust oracle. The author scripts and their expected text are the unmodified files at `4312b04`. Only the reviewer source and this receipt belong in this directory.

## Exact replay

Run from the review worktree root with Bash. Set `out` to the review's external output directory and `ym_python` to the supplied interpreter in the main repository's existing virtual environment. The private run saved those assignments in `replay.env`. The production of the three transcripts was sequential, on one allowed CPU at nice 19. The interpreter was Python 3.13.3 with NumPy 2.4.4. The compiler was rustc 1.97.1. No package installation is needed.

```bash
set -eu
: "${out:?set the external review output directory}"
: "${ym_python:?set the existing virtual environment interpreter}"
src=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N14
ev=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N14r
mkdir -p "$out/target"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export CUDA_VISIBLE_DEVICES=''

nice -n 19 taskset -c 0 "$ym_python" -c 'import sys,numpy; print(sys.version.split()[0], numpy.__version__)'
nice -n 19 taskset -c 0 "$ym_python" "$src/band_model.py" > "$out/band_model.txt"
cmp "$src/band_model.report.txt" "$out/band_model.txt"
nice -n 19 taskset -c 0 "$ym_python" "$src/ritz_lower_sum_check.py" > "$out/ritz_lower_sum_check.txt"
cmp "$src/ritz_lower_sum_check.report.txt" "$out/ritz_lower_sum_check.txt"

nice -n 19 taskset -c 0 rustc -O -C codegen-units=1 -C link-arg=-Wl,--threads=1 "$ev/replay.rs" -o "$out/target/replay"
nice -n 19 taskset -c 0 "$out/target/replay" > "$out/rust-replay.txt"
sha256sum "$out/band_model.txt" "$out/ritz_lower_sum_check.txt" "$out/rust-replay.txt"
```

Both `cmp` commands returned zero. The Rust oracle enumerates symmetry orbits, checks their full multiplicities against $(2n)^3$, evaluates two energy dispersions and the two historical cost definitions, and propagates errors to the proposed decision. It also evaluates the F6 equivalence gate, the slow-mode example, and a connected periodic correlator with exact unit energy gap.

| Private transcript | SHA-256 |
|---|---|
| `band_model.txt` | `a038c90227f341ac3819dd3a003a5d05933f6727545c715ef89458eac208322b` |
| `ritz_lower_sum_check.txt` | `0d9c63199c7819c641ac39ad1674b5fef20e3c3a0b3d46415749f3ce9f58ba69` |
| `rust-replay.txt` | `cdccfd644118e7344b59fa2a2bb0e3097c83a6681c56b7c9cbba028e727eca4b` |

## Source checks

The four historical scalar and line masses are in `notes/YM-N06-spectral-seed.md` lines 97–102. Its table lines 131–134 uses the statistic implemented in `ledger/evidence/YM-N06/analyze2.py` lines 63–69. The matching reference values are in `ledger/evidence/YM-N06/crossings.txt` lines 9–10 and 13–14. The empirical dispersion comparators are in `ledger/evidence/YM-N07/reduction.txt` tables 1–2. YM-N09 supplies the one-axis F6 target in `notes/YM-N09-twist-ratios.md` lines 111–123. Paths in this paragraph are relative to the program directory.

N13 was read via `git show` without switching worktrees. Set `n13_source` to the local N13 stage-1 revision in the private environment file. The immutable design blob is `8710b06ec807a272ea72bbe5ed3280e3765aeaec`; the stage-1 note blob is `b10f1c2338f837e05d7e95abfcd62e6e99d062f4`. The stage-1 note reports only the one-plane reading.

```bash
plan=docs/plans/yang-mills-mass-gap
git show "$n13_source:$plan/ledger/evidence/YM-N13/design.md"
git show "$n13_source:$plan/notes/YM-N13-three-ratios.md"
git rev-parse "$n13_source:$plan/ledger/evidence/YM-N13/design.md" "$n13_source:$plan/notes/YM-N13-three-ratios.md"
```

The same contents can be read directly with `git cat-file blob` and the corresponding blob ID. The H8 interpolation uses the scale in `ledger/evidence/YM-N08/design.md` line 5. All operating probabilities in the review are conditional calculations from stated inputs, independent of any unreported N13 result.
