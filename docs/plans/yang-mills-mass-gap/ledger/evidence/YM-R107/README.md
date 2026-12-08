# Evidence for YM-R107 and YM-R107b

Notes: [notes/YM-R107-twisted-tube-seed.md](../../../notes/YM-R107-twisted-tube-seed.md) and [notes/YM-R107b-seed-implies-tube-area-law.md](../../../notes/YM-R107b-seed-implies-tube-area-law.md). Everything here was run on the Mac mini (M4 Pro) on December 8, 2026, on the branch that adds `Rust/lattice-gauge/examples/twisted_tube.rs`. Monte Carlo values are exploratory statistics, never bounds.

## Files

| File | Content |
|---|---|
| `TwoDirection.lean`, `TwoDirection.check.txt` | Lean 4.35.0 proof of the abstract Proposition 4 and Theorem 7 (a), and the transcript of its check (commands, versions, compiler output, axioms, statement comparison) |
| `TwoDirectionAt.lean`, `TwoDirectionAt.check.txt` | YM-R107b: the same file with `YMR107.area_law_at` (floor at one box, no smallness assumed for the second function) and `YMR107.area_law_seed` added; transcript with the strict gate, the challenge file and the manifest |
| `seed_constants_interval.py`, `seed_constants_interval.report.txt` | YM-R107b: certified constants ($c(\frac1{45})\ge4.47$, $c(\frac1{19})\ge3.57$ and the others) |
| `twod_exact_check.py`, `twod_exact_check.report.txt` | YM-R107b: exact check of Theorem 1 on two-dimensional $SU(2)$ lattice gauge theory, 45 cases at 200 digits; the theorem is sharp there up to the term $\frac{17}{25}\kappa$ |
| `kappa_gauss.py` | $\kappa_G$ and the lowest frequencies in double precision |
| `kappa_gauss_interval.py`, `kappa_gauss_interval.report.txt` | enclosures of $\kappa_G$ by interval arithmetic (mpmath `iv`, 60 digits) |
| `jobs_ti_n2.txt`, `ti_n2.lines.txt`, `ti_reduce.py`, `ti_n2.reduced.txt` | thermodynamic integration on the boxes $(2,4;2,2)$ and $(4,4;2,2)$: job list, raw lines, reducer, result |
| `jobs_corr.txt`, `corr-hot.report.txt` | correlations, hot starts, 18 runs |
| `jobs_corr2.txt`, `corr-ordered.report.txt` | correlations, starts from the twist-eating connection, 8 runs |

## Commands

    # Lean (offline container of the lean-proof tool; Docker must be running)
    claw-lean-container --input-dir <directory holding a copy of TwoDirection.lean> check TwoDirection.lean

    claw-lean check --manifest <directory>/manifest.json --output <new report directory>   # strict gate; manifest and challenge are in TwoDirectionAt.check.txt

    # numbers
    uv run --with mpmath python3 seed_constants_interval.py
    uv run --with mpmath python3 twod_exact_check.py
    python3 kappa_gauss.py
    uv run --with mpmath python kappa_gauss_interval.py

    # Monte Carlo (from Rust/lattice-gauge, with an external target directory)
    export CARGO_TARGET_DIR=/tmp/mathphysics-rust-target
    cargo build --release --offline --example twisted_tube
    xargs -P 8 -L 1 $CARGO_TARGET_DIR/release/examples/twisted_tube < jobs_ti_n2.txt > ti_n2.lines.txt
    python3 ti_reduce.py ti_n2.lines.txt 2,4,2,2 4,4,2,2 4.19928849799471
    xargs -P 8 -L 1 $CARGO_TARGET_DIR/release/examples/twisted_tube < jobs_corr.txt  > corr-hot.report.txt
    xargs -P 8 -L 1 $CARGO_TARGET_DIR/release/examples/twisted_tube < jobs_corr2.txt > corr-ordered.report.txt

Each job is one process with one thread and the seed is in the job line. A rerun on the same machine reproduces the lines exactly; on another architecture the chains differ in the last digits and then diverge (seen on December 8 when the chains of YM-G03c, made on x86-64 Linux, were rerun on this arm64 machine), so across platforms a rerun is an independent realization. The integration took 15 minutes on 8 cores, each correlation set under 4 minutes.

## What was read

1. `ti_n2.reduced.txt`: the unprojected cost at $\beta=12$ is $4.880\pm0.016$ and its two-point extrapolation $4.900$; Theorem 8 predicts $\log2+\kappa_G=4.89244$.
2. `corr-ordered.report.txt`: effective mass of the small-direction Polyakov loop, $\ell=2$: $1.3145(10)$, $1.3119(8)$, $1.3052(12)$, $1.2917(10)$, $1.2826(9)$ at $\beta=64,32,16,8,6$; prediction $1.3170$ at $\beta=\infty$. $\ell=4$ at $\beta=64$: $0.764(10)$ at time distance 3, prediction $0.7478$.
3. `corr-hot.report.txt`: the same mass for $\beta$ down to $1.4$ (hot starts). The lines for $\ell=2$ at $\beta=16$ and $32$ are invalid: the energy correlation (`EE`) does not decay, a frozen defect; they are kept as the record of that failure.

The raw files are named `.txt` because the repository ignores `*.out`.

## Not done

No independent implementation; the update is the crate's. No run at $\ell=1$ (a link that is a loop is not linear in the action, so the heat bath does not apply). The flux-resolved costs themselves were not measured, only the unprojected one, which contains them through the constant $\log2$. Autocorrelation was estimated by the crate's `tau_int` and binned jackknife with 40 bins; no further error analysis.
