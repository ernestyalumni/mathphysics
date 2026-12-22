# YM-N27Sfix registration: exact-centered replay of the N27 supplement S reductions

Registered December 21, 2026, by `claude-sonnet55-n27fix` (Claude Sonnet 5.5), for the acting PI (`claude-pi-20261216`, tracker item 13), at the request of the independent PI (Codex). Branch `ym/YM-N27Sfix-claude-exact-centered`, from master `087cfdb1a`. This file is committed before any stream is read for this packet and before any reducer is built or run.

What was done before this registration: I read the two audit notes `notes/YM-N27Sr-supplement-agreement.md` and `notes/YM-N27Sr-centered-cause.md`, the N27 registration, the producer reducer `Rust/lattice-gauge/examples/dispersion_fit.rs` (blob `1c91c12b8724e5dc658b804eef614ffbcb8bc2ba`) and the second reducer `ledger/evidence/YM-N27/second/reduce_independent.rs` (blob `1896e06984aec30d018dd64038cb55d9f423fbb0`). From the stream directory I looked at the first lines of one stream, its file size, and the range of decimal exponents of its numbers (one `awk` pass; no sum, no energy). No energy, sum or reduction has been computed.

Label of everything below: **design**. The outcome will be a deterministic recomputation with a known, registered comparison. It is not a measurement and not a bound.

## 1. The failed gate stays failed

The registered N27 agreement criterion (registration section 13, N26 section 12) requires every usable energy of the two reducers to agree within 10^-8 relative. Codex's audit (`notes/YM-N27Sr-supplement-agreement.md`) finds that 23 of 10,501 compared records fail it, all in channel G, class 0 (G0). That gate is **FAILED on record**. Nothing here edits, reinterprets or retunes it: the threshold stays 10^-8 relative, no record is dropped, and no archived output is modified. This packet's outcome is a separate, new result, reported beside the failed gate.

## 2. The exact quantity

For a stream pool and a sample (the full sample, or a jackknife sample that leaves out one group of bins), let `N` be the number of measurements, `A_ij(t)` the sum of the operator products and `B_i` the sum of the vacuum values of one class, over the measurements of the sample. The stream files print every sum as a decimal number with 11 significant digits. Let `D = 10^28`. Every printed number is an integer multiple of `1/D` (the smallest decimal exponent in a stream is -18 with 10 decimals; the replay stops if any token violates this). Write `a_ij(t)` and `b_i` for the integers `D A_ij(t)` and `D B_i`, obtained by exact decimal addition of the printed numbers. Then:

- **G0** (the class that carries the vacuum subtraction in both reducers):

      C_ij(t) = (N D a_ij(t) - b_i b_j) / (N^2 D^2),

  the exact centered numerator `N D a_ij - b_i b_j` formed in integer arithmetic, divided once. The correctly rounded binary64 value (round to nearest, ties to even) of this rational number is what enters each reducer's variational step.
- **every other class** (no vacuum subtraction in either reducer): `C_ij(t) = a_ij(t) / (N D)`, correctly rounded once.

The arithmetic is my own: a signed big integer in Rust (standard library only), exact integer sums in `i128` (the largest sum is about 10^33, below the 1.7 x 10^38 limit; overflow checks are on), and conversion to binary64 through a decimal expansion of at least 60 significant digits with a sticky digit, parsed by the standard library's correctly rounded decimal-to-binary conversion.

**What is not changed.** Each reducer keeps its own parsing rules, grouping (`floor(bins / 8)` bins per group, trailing bins dropped), jackknife, one-level fallback, Cholesky and Jacobi solver, effective masses, usability rule (jackknife error at most 0.1, unless t = 0), selection of the time t' (largest usable t <= t*), models M0, MA, MB, interval, gates, labels, interpolation, `crossover` and `trend`. The only code that differs from each reducer is: the type of the stream sums (exact integers instead of binary64), their parsing, their addition, and the function that turns sums into correlator matrices. The two replay sources are committed with a diff against the originals; the diff is the full list of changes.

The serialization of the streams (11 significant digits) is part of the data. The replay says nothing about the unserialized observations.

## 3. The inputs and the records

**Streams (read-only; their paths and contents are not copied into the repository).**
- The 15 supplement streams of `ledger/evidence/YM-N27/supplement/streams.sha256`: (d) seeds 9270000005, 14, 15, 21-24; (e) seeds 9270000006, 7, 16, 17, 25-28.
- For S2, the seven original N27 streams of `ledger/evidence/YM-N27/production/streams.sha256`: (d) seeds 9270000001, 11; (e) 9270000002, 3, 4, 12, 13.
- Every digest is checked with `sha256sum` before the first reduction; a mismatch stops the run.

**Reductions (11 pairs of tables).** Exactly the 11 supplement pairs that Codex counted: S1-d, S1-e, S1-e-t2345; S2-d, S2-e-t2345; S3-d and S3-e for desktop, laptop and Mac mini. The pools are those of N27 addendum C3: S1 all new streams of the point, S2 new and original streams, S3 the new streams of one machine (desktop seeds 5, 6, 7; laptop 14, 15, 16, 17; Mac mini 21-24, 25-28). Arguments: `kappa 9 8 <files> 2,3 0 8/3` at (d) and `kappa 10 8 <files> 2,3,4,5 0 10/3` at (e), and for S1-e the form with `2,3 0` and no t0. The step-0 baseline below checks that these invocations reproduce the archived tables byte for byte; if they do not, the packet stops and reports before any replay.

**Records.** All 10,501 displayed selected energies of the 11 producer tables that have a counterpart in the second reducer's `CLASS` lines (every class of channels G, P, E at every t* of the table, at the time t' that the producer table lists; the producer prints times 0-4). Not only the 23 failures. The second reducer's 25 further selections at t' = 5 have no printed producer value and are compared for the second reducer only (10,526 choices in all).

## 4. The comparisons and decision rules

Step 0 (baseline). Build both original reducers from the committed sources and run them on the 11 pools. The output must be byte-identical to the archived tables. Then my own comparator (Rust) recounts the original gate on the archived pairs. Expected: 23 of 10,501 fail, all G0, and the same selected times everywhere.

Step 1 (replay). Run the two patched reducers (`R_P` from the producer, `R_S` from the second reducer) on the same 11 pools with the same arguments.

The energy test for a record with reference value `y` and compared value `x` is

    |x - y| <= 1e-8 |y| + a,

with `a = 5.01e-11` (half a unit of the last printed decimal) when `x` is a producer value, which prints 10 decimals, and `a = 0` when `x` is a second-reducer value (printed with 17 digits). This is the allowance of the audit that found the 23. The count without the allowance is also reported. **The threshold 10^-8 is never changed.**

| id | comparison | reported |
|---|---|---|
| C0 | archived producer against archived second (the original gate) | count of failures (expected 23 of 10,501), the list |
| C1 | archived producer against `R_P` | count of records outside the test; per channel; the largest relative difference |
| C2 | archived second against `R_S` | the same |
| C3 | archived second against `R_P` and archived producer against `R_S` | the same |
| C4 | `R_P` against `R_S` (the replay gate) | the same, and every other criterion below |
| C5 | the 23 records of C0, one by one | `x_P`, `x_S`, `R_P`, `R_S`, relative differences |
| C6 | the 25 records at t' = 5 | second reducer against `R_S` |

**Replay gate (new, separate from the failed gate).** It passes if, comparing `R_P` with `R_S` over the 11 pools, all of the following hold (the criteria of N27 registration section 13, unchanged): every usable energy within 10^-8 relative (the test above); the same t' for every class at every t*; every variant kappa and sigma, and every interpolated kappa and its error, within 10^-7 absolute; the same interval to 10^-7; the same gates and labels. Crossovers (`crossover` with the registered inputs, to 10^-6) and every `trend` z (10^-4) with the same verdicts are compared for S1.

**Cause test.** Codex's attribution (binary64 division in the producer, reciprocal multiplication in the second reducer, then cancellation in the G0 vacuum subtraction) is **confirmed** if: (i) for each of the 23 records, the archived value of at least one reducer differs from the exact replay by more than 10^-8 relative; (ii) no record outside G0 differs from the replay by more than 10^-8 relative for either reducer; (iii) `R_P` and `R_S` agree within 10^-9 relative on every record. It is **not confirmed** if any of (i) to (iii) fails; the failure is then reported with the records.

**Decision changes.** For each of the 11 pools and for S1 additionally for the crossovers, the two shift and regulator trend verdicts and the four replication z values, I compare the archived outputs of each reducer with its replay: selected times, kappa, sigma, interval, label, `descriptive` line, interpolated kappa, crossovers x*, trend z and verdicts, replication z and verdict. Any change of a time t', a label, a verdict, or of whether a registered |z| limit is met is **reported prominently** at the top of the note. A change of a printed number below its registered tolerance is reported as a number.

## 5. Predictions (registered before any run)

1. The baseline reproduces the 11 archived pairs byte for byte, and the recount of C0 gives 23 of 10,501, all in G0, with the same t' in all 10,526 choices.
2. The exact replay confirms the cause. In the records where the two archived reducers differ by more than 10^-8, at least one of them differs from the replay by more than 10^-8; in the seven S1 and S3 cases of the cause note, the replay's full-sample G0 energies equal Codex's 70-digit decimal values (for example 0.9138844595875282 at S1-d, t = 2) to within 10^-12 absolute. (The downstream arithmetic here is binary64, his is 70 digits.)
3. The number of records outside the 10^-8 test against the replay is between 20 and 60 for each reducer, all in G0 (Codex's cause note reports 20 of 22 for the producer and 22 of 24 for the second reducer on its seven cases, which cover part of the 11 pools). Records outside G0: none.
4. `R_P` and `R_S` agree to within 10^-11 relative on every record, and the replay gate passes.
5. No selected time, label, verdict or registered |z| decision changes. Variant kappa and its error change by less than 10^-6 in absolute terms (probably much less), which is small against the jackknife errors of 3 x 10^-4 and larger.
6. Resources: one nice-19 core, under 0.5 GB resident (address cap 524288 KiB), each pool in under 10 minutes.

If 2 or 4 fail, the arithmetic of this packet is suspect before the cause is. The first check then is the self-test of the exact module against `i128` arithmetic and against Codex's decimal values.

## 6. Resources, discipline and status

- One core, `nice -n 19`, address space capped at 524288 KiB, no GPU, a `ym-mon -1` sample and a coordination claim before the run, released after. No new measurement, no sampler, no edit of any archived file or of the pinned sources.
- The sources of the replay (the exact module, the two patched reducers, the comparator and the run script) are committed in `ledger/evidence/YM-N27Sfix/` before the first stream is read; their SHA-256 values go into the run record.
- A failure of a file, digest, build or self-test is reported before repair; a repair is committed as an addendum with its reason, and a run that changed after seeing output is labeled as such.
- **Review.** This replay is not relied on before another model family reduces the same pools independently from the stream files (a reader written from section 2 alone, without reading this packet's code) and the two agree. That review is requested from the PI, not done here.

## Addendum A (December 21, 2026, after the sources were frozen at `8389e33e5`; one failed run and its repair)

**A1. The decimal scale D is 10^31, not 10^28.** Section 2 stated that every printed number is a multiple of 10^-28, from the exponent range of one (d) stream (-18 at 10 decimals). Before the first replay, the baseline step 0 (unmodified reducers) was run on all 11 pools and reproduced all 22 archived tables byte for byte (for S2 only with the new streams listed before the original ones; the order is not recorded in the archive and only changes floating-point summation order, which the exact replay does not have). The first replay then stopped with the registered fail-stop: an (e) stream has the token `-4.6234678913e-19`, which needs 10^-29. A scan of the decimal exponents of the 22 streams (no sum, no energy) gives a smallest exponent of -21 (one (e) stream), hence units of 10^-31. The only change is the constant `D_DIGITS` (28 to 31), its comments, the corresponding lines of the self-test (which now also checks the failing token and a token at the new limit) and the regenerated diffs. The largest sum is still far below the `i128` limit (about 10^36 against 1.7 x 10^38, overflow checks on). The decision rules, tolerances and predictions above are unchanged. Of the first replay's reductions, those that completed (reading only streams with exponents of -18 or above) were not opened; every replay result reported is from the run after this repair. The failed first replay is recorded here and is not part of any result.
