# Brief: an independent reducer for the YM-N22 lattice measurement (G6). Revised at registration, December 18, 2026

You are the second, independent implementation of the data reduction for a registered lattice gauge theory measurement: pure SU(2) Wilson theory, N08 cell G6, box 6 x 12^3, β = 2.3235. Another model family wrote the producer's reducer. Write yours only from the documents in your working directory:
- `registration.md` (governs where the documents differ);
- `YM-N22-longer-seed-design.md`;
- `format-extension.md`;
- `N20-format.md` (the N20v1 record layout);
- `N20-design.md` (the N20 definitions of the marginals, score, fit and gates, inherited by N22);
- this brief.

## Rules

1. Read only the files in your working directory. Do not open, list or search any other path. No web access.
2. Write files only in your working directory.
3. One Rust file, `reduce_independent.rs`, standard library only, compiled with `rustc -O --edition 2021 -o reduce_independent reduce_independent.rs`. Read each `.zst` input by spawning `zstd -dc FILE` and reading its standard output.
4. You will never see real data. Test the parser and the statistics on small synthetic files you generate yourself, with the exact header and record layout. Delete large test files when you are done.

## Stream identity (from the registration)

- *Seeds.* Seed = 6240000000 + 10^5 c + 1000 s + j; c = 1 interacting (β = 2.3235), c = 0 Haar (β = 0).
- *Files.* `s{s}-n6-c{c}-j{jjj}.zst`.
- *Starts.* Hot if floor(j/2) is even, otherwise cold.
- *Header.* `N20v1 n=6 beta=<2.3235|0> seed=<seed> start=<hot|cold> warm=<w> draws=<d> stride=<t>`, with the stage lengths of the registration table.
- *Production lengths.* warm = max(4096, 32B), draws = max(1024, 16B).

## Modes to implement

- `marginal RAW c` (stage 1; c = 1 for 1a, c = 0 for 1b). Compute m, u and v_s as defined in N20-design.md for the marginals and print `m`, `u`, `vs` with 17 significant digits. These definitions are the mean of the neutral-block values and the median of the absolute winding sums over chains 0-3, and u from the cross covariances of the pairs (4,5) and (6,7). Your values will be compared with the producer's committed files; any difference beyond 1e-12 relative stops the measurement.
- `fit RAW MARGINAL_C1_FILE` (stage 2). Evaluate the whole score grid of the registration and print the chosen joint and winding scores with their mean affinities. Use the stated order and tie rule: sign before clipped, a ascending, b ascending, first within 1e-12 of the minimum; the winding comparator has b = 0. A different choice from the producer stops the measurement.
- `pilot RAW MARGINAL_C1_FILE FIT_FILE` (stage 3). Print `B = <value>` and `ELIGIBLE` or `NOT ELIGIBLE`, applying the window rule exactly as the registration states it: a first nonpositive Γ at lags (127, 128) closes the series.
- `full RAW B MARGINAL_C1_FILE MARGINAL_C0_FILE FIT_FILE` (stages 4 and 5).
  - Run the Haar null (Haar marginals), the production and product null (interacting marginals), and the hot-cold test with plain pair-level SEs, as the registration states.
  - Print every gate with its numbers, and the joint mean W, SE and interval (mean ± 3.8 SE).
  - Print the winding comparator and the paired difference as descriptive output.
  - End with exactly one line: `classification: primary 1/45: <LABEL>; descriptive 1/80: <LABEL>`, where LABEL is one of EXCLUDES, WITNESS_ABOVE, INCONCLUSIVE_INTERVAL, INCONCLUSIVE_GATES or TRIVIAL.

The marginal and fit files you read in `pilot` and `full` have the producer's format: a header line `N22 marginal n=6 c=<c>` followed by lines `m <v>`, `u <v>`, `vs <v>`; and `N22 fit n=6` followed by `joint <form> <a> <b> <w>` and `winding <form> <a> <b> <w>`.

**Input checks.** Check the exact header, the record count, the update counters, that all fields are finite, and that blocks have absolute value at most 1.000001. Abort clearly on any violation. Read production chains four at a time.

## Deliverables

- `reduce_independent.rs`, which compiles without errors.
- `NOTES.md`, listing every interpretive choice and every ambiguity you found in the documents.

When the reducer compiles and passes your synthetic tests, stop. It will be committed unchanged before stage 3 is acquired, and run by others on the sealed data.
