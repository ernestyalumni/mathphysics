# Brief: an independent reducer for the YM-N20b lattice measurement

You are the second, independent implementation of the data reduction for a registered lattice gauge theory measurement (pure SU(2) Wilson theory, box 6 x 12^3, beta = 2.3898). Another model family wrote the producer's reducer. Your reducer must be written **only** from the documents in this directory, so that the two implementations are independent.

## Rules

1. Read only the files in this directory: `n20-design.md`, `n20-format.md`, `n20b-design.md`, `n20b-registration.md`, `fit-n6.txt`, `marginal-n6-c0.txt`, `marginal-n6-c1.txt`, and this brief.
2. Do not open, list or search any other path on this machine. In particular, read no file named `reduce*.rs` anywhere, no repository, and no data folder. No web access.
3. Write files only in this directory.
4. Language: one Rust file, `reduce_grok.rs`. Use the standard library only, compiled with `rustc -O --edition 2021 -o reduce_grok reduce_grok.rs`. Read each input by spawning `zstd -dc FILE` and reading its standard output.

## What to implement

The registration's section "Operational definitions" is the specification. Where it and the designs differ, the registration governs.

- `reduce_grok RAW_DIR pilot`: read stage 3 (8 chains), compute every series' integrated autocorrelation time with the registered window rule, and print a line containing `B = <value>` and `ELIGIBLE` or `NOT ELIGIBLE`.
- `reduce_grok RAW_DIR full B`: run three parts.
  - the Haar null, from stage 4 (16 chains, 8 pairs, block 8, Haar constants);
  - the production estimate, from stage 5 (384 chains, 192 pairs, block B, interacting constants);
  - the product null and the hot–cold contrasts.

  Print every gate with its numbers. Print the joint mean W, its SE and the interval mean ± 3.8 SE, the comparator and the paired difference (descriptive), and finally a line
  `classification: primary 1/45: <EXCLUDES | ABOVE | INCONCLUSIVE (interval overlaps) | INCONCLUSIVE (gates)>; descriptive 1/80: <same choices>`.
- `reduce_grok RAW_DIR n20 B`: the same computation on N20's older file layout, for validation, with three differences.
  - file names use two-digit chain numbers, `s{s}-n6-c{c}-j{jj}.zst`;
  - seeds are `6202600000 + 1000000*6 + 100000*c + 1000*s + j`;
  - stage 5 has 32 chains.

  Run its pilot step first, then the full step.

**Input checks.** Validate every input as the registration and format require: the exact header, the record count, the update counters, finite values, and block values of absolute value at most 1.000001. Abort with a clear message on any violation.

**Memory.** Read production chains four at a time (one quadruple), so memory stays small. A chain has 1024 records of 1804 bytes.

## Testing

You have no access to real data and must not look for any. Test your parser and statistics on small synthetic files that you generate yourself in this directory, with the exact header and record layout. For example, write a separate small Rust generator, and remove large test files when done.

## Deliverables (all in this directory)

- `reduce_grok.rs` (final; it compiles without errors).
- `NOTES.md`: a short list of every interpretive choice you made, and of anything in the documents you found ambiguous.

Do not run anything that needs a GPU or network. When `reduce_grok.rs` compiles and passes your synthetic tests, stop.
