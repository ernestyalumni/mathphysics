# Brief: an independent reducer for the YM-N22 lattice measurement (G6)

You are the second, independent implementation of the data reduction for a
registered lattice gauge theory measurement: pure SU(2) Wilson theory, N08 cell
G6, box $6\times 12^3$, $\beta=2.3235$ (nominal $L\sqrt{\sigma}\simeq 2.05$).
Another model family wrote the producer's reducer. Your reducer must be written
**only** from the documents placed beside this brief, so that the two
implementations are independent.

**Timing.** This brief is prepared before registration. Do **not** begin the
independent reducer until the registration packet is committed and a sealed
working directory is handed to you with copies of the allowed documents only.
Until then, treat this file as a draft of the commission.

## Rules

1. Read only the files in the sealed working directory handed to you (expected
   names: design note, registration, format-extension, N20 record-layout
   excerpt, committed G6 marginal and fit files, and this brief). Exact file
   names are fixed when the directory is sealed.
2. Do not open, list or search any other path on this machine. In particular,
   read no file named `reduce*.rs` anywhere, no repository tree, and no raw
   data folder. No web access.
3. Write files only in that sealed directory.
4. Language: one Rust file, `reduce_independent.rs`. Use the standard library
   only, compiled with
   `rustc -O --edition 2021 -o reduce_independent reduce_independent.rs`.
   Read each input by spawning `zstd -dc FILE` and reading its standard output.

## Cell and schedule (from the registration)

- Header layout remains `N20v1` (same record bytes as N20); allowed couplings
  for this packet are documented in `format-extension.md`.
- Seed $=6240000000+10^5 c+1000 s+j$ ($c=1$ interacting, $0$ Haar).
- Files `s{s}-n6-c{c}-j{jjj}.zst` with three-digit $j$.
- Stages: interacting marginals (s=1), score fit (s=2), pilot (s=3, 8 chains),
  Haar null (s=4, 16 chains), held-out production (s=5, **384** chains /
  **192** pairs). Pilot eligibility and $B\le 64$ as in N20b.
- Primary threshold $1/45$; $1/80$ descriptive only.

## What to implement

The registration's operational definitions (pair statistics, score, window,
pilot, estimates, nulls, hot–cold, precision gate) are the specification.
Where the registration and the design note differ, the registration governs.

- `reduce_independent RAW_DIR pilot`: stage 3; print `B = <value>` and
  `ELIGIBLE` or `NOT ELIGIBLE`.
- `reduce_independent RAW_DIR full B`: Haar null (stage 4, Haar constants),
  production (stage 5, G6 interacting constants), product null and hot–cold.
  Print every gate with numbers; joint mean $W$, SE, interval mean $\pm 3.8\,\mathrm{SE}$;
  winding comparator and paired difference (descriptive); finally
  `classification: primary 1/45: <...>; descriptive 1/80: <...>` with the same
  four labels as N20b (`EXCLUDES` / `ABOVE` / `INCONCLUSIVE (interval overlaps)` /
  `INCONCLUSIVE (gates)`).

Use the **committed G6** marginal and fit files supplied in the sealed
directory. Do not hard-code N20's $\beta=2.3898$ interacting constants.

**Input checks.** Exact header, record count, update counters, finite fields,
blocks with absolute value at most $1.000001$. Abort clearly on any violation.

**Memory.** Read production chains four at a time (one quadruple).

## Testing

You have no access to real data and must not look for any. Test the parser and
statistics on small synthetic files that you generate yourself in the sealed
directory, with the exact header and record layout. Remove large test files
when done.

## Deliverables (all in the sealed directory)

- `reduce_independent.rs` (compiles without errors).
- `NOTES.md`: every interpretive choice and any ambiguity in the documents.

Commit your classification **before** any comparison with the producer.
Do not run anything that needs a GPU or network. When the reducer compiles and
passes your synthetic tests, stop.
