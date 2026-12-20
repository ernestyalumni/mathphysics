# YM-N28r: independent reader for N28, N28b and N28c

A separately written reducer (Claude family) for the conditional vacuum-weight tests of
`notes/YM-N28-conditional-vacuum-weights.md`, `notes/YM-N28b-iterative-vacuum-weights.md` and
`notes/YM-N28c-matrix-vacuum-weights.md`. It was written from those papers, their registrations
(`ledger/evidence/YM-N28*/registration.md`) and the source of `dispersion_scan` at 57903b51 only. The
author had not seen any producer reducer, producer output, control output or absolute amplitude when the
source was frozen.

Standard library only. Build and run, from `src/`:

    rustc -O --edition 2021 -o n28r main.rs
    ./n28r controls                          # the registered exact synthetic controls and parser gates
    ./n28r selftest-reduce 12 24 out.txt     # plumbing and timing on synthetic, physically shaped streams
    ./n28r reduce <manifest.json> <out.txt>  # one sealed point; manifest lists L, T, beta, seeds, SHA-256

Files: `src/num.rs` (big integers, exact rationals and intervals, SHA-256, a small JSON reader),
`src/data.rs` (class enumeration, orbit factors, the integrity-checking stream reader, pooled statistics,
GEVP direction), `src/n28.rs` (N28, N28b and N28c on exact interval data, exact inertia),
`src/controls.rs` (controls), `src/main.rs` (reduction driver and report).

Choices where the registrations leave room (each is a possible source of an immaterial difference):

1. The interval around each mean is `[floor(10^14 (mean - k SE)) - 1, ceil(10^14 (mean + k SE)) + 1]` in
   units of `10^-14`: one unit of extra padding on each side.
2. Candidates are tried in the order unit vectors e0..e3, then the GEVP vector; delays t = 0..3 within a
   candidate; a later candidate replaces the retained one only if it is strictly larger.
3. In N28, the sum comparison is strict (`S > g*`), as registered; N28b uses `S >= g*`, as registered.
4. A stream must contain the records of every bin in the emission order of `dispersion_scan` (G classes in
   header order, P classes, E if declared, GB); any other order is an integrity failure.
5. In N28c the matrices are real symmetric 4 by 4; all inertia computations are exact (fraction-free
   congruence on integer matrices).
