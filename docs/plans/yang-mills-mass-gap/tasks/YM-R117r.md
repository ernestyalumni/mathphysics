# YM-R117r — Independent review of the finite-center tube bounds

Review the finite-volume mathematics of YM-R117 at `f7de748`. Recover the
sector traces and twists from the Wilson plaquette weight, audit the rectangle
and dyadic inequalities against YM-R107b and the declarations of
`TwoDirectionAt.lean`, and determine the scope of the signed counterexample.
Derive the fundamental Wilson-loop estimate and identify the hypotheses needed
for the wide-torus induction of YM-R118.

The evidence consists of a byte comparison with the original Rust transcript
and an independent exact finite gauge theory with three flux sectors. The
review uses one CPU core. A Lean build, a proof of the four-dimensional seed,
and a continuum limit are outside this packet.

The review is in `notes/YM-R117r-codex-review.md`. The exact commands are in
`ledger/evidence/YM-R117r/README.md`, relative to the program directory.

## Disposition

Accept with corrections. Restrict both bounds to nonzero charges, use the
two-sector floor for their sum, and state the extra Wilson inputs. The review
gives a conditional wide-torus inequality on paper by controlling every
twist and averaging the deficits. The original transcript matched byte for
byte. The independent gauge oracle and the rational bounds for one induction
step passed.
