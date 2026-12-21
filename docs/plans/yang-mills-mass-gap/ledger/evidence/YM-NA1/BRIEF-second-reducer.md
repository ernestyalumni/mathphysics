# YM-NA1: brief for the second, blind reducer

For an agent of another model family. You receive this brief and the data files, and nothing else.

## Rules

- Do not open `reduce.rs`, `registration.md`, the note `YM-NA1-su2-corner-gates.md`, the private run folder, the tracker thread of NA1 or any board or log that mentions NA1 before your reduction is committed. They contain the producer's code, predictions or results.
- Write your own program from this text (Rust, standard library only). Commit the program first, then its output, then a two-paragraph statement of the outcome. Only after that compare with the producer.
- If a definition below is ambiguous, state the reading you chose and why. Do not ask the producer.
- One CPU core at nice 19 and under 0.5 GB are enough. No GPU.

## Data

One text file per run. Lines are fields separated by single spaces.

- Header lines start with `# ` and hold pairs `name value`: `group` (su2 or u1), `beta`, `n` (block side), `window` (W), `side` (L), `configs` (N), `cubes` (C), `steps` (comma-separated list of flow levels), `tests` (always 6), `seed` and settings that you do not need. A line `# columns: ...` repeats the layout. The last line is `# END`; a file without it is incomplete and must be rejected.
- `O i p X...`: configuration i = 0, 1, ..., N - 1 in Markov-chain order; p is the average plaquette of the full lattice; then the observables X[level][k] with level slowest and k = 0, ..., 5, evaluated on the configuration.
- `Z i z0 z1 z2 z3 q tag X...`: the same observables after the links of one cube were redrawn from their conditional law; z is the corner of the cube relative to the window (each coordinate from 1 - n to W - 1), and q is the probability with which this z was drawn. `tag` is `full` (complete inner chain) or `half` (the same cube after half of the inner chain; present only in some runs). Each configuration has C cubes, drawn independently.

Use the `full` records everywhere except in the inner-chain check.

## Families and tests

J = W / n. For each level there are three families: `center` (k = 0), `broad` (k = 1) and `momentum` (k = 2, 3, 4, 5 pooled as four equivalent components). There are 4 levels, so 12 families.

For a function u of one observable, write u_i = u(X_i) and u_ic = u(X after redrawing cube c). Define

    V(u) = 4 * sample variance of u_i over the configurations used (divisor: number of configurations minus one)
    E(u) = 4 * n^-4 * average over the configurations and cubes used of (u_i - u_ic)^2 / (2 q_ic)

For the momentum family V and E are averaged over the four components.

- **Linear test:** u = X (any affine rescaling gives the same ratio when the four momentum components are each divided by their own standard deviation; do that for the momentum family, with the standard deviation taken from the training half). Its ratio is R = E / V.
- **Ramps:** u = clamp(1/2 + (X - m)/(2 w s), 0, 1), where m and s are the sample median and the sample standard deviation of that component on the training half, and w is 1, 1/2 or 1/4. For ramps with V > 1/2 define Omega = E / (V - 1/2).

## Sample splitting

The first N/2 configurations are half A and the last N/2 are half B. Do the following twice, with (training, evaluation) = (A, B) and (B, A).

1. *Linear:* choose the family with the smallest R on the training half. Compute ln R of that family on the evaluation half.
2. *Ramps:* among the 36 ramps, restricted to those with V >= 0.6 on the training half choose the one with the smallest Omega on the training half. Compute ln Omega of that ramp on the evaluation half (m and s stay those of the training half).
3. *Error:* delete-one-block jackknife on the evaluation half with 25 blocks of consecutive configurations (block of the i-th configuration of the half: floor(25 i / (N/2))).

The result of the run is the average of the two logarithms. Its error is the average of the two jackknife errors (added linearly, not in quadrature).

## What to report

1. For each run: J, ln R and its error, ln Omega and its error, the families and ramps chosen, and the upper limits exp(ln R + 3 error) and exp(ln Omega + 3 error).
2. For runs with the same group, beta and n, and for the pairs of windows with J_2 = 2 J_1: the exponent alpha = -(ln R(J_2) - ln R(J_1)) / ln 2 and its error, with the two run errors combined in quadrature.
3. The class of each such pair: FALLING if alpha - 3 error > 1, LEVEL if alpha + 3 error < 1, otherwise UNDECIDED.
4. Checks: (a) for every observable and run, the average over configurations of the sum over cubes of (X_ic - X_i)/q_ic, divided by its standard error; it should be compatible with zero, because a redrawn configuration has the same law. (b) For runs with `half` records, E(full) - E(half) for the linear tests, with a paired error, relative to E(full). (c) The integrated autocorrelation time of each observable.
5. Anything in the data that the definitions do not explain.
