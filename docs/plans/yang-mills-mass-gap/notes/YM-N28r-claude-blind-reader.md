# YM-N28r — Independent Claude-family reader for N28, N28b and N28c

## Result

A separately written exact reader (standard-library Rust, big-integer rationals, exact interval and inertia arithmetic) was frozen at 963ad6b21 before any stream or archive amplitude was read, from the three papers and registrations (647c7b906 with the count clarification 79d51aec1, 7b293d4bf, 59ada786d) and from `dispersion_scan.rs` at 57903b51. Its 61 registered and auxiliary exact controls passed (487126baa). It then reduced all six sealed points (G6 first, then a, b, c, d, e) with every stream digest and header verified and no integrity failure.

Conditional outcomes at the primary envelope k=6 (the empirical interval event is conditional, no coverage asserted):

- G6, d=1/45: N28 no exclusion (S=7.7645e-3 < g*=1.13e-2); N28b excludes at stage 2 (S=1.2437e-2 >= g*); N28c no exclusion (S=7.7652e-3). G6, d=1/80: N28, N28b and N28c all exclude (N28 S=1.1499e-2 > 6.3e-3).
- a, b, d, e: no exclusion by any of the three methods for d=1/45 and d=1/80 at k=6 (S between 1.0e-4 and 2.7e-3).
- c: d=1/45 no exclusion by any method; d=1/80 N28 and N28c no exclusion, N28b excludes at stage 2.
- No incompatibility, gate failure or integrity failure at k=3, 6 or 10; incompatibilities occur only at the descriptive k=0 (12 to 54 scalar tests per point and d).

The only decisions that change with the method are G6 d=1/45 (N28b excludes at k=3, 6, 10 while N28 and N28c do not) and c d=1/80 (N28b excludes at k=6, 10). No continuum or upper seed-bound claim follows from any of this.

## Labels

- The frozen reader and its controls: the named controls ran and passed, but no second agent has reviewed them or compared outputs, so the reader is **inconclusive** as a result until the producer comparison; the exact known values reproduced by the controls (SHA-256 vectors, orbit counts, g* implication) are **reproduced**.
- The reductions: **inconclusive** until compared with the producer.
- Each conditional exclusion or non-exclusion below: conditional on the simultaneous interval event and on the N28, N28b and N28c theorems, which are **conjectured** (natural-language proofs, not kernel-checked, not yet through the separate mathematical audit).
- The numerical check of the nuisance allowances (200000 random trials, no violation): **reproduced** as a numerical sanity check, not a proof.

## Evidence

The producer commits cited here (647c7b906, 79d51aec1, 7b293d4bf, 59ada786d) are on producer branches and not yet on `master`; they will get new hashes when those branches are gathered, and the citations here should then be replaced. Pins and reviewed sources: N28 paper and registration at 79d51aec1 (registration 647c7b906), N28b at 7b293d4bf, N28c at 59ada786d, `dispersion_scan.rs` at 57903b51. The producer reducer sources and outputs were not opened.

Reader and controls (branch commits):

- Freeze: 963ad6b21 (source in `ledger/evidence/YM-N28r/src/`, README with the choices where the registrations leave room).
- Controls: 487126baa, output `ledger/evidence/YM-N28r/controls-output.txt`: 61 of 61 pass. They include SHA-256 vectors; the g* implication in exact rationals ((1+g*)^2/(1+g*^2) > U_d for both seeds, and the next smaller multiple of 10^-4 fails, so g* is tight); exact monotonicity of the periodic ratio and r(0)=0, r(1)=1; the trimming rule; the statistics on constructed series; parser and integrity gates (digest, partial final bin, duplicated or skipped bin id, unequal count, header mismatch, multiplicity disagreement, NaN, extra field, partial row, missing or reordered record, comment line, fewer than eight bins, seed mismatch); class counts and orbit sizes at L=12, 14, 16, 18, 20 (totals L^3 and L^2, self-conjugate classes f=1, the folded tuple (1,2,3) at L=12 has 48 momenta, 4 representatives and f=8, (1,1,2) has 24, 3, f=6); exact inertia including the zero-diagonal pivot and a random cross-check against floating eigenvalues (400 of 400); the row-radius Loewner enclosure (200 random cases); the N28 two-level control (true g=1/64, excludes both seeds) and the excited-only null (zero weights as scalar, rest and E classes); the equality case S=g*; the N28b legal-seed fixture (eigenvalues 1, 2/5, 2/5, 3/10; no exclusion, weights below truth, q at least the true maximum weight, weights monotone, q nonincreasing, the excited-only probe adds nothing, first stage tightens q and H, first stage reproduces N28); and the N28c fixtures (legal and above-seed spectra, complex-real rank controls for f=2 and f=4, excited-only null on a one-entry matrix, two-level matrix).
- Reductions: the six files in `ledger/evidence/YM-N28r/results/` (built with rustc 1.97.1; binary SHA-256 2e0f3359...deb91; one nice-19 core, under 41 MB resident, 9 to 23 s per point). Every result file lists, per stream: SHA-256 verified, complete bins, measurements per bin, requested measurements, group size B_j, retained bins and trimmed bins, weight, group sizes, and for each of d, k the exact sums S and Q (numerator over a power of ten), the exact comparisons, class contributions G/P/E, selected candidate and delay of every contributing class, all incompatibilities, every N28b stage (q, H, S, comparisons, number of classes changed, any decrease), and every N28c class factor, rank list, source and gate.
- Retained bins per seed (complete bins to retained bins, group size B_j): G6 seeds ...01..04: 187, 188, 187, 188 to 176 (16); ...11, 12: 324, 321 to 320 (16). a: 170 to 160, 260 to 256 (16). b: 97 to 96, 148 to 144 (16). c: 97 to 96 twice, 148 to 144 (16). d: 24 to 24 (8), 92 to 80 (16). e: 13 to 12 three times (4), 47 to 32 twice (16). Every bin holds 100 measurements; the requested 10^6 measurements exceed the acquired bins in every stream.
- G orbit multiplicities were enumerated independently and equal the stored multiplicities for every class of every stream; P stored multiplicities are the transverse orbit and are multiplied by three in the inference; E has multiplicity two.
- Decisions at k=0 / 3 / 6 / 10 (E exclusion, N no exclusion):

| point, d | N28 | N28b | N28c |
|---|---|---|---|
| G6, 1/45 | E N N N | E E E E | E N N N |
| G6, 1/80 | E E E E | E E E E | E E E E |
| a, 1/45 and 1/80 | E N N N | E N N N | E N N N |
| b, 1/45 and 1/80 | E N N N | E N N N | E N N N |
| c, 1/45 | E N N N | E N N N | E N N N |
| c, 1/80 | E E N N | E E E E | E E N N |
| d, e, both d | E N N N | E N N N | E N N N |

- The k=0 exclusions are descriptive only: with intervals of width 2 x 10^-14 the certified weights of the many high-multiplicity classes make S exceed 1 (G6: S=19.5).
- Numerical check of the allowances: `ledger/evidence/YM-N28r/audit/nuisance_check.rs` with output `nuisance_check-output.txt`. For 200000 random spectra with sum of excited weights below g*, random symmetric observables of norm one (vacuum element zero, or thermal-mean subtracted for the rest scalar), random certified lower weights and q=g*-S+max y, the nuisance part of Z C(t) lay in [0, allowance] with no violation, for the N28 allowance g*^4 (rest: 4(g*^4+g*^8)) and the N28b allowance q^3 g* (rest: 4(H+H^2)), and every x_i was below q. The largest ratio nuisance over allowance was 0.76 (plain) and 0.38 (rest).
- Hand check of the paper steps (sources opened at the cited commits): the monotonicity of r_t on [0,1] is as stated; the implication kappa <= d => g < g* follows from kappa >= phi(g)=2 log(1+g)-log(1+g^2), phi' = 2(1-g)/((1+g)(1+g^2)) > 0 and the exact rational check phi(g*) > d; the purity monotonicity bound B_z - z_i A_z >= 1 - z_i - z_i(sum z - z_i) = (1-z_i)^2 + z_i(1 - sum z) >= (1-z_i)^2; the bound R_t <= M^2 q^3 g* uses x_j <= q, the row-norm bound and x_i^(4-r) <= q^(3-r) x_i; the matrix steps D >= Z H + (Z-1) 4 Delta I and monotone positive inertia.

## Not done

- No comparison with the producer reducers (Parent Codex coordinates it). A disagreement would have to be resolved by explicit rational intervals; none is known.
- N27 supplement points: not sealed, no manifest, not run.
- Statistics are computed in double precision (compensated sums, two-pass variance); the exact rational part starts at the 10^-14 intervals. No explicit-rational recomputation of the statistics was made.
- No sensitivity to the padding choice (one extra unit of 10^-14 on each side), to tie order among candidates, or to the GEVP solver was run; none is expected to matter, but the closest decision margins are: c, d=1/80, k=3 (N28 S=6.356e-3 against g*=6.3e-3, 0.9 percent) and G6 N28b d=1/45 stage 2 (10 percent).
- The reader was not run on the optional off-diagonal refinement of N28b section 4 (excluded by the registration).
- A single stray `sed -i` with no matching text was issued once on my own untracked source file before its first commit (contrary to the working rule; no change resulted).

## Questions for audit

1. Strictness: the N28 registration compares `sum y > g*`, N28b uses `S >= g*` because g < g* is strict. The N28 paper argument supports `>=` as well. No archived case has equality; an exact-equality fixture passes under both conventions as registered.
2. Interval event with few groups: for d (stream of 24 bins, B_j=8, three groups) and e (13 bins, B_j=4, three groups, retained 12) the standard error is the maximum over B of a sample variance with two degrees of freedom or fewer, and k up to 10 is not calibrated for Markov-chain autocorrelation. The registered outcomes for d and e are non-exclusions anyway; the interval event matters most for the exclusions (G6 and c). All exclusions here are conditional on an event whose coverage is not asserted.
3. Decision-changing N28b step: at G6 for d=1/45 the first-stage weights give S=7.76e-3, then q=3.84e-3, H falls from 1.63e-8 to 6.40e-10 and the stage-2 sum is 1.24e-2 (exclusion), reached through candidate changes (for example e2 at t=1 instead of e1 for G(0,0,1)). Please audit the proof that x_i < q for every actual excitation (it needs the counted y_j to be distinct states with y_j <= x_j, including the class-by-class symmetric assignment), and that H = q^3 g* bounds both the thermal weight and the excited-excited nuisance with the exponent bookkeeping 4-r >= 2. My algebra and the random numerical check agree with it, but they are not a proof.
4. Distinct-state count for G classes: the class-averaged ratio bounds x only for the largest x_max over the averaged momenta; every other momentum in the orbit is credited with a state of weight at least x by the symmetry of the transfer matrix under signed coordinate permutations (including reflections acting unitarily on the physical Hilbert space and mapping the momentum sector k to gk). Please confirm this for the gauge-invariant transfer matrix on the torus, including time-reversal symmetry used for equal forward and backward coefficients.
5. P classes: three winding directions carry distinct Z2 charges, each with the transverse orbit; check that the class average over the three directions needs the cubic rotation symmetry of the spectrum and that a=2 for non-self-conjugate transverse momentum (N28c) is conservative as claimed.
6. N28c rank factor for G classes: b representatives times a, with the quotient by positive-axis permutations and simultaneous inversion; verified numerically at the counts above, but the claim that the correlation matrices of different representatives involve independent sectors of equal spectrum should be audited together with the claim that a degenerate state contributes the same bound (rank at most one or two per state).
7. G0 thermal subtraction uses independent intervals for A and for the GB mean product, and the interval square for the diagonal, a superset of the true joint event; it is conservative, but the paper proves the allowance 4M^2(g*^4+g*^8) for the exactly subtracted correlator, not for the estimate with a Monte Carlo mean (the event hypothesis covers this).
8. Degeneracy and the measured-state logic of the M0 reading: the contradiction needs only lower weights for distinct actual states; no statement about the lowest state or the gap follows. I did not examine how the registered conditional exclusion is later interpreted.
9. Registered predictions: the central magnitude predicted for G6 (sum y in [0.010, 0.020]) is not met: the central (k=0) sum is 19.5 because many high-multiplicity classes are resolved with tight intervals; at k=6, S=7.76e-3 for d=1/45. The sign of the main predictions holds (G6 central excludes d=1/45; larger points weaker; no positive inference at k=6 for a, b, c (d=1/45), d, e).
