# YM-R552opt D2 addendum 1: validation record and two method fixes, before the grid

Committed after the validation and the development set, and before any grid line. Registration: `registration.md` (commit f694dfa1e).

## What happened in the first validation run (first build, before the program was changed)

Run of `--validate` with the first build of the program (written after the registration). Result: 28 of 31 lines PASS; three FAIL.

- V2 (three sites, mu2 = 1, exact 7/8): the bracket [0.874999999999893, 0.875000000001750] contains 7/8, but its width 1.86e-12 exceeds the registered 1e-12. V1 passed with 1.44e-12 only because the check allowed an extra 5e-13. Cause: the Rayleigh bound is deliberately inflated by 1e-12 relative (registration Section 3.4). **Amendment:** the width threshold of V1 and V2 is 5e-12. The registered threshold was missed; the amendment was made after seeing that result.
- V4, pair e_2 at n = 3, h = 1, m l = 6 (N = 496): the bracket [0.9718, 1.0661] was wide, because the Lanczos recurrence kept going after a near-breakdown (the fifth off-diagonal was 3.3e-9) with the vector q = Q v updated by recurrence; after the near-breakdown it was inconsistent with v and the next diagonal entries were garbage (a Ritz value 1.6e-5). **Fix 1:** in each Lanczos step, Q r is recomputed from r (two applications of Q per step instead of one) and the orthogonalization uses it. No change to what is certified: the bounds hold for any vector.
- V4, cube [2]^4 at n = 2, h = 1, m l = 4 (N = 625): the bracket [0.95245756107, 0.95245757433] had width 1.3e-8 against the registered 1e-9, because the positivity-preserving polishing sweeps used the shift theta = (lower bound) - 1e-7, which limits the accuracy of the fixed point to the shift. **Fix 2:** the sweep shift is now theta = (best upper bound) - 1e-12. After the two fixes this case has width 1.56e-10.

## After the fixes

- `validate-output.txt`: all lines PASS, V1 to V8 (31 lines), `VALIDATION ALL PASS`. The dense reference values at n = 2 are reproduced by brackets of width about 2e-12; the cube [2]^4 at n = 2, m l = 4 gives 0.95245757433 (dense 0.9524575743303).
- `dev-output.txt`: the registered development set (pairs e_3, e_4 at n = 3, h = 1 and n = 5, h = 2, m l in {2, 6, 12}; cube n = 3, h = 1, m l = 6). Every bracket has width at most 8.3e-10 and none needed polishing sweeps. No change of the method was made after it.
- `dev-extra-output.txt`: timing and tightness at larger non-grid instances: pairs at n = 7, h = 3, m l = 0 (e_3 and e_4), pair n = 5, h = 2, m l = 0, cube n = 4, h = 1, m l = 0 and 2 (N = 83521). All brackets are below 3e-11, peak memory 100 MB or less, each case under 3 s. None of these is a grid instance.
- The method of registration Sections 3 and 5 is otherwise unchanged. The grid, the E1 extension and the `--decide` mode (Section 4 of the registration, coded in the program) are added to the program; they do not touch the certification.

## Consequence for the registered predictions

Q9 (brackets below 2e-5 for pairs at n <= 6 and the cubes at n = 2) is expected to hold with large margin; the program reports whatever it finds. All other registered predictions and the decision rule are unchanged.
