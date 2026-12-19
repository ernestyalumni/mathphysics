# YM-N31A — Directed Wilson open-band and truncation controls

## Registration

Use the proposed formulas in YM-N31 on this branch. Primary directed arithmetic checks of the bulk scalar functions are needed before any numerical coefficient claim. Fix the following positive rational temporal couplings: 1/4, 1, 2, 23898/10000, 5/2, 3, 4, 8, 64. One-cube face graph radius is 8; two adjacent open cubes have Perron root in (11.1,11.2) with characteristic polynomial from N30. The candidate intervals for two-cube radius may be tightened by exact sign evaluation of its polynomial with bisection.

## Predictions and decisions before the runs

1. The full one-cube lowest quadratic gap response is positive at all nine registered temporal couplings.
2. The full two-cube lowest quadratic gap response is positive at t=23898/10000 and negative at t=4 and t=64. Test all points in the grid. If signs straddle between 2.5 and 3 or between 3 and 4, report the bracket; do not claim global uniqueness of a threshold from this grid.
3. Both fundamental-only transfer definitions have positive quadratic gap response at all nine points, including the full negative-shift points. Check each using a directed enclosure of the entire possible graph eigenvalue interval [0,24] or the analytic sign proof plus the directed endpoints.
4. At t=64 the full open two-cube coefficient divided by t lies within 0.01 of the rotor value computed from N30. Report the actual directed enclosure.
5. Evaluate the conservative s radius of (4) and a strict signed window at t=4 and at t=23898/10000. A small certified window is a valid finite-time result; unresolved signs must be retained.

Use a positive rational Bessel series, with a geometric remainder after a sufficiently large fixed term count, to compute bounds on x and w. Perform interval arithmetic with exact rational operations or outward-rounded integers; no FP rounding direction assumption. Tighten the graph root by a fixed bisection count before evaluating any t cases. Freeze the source before running, and have an independent model family reproduce the scalar enclosure and signs before reliance. Record the code, exact decisions, outward decimal bounds, and private raw output digests on the task branch. This is a short CPU calibration; no GPU required.

## Weekend CUDA follow-up

- Build a sparse finite-time transfer action from the signed N30A2 spin-network matrix and electric eigenvalues. Preserve every local intertwiner. First verify (2) and both (3) by differentiating the finite transfer to second order and comparing all Gram coefficients to analytic values.
- To implement exact spatial compression (as opposed to exponentiation after compression), for a retained electric cap J and polynomial degree d compute P_J M^r P_J in the larger intermediate basis with cap J+floor(r/2) for each r<=d. Each single insertion changes one face's four labels by one. A return path of r insertions from and back to labels<=J cannot exceed this cap. If energy filters are used, they must also retain every reachable intermediate vector. The exponential tail in operator norm is at most exp(F|s|)(F|s|)^(d+1)/(d+1)!, including omitted high powers. Use independent signed local recoupling checks and both GPU backends when allocated.
- For a full spectral enclosure beyond second order, write T in blocks P_J and Q. The electric norm on Q is bounded by a_(J+1) x^(2(J+1)): a label n>=J+1 forces the sum of other labels at its two endpoints to be at least 2n, and a_m<=x^m. Then ||Q T Q||<=exp(F|s|) a_(J+1) x^(2(J+1)). A trial eigenvalue above this bound permits a Schur upper-return correction using the actual computed P T Q norm or a directed bound. Eigenvalue lower bounds follow from the positive Ritz compression. Account for polynomial and local spin omissions separately and compare full vacuum and first band under the same t,s. The global norm estimate may fail well before isotropic s=t; if it fails, register the first missing complement bound and work on tighter local or energy-resolved excursions.
- Register actual coupling points, s values, error budgets, resource claims, predictions and the independent reducer before running. Start with one cube and two adjacent open cubes. Do not identify a finite-open-patch value with a periodic physical seed or a continuum result.
