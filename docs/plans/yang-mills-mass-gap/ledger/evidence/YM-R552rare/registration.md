# YM-R552rare registration: pinned gates at rare pins, in solvable one-dimensional chains

Registered by `claude-opus55-r552rare` (Claude Opus 5.5) on December 21, 2026, before the program exists or runs. The runs test formulas on explicit models. They are not evidence about the Wilson, induced or native law.

## Conventions

One coordinate (Euclidean time), real field phi, density exp(-integral [phi'^2/2 + V(phi)]). Lattice form with mesh a: weights exp(-(x-x')^2/(2a) - a (V(x)+V(x'))/2). Blocks V_i = [i l, (i + 3/2) l). The patch with r = 2 is D = [0, 5l/2], pinned at both ends by y = (y_0, y_1). By the Markov property its gate is 1 - rho(y), with rho(y) the maximal correlation of phi(l) and phi(3l/2) under the pinned law.

Models: G, V = phi^2/2; A, V = phi^4; A2, V = (phi^2 - 2)^2; B, V = |phi|; C, V = |phi| (2 - cos(2 pi phi)). In every model V tends to infinity, so the transfer operator has a spectral gap.

## Run R1: angles as functions of the pins

Transfer matrices on a grid in phi, l in {1, 2, 3}, two meshes a for each model.

- *Free value.* For V = 0 (or linear V) rho = [s s' / ((s + h)(s' + h))]^(1/2) with s = s' = l and h = l/2, that is 2/3 for every l.

Predictions:

1. G: rho does not depend on the pins (spread below 1e-6) and agrees with the Gaussian formula.
2. A and A2: rho(y, y) saturates as y grows (change below 0.01 from y = 10 to y = 20), and the supremum over the scanned pins decreases with l.
3. B: rho(y, y) tends to 2/3 for every l; within 0.005 once y >= L^2/8 + 3 L^(1/2), L = 5l/2.
4. C: the maximum of rho(y, y) over y in [k + 0.3, k + 0.7] tends to 1 as k grows, for every l; above 0.99 at k = 100.

## Run R2: the repaired gate on a finite chain

Nearest-neighbor chain with states 0, +, -, * (the state * at both ends of a patch makes the interior bistable), blocks V_j = {j, j+1}, patch D = {0, 1, 2}, pins at -1 and 3, bad event "pin = *", kill blocks V_{-1} and V_2. For every choice of the outer states s_{-2}, s_4, on the 4^5 = 1024 functions of the five sites -1, ..., 3:

- g: least pinned gate over pins different from *; g_worst: pinned gate at (*, *);
- tau: the largest two-replica conditional probability of a bad pin;
- the largest value of V_b(u) / RHS(u), where V_b(u) = E Var(u | exterior of D) and RHS is the right side of the repaired inequality.

Prediction 5: the largest ratio is at most 1 for every outer pair, while V_b(u) divided by the energies of the two interior blocks alone reaches 1/g_worst.

## Run R3: constants

- Effective gate and admissible total bad probability at side 16, from the constants of YM-R552star Theorem 4.1.
- Largest topological charge of the centered half instanton in a cube of side 3/2 inside the ball of radius (r + 1/2)/2, r = 3 to 8. Prediction 6: below 1/2 for r >= 3.

## Decision rule

A failure of 1 or 5 means an error in the program or in the proof, and stops the use of the corresponding statement. Failures of 2, 3 or 4 withdraw the corresponding proposition until explained. All outcomes are recorded.

## Resources

Rust, standard library, one core, nice 19, address space at most 500000 KiB, no GPU, estimated under 20 minutes in total.
