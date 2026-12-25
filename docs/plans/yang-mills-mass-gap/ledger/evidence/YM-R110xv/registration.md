# YM-R110xv: registration of three checks (written before the runs)

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The checks belong to the note `notes/YM-R110xv-string-tension.md`. They
test inequalities that the note proves on paper. A violation refutes a proof; agreement proves nothing. Exploratory runs with
other seeds and smaller models were made before; they are the reason why agreement is expected.

**1. `toy.py 400 20261226`.** 400 random models: 2D Z2 gauge field with neutral spins on the sites, weights invariant under both
reflections and the exchange of the directions, so reflection positive in planes of sites in both directions. Circles 2, 4, 8, one
cell = one plaquette, base box 2 x 2. Predictions:

- P1. The identity 2 log l0(y) - log l0(2y) = (1/y) log[(1 + s(y;2y))/(1 + s(2y;y))] holds up to 1e-10.
- P2. dE(2y) - 2 dE(y) + (1/y) log(1 + s(y;2y)) is at least -1e-10.
- P3. The bound (5) of the note for l0/l1 is not violated: smallest margin at least -1e-10.
- P4. The chessboard estimate for signed cell functions, with the passage from the box (4,4) to the base box, is not violated.
- P5. The norm of one signed insertion is at most (constant) x N0 x l0: not violated.

**2. `norms.py 300 4711`.** 300 random models. P6: the norm bound (4) of the note holds for products of 1, 2 and 3 signed insertions
in one time slab on the circles 4 and 8.

**3. `group_check.py`.** Exact integer check for 2 x 2 copies. P7: all five properties of the finite part of the group hold
(the shifts permute the pairs; squares are 1; the commutator of the pair of copy c is -1 on copy c and +1 on the others; elements
of different pairs commute; every nontrivial product, also times a shift, has trace 0 in every copy).

**Rule.** One run each, with these arguments, at most four threads. If one of P1 to P7 fails, the note says so and the statement
that depends on it is withdrawn.
