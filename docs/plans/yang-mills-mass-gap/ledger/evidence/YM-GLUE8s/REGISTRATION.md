# YM-GLUE8s registration: two exact checks

Author: `claude-fable52-g8` (Claude Fable 5.2), December 25, 2026. Written before the programs exist and before any run.
Two control computations for the note `notes/YM-GLUE8s-static-domination-suffices.md`. Neither proves anything. Each can refute a step of the note, or its own program.
Programs: single files, standard library only, `Rust/exact-transfer/examples/ym_glue8s_chessboard.rs` and `ym_glue8s_lemma1.rs`. CPU, one thread, nice 19, below one minute and below 300 MB each. Double precision.

## A. The chessboard step in two dimensions

*Claim under test* (for a reflection-positive field; tiles are closed squares of side a, tori with sides in 2a N). For an event E of the variables of one closed tile let Z_T(E) be the partition function of the torus T restricted to the event that every tile of the aligned tiling carries its multiply reflected copy of E (reflect in x for odd column index, in y for odd row index). T_0 is the torus of 2 x 2 tiles and p the pressure per site. Then

    (A1)  Z_T(E)^(1/#tiles of T) <= Z_{T_0}(E)^(1/4);
    (A2)  (1/|T|) log Z_T does not increase when a side of T grows, and it is at least p;
    (A3)  for positions Q_1, ..., Q_k (lower left corners, any alignment) whose half-open tiles [x, x+a) x [y, y+a) are pairwise disjoint,
          P_T( the translate of E occurs in the closed tile at every Q_i ) <= ( Z_T(E)/Z_T )^( k / (a^2 #tiles of T) ),
          and the right side is at most (z*)^(k/a^2) with z* = Z_{T_0}(E)^(1/4) e^(-p a^2).

*Model.* Spins +1, -1 on the torus n_1 x n_2, weight exp( K sum over nearest-neighbor pairs s_x s_y + h sum_x s_x ) with respect to counting measure.
Parameters: (K, h) = (.3, 0), (.6, 0), (-.4, 0), (.3, .2). For h = 0 the pressure is Onsager's:
p = log 2 + (1/(8 pi^2)) times the integral over [0, 2 pi]^2 of log( cosh^2(2K) - sinh(2K) (cos t_1 + cos t_2) ). For h != 0 the last inequality of (A2) and of (A3) is not tested.

*Tiles and tori.* a = 2 (closed tile 3 x 3 sites): tori 4 x 4 (= T_0), 8 x 4, 12 x 4, 16 x 4, 8 x 8, 16 x 8. a = 1 (closed tile 2 x 2 sites): tori 2 x 2 (= T_0), 4 x 2, 4 x 4, 8 x 4, 8 x 8.

*Events,* as sets of configurations of the closed tile in a fixed order of its sites. For a = 2: E1 = the center is + and at least 5 of the other 8 spins are -; E2 = the lower left corner is + and the upper right corner is -; E3 = all 9 spins equal; E4, E5, E6 = pseudo-random sets, each configuration included with probability .3, .5, .1, from a generator with the seeds 1, 2, 3 that is written in the program.
For a = 1: F1 = lower left +, upper right -; F2 = exactly one spin -; F3 = a pseudo-random set of density .4, seed 4.

*Positions for (A3).* a = 2 only, on the tori 8 x 4, 12 x 4 and 16 x 4: 40 families per torus, parameters and event, drawn by the generator (seed 5): k between 1 and the largest number found by a greedy random packing, positions uniform subject to disjointness. At least 10 of the 40 must contain two positions of different alignment classes (x mod 2, y mod 2).

*Self-test of the program.* On the torus 4 x 4 every Z_T(E), Z_T and every probability of (A3) is also computed by enumeration of the 65,536 configurations. Agreement to relative 1e-10 is required before anything else is reported.

*Recorded only, no prediction.* The same comparisons (A1) and (A3) with translated copies of E in place of reflected ones, and (A3) with the exponent k in place of k/a^2.

## Predictions A

1. The self-test passes.
2. (A1) holds in every case, with relative tolerance 1e-10.
3. (A2): monotone in every case; for h = 0 every (1/|T|) log Z_T is at least Onsager's p, and the smallest excess over p occurs on the largest torus.
4. (A3) holds in every case, with relative tolerance 1e-10.

Decision: a failure of 2, 3 or 4 that survives the self-test withdraws the section on reflection positivity of the note until it is explained. The "recorded only" lines decide nothing.

## B. Lemma 1 by exact optimal transport

*Claim under test* (Lemma 1 of the note). For a coupling of m_Lambda( . | s) and m_Lambda( . | s') that minimizes the expected number of differences in Lambda, with rho(x) the probability of a difference at x (rho = 1 on D_0, 0 elsewhere off Lambda):

    (B1)  for every block B in J:   sum_{x in B} rho(x) <= sum_{y in dB} c_B(y) rho(y) + b eta_B;
    (B2)  for every x_0 in Lambda and eps = t log(1/theta)/n_*, t = .25, .5, .9:
          c_0 rho(x_0) <= sum_{y in D_0} e^(-eps |y - x_0|) + b sum_{B in J} eta_B e^(-eps dist(x_0,B)),     c_0 = 1 - theta e^(eps n_*).

*Models.* A ring of n = 7 sites, values in {0, 1, 2}, weight prod_x phi(x_x) prod_x psi(x_x, x_{x+1}) with psi symmetric and strictly positive. Each sample draws phi in [.5, 1.5] and psi = exp(g u), u symmetric with entries uniform in [-1, 1], g = .3, .8, 1.5, and with probability 1/2 one pair of values gets psi multiplied by 8 (a strong rare interaction).
- Part 1: single-site blocks, B = {x}, dB = {x-1, x+1}, n_* = 2, b = 1.
- Part 2: blocks of two adjacent sites, B = {x, x+1} for every x (overlapping), dB = {x-1, x+2}, n_* = 3, b = 2.

*Good pins and the constants of (G).* The pins of a block are a pair of values. For two pins the cost of (G) is the optimal transport cost between the two block laws for the Hamming distance on B (for one site, the total variation distance). The good set is built greedily: go through the 9 pins in a random order and keep a pin if its cost to every pin already kept, divided by the number of sites of dB where the two differ, is at most cbar; cbar = .2 (part 1) and .15 (part 2).
Then c_B(y) = c for both pins y, with c the largest such ratio over pairs of good pins, and theta = 2c (each site is a pin of two blocks). Samples with fewer than 2 good pins or theta >= .95 are discarded and counted.

*Cases.* For each sample: Lambda = an arc of k sites, k = 1, ..., 4 (part 2: k = 2, 3, 4), J = all blocks inside the arc; s, s' uniform on the rest of the ring, conditioned to differ somewhere. The minimizing coupling is computed by an exact method for the transportation problem between the two laws on 3^k points with the Hamming cost (transportation simplex or minimum-cost flow), to a duality gap below 1e-9.
beta_B(s) is computed from m_Lambda( . | s) by enumeration; eta_B as in the lemma. 300 kept samples per part and per g, 4 cases per sample.

*Control that should fail.* The same inequalities for the independent coupling of the two laws.

## Predictions B

5. For the minimizing coupling (B1) and (B2) hold in every case, with absolute tolerance 1e-7.
6. For the independent coupling (B1) fails in at least one case of each part.

Decision: a failure of 5 withdraws Lemma 1, and with it Theorems 1, 2 and 4, until it is explained. A failure of 6 is recorded, and means that the test has little power.
