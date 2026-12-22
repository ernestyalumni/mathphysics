# YM-N41F11x: registration of the independent evaluation

Committed before the program is written or any sealed table is read by it.
Object: the proof chain of 467b630dc (N41F11), in particular the claim that the
sealed cap-two moment polynomials are the Wilson moments of N41 (9)-(10), the
cutoff allowances of C0r, and the inequality N41 (16).

## Method

For SU(2) elements as unit quaternions, (1/2)Tr(A B^-1) = A.B. With frames
g_2 = n_2 g, g_3 = n_3 g the open-corner row of N41 (10) is

    H(g;x,Y) = E_(n_2,n_3) p(h_12.Y_12) p(h_13.Y_13) p(h_23.Y_23),
    h_12 = g_2^-1 x_12,  h_13 = g_3^-1 x_13,  h_23 = g_3^-1 x_23 g_2.

p is a polynomial of degree K, so H is a tensor in the space of polynomials of
degree at most K on (S^3)^3. The program uses orthonormal polynomials for the
magnetic law, Gauss rules of the exact degree in cos(theta) for the weight
exp(beta cos theta) sin^2(theta), and product rules of the exact degree on S^2.
All six moments at cap two are then exact up to rounding. The common conjugation is the
orthogonal projection on the span of the invariant polynomials, whose dimension
must be 99 at K = 2. No spin recoupling, no CRT, no code or table of the
YM-N41 packets is used in the evaluation. Double precision.

## Predictions

- P1. At the fixed rational ancestor (1,2,2,4)/5, (2,1,-4,2)/5, (2,-4,2,1)/5, at 64
  random ancestors (eight in each sign chart) and at the 8 central ancestors, the six moments agree with
  the sealed polynomials to 1e-11.
- P2. No ancestor found by multistart ascent on the sealed polynomials has
  u_K > .074, ell_K > .245 or S_K > .171.
- P3. At 12 ancestors, among them the maximizers of P2, and all frames g of the rule,
  the difference between K = 3 and K = 2 obeys ||H_3-H_2|| <= .002078 and
  |E_Y(H_3-H_2)| <= .000424.
- P4. At K = 1 the directly projected joined ratio (common conjugation of all
  six chords, one shared frame) is at most the right side of N41 (16), for 40 random
  pairs of ancestors and for the pairs of central ancestors.
- P5. For Haar reference and one rim label on each rim, labels 0,1,2, the squared
  norm of the averaged term equals C0r (1) to 1e-12 at random x and g.
- P6. With one label triple in each factor, |<F_l, W F_l'>| <= gamma_l gamma_l' G G G
  (C0r (2)-(3)) at random x and g.

## Decision rule

- P1 fails at any point after the ordering of the three chords is fixed on the rational
  ancestor: the certificate is not about the stated kernel. Verdict REJECT until explained.
- P2 fails: a direct counterexample to the certified inequality. Verdict REJECT.
- P3, P5 or P6 fails: C0r is wrong or misapplied. The full-spin statement is rejected;
  the cap-two statement is unaffected.
- P4 fails: N41 (16) is wrong. Verdict REJECT for the joined statement.
- All hold: this supports the chain numerically. It is not a proof of any
  uniform statement; the proof status rests on the paper audit and on the exact certificate.

## Addendum 1 (after P1-P6, before the runs it describes)

P1-P6 passed (outputs in this folder). They compare values at 73 ancestors. Two additions make
the comparison uniform and replace the sign cover by a different one.

- P7, identity of the whole table. The difference D of the two evaluations of a moment is an invariant
  polynomial of degree at most 4 in each quaternion, a space of dimension 1359 with
  Haar reproducing kernel k(x,x') = int dr prod_i k4(x_i . r x'_i r^-1),
  k4 = sum_(n<=4) (n+1) chi_n. At 1359 random ancestors with nonsingular kernel matrix G,
  ||D||^2 = D^T G^-1 D and sup |D| <= 55^(3/2) ||D||. Prediction: the bound is below 1e-6 for all
  six moments. (The margins of the certificate are above 1e-2.) Fail: the table is not identified.
- P8, sign cover. In the eight stereographic charts, split each into the 16 coordinate orthants of
  (u,w,z,h); on each unit box use the tensor Bernstein basis of degree 8 in each variable
  (531441 coefficients), with midpoint bisection. In double precision, a box is accepted when all coefficients exceed
  1e-9 times the sum of the absolute power coefficients. Prediction: the three
  registered inequalities u <= .074, ell <= .245, S <= .171, with the 2e-14 rounding charge, are accepted on all 128 root boxes.
- E1, exploratory. The suprema found are far below the registered bounds. Test the tighter allocation
  U = .0575, L = .0965, lambda = .16, for which
  S' = 2.4165 e0 + .93025 w0 + .0579 (e_perp + w_perp),
  with finite targets u_K <= .057, ell_K <= .094, S'_K <= .084. By C0s they would give
  e_joint < .0987 and q = .14. A double-precision cover is evidence for an exact certificate, not one.

## Addendum 2 (after P8 and E1, before the run it describes)

The theorem takes its mean floor .56 from an earlier packet on one closed corner. P9 replaces that import by the
same table: M_2 >= .5605 on all 128 root boxes of the orthant cover, with the 2e-14 rounding charge. With the
C0r bound |M - M_2| <= .000424 this gives M > .56 for the full-spin mean of the connected corner itself.
Fail: a box is not accepted. E2, exploratory: the same with .70 in place of .5605.

P7 was started as one run and reached its time limit after 280 s without output. It is rerun unchanged
in nine resumable parts of 151 ancestors.
