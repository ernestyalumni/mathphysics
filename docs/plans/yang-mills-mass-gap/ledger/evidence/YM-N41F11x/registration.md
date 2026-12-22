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
