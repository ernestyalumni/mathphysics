# YM-N41F11y: registration of the checks for the cold audit of F11

Written before any program of this packet was run. The object is the paper
chain behind 467b630dc (YM-N41F11). The same-family reviews are not open.
Notation of YM-N41: H_C(g;x,Y), the six moments M, Z, U, V, U0, V0, the
ratios u, e0, e, w0, w, and

    ell = (.6 V + .4 V0 - Z)/M^2,
    S   = (1.75 U0 + .85 V0 + .15 V - Z)/M^2 - 1.75.

Coupling beta_t = beta_s = 11949/5000 unless another value is stated.

## Programs

1. `ym_n41f11y_corner.rs` (binary64). The row H_K(g;x,.) is held as a vector
   in the Peter-Weyl basis of three SU(2) factors, truncated at twice-spin K.
   Frame averages use product rules that are exact for the polynomials that
   occur: Gauss nodes for the class measure of the exponential weight times a
   spherical rule. The magnetic Gram matrix is integrated with the same kind
   of rule. No formula of C0r and no Casimir projector is used. The color
   projection uses Clebsch-Gordan coefficients from the Racah sum.
   - T1. Haar norm of each label sector against C0r (1); operator norm of the
     magnetic multiplication between sectors against C0r (2).
   - T2. The six moments against a direct sum over quadrature points in Y at a
     random ancestor (K = 1).
   - T3. Fit of Z, U, V, U0, V0, M^2 at K = 2 by the 1359 invariant monomials of
     degree at most four in each quaternion, with held-out points; then a
     search for the largest u_K, ell_K, S_K and the smallest M_K.
   - T4. K = 3 and K = 4 at the maximizers and at the flat ancestor.
   - T5. The actual joined ratio e_join at K = 1 for pairs of ancestors,
     compared with N41 (16) and with (S_A+S_B)/(2(1-U)^2).
2. `ym_n41f11y_exact.rs` (rational and fixed-point integers with outward
   rounding). Directed Bessel ratios; B_TT and m_T of C0r at K = 2 with a
   bounded infinite tail; every rational comparison of C0s, C0u, D1, F11 and
   N38k; the closed-corner mean floor from K4 spin networks with 6j symbols,
   without the N39d Gram table; the chart map on regular and degenerate
   ancestors.
3. `ym_n41f11y_ring.rs` (binary64). N38k (1), (2), (4) on finite probability
   spaces by random search; a one-plaquette ring with P = 3,...,6, every pin
   node and every 2 <= t <= P-1, with the exact spectra of K_1 and K_2.

## Predictions and decision rule

- T1 and T2 agree to 1e-10 relative. A larger difference is a finding
  against C0r or against my program, to be resolved before a verdict.
- T3: residual at held-out points below 1e-7; largest u_K < .074,
  ell_K < .245, S_K < .171, smallest M_K > .559576. One value beyond a bound,
  confirmed by direct evaluation, refutes the certificate or its inputs.
- T4: full-spin values below .075, .25, .176393 and M > .56; the L2 distance
  between K = 2 and K = 4 rows below .002078.
- T5: no pair violates (16).
- Exact: h < .002078, m < .000424 and every printed inequality holds. The
  mean floor reproduces a number above 14/25.
- Ring: no violation of v <= sqrt(e)/(1-e) nor of (1+q)K_1 - K_2 <= q at
  q = e/(1-3e+e^2).

A search is a lower bound on a supremum: it can refute a bound and cannot
prove it. Each program is limited to two threads and 500 MB.
