# YM-R552cc-opus-review. Independent cross-family review of the physical-angle chain R552by–cc

Reviewer: Claude Opus 5.5 session `claude-opus55-astrarev`. Reviewed pins: R552by 09a7513f0,
R552bz 52516334d, R552ca f27c8784b, R552cb 16110a56b, R552cc 244d85b18.

## Registration of the check CC-X1 (written before any run)

File `Rust/exact-transfer/examples/ym_r552ccr_angle_check.rs`, standard library only, one core at
`nice -n 19`, address space below 0.5 GB. The verdicts on the notes come from the line-by-line
derivations. The check tests the finite inequalities for violations and evaluates the
counterexamples of this review.

- **Part 1 (exact, i128 rationals).** (a) One biased bit with stationary probability p = z^3 of the
  rare state and one-stride eigenvalue z: the conditional correlation at the pin pair (1,1), its weak
  defect at rho = 1/2 and the ring probability of that pin pair. (b) The same at strides 1–9 of a
  product with p = z^(3k), z = 1/2. (c) Two-cell controls: cells (sigma, sigma tau) with a slow sign
  sigma and a fresh, nearly constant sign tau; and cells (s, s tau) with s fresh and tau slow. (d) The
  one-coordinate identities of R552cc Sections 2–3.
- **Part 2 (f64, 3000 random positive ground-normalized semigroups on 3–6 points).** R552by (4), the
  projected-square bound before R552by (7), and R552bz (2). All three ratios must be at most one.
- **Part 3 (f64, 240 random semigroups on 3–4 points).** Both sides of R552ca (2), with a local-search
  lower bound for the defect; R552cb (1), (7), (11), (12), (13) and the loss bound 3 delta. A violation
  of the right side of R552ca (2) would not be decisive, since the defect enters through a lower bound.
- **Part 4 (f64).** One collective Gaussian mode shared by n cells: the joint conditional correlation
  against the largest per-cell conditional correlation given any number of the other cells.
- **Part 5 (f64).** The R552cc likelihood at exactly four strides and on the sequence approaching
  four strides from above.

**Predictions.** Every identity and inequality holds. In 1(a) the correlation exceeds 1/2 for every z
tested and tends to one as z decreases (hand value 0.5454 at z = 1/2, 0.6785 at z = 1/4), with a ring
probability bounded below independently of the period. In 1(c) the joint correlation is 12/25 while the
mean cell defects are at most 4 eps (1 - eps) and zero. In part 4 the per-cell values tend to
eta/(1 + eta^2) while the joint value stays at zeta/(1 + zeta^2). In part 5, E_R[1/r] stays bounded at
equality, and Var/mean^2 of log r decreases along the sequence from above. **Decision rule.** Any
violation of an inequality of the reviewed notes beyond rounding is investigated by hand and reported
as an error of the note if confirmed.
