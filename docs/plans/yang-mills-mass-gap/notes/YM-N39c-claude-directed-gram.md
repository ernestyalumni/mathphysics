# YM-N39c-claude. Directed GPU evaluation of the order-2 reciprocal positive-polynomial Gram on the 600-cell cubature

Dependencies, cited and not redone: N38e (47-state basis), N39 (complete raw Gram), N39b (constant-ratio pencils),
N39c design and cubature check (cb2c51878), N36b with its review items, N35Cr section 2 item C2. Evidence in
`ledger/evidence/YM-N39c-claude/` (registration with addenda A1 to A4, sources, receipts `result.md`).

## Result

- The 120-node 600-cell cubature integrates all 1365 monomials of degree at most 11 exactly (independent exact
  arithmetic in Z[phi], Rust; 84 of 84 even degree-12 monomials fail, so the check is not vacuous), and a directed
  binary64 evaluation of the same node averages on the GPU contains every exact Haar value.
- With the numerators kept exactly and the order-2 reciprocal p(g)=kappa(2-kappa g), the four 47x47 Gram integrals
  (h^2, G', J'_1, J'_2) were summed over all 120^3 chord-node triples in directed binary64 intervals for the 54
  pin/period/coupling fixtures of N39b (beta = 0, 1/10, 1/2; P = 9, 18; eight central sign pins and the generic pin),
  tiled by 32768 triples (230.5 MB of device memory, 101 MB of host memory, 19.6 s per stage on the RTX 3060). The RTX 3070
  stream is byte-identical.
- Reciprocal residual: delta = eps^2 is the same for G, J_1, J_2 and for every pin and period: 0 (Haar), 1.19e-14
  (beta 1/10), 3.85e-8 (beta 1/2). The N39b ceilings were 2.18e-7, 2.18e-7, 4.72e-6 and 3.93e-4, 3.93e-4, 2.41e-3. The
  residual is smaller by a factor 1.8e7 to 4e8 at beta = 1/10 and 1e4 to 6e4 at beta = 1/2.
- Centered test (hyperplane x . (G_U c_t) = 0, integer lower PSD floor): certified at eta = 0, zero defect, in all 108
  rows (both q0 = 1/2 and 1/15, all pins, both periods, all three couplings, Haar included). N39b certified eta = 1/50.
- Full-space test: certified at eta = 1/10^7 at every row except beta = 1/2, q0 = 1/2, where the least ladder value is
  1/10^5 (the formula floor of N35Cr C2 is 1.16e-7 there, above the rung 1/10^7). Eta = 0 fails in all 108 rows, as the
  constant direction predicts. Both tests are reported; the centered one carries the information.
- The guards that catch an error invisible at Haar passed at every nonzero coupling (S from the nodal sum against the
  exact N39 S; Ghat c_t = S c_{P-t}/Z in intervals with a rigorous bound; the constant identities; the null defect of N36b;
  and the new guard G7 on the matrices actually used in the assembly, which detects an exchange of the two ancestors).
- Failing controls: at beta = 1/2 the uncertified double-precision threshold of the centered form is q_c = 2.5444e-8 (the
  same at all 18 pin/period jobs); the certified centered test passes at 2 q_c = 5.09e-8 and fails at q_c/2 = 1.27e-8,
  where the float eigenvalue is negative. At beta = 1/10 the centered form is nonnegative in double precision down to
  1e-12, below what the interval enclosures can resolve, so only the must-fail cases are available there (see Evidence).
- Whole-ring Hellinger budget 1/20 (N39b, N35C (4)): passes at Haar (36 rows) and fails at all 72 nonzero-coupling rows,
  row by row equal to N39b. **A polynomial-law result says nothing about ordinary Wilson SU(2) beyond what that registered
  budget permits, and it does not permit it at positive coupling.** Raising the reciprocal order shrinks delta but cannot
  touch the temporal polynomial-to-Wilson error, which is what fails.

## Labels

- Exactness of the cubature on the 1365 monomials; GPU moment table inside the exact Haar values: **verified** (exact
  integer arithmetic; interval containment).
- The directed Gram enclosures, the guard identities, agreement of the CPU nodal oracle on five jobs (all 4512 entries of each
  inside the GPU interval, worst deviation of the oracle from the interval midpoint 2.3e-14 of the absolute sum, at Haar) and byte identity on two
  GPU architectures: **verified** finite arithmetic, same-family. Not yet reduced independently by another model family,
  which the protocol requires before the program relies on the rows.
- Certificates of the centered test (eta = 0) and of the full test (ladder values), for the polynomial law at the 54 fixed
  fixtures: **verified** as sufficient tests under the stated enclosure chain, same-family reduction only. A failed rung is
  unresolved, never a refutation.
- The secondary centered direction x orthogonal to G c_t (Lemma H of the N36b review) gave identical results in every row;
  Lemma H itself is **conjectured** (not checked by another family). No decision here uses it.
- The uncertified threshold q_c: **computed** in double precision, not certified.
- Nothing here concerns the ordinary Wilson ring, a volume, a pin cover or a continuum limit: **not claimed**.

## Evidence

Registration first (7d6288bd1), then the oracle and the exact check (all 1365 monomials, before any GPU use), the CUDA
program and the host reducer frozen at 9b602ce0c before any GPU run. Addendum A1 (requested by the acting PI after the
N36b review: exchanged ancestors, failing controls, enforced preconditions, direction of the centered test) was committed
after the Haar GPU run but before any reduction; A2 to A4 are corrections found while reducing stage 3 and are disclosed in
the registration: the first centered test used a rank-one penalty whose own interval radius (7e-4 of the form scale)
could not resolve the failing-control margin 5e-9 at beta = 1/2, so it was replaced by the exact hyperplane basis with
interval quotients (as in N36b), and all three stages were reduced again with the final reducer (e6e0a2456). Only those
final reductions are reported. Commands, hashes and the table of guards are in `result.md`; rows are in `rows-beta*.csv`.

What was computed. Per job the vectors c_l are carried in directed intervals from the outward-rounded N39 S; eps_n =
|1-kappa c_{n,0}| + kappa sum |c_{n,i}| L_i with L_i the absolute coefficient sums (upward); numerators are certified
positive; the CUDA program sums w F_i F_j over the 1,728,000 triples with explicit directed intrinsics (no fused operation,
no fast-math), the host divides by 120^3 and by the interval Z, builds G_U, J_{1,U}, J_{2,L} from midpoints and
row-sum radii (Loewner outer bounds), assembles Q = (q0+eta)(1-delta_G) G_U - G_U Bbar_U G_U in directed interval matrix
arithmetic, and certifies Q (or its restriction to the hyperplane) positive definite by the exact integer floor
(2^80, allowance 47 plus the row-radius bound) and Bareiss pivots in a self-written exact big-integer layer.

Comparison with N39b (maximum over all pins, periods):

| beta | quantity | N39b | here |
|---|---|---|---|
| 0 | delta_G, delta_1, delta_2 | 0, 0, 0 | 0, 0, 0 |
| 1/10 | delta_G, delta_1, delta_2 | 2.18e-7, 2.18e-7, 4.72e-6 | 1.19e-14 each |
| 1/2 | delta_G, delta_1, delta_2 | 3.93e-4, 3.93e-4, 2.41e-3 | 3.85e-8 each |
| all | eta certified (full test) | 1/50 | 1/10^7 (beta 0, 1/10, and 1/2 at q0 = 1/15); 1/10^5 (beta 1/2, q0 = 1/2) |
| all | eta certified (centered test) | not run | 0 |
| 1/10, 1/2 | whole-ring H budget 1/20 | FAIL (72 rows) | FAIL (72 rows), identical |

The three residuals coincide because for the dominant eigenvector of the transfer, which fixes the ratios c_{n,i}/c_{n,0}
at every step, the coefficient-sum range eps is pin independent and almost independent of the step. This is why the order-2
residual is the square of a number already visible in N39b.

Controls, as registered in A1. At every row the certified centered test with eta = -2 q0 fails (no abort). At Haar and at
beta = 1/10 the certified centered test at q0 = 1/2, eta = -1 fails; the threshold q_c is 0 in double precision (below 1e-12) at
both. At beta = 1/2 the pair above is certified in the expected way for all 18 jobs. The exchanged products of G7 are off by
0.445 and 0.802 (beta 1/10) and 0.935 and 14.4 (beta 1/2), against agreement to 7e-9 for the matrices actually assembled.

Predictions of the registration, judged. Met: 1, 2, 3, 4 (Haar: centered passes at eta = 0, full fails at 0 and passes at
1/10^7), 5 (the new residuals are below the squares of the N39b ones), 7 (full test), 8, 9 (oracle), 10 (resources and byte
identity: a stage took 19.6 s, 230 MB, 101 MB host). Exceeded: 6, since the centered test passes at eta = 0 in every row,
including beta = 1/2 at q0 = 1/15, where the registration only expected three quarters of the rows.

## Not done / not checked

- No independent reduction of the stored GPU streams by another model family; the raw streams and their hashes are retained
  for that purpose. The Python reducer of N39b, the N39b-style exact Schur pivots and the N36br interval reader were not used.
- The Hellinger budget (registration section 8(iii)) was evaluated inside the reducer, not the oracle, in binary64 logarithms
  with a margin; it equals the N39b column in all 108 rows.
- The full-test ladder stops at 1/10^7 above the formula floors (3.7e-14 at beta 1/10, 1.2e-7 at beta 1/2, q0 = 1/2); the exact
  least eta of the full test was not located. The centered test needs no such search (eta = 0).
- The uncertified threshold q_c was not certified; at beta = 1/10 no failing pair was possible above the resolution of the
  interval enclosure. The secondary hyperplane direction rests on Lemma H, which no second family has reviewed.
- No pin cover (N35Cr Lemma B, N36b cover): fixed pins only. No average over pins, no statement for other couplings, periods
  or strides, no spatial-size, running-coupling or continuum statement. Degree-two passes at fixed pins carry no information
  about the Wilson angle at the stated Hellinger failure: the polynomial law here is a strong-coupling, fixed-degree law
  (Lemma D of N35Cr), and a small angle is expected of it.
- The oracle compares five of 54 jobs, not all; the other jobs are covered by the guards G1 to G4 and G7, which are
  independent of the quadrature.

## Questions for the strategist

1. Is a cross-family reduction of the retained GPU streams wanted now, and by which family, before the rows are cited?
2. Given that the centered test is certified at eta = 0 with a margin of about 2.5e-8 against q0 = 1/15 at beta = 1/2, should
   the next step be Lemma A (multiplicative transfer) with a higher temporal degree, since the Hellinger budget, not the
   Gram arithmetic, is what binds?
