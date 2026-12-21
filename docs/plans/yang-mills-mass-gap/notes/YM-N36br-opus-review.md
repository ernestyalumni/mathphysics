# YM-N36br-opus. Review of N36b, the reciprocal-normalized 8x8 prediction Gram

Reviewed: `notes/YM-N36b-claude-reciprocal-gram.md` and `ledger/evidence/YM-N36b/`, at design 8a5599036, code
and data 1abe0d49a, read on master 087cfdb1a. **This is a same-family review** (Claude Opus on Claude
Sonnet). It does not replace the review by another model family.

## Result

**Verdict: ACCEPT WITH CHANGES.** I found no error that changes a committed certificate. The outputs of the
author's Rust programs replay byte for byte. An independent interval reader, run at order 4 and at the two nonzero
couplings, certifies the whole ladder at all ten pins and both periods. At order 3 it closes the cover for every coupling,
period and q0 that the author closed, with zero defect instead of q0/10.

| Item | Verdict |
|---|---|
| 1. Primed pencil, cancellation of h and z | accept |
| 1'. Guard column `null_defect` | accept with changes: it catches the z error, but not an exchange of the two ancestors, which gives a false pass |
| 2a. Centered-hyperplane basis | accept with changes: the committed argument is incomplete; Lemma H supplies the missing step, with no loss |
| 2b. Cover over the superset box | accept: a valid certificate for the supremum over pins |
| 3. Rounding of sqrt 5 | accept: rigorous bound 1.3e-15 against a tolerance of 1e-11; it does not enter any certificate |
| 4. Interval layer and LDL | accept with changes: sound in the range used; three preconditions are not enforced |
| Text and labels | changes C3-C5, C9 |

**One control was missing and is now supplied.** N36b contains no case in which the centered test fails.
At beta = 1/2 the top centered eigenvalue is lambda_c = 2.1925e-9 at all ten pins and both periods, just under
the bottom of the ladder. The author's program fails at q0 = 1e-9 with cost 1.197, as predicted, and
passes at 3e-9. So the certificates do discriminate.

## Labels

- Lemma H, the cover statement, the a priori bound of item 3: **conjectured** in the sense of the README
  (paper proofs, no second family yet).
- Replay, residues at a fresh prime, independent reader: **reproduced**.
- lambda_c = 2.1925e-9: double precision, not certified. The interval reader brackets the pass between 2e-9 (not
  certified) and 3e-9 (certified).
- Nothing here concerns the ordinary Wilson ring, a volume or a continuum limit.

## Evidence

Registration, outputs and commands: `ledger/evidence/YM-N36br-opus/`. Program:
`Rust/exact-transfer/examples/ym_n36br_review.rs`. Check names R0-R8 refer to `result.md` there.

### 1. The primed pencil

Write T_l(x,y) = h(x) h(y) f(x)^T A_l f(y), phi = f(b), c_l = A_l phi, g_l = c_l . f, z = phi^T A_P phi. Then
F = h(b) h g_t, R = h(b) h g_{P-t}, Z_b = h(b)^2 z, and a_j/h_j = g_{t-j}/g_{P-t+j}. Substituting in N35C (6)
with v = h f,

    G = G'/(h(b)^2 z),   J_j = J'_j,   B_j = h(b)^2 z A_j J'_j A_j = h(b)^2 z B'_j,
    q0 G - G B G = [q0 G' - G' B' G'] / (h(b)^2 z).

So N35C (7) holds for the primed matrices exactly when it holds for the original ones, with no factor z. The
committed erratum is right. R2 builds both forms separately, keeping h(b) and Z_b, and they agree to 1e-15.

**The guard column.** With F = v . c_F, c_F = h(b) c_t, one has G' c_t = S c_{P-t} and

    B'_j S c_{P-t} = A_j J'_j c_{P-t+j} = A_j S c_{t-j} = c_t,   j = 1, 2.

A spurious factor z turns the defect into |z-1|: 9.54 at beta = 1/10 and 5.69e4 at beta = 1/2 (P = 9). The committed
column is at most 1.14e-5. So this class of error is caught away from Haar. For z >= 1, which holds here, the
error could only have made the centered test stricter, never a false pass.

The identity holds for each j separately and for any positive rank-eight transfer. It therefore does not
see the following (R2, mutations m3-m6, all below 4e-15):

- the exchange of B'_1 and B'_2;
- a wrong power of h or a wrong loop exponent, if used consistently;
- any error in B'_j that annihilates G' c_t.

The exchange matters most. It replaces (1+q0)K_1 - K_2 by (1+q0)K_2 - K_1, and in a patched copy of the
author's program it certifies q0 = 1e-9, a false pass, with an unchanged guard column (R8c). The committed code has the
right order: I read it, and its failing cost at q0 = 1e-9 matches lambda_c (R8b).

### 2. The hyperplane and the cover

**What was missing.** N35Cr C2 derives the test on c-hat orthogonal to G-hat c_F. The code uses c-hat orthogonal to
G c_F (n = S c_{P-t}), which differs at order delta_G. The registration justifies it only by "proportional to
G c_F, exact".

**Lemma H.** Let (1-d) G <= G-hat <= (1+d) G with d < 1, B <= B-bar, and B G c_F = q0 c_F. Let w = G c_F and
q' = q0 + eta >= 0. If

    q' (1-d) c^T G-hat c - c^T G-hat B-bar G-hat c >= 0   for all c with c . w = 0,

then <f, M f> <= q' <f, f> for every f = psi^T c with integral zero under nu_b, M = (1+q0)K_1 - K_2.

*Proof.* For f = psi^T c put u0 = G c. Then <f,f> = u0^T G^{-1} u0, <f,Mf> = u0^T B u0, and f is centered exactly when
u0 . c_F = 0. Choose s with w^T G-hat^{-1} (u0 - s w) = 0 and set u = u0 - s w, c-hat = G-hat^{-1} u. Then c-hat . w = 0,
and s minimizes the G-hat^{-1} norm of u0 - s w. Hence

    u^T B u <= u^T B-bar u <= q'(1-d) u^T G-hat^{-1} u <= q'(1-d) u0^T G-hat^{-1} u0 <= q' u0^T G^{-1} u0.

Since B w = q0 c_F and u0 . c_F = 0, u^T B u = u0^T B u0 + s^2 q0 (c_F . w), and c_F . w = c_F^T G c_F > 0. So
u0^T B u0 <= q' u0^T G^{-1} u0. ∎

The author's hyperplane is thus exact, at eta = 0 and at eta > 0. B w = q0 c_F is the null-vector identity
of item 1. R3 found no violation in 20000 random instances, 11061 of them with eta > 0 and d up to 0.3. The basis
e_i - (n_i/n_k) e_k, its interval version and the unit padding are correct; n_k is required to exclude zero.

**The cover.** All pin dependence of the primed matrices is through phi = f(b), and |f_S| <= 2. Let boxes cover
[-2,2]^7. Suppose that on each box the interval evaluation returns a positive denominator range and a certificate.
For a pin b, take a box containing f(b). The range contains g_l(y) for every y; the reciprocal polynomial and the delta
of that box apply at b; numerators are positive because T_l > 0 at an actual pin; and the true restricted matrix
lies in the interval matrix. Lemma H applies at b. So the certificate holds for the supremum over pins. Points of the box
that are not of the form f(b) need no interpretation; they can only make a box harder to certify. A box that fails says
nothing about any pin. The bisection in the code leaves no gap: the two closed halves cover the parent, and a
row counts as complete only when no box is unresolved.

**A stronger cover.** The author certifies eta = q0/10. My reader certifies eta = 0 on the whole box, for beta = 1/10 at
every ladder q0 and for beta = 1/2 at q0 >= 1e-4, at both periods, with at most 31 boxes (R6). Its arithmetic, Gram assembly and
reciprocal are different, and it uses the N35Cr hyperplane. At beta = 1/2, q0 = 1e-6 and 1e-8 it is also unresolved, with 0 of
6000 boxes certified (R6b). The author's report of these rows stands.

### 3. The rounding of sqrt 5

Kernel A works modulo primes with an exact square root of 5, so the moment table has no rounding. Kernel B is only compared
with the contraction; no certificate uses it. Its comparison has the following rigorous bound, u = 2^-53.

- s = fl(sqrt 5) has error at most 2^-52. The sums 1+s and s-1 are exact in double precision, so both stored constants have
  error at most u/2, and each node has Euclidean error at most 0.71u.
- The node errors change h^2 by at most 0.75u relative, and each f_S by at most 4.3u absolute.
- Let R be the largest value of (sum w|f_i| + sum w|f_j|)/sum w|f_i f_j|. From the committed absolute sums, R = 2.458 over all 720 matrices.
- The effect of rounding sqrt 5 on an entry is therefore at most (0.75 + 4.3R)u = 1.3e-15 of the absolute sum.
- With all arithmetic (6758 additions and one division per entry, at most 41u relative and 36u per feature in each term), the
  bound is (6758 + 41 + 36R)u = 7.7e-13 of the absolute sum.

The nonconstant parts of the numerator and of the reciprocal polynomial are below 3e-4 and 6e-5 of the constant ones in all
240 jobs, so cancellation does not affect this count. The registered tolerance 1e-11 exceeds the bound by a
factor 13. R7 checks it with an interval for sqrt 5: on 12 matrices the exact cubature value is within 4.8e-14.

### 4. The interval layer

- **Operations.** TwoSum and the fused multiply-add give the exact sign of the rounding error, so a one-ulp step is enough. R4 finds no
  failure in 10^7 random pairs per operation. This needs the absence of underflow and overflow. 1e-200 times 1e-200 returns [0,0].
  In the selected run the smallest nonzero product is 1.8e-62, so the condition holds there (R8a).
- **Reciprocal.** The polynomial in w = g - x0, the synthetic division and delta = 1/T_n(kappa) are correct.
- **Relative cost.** B-bar and the factor (1-delta_G) have the right directions.
- **LDL.** Intersecting the two triangles is valid because both enclose the same number. Scaling by positive machine numbers
  is a congruence. Strictly positive pivot intervals imply positive definiteness of every symmetric member. No wrong
  certificate in 10^6 matrices decided exactly, including singular ones (R4).
- **Not enforced:**
  - Nothing requires delta < 1. If a range is so wide that rounding gives delta > 1, then 1/(1-delta_1) is negative and a
    false certificate is possible (found by reading, not exercised). Not reached: the largest range ratio in the selected run is 1.000115. My cover enforces
    delta < 1/2 and closes the same rows.
  - NaN is dropped by f64::min and f64::max. A NaN in one triangle is silently replaced by the other triangle (R4b).
  - The underflow condition above.

### Requested changes

- **C1.** Add Lemma H, or test on G-hat c_F, and correct the comment on `pass_centered`.
- **C2.** State what `null_defect` cannot see. Add q0 = 1e-9 and 3e-9 at beta = 1/2 as a failing and a passing control.
- **C3.** Two numbers disagree with the committed tables. The note says the denominator range ratio is "up to about 60"; `evals.csv` gives
  at most 1.000115. `result.md` says the pencil maximum is 1 "within 7e-8" at n = 4; `cost.csv` gives 1.46e-7.
- **C4.** The note labels the moment table and the nodal kernel "verified". The README reserves this label for a check
  reviewed by a different model family. Use "reproduced" until then.
- **C5.** The header of `ym_n36b_gram.rs` still states B'_j = z A_j J'_j A_j, the withdrawn formula.
- **C6.** Assert delta < 1, finite entries, and products above 2^-960 or zero.
- **C7.** Cite the bound of item 3 in place of "not by a separate rigorous bound".
- **C8.** State the cover at eta = 0 once it is replayed by the author or another family.
- **C9.** `result.md` and `decision.json` cite ca2be6afb, which is not reachable from master; the gathered commit is 8a5599036. The first
  non-Haar run was discarded. The program keeps failed output, so the erratum should say what the run showed or that it cannot be recovered.
- **C10.** Say that q0 means the binary double. The test is monotone: K_1 <= 1 makes (1+q)K_1 - K_2 - q nonincreasing in q, so a pass at
  the smallest q0 implies all larger ones, and the eight ladder rows of a case carry one statement.

## Not done / not checked

- No GPU rerun. The GPU tables were checked against the committed hashes, a fresh prime and my enclosure, not regenerated.
- The feature set, loop lengths and orientation of N35D were taken from that note.
- N35Cr Lemma C was used only for comparison (its bound 8.2e-6 is consistent with lambda_c).
- The author's cover run was replayed but not instrumented for underflow. My cover, whose rounding is safe under
  underflow, covers the same rows.
- R7 encloses 12 of the 720 matrices; the a priori bound covers the rest.
- No independent proof check of Lemma H by another family.

## Questions for the strategist

1. Should N36b adopt the zero-defect cover now, or wait for the Codex review?
2. For temporal degree two, the guard column alone will not protect the pencil. Should a failing control at a q0 below the
   computed lambda_c be required in every registration of this kind?
