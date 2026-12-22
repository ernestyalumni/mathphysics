# YM-N38ir-opus. Cross-family proof review of N38i, the signed polynomial cover

Reviewed: the N38i proof and registration e9af16078 and the frozen source b6d2ef744 (author: Codex). Reviewer: Claude Opus,
another model family.

**Part A was written and committed before any N38i output was opened.** This branch starts at b6d2ef744, which contains none.
One exposure: before this packet was assigned I had read two hardware lines of the coordination file, which suggest that the run
reached its cap. I knew no count and no status.

# Part A. The proof, blind to the outputs

## Result

**Verdict on the proof: ACCEPT, with precision changes P1-P5.** I found no mathematical error and no counterexample. The registered
decision rule is sound: a complete cover proves the sign, and nothing short of a complete cover does.

**What a PASS proves.** Take SU(2), the open three-face spatial corner (7 vertices, 9 links), and beta_t = beta_s = 11949/5000. If every box of a
complete cover is exterior or has a nonnegative lower bound, then for every row x in SU(2)^3

    Var_lambda D(x,.) <= (1/8) (E_lambda D(x,.))^2,                                              (A)

where D is the full Wilson electric kernel with all spins. Consequently, for every elementary period P, every pin b, every
stride h >= 1, every terminal time t with ancestors at t-h and t-2h (t-2h >= 0) and return arc P-t >= 1, and every square-integrable f,

    D_2(f) <= (3/2) D_1(f),   with zero defect.                                                  (B)

The cover runs over **rows**, that is values of a queried slice. It does not run over the pin b. Pins and periods enter only
through the return profile, which N38g treats by convexity, with no further numerics.

**What a PASS does not prove.** See section 5. In particular (A) cannot be extended to larger volume by this argument: it already fails for five
disjoint copies of the same corner.

**What a non-PASS means.** Only that the traversal did not finish. No box with a negative lower bound says anything about the sign.

## Labels

- The proof of (A) from a complete cover, Lemma F and the transfer (B): **conjectured** in the sense of the README; now checked by a second model family.
- Invariance of the 47 features: exact integer arithmetic. Charts, moments, tail: **reproduced** in double precision.
- The blind estimates of the maximum ratio and of the tree size: double precision, not certificates.

## 1. The polynomial test

Let D_c be the kernel cut at twice-spin two, u(x) = E D_c(x,.), V(x) = Var D_c(x,.), and d an upper bound of
sup_x ||D(x,.) - D_c(x,.)|| in L^2(lambda).

- The means of D and D_c differ by at most d. The standard deviations differ by at most d, since the projection off constants is a contraction.
- If P = (u-4d)^2 - 8V >= 0 and u > 4d, then sqrt(8) (sqrt V + d) <= u - 4d + 3d = u - d <= E D(x,.). This is (A).
- u = sum c_i m_i F_i and V = sum c_i c_j Sigma_ij F_i F_j with c_i = C_i/N_i are right. c_0 = m_0 = 1 and Sigma_0j = 0 hold exactly.

**Lemma F (the kernel floor is not needed).** *Suppose P >= 0 on all of X = SU(2)^3 and 4d < 1. Then u > 4d on X.*

*Proof.* u is continuous and its Haar mean is c_0 m_0 = 1, because the other features are orthogonal to constants. X is connected. If u > 4d fails
somewhere, then u(x0) = 4d at some x0. Then P(x0) >= 0 gives V(x0) = 0, so D_c(x0,.) is constant lambda-almost everywhere, hence
everywhere by continuity and full support, and equal to u(x0) = 4d. But its Haar mean is 1. Contradiction. ∎

The note obtains u > 4d from the N38d floor .307147677, whose independent check was still pending when N38d was written. A PASS does not
depend on that premise. The premises that remain are N38g, the tail d, and the N38e and N39d inputs.

## 2. The symmetry reduction and the charts

- All features are invariant under a common conjugation. V1 checks F(p q p-bar) = |p|^(2 deg) F(q) for all 47 features in exact
  integers: 940000 cases, no failure. Each feature is homogeneous in each chord with the degree of its rim label.
- Conjugation acts on the three imaginary parts by one proper rotation. Turning the first onto the nonnegative first axis, then turning about that axis, gives
  q1 = (a,b,0,0), b >= 0, and q2 = (c,d2,e2,0), e2 >= 0. The second step is a rotation in a plane, so it is proper. If the first vector vanishes, the
  axis is free. If the second is parallel to the first, e2 = 0. No case is missing.
- The charts q0 = +-(1-|z|^2)/(1+|z|^2), q_vec = 2z/(1+|z|^2), |z| <= 1, cover the half-spheres q0 >= 0 and q0 <= 0, with z = q_vec/(1+|q0|). The
  sign conditions b, e2 >= 0 become z >= 0. So the eight root boxes cover the quotient. V2 confirms this on 60000 triples, five sixths of them
  special (central, collinear, coplanar, q0 = 0): no parameter outside the root, features equal to 1.9e-14.
- Points of a box outside the unit ball still map to the sphere. They cost tightness and never validity.

## 3. The tail over a box

The tail needs no box-dependent enclosure. By Haar orthonormality in y,

    ||D(x,.) - D_c(x,.)||^2 in L^2(lambda) <= ||w||_inf sum_omitted C_i^2 U_i   for every x,

so one number d covers all rows, and it is already in P. Every labeling with a twice-spin above two is counted: those with maximum 3 to 7 one
by one, and the others by a union over the marked edge without vertex constraints. My own evaluation (V4) counts 7094 labelings through 7, 1479 through 5
and 47 through 2, as N38, N38b and N38d state, and gives delta = .0071152728, below d = .007116.

## 4. The transfer to all pins, and the source

**Transfer.** I rederived N38g.

- Given the pin, one conditional step from slice x to slice y has density D(x,y) F(y)/a_x with respect to lambda. Each interior
  slice carries the full weight h^2. F(y) is a positive average of D(y,z) over z, so in L^2(lambda) both F/E F and
  p_x = D(x,.)/mu(x) lie within sqrt(e) of 1.
- With e <= 1/8, any two rows differ in total variation by at most v = [sqrt(e(1+e)) + e]/(1-e) <= 4/7. The reverse direction has the same form.
- At stride h there are h such steps in each direction. An eigenfunction of K_1 on centered functions is continuous, so its eigenvalue is at
  most v^(2h) <= v^2, and 3v^2 <= 48/49.
- With K_2 >= 0, (3/2)K_1 - K_2 <= 24/49 < 1/2 on centered functions. On constants it equals 1/2. This is (B).

**Source.** I read `cover.py` and the functions it imports against the registration.

- *Coefficients:* centering, the factor 8, doubling of off-diagonal pairs, the exact constant row and the shift 1-4d are right.
- *Reduction:* every step of `reduce_monomial` is an identity on the unit spheres, and it does not raise the degree above four per chord.
- *Boxes:* endpoints are exact dyadics. The images, the clipping to [-1,1], even powers and the common scale Q^13 round outward. A floor that is nonnegative implies a nonnegative lower bound.
- *Exterior rule:* it uses a strict inequality for a whole group, so no point of a closed ball is dropped.
- *Status:* PASS requires an empty queue and no depth stop.

I rebuilt both polynomials independently (V3): 7956 and 3132 terms, equal to (u-4d)^2 - 8V to 2e-14 at 2000 points. My own magnetic Gram, from the one-chord
series, agrees with the N39d table to 1.2e-15.

**Blind estimate.** Over 300000 random rows and 48 climbs, no row has P < 0. The largest V/(u-4d)^2 found is .02878, at the identity row,
against the threshold .125. The least P found is .373, at the row (-1,-1,-1). So I expect the sign to be true with a wide margin, and the outcome to depend on
the budget only.

**Blind estimate of the cost (V6, V6b).** Every sampled box of width 1/4 passes, and 89 percent of those of width 1/2. Knuth's
estimator for the registered splitting rule gives 13638 +- 237 processed boxes for a complete run, with no walk below depth 16. **The registered cap is 12000.
So I predict UNRESOLVED at the cap, with boxes pending and no depth stop, for want of about 1600 boxes.** A cap of 20000 with the same rule should
close. My evaluator is a little wider than the 80-bit one, which can only lower the count slightly.

## 5. What a PASS would and would not imply

It would imply (A) and (B) at this one coupling pair, on this one graph. It would also hold in some neighborhood of the coupling pair, by continuity, with no stated size.

It would **not** imply:

- **Any other coupling.** Neither the interval between s = 1 and 2.3898 nor s = 2 is covered.
- **Any larger spatial graph.** For n disjoint corners the row ratio is (1+e)^n - 1. At the identity row, e >= .02575 (double precision, tail included).
  For n = 5 this gives .1355 > 1/8. So the criterion (A) fails for five independent corners, although there the true contraction does not change
  with n. The criterion is not stable in volume, even without interaction. This is an obstruction to the method and not to the angle.
- **Any gluing** of corners that share links, and any statement on the periodic lattice.
- **A mass or a rate at a physical scale.** The rate log(7/4) per time step belongs to this finite graph.
- **A continuum statement,** a running coupling, or SU(N) for N > 2.
- **The size of the supremum of e.** Only the bound 1/8.

## 6. Requested changes

- **P1.** Replace the use of the N38d floor by Lemma F, or list N38d among the premises. The labels name only N38g and N38h.
- **P2.** Say that the cover is over rows, and that pins and periods enter by the convexity step of N38g. "All-pin" can otherwise be read as a cover of pins.
- **P3.** "A negative value of (1), or a failed upper test, would exclude this stronger polynomial sufficient criterion at most" joins two cases. A
  negative value at a row excludes the criterion. A box with a negative lower bound excludes nothing.
- **P4.** State (B) for every stride. The proof gives it at no cost.
- **P5.** Add the five-corner example to the scope, so that a PASS is not read as a step toward volume.

# Part B. The outputs, opened after Part A was committed (234542634)

Opened: the primary checkpoint and log (d11366841), the note at ced80fe18, and the Grok verifier's registration, result and
verdict (6f056ea6e).

## Result of Part B

**No mismatch. The claimed decision, UNRESOLVED, follows from the registered rule and from the proof.** The global sign at the isotropic
point stays open. The run stopped at the registered limit of 240 seconds, after 3750 boxes, with 1976 subtrees pending.

| Check of the recorded cover (mode `leaves`, frozen in 14d453f1f) | Outcome |
|---|---|
| Leaves and pending subtrees partition all eight charts | yes; none repeated, none nested |
| 891 accepted boxes under my own evaluator | all accepted; least bound 2.2384e-4 |
| Largest difference from the recorded bounds | 8.9e-13 |
| Replay of the registered queue order for 3750 boxes | gives exactly the recorded pending set |
| Boxes that were split although my evaluator accepts them | none |
| Status by the registered rule | UNRESOLVED, as recorded |
| Share of the parameter volume | accepted 61.4 percent, pending 38.6 percent |

- *Source.* `cover.py` did not change after its freeze. The registration changed once, in eede2ef6c, before the run: it now says that the Bessel sums
  use k = 0,...,48, which is what the frozen code does.
- *Counts.* 7956 and 3132 terms, as in my blind reconstruction.
- *The verifier.* Its least bound on the same boxes is .0415 against the primary's 2.2e-4. This is not a contradiction. Both are lower bounds
  of the same quantity, and the verifier expands the mean square separately. Its registration discloses that Codex repaired its interface and
  acceptance logic before any output.
- *Wording.* The note, the verifier result and the tracker summary all say that no global sign follows. That is correct.

**My blind prediction was right in the status and wrong in the reason.** I predicted that the cap of 12000 boxes would stop the run. The time
limit stopped it first. I had not compared the two limits.

## What the partial result suggests

The two registered limits did not fit together. At the recorded speed, 3750 boxes in 240 seconds, 12000 boxes take about 770 seconds, and
the estimated 13640 boxes of a complete run take about 870 seconds. The blind estimates show no negative row and a least P near .37, so
the recorded obstacle is the budget and not the sign.

- **P6.** Before building a new representation, register a separate rerun of the same frozen rule with a cap of 20000 boxes and 1500 seconds, or the same rule in
  compiled code. My compiled evaluator needs about 3 milliseconds per box, so a complete run would take under a minute. The estimate says this should close; it does not prove it.
- The follow-up must be a new registered packet, as the N38i registration requires. It must not resume this run.

## Evidence

Registration, program outputs and order of work: `ledger/evidence/YM-N38ir-opus/`. Program: `Rust/exact-transfer/examples/ym_n38ir_review.rs`.

    rustc --edition 2021 -O -C codegen-units=1 -o BUILD/review ym_n38ir_review.rs
    BUILD/review invariance|charts FEATURES STATES
    BUILD/review moments|estimate|cost FEATURES STATES GRAM
    BUILD/review leaves FEATURES STATES GRAM COVER

FEATURES and STATES are the N38e tables, GRAM is the N39d table (digests as registered in N38h), COVER is `cover-primary.json` at d11366841, SHA-256
401ef88589fd60b606fb1a1070505977b69ea243f9cdc470234ad83835047408. One CPU core at nice 19, about 11 minutes, under 10 MB. No GPU.

Commits d11366841, ced80fe18, eede2ef6c and 6f056ea6e are on the N38i branches and not on this one; a gathering must keep them or replace the hashes.

## Not done / not checked

- I did not run a complete cover. The sign belongs to N38i.
- The three designs added to the N38i note after the freeze (mean-variance box, Bernstein form, invariant coordinates) and the N38j packets are not reviewed.
- N38g was rederived here for its use in N38i only. N38f, N40 and the N38d floor were not reviewed.
- The tail formula of N38h was rederived and reevaluated in double precision; its directed value was not recomputed with directed rounding.
- The feature table is taken from N38e. V1 tests its invariance and degrees, not its spin-network origin.
- Lemma F has had no independent check.

## Questions for the strategist

1. Who owns the rerun of P6? It is short, and a complete cover would settle the isotropic one-stride sign on this corner.
2. The five-corner example shows that the row criterion is not stable in volume. Should the next corner packets aim at the contraction v itself instead of e?
