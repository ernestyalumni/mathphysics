# YM-GLUE8s. Static domination of bad pins suffices: Question S for every theta < 1, in every dimension

Author: `claude-fable52-g8` (sections 1 to 8 written on Claude Opus 5.6, December 24, 2026; revised on Claude Fable 5.2, December 25, after the readings named in section 8). Branch `ym/YM-GLUE8-claude-fable52-g8`. Paper only; no program was run.
Question S is stated in YM-GLUE4, section 8. It was open for 0 < theta < 1 in more than one dimension (YM-GLUE8, section 3).

**Status (December 30, 2026): Theorem 3 is proved in Lean (packet YM-GLUE8L, checked by the kernel). An audit by another model family accepts Theorems 1 and 4 and Proposition 5 and asked for a repair of Corollary 6, which this version makes. The two registered checks ran and all predictions hold.** See the labels at the end of section 8. "Resume here" says what is to be done.

## Result

1. **Question S has the answer yes (Theorem 1).** If the influence sum between good pins is theta < 1 and P(all blocks of N have bad pins) <= z^|N| for the stationary law, then covariances decay exponentially, uniformly in the volume, as soon as z <= z_0. The constants z_0 and the rate depend on theta and the geometry of the blocks only. The dimension is arbitrary.
2. **Lattice gauge theories (Theorem 2).** The same holds for agreement modulo gauge, that is, with hypothesis (G) of YM-GLUE4. So in Theorem 2 of YM-GLUE4 the escape hypothesis (E), a statement about every start, can be replaced by static domination, a statement about the Wilson measure alone.
3. **A one-box criterion that excuses rare boundary values (Theorem 3).** If in a box of three cells per side the boundary values influence the central cell by at most delta < 1/(5^D - 3^D) (1/544 in D = 4), except for boundary values that are dominated by a product law with constant z <= z_0(D, delta), there is a gap. Here z_0 does not depend on the size of the cells. This is a statement at one fixed coupling. Nothing follows for the continuum limit unless the criterion holds with cells of bounded physical size as the spacing goes to 0, and that is not examined.
4. **The lemma (L3) of YM-GLUE16 (Theorem 4).** It holds in the counting form for a frozen environment. The multiscale grouping of bad blocks that YM-GLUE8q left open is not needed.
5. **The domination from reflection positivity (Proposition 5, Corollary 6; section 9).** For a reflection-positive field the domination of the bad boundary values on every torus follows from one number, computed on the torus of ten cells per side, and a lower bound of the pressure. So the criterion of Theorem 3 refers to finite objects only. Proposed by the acting PI; Corollary 6 was repaired after an audit.
6. **Formal and numerical status.** Theorem 3 is proved in Lean by another argument (YM-GLUE8L). Lemma 1 and Proposition 5 passed two registered exact checks on small systems (section 10).
7. **Not given.** Neither (G) with theta < 1 nor the domination is shown for SU(2) outside strong coupling. The constants are qualitative: for single sites in D = 4 and theta = 1/2 the proof gives log(1/z_0) of order 1e45; for Theorem 3 the Lean proof gives 4.2e12 and the proof of this note 6e16 (section 8). Nothing here concerns the continuum limit.

## 1. Setting and theorem

*Field.* A discrete torus of dimension D. V is a finite set of variables, each located at a site, at most v_1 at one site; |x - y| is the maximum distance of the sites. Each variable takes values in a Polish space with a reference probability. The law m has a density that is a finite product of strictly positive, bounded, measurable factors.
For Lambda in V, m_Lambda( . | s) is the conditional law on Lambda given the values s off Lambda. It is given by a formula for every s, and it reads s only on dLambda, the variables off Lambda that occur in a common factor with a variable of Lambda.

*Blocks.* BB is a family of subsets of V that covers V (the blocks of one round). For every B in BB the set B with dB has diameter at most n_*, |B| <= b, and every variable lies in at most b_0 blocks. For every B a measurable set of values on dB is called good; otherwise the pins of B are bad.

- **(G)** For any two good pins xi, xi' of B there is a coupling of m_B( . | xi) and m_B( . | xi'), measurable in (xi, xi'), with

      E #{x in B : x_x != x'_x} <= sum over y in dB with xi_y != xi'_y of c_B(y),      theta = max_y sum over the B with y in dB of c_B(y) < 1.

- **(D)** m( the pins of every B in N are bad ) <= z^|N| for every N in BB.

**Theorem 1.** For all D, v_1, b, b_0, n_* and theta < 1 there are z_0 > 0, c > 0 and C such that (G) and (D) with z <= z_0 imply, on every torus and for all bounded f, g that depend on the variables in A and in A',

    |Cov_m(f,g)| <= C^{|A|+1} osc(f) osc(g) e^{-c dist(A,A')}.

*Idea.* Two copies are revealed cell by cell around the places where they differ. A cell at distance L from all differences is revealed with a new difference with probability at most delta, unless some block near it has bad pins with conditional probability above a threshold lambda (an alarm). L and lambda depend on theta and the geometry only, not on z.
In an alarm the pins of that block are revealed. They are bad with probability at least lambda, so in a long exploration a fixed fraction of the alarms find bad pins, and by (D) this has a small probability per step once z is small against a constant that depends on lambda and L.

## 2. One step

**Lemma 1.** Let J be a subset of BB, Lambda the union of its blocks, s and s' values off Lambda, and D_0 the set of variables off Lambda at which s and s' differ. For B in J let beta_B(s) be the probability under m_Lambda( . | s) that the pins of B are bad. Put eta_B = 0 if all pins of B are off Lambda and s = s' on them, and eta_B = min(1, beta_B(s) + beta_B(s')) otherwise.
Let eps > 0 with theta e^{eps n_*} < 1 and c_0 = 1 - theta e^{eps n_*}. There is a coupling of m_Lambda( . | s) and m_Lambda( . | s') such that rho(x) = P(x_x != x'_x) satisfies, for every x_0 in Lambda,

    c_0 rho(x_0) <= sum_{y in D_0} e^{-eps |y - x_0|} + b sum_{B in J} eta_B e^{-eps dist(x_0,B)}.          (1)

*Proof.* Take a coupling that minimizes the expected number of differences in Lambda; it exists, because the couplings form a weakly compact set and the cost is lower semicontinuous. For B in J redraw B in both copies, given the values off B: by (G) if both pins are good, equal if the pins agree, independently otherwise. The result is again a coupling of the two laws, since B lies in Lambda.
Only the values on B change. By minimality, with rho = 1 on D_0 and 0 elsewhere off Lambda,

    sum_{x in B} rho(x) <= sum_{y in dB} c_B(y) rho(y) + b eta_B,

because the pins differ and are bad in one copy with probability at most eta_B. Let w(x) = e^{-eps |x - x_0|} and multiply by the maximum of w on B, which is at most e^{eps n_*} w(y) for every y in dB and equals e^{-eps dist(x_0,B)}. Sum over B in J. Every x in Lambda lies in some B in J, so

    sum_{x in Lambda} w(x) rho(x) <= theta e^{eps n_*} sum_{y in Lambda or D_0} w(y) rho(y) + b sum_{B in J} eta_B e^{-eps dist(x_0,B)}. QED

(The minimizer can be chosen measurably in (s,s'), or replaced by a measurable coupling that is minimal up to an error; the error enters (1) additively and is taken to 0.)

## 3. The exploration

*Cells.* Cut each period into intervals of length between L and 2L - 1 (one interval if the period is shorter than L), L >= 8 n_*. The products of intervals are the *cells*, and the coarse distance of two cells is the maximum distance of their positions on the cycles of intervals. Cells at coarse distance at least 2 have distance at least L + 1. A point at distance at most L from a cell Q lies in a cell at coarse distance at most 1 from Q.

*State.* A set J of blocks, Lambda the union of J; values s, s' off Lambda (the *revealed* values of the two copies); a set I of *infected* cells; a set of *treated* cells. **To remove a set S** is to delete from J all blocks that meet S. The variables that leave Lambda are then revealed; they lie within n_* of S, and all of S is off the new Lambda.

*Start.* Draw the values on A independently in the two copies, with the law m. Remove A and reveal the other new variables independently from their conditional laws. I is the set of cells that meet A. No cell is treated.

*Step.* Let Y be the set of cells at coarse distance exactly 2 from I that are not treated. If Y is empty, stop. Otherwise let Q be the first cell of Y in a fixed order. A block B in J is *alarmed* if dist(B,Q) <= L/2 + n_*, some pin of B is in Lambda, and beta_B(s) > lambda or beta_B(s') > lambda.

- *Test.* If there is an alarmed block, take the first one, B. Remove dB, and reveal the new variables by any coupling of the two conditional laws. Add to I all cells that meet dB; there are at most 2^D.
- *Trial.* If there is none, take the coupling of Lemma 1 for the current J, Lambda, s and s', before Q is removed. Then remove Q and give the new variables, in both copies, the values they have under this coupling; the rest of the coupling is discarded. Q is now treated. If the copies differ at one of the new variables, the trial *fails*, and Q is added to I.

*Three facts.*

(i) *Each copy has the law m.* Let F_t be the past after t steps: the revealed values of both copies and all choices made. The rule that selects step t+1 is a function of F_t. Given F_t, the new values of the first copy have the law that m_Lambda( . | s) gives to the new variables, with the Lambda and s of time t, whatever coupling is used; those of the second copy have the law given by m_Lambda( . | s'). At the end the remaining variables of each copy are drawn from its conditional law.
The number of steps is bounded. By induction backward from the last step, the completed first copy has, given F_t, the law m_Lambda( . | s) on the Lambda of time t: if this holds at time t+1, then given F_t the new values have the marginal law and the rest has the conditional law given them, and these compose to m_Lambda( . | s).
At t = 0 this says: given the two initial values x_A and x'_A, the first completed copy has the law m( . | x_A) and the second m( . | x'_A). The initial values are independent with the law of m on A. So each copy has the law m. Formula (3) uses the conditional statement.

(ii) Every revealed variable at which the copies differ lies within n_* of a cell of I. This holds at the start and after each test and each trial.

(iii) The exploration stops: a trial treats a new cell, and a block that was tested has all its pins off Lambda and is never alarmed again. When it stops, all cells at coarse distance 2 from I are treated, so no variable of Lambda lies in them. Let Lambda_out be the set of all variables of Lambda in cells at coarse distance at least 3 from I. The rest of Lambda lies in cells at coarse distance at most 1 from I. Two such cells have coarse distance at least 2, so their distance is at least L + 1 > n_*, and no factor joins variables at a distance above n_*. So no factor joins Lambda_out to the rest of Lambda.
The variables of dLambda_out are revealed, and they lie in cells at coarse distance at least 2 from I, so by (ii) s = s' on dLambda_out.
So the two conditional laws on Lambda_out are equal, and they are independent of the rest. Draw Lambda_out equal in both copies. Then the copies agree on every cell at coarse distance at least 2 from the final I.

**Lemma 2 (trials).** If theta = 0, put 1/2 in the place of theta from here on; the proofs use only that the sums in (G) are at most theta. Let eps = log(1/theta)/(2 n_*), so that c_0 = 1 - theta^{1/2}, and G(eps) = sup_x sum_{y in V} e^{-eps |x - y|}. Given the past, a trial fails with probability at most

    delta(L,lambda) = v_1 (3L)^D c_0^{-1} [ (1 + b b_0) G(eps/2) e^{-eps (L/4 - n_*)} + 2 lambda b b_0 G(eps) ].          (2)

*Proof.* The new variables x_0 lie within n_* of Q, so there are at most v_1 (2L + 2 n_*)^D of them. Differing revealed variables lie within n_* of I, hence at distance at least L - 2 n_* from x_0. A block with dist(x_0,B) <= L/2 has dist(B,Q) <= L/2 + n_*. If all its pins are revealed, they lie within L/2 + 2 n_* of Q, so at distance more than n_* from I, and by (ii) they agree: eta_B = 0.
Otherwise it is not alarmed, and eta_B <= 2 lambda. For the other blocks use eta_B <= 1. Insert this in (1), and use sum_B F(dist(x_0,B)) <= b_0 sum_y F(|x_0 - y|) for decreasing F >= 0 and e^{-eps r} <= e^{-eps r/2} e^{-eps r_0/2} for r >= r_0. QED

## 4. The count

By (iii), Cov_m(f,g) = (1/2) E (f - f')(E(g | x_A) - E(g | x'_A)) for x_A, x'_A independent, so

    |Cov_m(f,g)| <= (1/2) osc(f) osc(g) P( the final I has a cell at coarse distance at most 1 from a cell that meets A' ).          (3)

Every cell that joins I is within coarse distance 3 of an earlier cell of I: 2 for a trial, and for a test the pins of B lie within L/2 + 2 n_* <= L of Q. Two sites in cells at coarse distance k have distance at most 2L(k+1). So with n = dist(A,A') the event in (3) requires that I grows by at least (n/(2L) - 2)/3 cells. Let M be an integer with 1 <= M <= (n/(2L) - 2)/3 and M >= |A| + 2^D.
Stop the exploration when I has grown by at least M cells. At that time |I| <= K_0 := |A| + M + 2^D <= 2M, because one step adds at most 2^D cells. Let T_1 be the number of tests, T_2 of trials and T_f of failed trials so far. Then

    M <= 2^D T_1 + T_f,      T_2 <= 5^D K_0,

the second because each treated cell was at coarse distance 2 from I and is treated once. One of three things happened.

(a) *T_f >= M/2.* By (2) and the bound on T_2 the probability is at most binom(5^D K_0, h) delta^h with h = ceil(M/2), so at most (4 e 5^D delta)^{M/2} if the base is at most 1.

(b) *T_1 >= h_1 := ceil(M/2^{D+1}), and fewer than lambda h_1/2 of the first h_1 tested blocks have bad pins in the copy that gave the alarm.* Given the past, a tested block has bad pins in that copy with probability above lambda, by (i). So the number of successes dominates a binomial variable, and the probability is at most e^{-lambda h_1/8}.

(c) *T_1 >= h_1, and at least lambda h_1/2 of these blocks have bad pins in the copy that gave the alarm.* Then in one of the two copies at least h_2 := ceil(lambda h_1/4) distinct blocks have bad pins, and all of them meet cells at coarse distance at most 3 from I. The set I is obtained from the cells that meet A by adding cells at coarse distance at most 3 from earlier ones. Such a set with at most K_0 cells is determined by a binary word of length 7^D K_0 (for each cell of I, in the order of a search from A, the list of its neighbors that belong to I).
Given I there are at most 7^D K_0 v_1 (2L)^D b_0 blocks near it. Each copy has the law m, so by (D) the probability is at most 2 * 2^{7^D (1 + v_1 b_0 (2L)^D) K_0} z^{h_2}.

*Choice of constants.* First take L >= 8 n_* so large that the first term of (2), with its prefactor, is at most e^{-2}/(8 e 5^D). This is possible because eps > 0 depends on theta and n_* only, so that term tends to 0 as L grows. Then take lambda <= 1 so small that the second term is at most the same number; it is linear in lambda. Then 4 e 5^D delta(L,lambda) <= e^{-2}. Then take z_0 with

    2^{2 * 7^D (1 + v_1 b_0 (2L)^D)} z_0^{lambda/2^{D+3}} = e^{-1}.          (4)

With kappa = lambda/2^{D+4} the three probabilities add up to at most e^{-M} + e^{-kappa M} + 2 e^{-M} <= 4 e^{-kappa M}. Together with (3) this proves Theorem 1, with c = kappa/(6L) and C a function of the same constants. QED

## 5. Lattice gauge theories: agreement modulo gauge

The variables are the links of a torus, U_l in a compact group, with Haar measure as reference and gauge-invariant factors of finite range (the Wilson action). A gauge transformation g acts by (gU)_l = g_x U_l g_y^{-1} for l = (x,y). Write int(B) for the set of sites all of whose links lie in B.

- **(G')** Good sets are gauge invariant. For any two good pins xi, xi' of B there are x with the law m_B( . | xi), x' with the law m_B( . | xi') and a gauge transformation h that is trivial off int(B), such that E #{l in B : x_l != (h x')_l} is at most the sum of c_B(y) over the y in dB with xi_y != xi'_y. The constant theta is defined as in (G).

This is (G) of YM-GLUE4. (D) is unchanged.

**Lemma 3 ((G') implies (G)).** Let (x, x', h) be as in (G'), and let k have the Haar law on the compact group of the gauge transformations that are trivial off int(B), independent of (x, x', h). Then (kx, khx') is a coupling of m_B( . | xi) and m_B( . | xi'), and it differs at the same links as x and hx'. So (G) holds with the same c_B(y).

*Proof.* A transformation that is trivial off int(B) moves no link outside B, hence no pin, and it preserves the block laws, because the reference measure is Haar and the factors are gauge invariant. So kx has the law m_B( . | xi). Given (x', h) the transformation kh again has the Haar law, so it is independent of x', and khx' has the law m_B( . | xi'). Finally (kx)_l = (khx')_l exactly when x_l = (hx')_l, since both sides carry the same k. QED

The converse is trivial (h = 1). So for gauge-invariant good sets a count modulo gauge transformations inside the block is the same hypothesis as a plain count.

**Theorem 2.** For the Wilson action, (G') and (D) with z <= z_0 give the bound of Theorem 1, with the same constants. Hence the transfer matrix in any lattice direction, on gauge-invariant functions, has a gap at least c, uniformly in the volume.

*Proof.* Lemma 3 and Theorem 1 give the bound. *Gap.* Let f be a bounded gauge-invariant function of the links of one time slice. At fixed spatial torus the covariance of f and its translate by t is at most C_f e^{-ct} for every time period at least 2t. Let the period tend to infinity. The functions f times the vacuum are dense, so the normalized transfer matrix has its spectrum off the vacuum in [0, e^{-c}]. QED

*Remarks.* (i) Lemma 3 is due to `claude-mac-b` (tracker item 13, comment 3044); the acting PI checked it (comment 3048), and so did I. The first version of this section (commit 6f4bec4e7) proved Theorem 2 directly, by carrying a gauge transformation of the second copy through the exploration. That proof was read without objection and is no longer needed.
(ii) The bound holds for all bounded f and g, gauge invariant or not. This is consistent: for supports that share no site, Cov(f,g) is the covariance of the averages of f and of g over the gauge transformations at the sites of their supports, and these averages are gauge invariant.
(iii) What (G') demands is unchanged: it includes pairs of good pins that differ by a gauge transformation of the surroundings, for example a center sheet that crosses the block (YM-GLUE4, section 3).

## 6. A finite-size criterion in which rare boundary values are excused

In sections 2 to 4 the condition (G) serves only to bound the failure probability of a trial. One can assume that bound for one box, and then the constants do not depend on the box.

*Setting.* The field of section 1, with interaction range at most L; no blocks. Cells and coarse distance as in section 3. For a cell Q let K_1(Q) be the union of the cells at coarse distance at most 1 from Q, and Sh(Q) the union of those at coarse distance exactly 2. For a union S of cells of K_1(Q) other than Q, the conditional law on K_1(Q) minus S, given the values sigma on S and xi off K_1(Q), reads xi on Sh(Q) only. Write p_{Q,S}( . | sigma, xi) for its marginal on Q.
For every Q and S let a measurable set of values (sigma, xi) on S and Sh(Q) be called good. Let E_Q be the event that for some S the values of the field on S and Sh(Q) are not good.

- **(F)** || p_{Q,S}( . | sigma, xi) - p_{Q,S}( . | sigma, xi') || <= delta for all Q and S and all good (sigma, xi), (sigma, xi') with the same sigma, in total variation.
- **(D_E)** m( E_Q for all Q in N ) <= z^|N| for every set N of cells with mutual coarse distances at least 5.

**Theorem 3.** Let delta < 1/(4 e^3 5^D). There are z_0 > 0, c > 0 and C, which depend on D and delta only, such that (F) and (D_E) with z <= z_0 imply, for every L, every torus and every such field,

    |Cov_m(f,g)| <= C^{|A|+1} osc(f) osc(g) e^{-c dist(A,A')/L}.

*Proof.* Choose lambda with delta + 2 lambda <= 1/(4 e^3 5^D). Explore with whole cells: Lambda is the union of the cells that are not revealed, and the copies differ on cells of I only. Start with the cells that meet A. At each step let Q be the first cell that is not treated and has coarse distance exactly 2 from I. If m_Lambda(E_Q | s) > lambda or m_Lambda(E_Q | s') > lambda, *test* Q: reveal all cells at coarse distance at most 2 from Q and add them to I (at most 5^D cells).
Otherwise make a *trial*: reveal Q by a maximal coupling of the two conditional laws, and add Q to I if the copies differ. In a trial let S be the union of the revealed cells of K_1(Q). They have coarse distance at least 1 from I, so the copies agree on them; let sigma be the common value.
The conditional law of x_Q in the first copy is the mean of p_{Q,S}( . | sigma, xi) over the conditional law of xi, and (sigma, xi) is good with probability at least 1 - lambda; the same for the second copy. By (F) the two laws have distance at most delta + 2 lambda, so a trial fails with probability at most 1/(4 e^3 5^D).
Facts (i) to (iii) of section 3 hold as before. In the count of section 4 a step adds at most 5^D cells to I, at coarse distance at most 4 from I. So M <= 5^D T_1 + T_f, and T_2 <= 5^D K_0 with K_0 = |A| + M + 5^D <= 2M. Case (a) has probability at most e^{-M}. In case (b), with h_1 = ceil(M/(2 * 5^D)), the bound is e^{-lambda h_1/8}.
In case (c) one copy has at least lambda h_1/4 distinct tested cells with the event E_Q, among them at least h_2 >= lambda h_1/(4 * 9^D) with mutual coarse distances at least 5, all at coarse distance 2 from an earlier I. The probability is at most 2 * 2^{2 * 9^D K_0} z^{h_2}. Take z_0 with 2^{4 * 9^D} z_0^{lambda/(8 * 45^D)} = e^{-1}. QED

**Remarks.**
1. *Gauge theories.* (F) modulo gauge: for good (sigma, xi), (sigma, xi') there are x, x' with the two conditional laws on K_1(Q) minus S and a gauge transformation h, trivial off int(K_1(Q) minus S), with P( x_Q != (h x')_Q ) <= delta. With an independent Haar-distributed transformation k as in Lemma 3, (kx, khx') is a plain coupling with the same property, so (F) itself holds. Theorem 3 then gives a gap at least c/L.
2. *The threshold.* With the sharper count T_f >= (1-u) M, T_2 <= (5^D - 3^D) K_0 and a Chernoff bound, every delta < 1/(5^D - 3^D) is admitted; that is 1/544 in D = 4.
3. *A canonical good set.* Let q_{Q,S}( . | sigma) be any kernel from the values on S to laws on the values of Q, and call (sigma, xi) good if || p_{Q,S}( . | sigma, xi) - q_{Q,S}( . | sigma) || <= delta/2. Then (F) holds by the triangle inequality, and the whole hypothesis is (D_E). The natural choice is the conditional law of x_Q given sigma on S under m; then E_Q is the event that the boundary at distance L influences Q by more than delta/2, and (D_E) says that this event is dominated by a product law with a small constant.
   If the same good sets are wanted on tori of all sizes, as in section 9, take one fixed kernel, for example that of one reference torus.
   For a single cell and the natural choice this is an estimate in mean under m: m(E_Q) <= sum over S of (2/delta) E_m || p_{Q,S}( . | x_S, x_Sh) - p_{Q,S}( . | x_S) ||. The domination over many cells is a further condition, and it cannot be dropped (YM-GLUE4, Proposition 3).
4. *Relatives.* With no bad values (z = 0) this is a criterion of the type of Dobrushin and Shlosman, for boxes from which any set of neighbor cells has been removed. The sets S are needed: a condition for full boxes only does not control the field next to a revealed cell.

## 7. A frozen environment: the lemma (L3) of YM-GLUE16

Let omega be an environment with law nu, and for each omega let m_omega be a field as in section 1, with the same V and BB. Now "B is good" is an event of omega.

- **(L1'')** For good B, (G) holds for all pins xi, xi' of B, with c_B(y) that may depend on omega and theta < 1 uniformly in omega, where the sum that defines theta runs over the good blocks.
- **(L2)** nu( all B in N are bad ) <= z^|N| for every N in BB.

**Theorem 4.** There are z_0 > 0, c > 0 and C, which depend on theta and the geometry only, such that z <= z_0 implies E_nu |Cov_{m_omega}(f,g)| <= C^{|A|+1} sup osc(f) sup osc(g) e^{-c dist(A,A')}, for f and g that may depend on omega.

*Proof.* Fix omega. In Lemma 1 let eta_B = 0 for good blocks and for blocks whose pins are off Lambda with s = s' on them, and eta_B = 1 otherwise. In the exploration a block of J is alarmed if it is bad, has a pin in Lambda and satisfies dist(B,Q) <= L/2 + n_*. Then Lemma 2 holds with lambda = 0. In section 4, case (a) is unchanged, uniformly in omega.
In the other case T_1 >= h_1 = ceil(M/2^{D+1}), so omega has at least h_1 bad blocks near a set I of at most 2M cells. By (L2) this has nu-probability at most 2^{2 * 7^D (1 + v_1 b_0 (2L)^D) M} z^{h_1}. QED

*What this changes in YM-GLUE8q.* The step that was missing there, a grouping of the bad blocks into regions with collars on every scale, is not needed. The exploration never looks at the bad set as a whole; it starts afresh at each difference. Theorem 4 of YM-GLUE8q remains valid as a statement for fixed omega.

*The form with a core.* (L1) of YM-GLUE16 counts the differences in the core of a cube only. Then the right form is (F) of section 6 for fixed omega, with "good" an event of omega near Q: the two laws are close on the core cell Q for every set S of neighbor cells that are held at equal values. The condition for the full cube (S empty) alone is not enough for this proof. YM-GLUE18 measured the full cube.

## 8. Constants, tests, and attempts to break the proof

*Size of the constants.* The Lean proof of Theorem 3 (YM-GLUE8L, by another argument) has explicit constants for D = 4 and delta = 1/1088: z_0 = 13600^(-446,148,000,000), that is log(1/z_0) = 4.2e12, and a decay factor exp(-1/48,960,000) per two cells. The proofs of this note give worse ones (computed from (2), (4) and Theorem 3 as written, D = 4). Theorem 3 with delta near 0: lambda = 1.0e-5 and log(1/z_0) = 6e16. Theorem 1 for single sites with nearest neighbors (n_* = 2): L = 1,456 and log(1/z_0) = 3e45 for theta = 1/2; L = 12,232 and 9e56 for theta = .9. I made no attempt to optimize. The main losses are the union over all shapes of the explored region, which costs a constant per infected cell while a bad block is found only once in 1/lambda tests, and the threshold lambda itself.
So Theorem 1 settles the principle, and it is of no use with a measured z. Theorem 3 is better in one respect: z_0 is fixed and L is free, so it suffices that the domination constant of the cells tends to 0 as L grows.

*Where each hypothesis enters.* (G) enters in Lemma 1 only. (D) enters in case (c) only, for each copy alone. No property of the pair is assumed.

*Tests on known cases.*

1. *Slow columns* (YM-GLUE4, Proposition 3). A column stays bad for k steps with probability of order e^{-ak}, so (D) requires z >= e^{-a}. The theorem then says that small z forces a gap, as is true. With one-block rarity in place of (D) the theorem is false, by the same model.
2. *Bad pins made at good pins* (YM-GLUE8, section 3.2: values 0, 1, 2, a redraw at good pins makes bad pins with probability theta/(2D) however small z is). This example excludes every proof that uses a uniform conditional bound on bad pins. Here such pins give an alarm if theta/(2D) > lambda, they are tested, and a fraction of the tests finds a 2.
3. *The Ising model*, good = all pins equal: 1 - theta is about 2 z^{2D}, and there is order at low temperature. The theorem needs z <= z_0(theta), and z_0(theta) from (4) is far below ((1 - theta)/2)^{1/(2D)}. No contradiction.
4. *Massless fields* (YM-GLUE10). A massless scalar passes any test of the form "influence on the core at most delta" when the threshold does not depend on the ratio of box to core. In Theorem 3 the ratio is 3 and the threshold is 1/(5^D - 3^D). The averaged influence of the massless scalar at this ratio is at least about 3^{-D/2}/pi, that is .035 in D = 4, against 1/544 = .0018. So it fails, at every scale.
   With r cells between Q and I in place of one, the threshold is of order r^{-(D-1)}, the power that YM-GLUE10 names as sufficient. For Theorem 1, theta >= 1 for the massless fields (YM-GLUE4, Proposition 4).
5. *Center sheets.* For the Z_2 gauge theory at weak coupling flux is rare, but pins that differ by a gauge transformation with -1 on part of the surroundings of a block force a sheet of differing links through the block. So (G') fails, as it must, since winding loops are ordered.

*Points of the proof that I tried to break.*

1. *Is the new value of a copy drawn from its own conditional law?* The next cell depends on both copies, and the coupling is chosen from both. Given the past the marginal of the first copy is m_Lambda( . | s). So by induction from the last step backward the completed first copy has the law m, whatever rule selects the cells. In a trial only the values on the new variables are kept from the coupling of Lemma 1; the rest is forgotten.
2. *Can a block be redrawn if part of it is revealed?* It cannot, and this is why Lambda is always a union of blocks: removing a set deletes the blocks that meet it. Then every variable of Lambda lies in a block inside Lambda, and no factor in Lemma 1 is lost near revealed cells.
3. *Bad blocks that stay near Q after a test.* Their pins are revealed. If they lie near a cell at coarse distance 2 from I, their pins agree, and equal pins give equal outcomes. They cost nothing.
4. *Tests are not independent.* Only the conditional bound "bad with probability above lambda, given the past" is used, one test after the other. The tested blocks are distinct.
5. *Several cells may fail at once.* Trials are made one cell at a time, each given the past. So the number of failures among the first T trials is dominated by a binomial variable.
6. *Why the floor of YM-GLUE8, Proposition 3.1, disappears.* The floor of order z is the bound for one step. Here one step has the larger floor delta, but each step is a new trial given the past, and the set of places where the conditional probability of bad pins is high is not assumed to be rare; it is tested.

*Earlier work* (from memory, unverified). The exploration is that of disagreement percolation (van den Berg and Maes 1994) with cells in place of sites. Mixing in the presence of rare bad regions is treated by multiscale and graded cluster expansions (Frohlich and Imbrie 1984; Bertini, Cirillo and Olivieri, about 2004) and, with a conditional hypothesis, by Dobrushin and Pecherski (1983). I do not know a statement with unconditional domination of bad boundary values, and I claim no priority.
Within this program the seed criterion (YM-R134, YM-R138) is an earlier criterion that needs no condition on every boundary value; it lives on finite tori and has a far better constant (remark of the acting PI, tracker item 13, comment 3072). What the present note adds is locality, independence of reflection positivity in Theorems 1 to 4, and the tolerance of rare bad boundary values.

*Labels.* Lemmas 1 and 2, Theorems 1 to 3: **conjectured** (complete paper proofs). Readings so far, all of commit 6f4bec4e7 (tracker item 13, comments 3043 to 3045):
- the acting PI, same model family as the author, line by line: no error found in Theorems 1, 2 and 3;
- Kimi K3.1 Pro, another model family, on self-contained statements: sections 1 to 4 "correct with repairs", no false inequality (the five repairs of wording are made in this version: fact (i) written out, the definition of Lambda_out, the order of operations in a trial, the choice of L, the case theta = 0); Theorem 3 and its remark 2 correct;
- `claude-mac-b`, same family: no gap found in Theorem 3; a Lean proof of Theorem 3 is in work (packet YM-GLUE8L), by another argument (a supermartingale bound in place of the joint process).

Later readings, of the gathered commit 76a75868f:
- Kimi K3.1 Pro, audit YM-K31H (470626b52; tracker comments 3356, 3357): Theorem 1 accepted, Theorem 4 accepted, Proposition 5 accepted on the stated tori with even sides; Corollary 6 needed a repair of its quantifier over the tori, which is made in this version (hypothesis (Cov));
- Theorem 3 is **proved in Lean**: `Rare.rare_criterion` of packet YM-GLUE8L (`claude-mac-b`; tracker comments 3054, 3058), Mathlib only, three standard axioms, compiled from an empty folder and passed through the kernel checker. The statement page was compared with Theorem 3 by Codex (comment 3077, accepted), by Kimi K3.1 Pro (comment 3094, accepted as corrected) and by `claude-mac-a`. The formal proof is not the proof of this note. I have not read the Lean files.

Theorems 1, 2 and 4, Lemmas 1 to 3, Proposition 5 and Corollary 6 remain **conjectured** (paper proofs with the readings named). Lemma 3: three readers of one family. Lemma 1 and Proposition 5 also passed the registered exact checks of section 10. The numbers of this section: arithmetic. The remarks on known cases: checks by hand.
*Literature.* A web search by another agent (reported in comment 3045, not verified by me) found no earlier version; closest are Dobrushin and Pechersky (1983), who need a conditional moment bound at every boundary value, and the multiscale work on outer disorder named above. No priority is claimed.

## 9. The domination from reflection positivity: a criterion on one finite torus

Proposed by the acting PI (tracker item 13, comments 3043 and 3045). I checked the argument and wrote it out. An outside reader doubted that one torus can control all others; the step in question is Proposition 5 (a). The registered check A tests (a), (b) and (c) in two dimensions, and all hold (section 10). A later audit by the same reader's family accepts Proposition 5 (YM-K31H).

*Setting.* The field of section 6 on a torus T whose sides are multiples of 10L, with cells that are cubes of side L. Assume

- **(NL)** the density on each torus is the product of the translates, by all multiples of L, of finitely many local factors, the same on every torus; in every coordinate direction each factor depends on the variables of at most two adjacent lattice hyperplanes; and the family of factors is invariant under the reflections in the hyperplanes x_i = c, c a multiple of L.

Nearest-neighbor pair factors satisfy (NL), and so does the Wilson action with the usual action of reflections on links. Under (NL) there is a symmetric transfer operator between adjacent hyperplanes in every direction, and m is reflection positive with respect to these hyperplanes.

A *tile* is a closed cube of 5 cells per side; variables on a common face belong to both tiles. For an event E of the variables of one tile, Z_T(E) is the integral of the density over the configurations in which every tile of the tiling carries its multiply reflected copy of E, and Z_T is the integral over all configurations. T_0 is the torus of two tiles per side, and p = lim (1/|T|) log Z_T is the pressure per site.

**Proposition 5.** Assume (NL). For every such torus T:

    (a)  Z_T(E)^{1/#tiles(T)} <= Z_{T_0}(E)^{1/2^D} for every event E of a tile;
    (b)  (1/|T|) log Z_T >= p;
    (c)  for a set N of cells with mutual coarse distances at least 5 and events E_Q of the tiles K_2(Q), Q in N,

         P_T( E_Q for all Q in N ) <= prod_{Q in N} zstar(E_Q)^{1/5^D},      zstar(E) = Z_{T_0}(E)^{1/2^D} e^{-p (5L)^D}.

So on each such torus T, (D_E) holds with z_T = max over the cells Q of T of zstar(E_Q)^{1/5^D}. A use of Theorem 3 that is uniform in the torus needs a bound on the supremum of z_T over the tori; this is what the hypothesis (Cov) below provides.

*Proof.* (a) Fix the numbers of tiles in the directions 2, ..., D, and let direction 1 have 2k tiles. Let A be the operator from the functions on the hyperplane x_1 = 0 to those on x_1 = 5L whose kernel is the integral of the density of the slab between them over the configurations in which the tiles of the slab carry their copies of E; factors inside a hyperplane are shared in halves by the two slabs that it bounds.
The next slab carries the reflected pattern, so its kernel is the transpose. Hence Z_T(E) = Tr (A A^T)^k. The operator B = A A^T is nonnegative, and it is of trace class because the kernels are bounded and the reference measures are probabilities. For such B the number (Tr B^k)^{1/k} is the l^k norm of the eigenvalues, and it does not increase with k.
So Z_T(E)^{1/(2k)} <= Z_{T'}(E)^{1/2}, where T' has two tiles in direction 1 and the same sides otherwise. Repeat in the directions 2, ..., D.
(b) With n layers in direction 1, Z_T = Tr S^n with a symmetric S. For even n this is Tr (S^2)^{n/2}, so (1/|T|) log Z_T does not increase when an even side grows. A limit of non-increasing functions of the other sides is non-increasing. Let the sides tend to infinity one after the other.
(c) Split N into the 5^D classes of Q modulo 5 in each coordinate. For one class the tiles K_2(Q) belong to one tiling of T, and the chessboard estimate gives P_T( E_Q for all Q of the class ) <= prod_Q ( Z_T(E_Q)/Z_T )^{1/#tiles}, where Z_T(E_Q) refers to the tiling of this class and to the pattern reflected from the tile of Q. By (a) and (b) each factor is at most zstar(E_Q). Holder's inequality for the 5^D classes gives the claim. QED

The chessboard estimate is that of Frohlich, Simon and Spencer (1976) and of Frohlich, Israel, Lieb and Simon (1978), for reflections in hyperplanes through sites and functions of closed boxes; cited from memory.

- **(Cov)** The good sets are given by one rule: for a reference cell Q_0 and every union S of cells of K_1(Q_0) other than Q_0, a set of values on S and Sh(Q_0); for every cell Q of every torus the good sets are the translates. Then the event E_Q of every cell of every torus is the translate of one event E of the reference tile K_2(Q_0).

Under (NL) and (Cov) the condition (F) is a statement about the reference box alone, since the laws p_{Q,S} are determined by the factors inside the tile.

**Corollary 6 (a criterion on one finite torus).** Assume (NL), (Cov) and (F), and let p_low <= p. If

    Z_{T_0}(E)^{1/2^D} e^{-p_low (5L)^D} <= z_0^{5^D},          (5)

with z_0 = z_0(D, delta) of Theorem 3, then on every torus with sides in 10L N covariances decay as in Theorem 3, and the transfer matrix has a gap at least c/L. The left side of (5) is

    P_{T_0}( all 2^D tiles carry their copy of E )^{1/2^D} * exp( (5L)^D ( (1/|T_0|) log Z_{T_0} - p_low ) ).

*Proof.* By (Cov) and Proposition 5 (c), z_T <= zstar(E)^{1/5^D} <= z_0 for every such torus, with zstar computed with p_low in place of p, which only increases it. Theorem 3 applies on each torus with the same constants. QED

Without (Cov) the statement is false as a certificate: the first version of this corollary took the maximum over the cells of T_0 only, and good sets that are chosen differently on a larger torus are not controlled by it. The audit YM-K31H found this and gives a product field as an example. Alternatively one may assume the bound for the supremum of z_T over all tori directly.

So the hypotheses refer to finite objects: one box of three cells per side with its sets S, for (F); the torus of side 10L; and one number p_low.

**Remarks.**
1. *The pressure.* By (b) periodic tori bound p from above. (5) needs a bound from below, by another argument (free boundary conditions, or an expansion), and it must be sharp to within |log z_0| 5^D / (5L)^D per site.
2. *Is the criterion close to necessary?* Not proved. With a canonical good set of section 6 for one fixed kernel, (F) holds by definition, and (5) holds for large L if (i) the probability of E, the event that the shell at distance L influences the cell by more than delta/2 given some set of neighbor cells, tends to 0 faster than z_0^{10^D}, and (ii) log Z_{T_0} - p |T_0| stays bounded.
   Both are expected in a phase with exponential mixing, where (i) is exponentially small in L. Neither follows from a gap alone as far as I can see: (i) is a statement of mixing in total variation in mean, conditional on neighbor cells, and (ii) concerns the finite-size correction of the pressure.
3. *Size.* With z_0 as in section 8 the cell size needed is of the order of |log z_0| 5^D correlation lengths. This is a criterion in principle. Its use would need much better constants.

## 10. Two registered exact checks

Registration, programs, outputs and a record of how they were run: `ledger/evidence/YM-GLUE8s/` (`REGISTRATION.md`, `RESULT.md`), programs `Rust/exact-transfer/examples/ym_glue8s_chessboard.rs` and `ym_glue8s_lemma1.rs`. Exact computations in double precision, about 6 s each. All six registered predictions hold.

- **A, Proposition 5 in two dimensions** (Ising weights at four parameter sets, closed tiles of side 2 and 1, tori up to 16 x 8, nine events of a tile of which four are pseudo-random and several are not symmetric under reflections). (a): 168 cases, no violation. (b): monotone in 60 of 60 pairs, and never below Onsager's pressure. (c): 2,880 families of positions, 2,421 of them with tiles of different alignment classes, no violation, both for the bound on the torus itself and for the bound through zstar.
  The transfer computation agrees with enumeration in 5,896 comparisons. Recorded only: with translated copies in place of reflected ones (a) fails in 6 of 168 cases, so the reflections are needed; without Holder's exponent no violation occurred in these cases, which proves nothing.
- **B, Lemma 1** (ring of 7 sites with three values, single-site blocks and overlapping two-site blocks, good sets built so that theta < 1, minimizing couplings by exact optimal transport with a dual certificate). The inequality for each block, which is the step from minimality, holds in 17,100 of 17,100 cases and is attained with equality. Inequality (1) holds in 62,100 of 62,100 cases. For the independent coupling the block inequality fails in about 30 percent of the cases, so the test can fail.

*What this does and does not show.* The checks could have refuted Lemma 1 or Proposition 5, and did not. They are no proof, they concern small systems in one and two dimensions, and they say nothing about SU(2). The programs were written by two helper sessions of the author's model family and run by the author; `RESULT.md` says in what sense "run once" does not hold. No second implementation exists.

## Resume here

State on December 30, 2026. Done since the first version: the readings and the Lean proof named in the labels of section 8, the repair of Corollary 6, the two registered checks.

1. Section 9 has had one outside reader (YM-K31H) and no reader for the repaired Corollary 6.
2. For the program: which of the two forms is the better target for SU(2), (G') with (D), or (F) with (D_E) through Corollary 6; and whether any of them can be reached at cells of a feasible size. With the present constants none can: the cell must be of the order of |log z_0| 5^D correlation lengths.
3. Constants. The union over shapes costs a constant per infected cell, while a bad cell is found once in 1/lambda tests. A proof that avoids this would be needed before the criterion can be used.
4. Check the literature named in sections 8 and 9 (cited from memory), and the references that the outside readers did not open.
