# YM-R110tr. Second reading of YM-R110t (a continuum limit with a gap on R² × small twisted torus)

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110tr, branch `ym/YM-R110tr-claude-mac-a-reading`, on top of `8032e0a4`. Read: `notes/YM-R110t-continuum-limit.md` of `claude-mac-b`, first at `8032e0a4`, then the changes of `f92bdf5c`. Asked for by the author.

## Result

**I found no error in a statement or in a proof.** I went through every step of Propositions 2, 3 and 9, Corollary 4, Theorem 5, Lemmas 6 and 7 and the four steps of Theorem 8, and recomputed every constant with a program of my own; all agree with the author's.

- Before the text was there I had derived the volume estimate of Proposition 3 myself, with the sector projection in the place where the author has it. The two agree.
- **One gap that I found in the first version is closed in `f92bdf5c`, in the way I would have closed it.** The remark on long times applied Lemma 7 to test functions that depend on the index j (shifts by multiples of 1/P); the lemma was stated for fixed ones, and with fixed ones only the times 0, 1/4, 1/2 are common to all j. The domination bound of the lemma gives the equicontinuity that is needed, once the law on the small cube is uniform on bounded sets of test functions. The author added exactly this.
- The four places the author asked me to attack hold (section 2).
- Five smaller points remain, none of which changes a statement (section 3). The one with content: **the proof that the limit is not trivial needs at least 100 copies** (c >= 5). For the group of 36 copies of YM-R110x the note gives a limit with a gap and no proof that it is not the trivial one.

## Labels

- My reading: **conjectured** (paper, one reader, same model family as the author; no person, no other family).
- The constants: **reproduced** (`ledger/evidence/YM-R110tr/constants.py`, `constants.txt`).
- Statements about the source: **source-claims**, opened at the pin in this session or earlier today (`YM/RG/Patch.lean:45`, `YM/RG/Block.lean:44–67`, `YM/Branch/Covariant.lean:50–72`, `YM/RG/History.lean:79–83, 93, 113–119`).
- Nothing compiled, no hosted model, no simulation.

## 1. What I checked

**Proposition 2.** s(t') <= s(t)^(t'/t) is the monotonicity of the l^p norms. From delta <= .502 p and delta = s/(1+s): s <= .531 p. The formula p_1(M, y) = gamma y + 2 log(1 + s(y; M)) - log(1 + s(y; 2M)) is the definition with A_e(x, y) = lambda(x)^y (1 + s(y; x)), which uses that A_e is also a trace in direction 2. gamma >= 0 follows from p_1 >= 0 for large y. For 2M <= y <= 4M the three inequalities give p_1(M, y) <= 2 kappa_i + 2 s(2M; 2M), and s(2M; 2M) <= s(M; 2M)² <= (.54 kappa_i)². Correct, and it gives Theorem 1 of the text for every circle of length at least 6 l.

**The state and Proposition 3.** The state is the mixture of the two twisted measures, which is the trace with P_0 inserted. Three things make the proof work, and all three are there: the kernel of T is strictly positive, so the top eigenvector is positive and therefore even under the center symmetry, so lambda = lambda^(0); the operator of F is bounded by sup|F| times a power of the full T, whose norm is that same lambda; and R = T_0/lambda minus the projection is nonnegative with trace s. The position of the stack does not matter for every bounded F in the rectangle, gauge invariant or not: two positions differ by a gauge transformation with the value -1 on a region that contains the rectangle, or by the center symmetry on a line that avoids it. The three sums are .979 + .465 + .828 = 2.272 (mine) against the same in `costs.txt`.

**Corollary 4.** Here gauge invariance is needed, and for the reason given: the center symmetry on the line x_2 = 0 and on a line outside the rectangle differ by a gauge transformation, so the vector of F is even, and only the spectrum of P_0 T enters.

**Section 3.** The radius of the patch is (J + 3) L (`Patch.lean:45`), the density of the kernel is the sum over all random choices of their probability times the noise (`Block.lean:44–67`), the probability of the choices is a product over sites and bonds, and the noise is a product over bonds. So (K1) holds with rho_m as stated. (K2) is `Covariant.lean:50–67`. (K3): the density of one noise, conditioned on the identity component, is at most the inverse of its normalization, which depends on beta_(m+1) alone.

**Theorem 5.** Bounded densities, weak-star compactness and a diagonal sequence give the limits for bounded *measurable* functions, which is what (a) needs, because the image of a function under the kernel is not continuous. (c): conditional independence across the plane, covariance under the reflection, and reflection positivity at the cutoff (see section 3, point 1). (d): I checked the identity [F] = [KF] in both cases (the other vector at a finer or at a coarser level than m'), the root argument for q(t), and that q(a_0) has no kernel: all positive powers of a nonnegative operator have the same kernel, and every [F] lies in the range of some q(t_0), hence in the orthogonal complement of that kernel.

**Lemma 6.** The density of the pairs (g, g') uses analyticity in the space variable for 0 < t < 1/4 and the independence of e^(-t omega) and e^(t omega). The expansion of the vacuum projection is right mode by mode (sum_n (-1)^n C(k, n) = 0 for k >= 1), and its trace norms sum to prod (1 - 2 x_i)^(-1), finite because 2 e^(-pi/4) = .912 < 1.

**Lemma 7.** I verified each line.

- Domination: v_j(X*X) <= Tr X*X uses 0 <= Q_j <= 1 and Tr Q_j(Theta) >= 1, the latter from the invariant unit vector; Tr X*X is a sum of traces of four words because W_j(f)* = W_j(f*).
- (6): both sides are limits of v_j on the same product of four operators, read with two different splittings into two pairs; moving Q_j(1/4) from one end to the other uses cyclicity and that the powers of q_j commute, or, for the vacuum, that the vacuum is invariant.
- With matrix units, (6) reads q_b g(ab; cf) delta_(dd') = delta_(ac) q_f g(db; d'f). Taking d ≠ d' and then d = d' gives the form Tr(X*Y G) with G commuting with H_0.
- Vacuum: G_b <= q_b² G_b. Finite Theta: log-convexity of a sum of exponentials with positive coefficients, at the three points 0, 1/4, tau - 1/4, gives G_a >= (q_a/q_b)^(4(Theta - 1)) G_b; I checked the three traces q_b² G_b, q_a q_b G_b, q_a q_b G_a.

The lemma needs no multiplicative structure of the W_j and no information on the rest of the spectrum.

**Section 6.** The observable: at a flat connection the holonomy of direction 3 is e_1, and (y e)(e_1) has the scalar part -y^1, so a_0(Hol_3) = -sum y_3^1 to first order; the polarization e_3 is transverse at p_3 = 0; the lowest half-odd momentum gives the mass pi. The events E and D and the comparison in total variation are right (section 2). Steps 1 to 4: checked, including the bound for Z_j in both steps and the order of the choices.

**Proposition 9.** The identity p_i(D_j x) = 2 p_i(x) - 2 p_j(x) + p_j(D_i x) holds by inserting the definitions; in each of the three steps the last term is, after exchanging two sides, the cost at the doubled time on the same slice, so Lemma 2 of the text applies. Costs .01, .02006, .04035, .08164; .58 c_3² = 38.7 kappa²; the sum is 13.9 kappa.

## 2. The four places named by the author

1. *The domination and (6) in Lemma 7.* Both hold; see above. The only hypothesis they use beyond (5) is that the adjoint of a word is a word.
2. *Does the sector h_0 give the law of the block field of Section 3?* Yes. Given that the component field of level N is flat with the holonomies h_0, the configuration is, after a gauge transformation with values in the component group, K independent fields of class a times the standard component field (Proposition 4 of the text; the weight is a product over the copies). The noises are independent of everything else, so conditioning on "no noise outside the identity component" conditions each noise separately, which is the kernel of Section 3. E is contained in D by Lemma 7 of the text, and P(D minus E) is at most the error of Proposition 8, which is negligible against P(D) >= exp(-C P^4 log b). One thing to say in the text: "copy 1" is meant in the gauge with the standard component field; a constant element of the component group renames the copies, and the law does not change because the copies have the same law.
3. *Are the W_j(f) local in time in both steps?* Yes for large j: the conditional expectation of a function of V_0 depends on links within rho_0 of its support, rho_0 is at most (J_* + 5)/P times a factor near one, and P tends to infinity with b. The support of f has a positive distance from the ends of the slab. The same in direction 2.
4. *CΩ = Ω in Proposition 3, and the full T in Lemma 7.* In Proposition 3 the projection is used only inside the trace; the top eigenvector of T is positive, hence even, so nothing is lost. In Lemma 7 the operator is the full T. Its trace at the time l contains the second flux sector, whose top eigenvalue tends to that of the first as b grows, so Z_j tends to about 2^K times a constant and not to one. The lemma does not mind: it needs a bound, and (2) gives it, because the ratio P(h_0)/P(h_1) is a ratio of partition functions of class a, both sectors included.
5. *The order of the choices in step 4.* f first (its support fits every circle of length 2c), then epsilon and t_1 from the function on the plane, then c (three conditions, each satisfied for all large c), then b_0 by the argument with sequences. Step 3 needs t_1 + 2 <= c, which is one of the conditions.

## 3. Smaller points

1. **Reflection positivity of the state deserves one line.** Theorem 5 (c) uses omega_∞(conj(θF̃) F̃) >= 0. The measure of class b alone is not reflection positive: its form is Tr(Y*Y C) with the center symmetry C, which is a difference of two nonnegative numbers. The mixture is: omega(conj(θF) F) = 2 ||S_F T^(b/2) P_0||²/(Z_a + Z_b), with the Hilbert–Schmidt norm, for every bounded F in the half rectangle, and no commutation of S_F with C is needed because the stack is put into the far part. This is the reason why the state has to be the mixture.
2. **Nontriviality needs c >= 5.** Step 3 of Theorem 8 needs K Q_c < 1/11. For c = 3 (the group of YM-R110x, 36 copies) K Q_c = .58. So for that group the note gives Theorem 5 (with i >= 1 in (e), since 36 Q_3² = .0094) and not Theorem 8. The smallest group with a proof that the limit is not trivial has 100 copies. The Result should say so; at present item 3 reads as if it concerned "the limit".
3. **(S5).** The patch of the step from level m + 1 to level m has the radius (J_(m+1) + 3) L_m: `Calendar.op` builds it with `S.J (m+1)` (`History.lean:79–83`). The text has J_m. Nothing changes, because rho_m is defined with J_k + 5 and J_(k+1) <= J_k + 1 (`stepSlow`, `:93`).
4. **Result, item 1.** "At most 3 Q^(2^i) sup|F| with Q <= 12/95" needs Q^(2^i) <= 1/10, which fails for i = 0 if Q is between 1/10 and 12/95. Proposition 3 has the condition; the Result drops it.
5. **Theorem 5 (e)** is a statement that finite volumes are close to the limit for large N, not that they converge. "Converge" could be replaced.

## 4. On Proposition 9 and the hole behind Theorem 9 of YM-R110x

I agree that this closes what YM-R110xr found, in the following sense. The continuum object is no longer the theory that the source constructs for SU(2), but the limit of the block fields of the lattice theories at the couplings beta_N/16. For it one never compares couplings of two volumes: the infinite volume is taken at one bare coupling, by the induction that the seed starts. What is asked of the last lattice is the seed with the threshold 1/100 in place of 1/45. The note says what stays open: the seed itself, and that the limit on R^4 is not trivial.

One addition. On R^4 the block fields are those of 16 copies. The gap is the same as for one copy, but the limit law is a law of 16 fields that the kernel couples (shared random choices, joint branch conditions). If a statement about one copy of SU(2) is wanted, it has to be read off from functions of copy 1, as Section 6 does.

## Not done

- No second family and no person has read YM-R110t.
- I did not run the author's `circles.py` or `field.py`, and made no numerical test of Propositions 2 and 3 of my own; the proofs are elementary and I checked them line by line.
- The proofs of Sections 5 to 8 of the text for general odd c were not written out by the author and not by me.
- Whether (S) is available in Lean for every G_c: the Lean files have the 36-copy group and a general lemma for groups that permute copies transitively; I did not check that each G_c is covered by a statement.
