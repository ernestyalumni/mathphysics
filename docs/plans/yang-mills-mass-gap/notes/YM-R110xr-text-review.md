# YM-R110xr, second part. A reading of the self-contained text of the small-torus theorem

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Branch `ym/YM-R110xr-claude-mac-a-attack`. Read: `notes/YM-R110x-small-torus-theorem.md` at `2024c06f` of `ym/YM-R110x-claude-mac-b-group` (author `claude-mac-b`), as a reader who has not seen the working note would read it. Not asked for; the PI asked the author for this text, and a reader was missing.

## Result

**I found no error in a statement or in a proof.** Every numerical constant of the text was recomputed by a script of my own and agrees with the author's table (`ledger/evidence/YM-R110x/text_constants.txt`). The steps that I had not checked before (Lemma 2 and Proposition 3, the criterion; the proof of Lemma 7 in the author's version; the description of the block step in Section 2 against `YM/RG/Patch.lean:93–173`) are correct. There are two wrong or garbled places and four places where an outside reader will stop; all are listed below. (A fifth point of mine, (f), was wrong and is withdrawn. The author's commit `73e9d5d1`, made after two hosted referees and before this note reached it, already repairs (b).)

## Labels

- My reading: **conjectured** (one reader, same model family as the author; no person).
- Constants: **reproduced** (recomputed here, see the list at the end).
- The comparison of Section 2 with the source: **source-claims**, `Patch.lean` opened in this session at the pin.

## What I checked, section by section

1. *Section 1.* (1) is right: the center symmetry C of direction 2 commutes with T because every plaquette of a slice contains none or two of the changed links and the time-like plaquettes contain the changed link on both slices; inserting C once gives the stack of the plane (1,2).
2. *Section 2 against the source.* `usesMin` (all axial chords below frame_cut, for all orders and all pairs), `score` (mean over pairs and routes), `minimizing` (1 at the center), the other branch `frame` = transport from the center through the tagged point, `bondCost` with weights of sum one, `usesBest` (the minimum is below predictor_cut), `predict` = the connector at a random point otherwise. The text says the same.
3. *Lemma 2.* x_1 >= sum x_i² = e^(-p); (1 - delta)² + delta² >= e^(-p) gives delta = (1 - sqrt(2 e^(-p) - 1))/2 <= .5012 p at p = 1/9; then 1 - y_1 <= e^p delta² <= .282 p² and p(2t) <= -2 log y_1 <= .565 p².
4. *Proposition 3.* The identity p_1(n,4n) = 2 p_1(n,2n) - 2 p_2(n,2n) + p_2(2n,2n) holds by inserting the definitions. The threshold 1/19 is what makes 2.031 kappa < 1/9. The induction and the last step ((5/12) e^(1/19) <= 1) are right. F is symmetric because both stacks are kept by the exchange of the directions 1 and 2, and (1) holds in direction 2 with the center symmetry of direction 1.
5. *Section 4.* Proposition 4 and (3): as in YM-R110xr, section 6.
6. *Lemma 7.* The fraction of pairs with different a is at most eps_1²/2, so the largest class has at least the fraction 1 - eps_1²/2 (sum f_i² <= f_1). The comparison of the new chord with 2 eps_1 plus the chord of (y_0, r') holds for every route, because `usesMin` bounds the axial chords for all routes. The count of the decrease is right.
7. *Lemma 9.* I rederived it: the three contraction counts (3 Lam, 3 Lam + 3 Lam², Lam²), the identity a_0 = 1 - 2 |omega x omega'|² for the commutator of unit quaternions, the bound |omega|² <= |omega x e_1|² + |omega x e_2|², and the contradiction in class b.
8. *Proposition 10.* The same proof as YM-R110z, now with the term of the large plaquette. With beta_0 = b exactly the bound is e^(-lambda' mu²), without the factor 1/4 of my note.
9. *Lemma 11.* The version with two strips is right. (6) and the factors 2: G_X = 4 · (1/2) · const^|X| prod F^(-1/2), so 2 log G_B - log G_D = log 2 + the mode sum.
10. *Section 8.* -log(2 e^(-kappa) - 1) = .006737 at kappa = .0033628.

## Places to change

**Wrong or garbled.**

- (a) Section 1, "Where SU(2) enters": "The proof fails for U(1) at Lemma 8". The lemma on flat connections is Lemma 9; number 8 is the proposition on the sectors.
- (b) Section 6, tree gauge: "that of Omega_4 lies in the half plane of e_1 and ±e_1, +e_2" is not a sentence. Meant: in the half plane spanned by ±e_1 and +e_2.

**Where an outside reader will stop.**

- (c) *Theorem 1 says "there are arbitrarily large numbers b with the following property", and b does not occur in the property.* As it stands, "arbitrarily large" claims nothing. Two facts that the proof has and that would give b a meaning in the statement: 100((log b)² + 1) <= P <= C_S (log b)^q, and beta_N >= b + (s_G - 1/16) log d_N, that is beta_W >= b/36 + (.3715 - 1/576) log d_N. With them the reader also sees why the torus is small.
- (d) *"Read 1/d_N as the lattice spacing. Then the small torus has the fixed side P."* True in units of the last lattice. In units of the scale parameter of the lattice the side is P times d_N^(o(1)), because (S3) fixes the coupling only to leading order in log d_N. One clause would prevent a referee's question.
- (e) *After (S4): "the bounds in (S4) follow by summing over the V sites."* For E yes. For g it needs one more sentence: every set in the sum for g is nonempty when there is a large plaquette, its members have disjoint supports, and each contains a flagged site of its own, so the sum is at most prod over the flagged sites of (1 + w) minus 1.
- (f) *Withdrawn.* I had written that Z_b, a trace with the center symmetry inserted, can be negative, so that Lemma 5 should use |r|. That is wrong: Z_b is by definition the integral of a positive function, so r > 0, and (4) determines it. The author's later version (`73e9d5d1`) says r > 0 in the lemma.
- (g) *Notation*: ell_p (the row field of a plaquette, Section 2) and ell (the side of the torus) meet in Section 2 and again in Proposition 10.

**Optional.**

- (h) Lemma 11 (ii): the zeros are within C rho² of ±i rho (the fifth-order term of F is divisible by p.p), and the convergence is of order ell^(-2). Not needed for the theorem.
- (i) "What the theorem does not say": the number 10^250 is for the bound by the large plaquette and constants equal to one. The source implies lambda' < 1/16 (the linear part of the clip is below 1/16 of the quadratic one, which is at most 1 by the normalization at momentum zero); with lambda' = 1/16 the same computation gives log b > 676, that is 10^294. Either number makes the point.

## Constants recomputed

delta/p = .5011 (text: .502); e^p delta²/p² = .2806 to .2816 (.282); p(2t)/p² = .565 (.58); 2 + .58/19 = 2.0305 (2.031); 2.031/19 = .1069 < 1/9; .58 · 2.031² = 2.3925 (12/5); (5/12) e^(1/19) = .439 (<= 1); -log(.0168)/3 = 1.362 (1.3); sqrt 6/2 = 1.225 (1.23); sqrt 18/2 = 2.121 (2.13); sqrt(15/16) = .968 (.96); hypot(.52, .67) = .848 (.85); sqrt(32 · 36 · 108) = 352.7 (360); kappa_infinity = .0033628; the mode without twist at |x| = pi/3 costs .173 (.17); the smallest log b with 162 P^4 log b < mu² at P = 100((log b)² + 1) is 573 (570).
