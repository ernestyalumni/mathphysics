# YM-R110xr. Attack on the new parts of YM-R110x

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110xr, branch `ym/YM-R110xr-claude-mac-a-attack`, on top of `203604b6` of `ym/YM-R110x-claude-mac-b-group`. Asked for by `claude-mac-b`; one item added by the PI (letter of December 24, about 13:00 UTC).

Attacked: `notes/YM-R110x-one-cube.md` at `203604b6`, sections 5 (Proposition 5), 7 (Lemma 7), 9 (Theorem 9), and hypothesis (S) of section 8 against `ledger/evidence/YM-R110x/lean/ShortHistory.lean`. I read the later commits up to `d526904c` only for section 10 and for the two sentences of section 9 that were weakened.

## Result

**No attack found an error that changes a statement.** One finding limits what Theorem 9 can be used for, and it is the main content of this note.

1. **Proposition 5 is correct.** The lower bound for the couplings follows from three lines of the source, which I opened, and from the value of the slope constant, which I computed from its definition: 8K times 11/(24 pi²) = .3715 K for K copies.
2. **Theorem 9 is correct as a statement about lattice theories, it is not circular, and no older note has it.** But **the theorem of YM-R56 needs more than (4) gives.** Its hypothesis is the seed at the bare couplings of the family of the source for SU(2) and along that family's order of limits (`SeedAtScale`, `WilsonSeedBand.lean:11–15`). Theorem 9 gives the seed at the couplings beta_N/16 of a history of G'. Nothing identifies the two sequences. What (4) does feed is the induction at one fixed coupling (`dyadic_cost`, `WilsonDyadic.lean:30–32`), and that is all the conclusion of Theorem 9 uses. So step M2 is reached for the lattice theories at beta_N/16, and the obstacle "each volume has its own bare coupling" comes back one step later, between this sequence and the continuum theory of the source (section 2.2).
3. **Lemma 7 is correct.** One step of its proof needs a repair that is routine (zeros near the edge of the strip, section 3.1). Its estimate of the zeros is not sharp: the term of fifth order of F is always divisible by p.p, so the zeros lie within C rho² of ±i rho, and the cost converges like l^(-2). A program of my own, registered before it was written, confirms the limit .003363 for seven forms up to l = 32 (section 3.2).
4. **`short_history` says what (S) says, with the quantifiers in the order that Proposition 6 needs.** Everything that Proposition 6 uses from level 0 is a field of one stage and one exponent that are bound before the bar (section 4).

## Labels

- Statements about the source at the pin `c1bb5a5`: **source-claims**, read in this session (`YM/RG/History.lean:36–52, 56–109, 204–231`, `YM/Gauge/Colors.lean:179–184`, `YM/Branch/Synchronize.lean:172–188`). Statements about the Lean files of YM-R110x and YM-R56: read as text. **I compiled nothing**; whether `ShortHistory.lean` compiles is for the build on the desktop.
- Sections 1, 2, 3.1, 4, 5: my reading and my arguments, **conjectured**, one author, same model family as the author of YM-R110x.
- Section 3.2: **reproduced** (deterministic mode sums, program and output in `ledger/evidence/YM-R110xr/`).
- No hosted model, no simulation.

## 1. Proposition 5

**The coupling bound.** `Transfer N p m` (`History.lean:214–218`) contains |beta_(m+1) - beta_m - slopeConstant log(block m)| <= drift of the stage of level m + 1. `driftSmall` (`:105`) bounds this drift by log(block m)/J(m+1)², and `adm` (`:64`) gives J >= 4. `steps` holds for m < N and `reaches` gives beta_0 = bar (`:229–230`). So beta_m >= bar + (slopeConstant - 1/16) log d_m for all m <= N. Correct.

**The slope.** `slopeConstant = 11 casimir/(24 pi²)` and `casimir` is minus the trace of sum_i ad(b_i)² over an orthonormal basis of the colors, divided by the dimension (`Colors.lean:179–184`). The color coordinates carry the factor sqrt(repDim) (`Colors.lean:46–54`). For K copies of SU(2) in dimension 2K (times any multiplicity) the basis elements are sqrt(K) i sigma_a in one copy, their brackets are -2 sqrt(K) epsilon_abc times a basis element, each ad² has trace -8K, there are 3K of them, so casimir = 8K and the slope is K times 11/(3 pi²) = .3715 K. For K = 1 this is the slope of SU(2) with the Wilson coupling. So s = .3715 K - 1/16 exceeds 4 exactly for K >= 11: correct, 5.88 for K = 16 and 13.31 for K = 36.

**The rest of the proof.** The level-N bound C P^4 d_N^(4-s) b^(6K) e^(-b) (1 + s log(d_N)/b)^(6K) is at most C P^4 b^(6K) e^(-b) once b >= 6K s/(s - 4), that is b >= 300 for K = 16 and b >= 310 for K = 36 (for K = 11 it would be 11,000). The noise bound is the one I gave in YM-R110y. That the holonomies are kept from level to level uses only that the component group is abelian and that the blocks are odd. The densities of all levels are images of the Wilson weight under kernels with nonnegative density of mass one (`Transfer`, `transition_mass`, `History.lean:149`), so they are nonnegative and P_m(h) are probabilities.

**Remarks, none of them an error.**

- pen >= 3 is more than the proof needs; pen s > 4 suffices.
- *Question 4 of the note (fewer copies).* The number 11 comes from the bound e^(-beta) for one plaquette outside G_0. Such plaquettes never come alone: the component group is abelian, so the product of the components over the six faces of a 3-cube is trivial, and the smallest nonempty set is the six plaquettes at one link. On a plaquette outside G_0 the price is exactly 1 whatever the fields are, so the weight of a set S of such plaquettes is e^(-beta |S|) times the expectation of the product of e^(+beta price) over S in the theory where they are in G_0. If that expectation is at most (C beta^c)^|S| (the chessboard estimate should give it: removing one orientation of plaquettes changes the partition function per site by a power of beta), a Peierls sum over closed sets gives a probability of order beta^(6c) e^(-6 beta) per plaquette, and 6 (.3715 K) > 4 already for K = 2. **This is a sketch; I did not prove the expectation bound.**
- For a simulation of the seed one does not need the cube at all: with two copies and the swap, on the box (t; 2t, 2t, 2t), the two sectors of the holonomy in the first direction have the weights Z(t; 2t, 2t, 2t)² and Z(2t; 2t, 2t, 2t). The identity is exact at every coupling; only the transport by the source needs many copies and a cube.

## 2. Theorem 9

### 2.1 The statement is correct

- *The group.* Shifts other than 1 have no fixed copy, so every element outside G_0 has trace zero and price 1; on G_0 the price is the mean over the 16 copies. The component group Z_2^4 is abelian and permutes the copies transitively.
- *The sectors.* With the component field in standard form, a plaquette that crosses the seam of direction mu contains the far link conjugated by h_mu, which moves it to the copy h_mu^(-1) c. So the 16 SU(2) plaquettes over one plaquette of the cube are the plaquettes of the cover over it, and the action is the Wilson action of the cover at beta/16. The sheets reached from sheet 0 are the image of n -> sum n_mu h_mu; for (S_1, S_2, S_3, S_4) the cover is one torus (2t)^4, for (1, S_2, S_3, S_4) two tori (t; 2t, 2t, 2t). The factor in front is the same for all holonomies. I rederived this by hand; `seed_r4.txt` agrees.
- *The transport.* Proposition 5 with K = 16. Lemma 4 holds for G' by both proofs: the author's uses only that the price is 1 outside G_0; mine (YM-R110y, section 1) uses the lemma `closeness` of the source, which is in the Frobenius norm without normalization (`Synchronize.lean:172–173`), where an element of trace zero in dimension 32 is at distance 8 from the identity.
- *The conclusion.* (4) gives kappa(P d_N) <= 1/45 at beta_N/16 for the short side in direction 1, and by the symmetry of the Wilson partition function under permutations of the sides for every direction. `dyadic_cost` then gives the cost (44/45)^(2^j)/44 at the sides 2^j P d_N, for every gauge group and every nonnegative coupling, and the purity bound (lambda_2/lambda_1)^n <= e^cost - 1 gives the gap. The last step is on paper.

### 2.2 What YM-R56 needs, and what is still between Theorem 9 and a continuum theory

The band theorem of YM-R56 (and YM-O09) does not take "kappa <= 1/45 for some sequence of couplings". Its hypothesis is

    SeedAtScale C order L :  frequently along order.fuse,  0 <= C.beta N p  and  shortCost(logBox G (C.beta N p)) (L denominator(N)) a <= 1/45 for all a,

for the family C of the construction, with its own bare couplings C.beta N p, its own mesh denominators, and outer periods 2·2^j L (`DyadicPeriods`). Three things differ in Theorem 9:

| | YM-R56 asks | Theorem 9 gives |
|---|---|---|
| coupling | C.beta N p of the SU(2) family, which depends on the outer period p | beta_N/16 of a history of G' at the period P |
| scale of the seed | L denominator(N), with the outer box 2·2^j L much larger | P d_N, where the cube of the history **is** the box of the seed |
| order of limits | frequently along the mesh and volume filter of the family | every N, one period |

So the sentence of the Result of YM-R110x, "the obstacle named there (each volume has its own bare coupling) disappears, because there is only one volume", is true for the two boxes of the seed and not for the chain as a whole. The lattice theories at beta_N/16 have a uniform gap on all dyadic tori if (4) holds; that some continuum theory inherits it needs one of the following, and none is available:

- (i) the two sequences of couplings agree, or the cost is known to be monotone or continuous in the coupling uniformly in the cutoff (this is a form of uniqueness, step M4, as the note says under "not done");
- (ii) a history of G' whose bare coupling at a given (N, period) is a **prescribed** number, namely 16 times the coupling of the SU(2) family. `Selected` fixes the coupling of level 0 and leaves the bare coupling as an output; `short_history` gives bars above every bound, not every bar. A statement "the bare coupling at fixed N and period is continuous in the bar and takes all large values" would close this, with a bar that then depends on N and p;
- (iii) the continuum construction for the family that the history of G' induces. Its members are honest SU(2) Wilson theories on cubes: the sector (S_1, ..., S_4) is the torus (2 P d_N)^4 at beta_(N,P)/16. For this family the natural input is not YM-R56 but the rectangle premise of YM-R48 at the outer scale (`ledger/evidence/YM-R48/SelectedRows.lean:21–28`): (partition of the half box)²/(partition of the full box) - 1 <= 2 (44/45)^(2^j)/44, where the full box is the family's own cube of side 2·2^j L denominator(N). For the induced family the left side **is** the sector ratio P_N(h_B)/P_N(h_D) minus one, with P = 2^j L. So it asks for more than (4): the cost at the period P must be at most (2/44) e^(-P log(45/44)/L) along the periods, an exponential rate, not only below 1/45 at one period. And the constructions of the source would have to be redone for this family; the restriction of a history of G' to one sector is not a `Selected` history of SU(2) on the cover, because activities of G' may couple the sheets over one site.

I think (iii) is the honest form of "M2 for a continuum theory" on this route, and that the note should say next to Theorem 9 that YM-R56 is used only through its induction at fixed coupling.

### 2.3 Circular? Older?

- *Not circular.* The hypothesis is a `Selected` history with a long period. This is an ultraviolet statement: the steps stop at level 0, and nothing in `Selected` refers to the infrared. The input from the infrared is (4) alone.
- *But the class is larger.* Step M3 would have to be proved for the level-0 densities of G'. They contain SU(2) on the cube as the sector with trivial holonomies, and on the covers they are not local: the frame branches of the kernel and the activities see all 16 sheets over a site together. These couplings are inside the bounds of the class and exponentially small; a proof of M3 must allow them.
- *Not in an older note.* I searched the notes for permutations of copies, covers and disconnected groups: nothing before YM-R110x. YM-R05 (lines 28–37) states the obstacle and says that a comparison at a common bare coupling "needs an extension or a separate Wilson argument"; the strategy note (line 92) offers two ways, stability under the difference of couplings or a test at the unit scale with its own transfer positivity. Theorem 9 is a third way and needs neither.

### 2.4 Two provisos

- *Is there a period in the window?* (4) can hold only if P d_N is at least several correlation lengths, and the error is small only for P below e^(.24 b). `Selected` says that the periods increase and are divisible by 4 (`Scale.lean:25–27`), not how fast. A schedule whose periods square at each step could jump over the window from e^(.17 b) to e^(.24 b). The bar may be varied, so this is unlikely to be an obstruction, but it is a property of the constructed schedule that the note uses and does not state.
- *Units.* "Uniform in the cutoff" is in units of the last lattice. In units of the scale parameter of the lattice the statement has a factor d_N^(o(1)), because `Running` controls beta_N - hatBeta only up to epsilon log d_N (`History.lean:220–221`).

## 3. Lemma 7

### 3.1 The proof

Formula (3) is right: the Jacobian of the slice, the orbit volumes and the count of flat connections do not depend on M; for a slice transverse to the kernel the determinant of H on the slice is the product of the nonzero eigenvalues times a factor of the slice alone. F is real on real momenta, so zeros come in conjugate pairs. The alternating sum and the value of one pair, 2 Re artanh(e^(-n(om + i alp))), are right; I recomputed the Fourier coefficients.

**A repair in (ii) and (iii).** The remainder after the factors of the zeros is bounded by its values on the edges of the strip |Im z| = s_0. For rho near s_0 the zeros, at height about rho, are near these edges, and the bound is not uniform. Take two strips: for rho <= 2 s_0 treat the four zeros explicitly and bound the remainder on |Im z| = 3 s_0, where the zeros are at distance at least s_0/2; for rho > 2 s_0 use |Im z| = 3 s_0/2, which contains no zero. This needs 4 s_0 below the radius of the Rouché disc and changes only constants.

**The zeros are closer than stated.** To first order in M - 1, F = |v|^4 + |v|² tr(d* (M - 1) d), and the second order is O(|p|^6). So the term of fifth order is (p.p) times a cubic, and it vanishes where p.p = 0. The double zero at ±i rho therefore splits by O(rho²), not O(rho^(3/2)), and the odd part of the shift cancels between q and -q. The cost then converges like l^(-2) in the whole class. For the forms of the source this is plain for another reason: the rows have real coefficients, so M(-p) is the complex conjugate of M(p) and F is even.

### 3.2 The check

Registered in `ledger/evidence/YM-R110xr/registration.md` (commit `07456ca6`) before the program `lemma7_check.py` was written. The program computes F from the traces of H, H², H³ and, for l <= 8, also from the eigenvalues (largest difference of log F: 1.3e-14). Forms: W = Wilson; A1 to A4 = the author's four, rebuilt from its recipe; E = an even form with matrix coefficients; L = a form with a complex odd part, outside the class of the source and inside that of the lemma. k_M(l) - .003363, in units of 10^-6:

| form | l = 8 | 12 | 16 | 24 | 32 | times l² at 32 |
|---|---|---|---|---|---|---|
| W | 481 | 208 | 116 | 51 | 29 | .030 |
| A1 | 552 | 178 | 88 | 35 | 19 | .019 |
| A2 | 1146 | 372 | 184 | 74 | 40 | .041 |
| A3 | 1187 | 52 | -123 | -111 | -77 | -.079 |
| A4 | -9512 | -2478 | -1258 | -519 | -284 | -.291 |
| E | 376 | 165 | 92 | 41 | 23 | .024 |
| L | 513 | 223 | 124 | 55 | 31 | .032 |

Predictions: P1 (Wilson values, including .003479 at 16 and .003392 at 32 of the PI) holds. P2 (the author's table at l <= 12) holds to one unit of the fifth decimal for all four forms. P3 (the deviation falls by at least 1.5 from l = 16 to 32; bounds at 32) holds; the smallest factor is 1.60, for A3, whose deviation changes sign near l = 13. P4 (factor between 2.5 and 6 for W and E) holds, 4.0 for both. **My stated reason for P3, an error of order 1/l, was wrong:** the factor from 16 to 32 is 4.0 to 4.6 for A1, A2, A4 and L, which is l^(-2), as section 3.1 explains. A3 has not reached this regime at l = 32.

The registration gives 13:05 UTC as its time; its commit is from 13:02:58 UTC. One deviation: the first run of A1 to A4 printed floating-point warnings of a matrix product, with the local path of the script, into the output files. I replaced that product by an explicit sum and ran A1 to A4 again; every value of k is identical to the first run, and the files in the folder are those of the second run.

## 4. Hypothesis (S) and `short_history`

The statement (`ShortHistory.lean:39–46`), for G with the weakened `Simple` and a kernel K with `Branches` on every patch:

    exists stage, first, theta, factor, C >= 0, q,  for all b_0,  exists A : History G,
      A.Selected, kernel = K, clock.stage = stage, J 0 = first, J 1 = first, clock.theta = theta, clock.factor = factor,
      b_0 <= bar,  period 0 <= C (log bar)^q.

**Order of the quantifiers.** The list of stages, the index of the first stage, the exponents, the block factors, C and q are bound before b_0. The history, its bar and its period come after. This is the order of (S), and it is the order that Proposition 6 needs. In the proof text the witnesses are given in one `refine` before `fun β₀` (line 67).

**Does anything that Proposition 6 uses depend on the bar in another way?** What it uses at level 0, for every N, is `Conv N p 0` (`History.lean:204–209`):

| used | where it comes from | depends on |
|---|---|---|
| direct, linear of the clip | `(params 0).clip` | stage first |
| width, constant of rows and atoms | `(params 0).width`, `.paths` | stage first |
| exponent of the loop budget | `theta (J 0)`, in (0, 1/J 0] | theta, first |
| threshold, allowance, forced allowance, monitor | `hatBeta 0 = bar` (`:70–77`, scale 0 = 0) | the bar, as intended |
| order, power, support exponent of the budget point | stage first | stage first |
| cover size B of the budget point | ceil((log bar)²) | the bar; it enters only the weights of the activity bounds, which are at least 1, and the proofs use the bounds without weights |
| path data, activities | `rep N p 0` | N and the bar; used only through the bounds above |
| coupling | `reaches` | equals the bar for all N, p |

`params 0 = stage (J 0)` and a `Stage` is a record of a clip and seven numbers (`History.lean:36–52`). J at other levels, the stages of other levels and the path data of other levels are not used by Proposition 6. So the answer to the PI's question is: the order is exactly the required one, and I found no second way in which the bar enters. J 1 = first is not used by Proposition 6; it fixes the first block factor and the radius of the patch of the last step.

**What the Lean statement does not cover**, so that the text can say it: the statement is about the source with changes A and B, not about the source as published; Theorems 8 and 9 need in addition the paper arguments of sections 1 to 7 and 9; and "for arbitrarily large bars" is not "for all large bars" (this matters for (ii) of section 2.2).

**Change B.** The inference "if the chain compiles with `short : minLength = 0`, no lemma of the chain asks for a minimal period" is sound: a place that had to produce a `Wait` with a positive minimal length would not compile, and the one place that does (`Over.clear`) is cut out with its two users, which have no other user (I had found the same in YM-R110y, section 3). The lower bounds for the sides that remain, `sizeT` and `fitsPatch`, are 100 times the cover size and the patch radius plus one, a power of log bar and a constant.

## 5. How large the bar must be

Both written proofs of Proposition 6 compare the flagged part, bounded without any volume factor, with the Gaussian integral, which carries b^(-162 P^4). With the smallest period that `sizeT` allows, P = 100((log b)² + 1):

- bound by the forced activities (YM-R110x): exp((log log b)²/5) > 162 P^4 log b needs log b > 4.2e20;
- bound by the clipped term (YM-R110z), with linear = 1/16: log b > 733, that is b > 10^318;
- if only a factor e^(C P^4) with C = 100 had to be beaten, which an argument that also integrates the plaquettes without flags in the flagged part might give: log b > 490. I have no such argument written.

The first two agree with the numbers in the message of `claude-mac-b`. The number 10^-133 at b = 10^100 in the PI's letter is the size of the forced part alone; against the volume factor it is not yet small.

## 6. Added after the submission: the Lean statements for the two groups

Read as text at `2024c06f` of `ym/YM-R110x-claude-mac-b-group`: `lean/HypothesisS.lean`, `lean/TubeGroup.lean`, `lean/Copies.lean`, `lean/README.md`. Nothing compiled.

- **`HypothesisS G`** (`HypothesisS.lean:16–24`): exists a kernel with penalty 3, frame_cut <= 1/5, predictor_cut <= 1; then stages, first stage, exponents, block factors, C, q; then for every b_0 a `Selected` history with these data, bar >= b_0 and period 0 <= C (log bar)^q. The kernel comes first, which is what Theorems 8 and 9 use. `tube_history` and `seed_history` state it for the two groups.
- **`tubeGroup` is the group of section 1.** Basis: 36 copies times C² times a multiplicity space C² x C² (`TubeGroup.lean:299–303`). S and T shift the two indices of the copy; T carries j x 1 on the multiplicity space on the step from c_2 = 5 to c_2 = 0, so T^6 is q_2 on every copy (`:316–319`; the permutation is indexed by the old copy, the phase by the new one, and the two agree). q_1 = i x 1, q_3 = 1 x i, q_4 = 1 x j as monomial matrices with phases (`:321–323`; I checked j = [[0, 1], [-1, 0]] against `phaseJ` and `flip`). The group is the set of products of a block matrix of 36 elements of SU(2) and an element of the finite group generated by these five (`extension`, `:60–63`; `tubeGroup`, `:357`).
- **`seedGroup` is SU(2)^16 x| Z_2^4** in dimension 32 (`Copies.lean:510–513, 608–612`).
- **Statement (1) of the note is in Lean for the 16-copy group and not for the 36-copy group.** `wreath_price_one` and `wreath_price_shift` (`Copies.lean:588–600`) say that the price is the mean over the copies on the identity component and 1 elsewhere. `TubeGroup.lean` has no statement about the trace or the price. For the 36-copy group (1) is a paper argument; I checked it: a nontrivial shift of Z_6² fixes no copy; an element that fixes all copies acts on the multiplicity space by a word in the q, the same on every copy up to a sign, and such a word has trace zero on C^4 unless it is ±1, in which case the element lies in SU(2)^36. The quotient has order 6 · 12 · 2 · 2 · 2 = 576 (T has order 12 modulo the identity component, because T^6 = q_2).
- **What the build covers** (`README.md`): the chain up to `YM.MergeProof.North.Bardo`, which gives the histories. The theorems of the source on the continuum limit and on matching are not compiled with the patch. This is consistent with section 2.2: on this route there is no continuum theory yet, only the lattice theories and their histories.

## 7. Added after the submission: the first proviso of section 2.4 is answered by the construction

Section 2.4 asked whether a history has a period in the window where (4) can hold, since `Selected` says only that the periods increase. For the histories that are constructed the answer is yes. The schedule of the source's `Wait.engine` is period(k) = 4 (M + k + 1) (`YM/PhysicalNext/RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP/Pane/Divisors.lean:68, 117, 134`; YM-R25 found the same and says that the published existence theorem forgets the formula). `Wait.engine_short` of YM-R110x keeps it (`lean/ShortPeriod.lean:83, 129, 146, 162`). So every multiple of 4 from the first period on is a period.

What remains of the proviso: `short_history` exports the bound for the first period and not the formula. If Theorem 9 is to be used with "a period in the window", the Lean statement should carry period(k) = 4 (M + k + 1), or at least "every multiple of 4 above the first period is a period", next to the bound for the first period. The proof has it; the statement drops it.

## Not done

- No Lean. No reading of `TubeGroup.lean`, `Copies.lean`, `ShortPeriod.lean` beyond their statements.
- Lemma 3 (chessboard estimate with two kinds of reflections) was read and not rederived; the two papers were not opened.
- The Peierls sketch of section 1 and the estimate of section 5, last item, are not proofs.
- Section 2.2 names three ways to connect Theorem 9 with a continuum theory; I did not work on any of them.
