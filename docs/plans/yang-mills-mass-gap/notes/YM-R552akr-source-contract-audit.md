# YM-R552akr. Interior signed-polynomial source-contract audit

## Verdict and scope

**REVIEW accept, restricted to R552ak Sections 2–6**, pending the separate
geometry and visibility review. Reviewed R552ak at
b703bd182fc65e79a63b06206f1a852a1653abab against November source
c1bb5a5566b2bad9d593980d470439f815895317 under lean/YM.
The paper reconstruction of the interior polynomial restart is supported
by the stated full producer hypotheses. I found no need for a
top-level response certificate for the modified polynomial. Equation
(11) is an equality of signed integrals. The additional passage from
(11) to a fine root test requires conditional independence of the
seed cones and kernel symmetry. I treat the R552aj geometry carrying
these assumptions as a separate dependency under review.

No Lean check or numerical measurement was run. The audit below uses
the source proofs rather than invoking their complete theorem
statements with some hypotheses omitted.

## 1. The single-coordinate input and the actual native columns

Replay.lean 26–43 defines the isomorphism of the Voice and Heard fields.
Badlands.lean 38–41 gives Freightage.lyrics with equality of the factory
entries and the same Music draft; Song.lean 22–30 gives the entries
of that draft as the Voice.plays. It is therefore legitimate to use
one Music at the original N,p for every column. Pond.lean 40–44 shows
that even a different existential witness of Freightage.lyrics used
in the native polynomial build has exactly the factory parcel. The
terminal label remains the original factory's terminal reading.

Pencil.lean 83–87 gives Ledger.reg and Ledger.f as linear maps,
so the regular and forced arrays of plays(0) vanish identically.
The coordinate update to e_j retains support tags and changes only
the x field. Every Format clause in Insertion.lean 52–61 and every
remainder budget clause in 63 onwards ignores x. Heard.earns at 0
and Heard.cone at 0 give remainder cost zero (nonnegativity from
rem_nonneg). This supplies the X_j demanded by Antilles.lean
43–55 with t=0 and w=1. Insertion.lean 37–50 gives exactly the unit
plus masked primary expression of (3) and zero marked term. The
representation threshold is the budget threshold by History.Conv.vac.
Caprese.lean 27–35 with the identity motion, weight zeta_k a_k^d,
coordinate size 1 and remainder cost 0 gives the claimed bound
on h_j. Crisp.lean 20–23 supplies the required Fiesta.coin.
This check does not require the threshold mask to be continuous.

Antilles.lean 43–55 permits the terminal comparison level m to
be k with k<N; all doors remain at the original cutoff N.
The bound in (4) follows from Work/G09.lean 183–188 and 210–213:
32(1+c_k)^2 times the discrepancy coordinate size is bounded by
the discrepancy cost, which is at most 2(1+c_k). The source's
gainChart (Bid/Loan.lean 122) is G(k,i) as written in the note.
No bound is needed on the inverse of the physical cutoff history.
Columns.lean 158–185 gives the exact wallet coordinate bound
(2) at the same original factory, using its calibrated reading
and the reference label. The induced l1 bound of 1/32 is a
columnwise estimate for a finite square matrix and yields the
inverse norm 32/31 via a geometric series; it does not require
Antilles to act linearly across the individual inputs. This checks (5).

## 2. Affordability and the unmodified upper polynomial

Brioche.lean 18–37 proves the march inequality down to the fixed
comparison gain for an arbitrary upper index. With w_l of (6)
the initial weighted cost equals zeta_l/4. In the next level the
exact gain quotient is L_i^(1/8), and L_i^d comes from alto.
Mauve.lean 31 controls the larger factor L_i^(d+1).
Paddle.lean 33–36 supplies positivity and Crisp.lean 20–23
supplies the later prices. Cherry.level gives nonincreasing march.
Thus (7) requires neither altered beta shooting nor a modified door.

Matrices.lean 26–30 and Insiders.lean 48–51 state respectively
the current scaled coordinate and moneys. From (4) the primary
coordinate has size at most 33/32 at k, so even the larger bound
2 used in (8) is safe. In particular the condition sought by
Placed.occursT is w_k moneys <= zeta_k, not a bound on the
reference label. Placed.lean 28 also explicitly passes from
moneys to paid by columns_ge. The first 11 lines of the
occursT proof (21–31) build the actual pushed, unnormalized
negative-native polynomial, apply Frost.upper and expose an
existential Served with full supportExponent and budget 1 at k<N.
The final price estimate is later, in lines 32–33. In the restart,
the weights of this native upper construction can be extended from
w_k by march above k; only their values at k are used in the
new representation. The lower part uses the march from l and
agrees at k.

## 3. Equation (9) changes precisely the singleton exponential entry

Overlay/Terminal.lean 25–28 defines Stock.census as every subset,
including the full set. Marker/Console.lean 4–13, 22–43
identifies the square-zero marker representation.
Extra/MULTISOURCE_TRAJECTORIES/Initial.lean 18–28 and
Algebra.lean 105–109 give respectively the singleton pass
coefficient and multiplicativity of pass on sums with zero
constant term. Neither of these demands real/nonnegative
coefficients. Accent.lean 29–46 identifies Served as an exact
restore with two Towed witnesses for the higher parts H,K.
The singleton exponential entry Mach(F) and singleton forced profile
Mach(g) are outside these two higher-order budgets.

For the negative label define E_j to be the actual scaled native
exponential entry and L_j the actual scaled native profile at
k. By Pond.lean 32–44, 53–65 and Badlands.lean 31–32, these
are the singleton carriers of the upper polynomial. Let U_j
be the copied stop mask. The factor added in (9) is
pass(Mach(U_j)). Commute it past the flag-field factor, and use
pass_add to change Mach(E_j)+sum H into
Mach(E_j+U_j)+sum H. The flag-field, Carton witnesses and both
Towed witnesses are identical; their prices at k do not change.

One still has to verify that the discrepancy constructed by
Antilles has exactly these two carried functions separately.
Counter.lean 39–43 and Accompany.lean 38–40 write its presentation
as beside(beside(X_j,plays(-b_0)),plays(b_0-a_j^*)).
Volumes.lean 26–28 and 37–41 give additivity of the compacted
forced profile and of the masked exponential entry for beside.
The hypotheses are the finite remainder bounds already carried
by the presentations and Heard.earns. The linearity of the
primary exponential entry follows from Ledger.reg, Ledger.x
and Ledger.tags with the common mask supports; summation is
absolutely convergent by the remainder bounds. License.lean
11–14 gives the analogous profile linearity directly. The two
play terms therefore combine to plays(-a_j^*) at the level of
each carrier. Since X_j has no forced array, its only
contribution is its exponential entry a_k^d h_j. The real
positive scale a_k^(-d) and every motion's translation,
rotation and optional conjugation preserve addition and this
real scaling (Domino.lean 22–23, 27–34). Hence both carried
functions agree exactly with liftF and liftK for Z_k.

The new polynomial's singleton coefficient is the old singleton
plus its constant coefficient R_k.eval times the added mask.
This is the same scaled discrepancy density, by Insertion.lean
48–50. Since the stop mask is bounded and measurable and the
number of modes is finite, integrability is preserved so the
complete Frost predicate holds at the new start, including the
exact carrier presentation. The proof is stronger than preserving
only the singleton coefficient: the higher joint terms remain
the actual restore rather than an assumed product.

## 4. Interior proof obligations

Bakery.lean 31–36 declares the five Yeast obligations separately.
The original proof's lines 43–48 consume the bill and cream
only in producing Wild.writes and Wild.patent at N. Those
fields are unnecessary for an interior argument. Line 41
obtains the forced array and exact local coin/profile identities
by sparkling from ticks. Equations (7) and keys give rates and
ticks at every required stop. Challenge.ships.debt (Accompany.lean
58–59) and Accord.plays (Accord.lean 18–20) give votes,
as used by Croissant.lean 39–49. These contracts work on the
original N,p with i<k; there is no application of the complete
Yeast/baker theorem with a redefined cutoff.

Bakery.lean 49–67 uses votes and the original selected history,
sound doors and aligned centers. Tale.gain rotates/translates
the carriers; pitch rescales between levels using alto_at.
The cost on this rotated/scaled Tale is affordable by Fiesta.room
and (7), and the other cost by Fiesta.coin and w_{i+1}<=w_i.
Lines 68–70 use ticks, votes and starship to identify the
ordinary push of the singleton coin. Domino.lean 27–34 supplies
pointwise coin equality together with domination of its chosen
forced array; only the resulting compacted profile, not the
particular indexing of this witness, enters the higher-order
presentation. Therefore the choices of dominated arrays at
different stops do not need an additional consistency assumption.

ChaletS.lean 28–31 makes Frost the conjunction of integrability,
singleton coin equality and Served. Tarry.lean 36–48 invokes
birth and Retain.endow in Frost.proofN only. The actual inductive
step in Tarry.lean 53–70 uses no such condition: push_get and
feeds provide singleton equality, StepData.push_integrable
preserves integrability, sways and stocked provide the local
Tale and domination, Matchup provides the two occupancies,
pins, runs and positivity, and Retain.days supplies Duty and
Volant. The exact contract Duty.pre in Temper.lean 43–47
has precisely these inputs and the previous Served budget.
It sends input exponent at least supportExponent(i+1)-4 to
output exponent supportExponent(i), both with budget 1.
The input exponent here is full supportExponent since
i+1<=k<N. Consequently it is sufficient to reproduce the proof
of the inductive step for i in [l,k), retaining N unchanged.
Paddle.lean 47–63 verifies that the Matchup geometry and weights
are provided from both stops with the respective march.
No construction of modified writes, patent, endow or birth
is used.

## 5. Exact signed coefficient and expense

Newell.lean 33–35 defines Vault in terms of singleton
exponential and absolute profile costs. Caprese.toasted with
(7) gives 2 and 1, respectively. Arbol.sail in Arbol.lean
17–26 uses the Served budget parameter f as 2f in finalBill.
Vac/Treasury.lean 38–43 then adds K(2+1+2*1)=5K to the
unmarked site expense. The sign of the coefficient is removed
only by taking its complex norm in sail. History.lean
225–240 gives the denominator from the original positive
Wilson partition function. The integral in (10) is therefore
the claimed signed full-mode coefficient, with the prefactor
w_l^K, not a bound on the expectation of the absolute
product. The positive weights and nonnegative support exponent
are supplied by march and the budget.

There is an alternative direct derivation of the exact numerator
identity which checks all subsets, including their signs.
Let A_c(F) be an original fine copy, and U_c(Y) the stop copy
of the bounded mask. With Z the Wilson partition function and
the original forward probability kernel from F to Y,
[q_k^-]_S is the push of the unnormalized fine density times
the product of (-A_c) over c in S. Indeed RG/Block.lean
66–74 defines the push as the integral of the real kernel
density against the probability Haar prior, and History.lean
149–150 establishes its mass property. After multiplication
by the stop factors, the coefficient for the full marker set
integrates to Z times
sum over S of E[product_{c in S}(-A_c(F))
product_{c notin S} U_c(Y)]. Each term is an integral over
the SAME forward joint measure. Complementary subsets
occur once, with no factorial and no assumption of independence
between fine marks and Y. The scalar equality is (11).
The kernel mass property then preserves the integral of that
coefficient through every subsequent push to l.

A small algebraic stress check isolates the role of the seed
geometry. Let F be a uniform sign, fine marks A_1=F,
A_2=2F, and let the two stop signs U_1,U_2 have conditional
mean F/2 and be independent given F. The four exact signed
terms are 2-1/2-1+1/4=3/4, also obtained from the product
of the two conditional discrepancies. If the two stop signs
instead share the same conditional draw, the last term is 1,
giving 3/2. Equation (11) itself still holds, while the
replacement by fine conditional means would be false.
This exhibits the precise additional hypothesis needed after
(11): disjoint seed cones (or an equivalent conditional
factorization). Under R552aj geometry and aligned kernel
symmetry, conditional factorization and copy consistency turn
(11) into the K-th power of the signed fine root test as
claimed. No signed moment bound can be turned into an absolute
product bound by this reasoning.

## Remaining dependencies

The above checks leave R552ak's local construction valid on one
full producer and the stipulated stop/cell alignment. The actual
seed geometry, period-uniform coordinates, reflected telescope
and visibility implication remain in the separate review.
The physical weak block inequality W5 remains unproved.
