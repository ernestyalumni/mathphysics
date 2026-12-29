# YM-R4C2 | The periodic seed and one winding have the same exponential rate

## Result

For the fine flat-conditional wreath law put e = 16 Pr(return) − 1. For m ≥ 128
and a periodic SU(2) seed cost K(m) ≤ 1/45 we obtain e(2m) ≤ 24 K(m)².
Together with YM-R4C1 this gives equality of the large-side decay
rates, also for upper limits over cutoff sequences in fixed physical units.
At three times the seed side the coarse 0.0629 test is necessary under
the stated transport conditions. No initial smallness is established.
Sections 7–8 extend the conditional bounds to unequal periods with
triangular shifts and bounded local tests, including a tilted example.
The determinant example survives connected-cover factorization at one
period but fails an additional half-period consistency check.
Sections 9–10 give a conditional gap bound and a pressure comparison.

## Labels

**Conjectured** for the paper deductions. **Source-claims** for the
cited results including existing Lean declarations. **Reproduced**
for exact finite arithmetic. No new Lean or human verification.

## Evidence

Source paths refer to mathphysics@b72f8d1a9 under
docs/plans/yang-mills-mass-gap. Run
`python3 ledger/evidence/YM-R4C2/check.py` from that directory.
[Expected output](../ledger/evidence/YM-R4C2/output.txt).
The checker uses exact integers and fractions for the ranks, all
component pairings, the two scales in the table, the constants in
(5), (5a), (10)–(13), (15), a joint-law example, a trace interpolation
example and the tilted quotient. No Monte Carlo data.
See the [review record](../ledger/evidence/YM-R4C2/review.md).

For the main argument read Sections 1–4 and 9. Section 5 concerns
transport to a coarse measurement. Section 6 explains the finite
spectral obstruction. Sections 7–8 treat the volume comparison,
and Section 10 gives a separate pressure consequence.

### 1. Two quantities at the same coupling

Use positive integer lengths and normalized Haar measure. Write Z for
the periodic isotropic SU(2) Wilson integral at β ≥ 0 and define

    K(n) = 2 log Z(n,2n,2n,2n) − log Z(2n,2n,2n,2n).

At even n take the regular 16-copy wreath group at coupling 16β on
the n-cube. Condition its component field on flatness and write ν for
the law of the four winding columns in Γ = F₂⁴. Each tuple H has
weight W(H), the Wilson integral at β on the induced 16-sheet cover.
The same factor 16^(−3n⁴−1) multiplies every weight before normalization,
from 16^(n⁴−1) based gauges and 4n⁴ independent component labels.
See notes/YM-R4C1-periodic-seed.md:108–134,260–297. Set

    e(n) = 16 ν(H₄ = 0) − 1,
    M₄ = uniform average of W(H),
    M₃ = uniform average of W(h,0) over triples h.

Thus 1+e = M₃/M₄. In particular **uniform averaging precedes taking
the ratio**. By the cylinder argument (6) of YM-R4C1, in any axis
the weights have nonnegative Fourier coefficients at fixed remaining
columns. Therefore the zero column maximizes the weight, and the
conditional probability of lying in any given subspace is at least
its uniform probability. The latter follows by expanding its indicator
in the characters of the annihilator. In particular 0 ≤ e ≤ 15.
The same conclusions apply after fixing only some of the other
columns, by averaging.

From YM-R4C1:320–341 we have, for every K ≥ 0,

    e(n) ≥ 315 (exp K(n)−1)/(709 exp K(n)+315)
         ≥ 315 K(n)/(1024+709 K(n)).                              (1)

Indeed for e < 315/709 solve its ratio bound for e. Above that
threshold the first inequality is automatic. The second follows from
exp K ≥ 1+K. This direction did not use changes of scale.

### 2. Bounding all tilted covers by five rectangles

Let Z_r be Z on r sides 2n and 4−r sides n, and
W_r = Z_r^(16/2^r), for 0 ≤ r ≤ 4. A tuple consisting of r
independent columns and otherwise zeros has weight W_r. For a
rank-r triple h, keep r basis columns and replace every dependent
column by zero. Successive zero-column maximization gives

    W(h,0) ≤ W_r.

This is an inequality. A dependent nonzero column can produce a
tilted cover with different periods.

Let D be the full-rank event. Expose the columns successively.
Conditioned on an independent prefix of length j, the next column
escapes its span with probability at most 1−2^j/16. For the first
column use its exact escape probability (15−e)/16. Consequently

    ν(D) ≤ Pr_uniform(D) (1−e/15).
    ν(D) = Pr_uniform(D) W₄/M₄.

This is the lower bound on the denominator missing from a direct
comparison of tilted weights. Count triples of ranks 0 through 3
by choosing a span and then a surjection onto it. Their counts are
N_r = (1,105,1470,2520), summing to 4096. In particular, putting

    U = ∑_{r=0}^3 (N_r/4096) (W_r/W₄−1),

we obtain 1+e ≤ (1+U)(1−e/15), hence

    e ≤ 15 U/(16+U) ≤ 15 U/16.                                     (2)

Each W_r ≥ W_{r+1} by zero-column maximization. The use of D
avoids assigning a rectangular shape to any of the tilted triples.

### 3. Quadratic converse

Put n = 2m and x = K(m) ≤ 1/45. This entire calculation keeps β
fixed. Use the side-doubling cost p_i(y) = 2 log Z(y) − log Z(D_i y).
The two inputs from ledger/evidence/YM-R56/ are
BoxRules.lean:11–21,49–52,95–149 and WilsonRecursion.lean:96–109.
A cost is nonnegative. After doubling its own side, a cost p ≤ 1/9
is at most (29/50)p². Let a_j be the cost of doubling the m side
in a rectangle with j other sides 4m and the rest 2m. Thus a₀=x.
Set B₀=x and B_{j+1}=2B_j+(29/50)B_j². Then a_j ≤ B_j for j ≤ 2.

Indeed increasing a transverse 2m to 4m gives
p_i(D_k y)=2p_i(y)−2p_k(y)+p_k(D_i y). Drop the nonpositive term.
The last term is the cost after doubling the short side of a
permuted copy of the original rectangle. B₂ < 1/9 at x=1/45,
and all the bounds are increasing.

For j = 0,1,2 the cost from Z_j to Z_{j+1} is the own-side
doubling estimate applied to a_j. Including the copy powers gives

    log(W_j/W_{j+1}) ≤ (8/2^j)(29/50)B_j².                         (3)

For j=3 the log ratio is exactly K(2m). Use
ledger/evidence/YM-R134L/Realization.lean:20–32,80–89,
the declaration wilson_growth with the kappa definition opened.
For m ≥ 128, K(m) ≤ 1/18, and every integer l ≥ m,

    17 K(l) ≤ (17 K(m))^(l/m).                                     (4)

Thus the fourth increment is at most 17x². If m < 128 use
44x² instead from YM-R56/WilsonRecursion.lean:103–109.

Let L_r be the sum of the increment bounds from j=r to j=3.
All L_r < 1. Bound exp(L_r)−1 by L_r/(1−L_r) in (2).
For positive x the resulting upper bound divided by x² increases
with x since L_r has nonnegative coefficients and vanishes to
order at least two. At x=1/45 the exact checker gives, respectively,
less than 24 and less than 50. For x=0 the inequalities force zero.
We conclude

    e(2m) ≤ 24 K(m)²     for m ≥ 128,
    e(2m) ≤ 50 K(m)²     for every positive integer m,              (5)

provided K(m) ≤ 1/45. The first bound uses (4). The second needs
only the older dyadic result. Neither constant is claimed sharp.

### 3a. All winding sectors

The argument also bounds the worst relative error of any one of
the 65,536 weights. Define

    D(n) = max_H |W(H)/W₄ − 1|.

For x = K(m) ≤ 1/45 and m ≥ 128,

    K(2m) ≤ D(2m) ≤ 190 x².                                      (5a)

The lower bound uses W₃/W₄ = exp K(2m). For the upper bound let
δ_r = W_r/W₄ − 1. The same bounds L_r/(1−L_r) as above give

    δ₀ ≤ 52 x², δ₁ ≤ 47 x², δ₂ ≤ 37 x², δ₃ ≤ 18 x²,
    δ₁ + 2δ₂ + 4δ₃ ≤ 190 x².

Use the unrounded L_r bounds for the last inequality. As before
every rank-r tuple has weight at most W_r. To bound the loss
below W₄, take a dependent column g and keep the rest fixed
with span S of rank r < 4. All outside values s have the same
weight f_out by linear relabeling of Γ fixing S pointwise.
Write f(g) for the weight. Both s and s+g are outside. By
conditional Fourier positivity,

    f(0) − f(g) ≤ [f(0)−f(s)] + [f(0)−f(s+g)].

Indeed 1−ab ≤ (1−a)+(1−b) for signs a,b, applied termwise
to the character expansion. Hence f(g) ≥ 2 f_out − f(0).
If H has rank r, replacing the dependent column by s raises
the rank by one and f(0) ≤ W_r. Starting from rank four, the
largest deficit relative to W₄ at ranks 3,2,1 is thus at most
δ₃, δ₂+2δ₃, δ₁+2δ₂+4δ₃ respectively. Rank zero has no deficit.

For total variation T(n) between ν and uniform on the four columns,

    e(n)/16 ≤ T(n) ≤ 15 e(n)/4.                                   (5b)

The lower bound uses one zero-column event. For the upper bound,
replace each column successively with an independent uniform one.
At each replacement condition on the as yet unreplaced other
columns. The conditional zero atom is maximal by (6) of YM-R4C1
and averaging. The conditional total variation is the sum of the
positive excesses over 1/16, at most fifteen times the zero atom's
excess. This excess averages to e(n)/16. Add the four distances.

### 4. Equality of rates with the order of limits specified

Let m_N ≥ 128 eventually, β_N ≥ 0 arbitrary, with the **same** β_N
for every multiple j m_N at that cutoff. Constant sequences are
allowed. Measure length in units of m_N or set m_N a_N = L > 0
for lattice spacing a_N. Define for integer j ≥ 1

    C_j = limsup_N min(1, 17 K_{β_N}(j m_N)),
    E_j = limsup_N min(1, e_{β_N}(j m_N))     for even j.

The cap makes the following statement include the case of zero rate.
With −log 0 = +∞,

    lim_{j→∞} −log C_j / j = lim_{j even→∞} −log E_j / j.           (6)

The rates in inverse physical length have one further factor 1/L.

If no C_j < 17/18, the first rate is zero and (1) gives the second
rate zero. In fact E_j ≥ C_j/68 for even j by (1), separating
K ≤ 1/17 and K ≥ 1/17. Otherwise fix a j₀ below this threshold.
For each j ≥ j₀ the cap is eventually inactive by (4), and for
k ≥ j ≥ j₀ we have C_k ≤ C_j^(k/j). This follows by applying (4)
before the limsup, since eventually K(j m_N) ≤ 1/18. Thus
−log C_j / j is eventually nondecreasing and converges, possibly
to infinity. For sufficiently large j, C_j < 17/45, and (5) gives

    C_{2j}/68 ≤ E_{2j} ≤ (24/289) C_j².

Squeezing proves (6), including when some C_j vanishes. Every step
takes the cutoff limsup at fixed j before sending j to infinity.
There is no exchange of thermodynamic and cutoff limits.
The same rate holds for the cutoff upper limits of T and of
min(1,D), by (5a)–(5b) and D(n) ≥ K(n) for even n. For D the
lower bound follows from W₃/W₄ and needs no smallness.

Keep the cap on K for general cutoff sequences. For fixed β and
fixed m_N = m the cap on K does not affect the exponential rate:
the Wilson price lies in [0,2] and there are six plaquettes per
site, giving K(n) ≤ 12β(2n)^4. The cap on e never changes a rate
because e ≤ 15. Equation (6) identifies two scalar rates. A
spectral interpretation still requires the reconstruction and
nontriviality arguments.

**A qualitative test.** For any fixed nonzero linear functional w
on Γ let f_{j,N} be the fine flat-conditional expectation of
(−1)^{w(H₄)} at side j m_N. The copy relabelings act transitively
on nonzero characters, so f_{j,N}=e(j m_N)/15. Then

    R > 0  if and only if  liminf_{j even→∞} limsup_N f_{j,N} = 0.  (6a)

Indeed R>0 forces E_j to decay. Conversely choose a single even j
at which the upper limit of f is below 1/1500. Then E_j < 1/100
and (1) implies C_j ≤ 68 E_j < 17/18. Equation (4) gives R>0.
Thus qualitatively small expectations along a sequence of
physical multiples suffice. This still requires control over
all late cutoffs at one fixed multiple. A diagonal sequence
j=j(N) with small expectations need not supply it.

### 5. A coarse-line consequence and its quantifiers

At a fixed cutoff let the auxiliary history period give side
n=P d_N. Its fine Wilson coupling divided by 16 is β. Use the
survival event from YM-R4C1:413–433, of probability J_N. Conditioned
on this event the line Y₄ in the pushed law has the fine conditional
winding distribution, since noise survival probabilities given the
input are constant. Thus with y = Pr(Y₄=0),

    J_N(1+e(n))/16 ≤ y ≤ J_N(1+e(n))/16 + 1−J_N.                    (7)

Suppose J_N ≥ 9999/10000. The following implications are separate
comparisons within a single coupling, with m ≥ 128 and n as listed.

| Ordinary seed hypothesis | Auxiliary side | Necessary upper bound on y |
|---|---|---|
| K(m) ≤ 1/45 | n = 2m | 0.06335 |
| K(m) ≤ 1/45 | n = 3m with m even | 0.06288 |

Indeed by (4) the cost at n/2 is ≤ (17/45)^(n/(2m))/17 ≤ 1/45.
Apply (5) there to get e(n) ≤ (24/289)(17/45)^(n/m), then (7).
Conversely at the auxiliary side itself y ≤ 0.0629 implies
K(n) ≤ 1/45 and y ≤ 0.06335 implies K(n) ≤ 1/18 by (1) and (7).
These thresholds use rational bounds only.

In particular the 0.0629 target of YM-R4C1, if false with the stated
survival and divisibility, rules out a 1/45 seed at one third that
side at the same coupling. A positive seed at one third forces the
target. Neither implication changes the history's period at fixed
bare coupling. To use the second row on a sequence one may select P
divisible by 12 using the arithmetic progression of YM-R4C1:66–72
and compare the ordinary Wilson integrals at P d_N/3. One cannot
take a seed from a separately tuned period without matching β.
The error 1−J_N need not vanish at fixed bar. In particular (6)
does not assert an equal rate for the pushed line.

### 6. What extra information can connected transfer traces supply?

Fix the three spatial columns h. Let S be their span, r its dimension
and q = 16/2^r. The spatial graph consists of q connected components.
One has period lattice n times the kernel of the map from ℤ³ to S
with columns h. Let A be the time-n cylinder on one such component
and U_s its deck translations. The same real symmetric half-cylinder
construction as in YM-R4C1:268–297 writes A as the square of a
Hilbert–Schmidt operator. Thus A is positive trace class. The deck
action commutes with A. With no normalization of A the exact identity is

    W(h,g) = (Tr U_g A)^q             if g ∈ S,
             (Tr A²)^(q/2)            otherwise.                    (8)

Indeed in the second case the q components pair off, and after
traversing a pair the two translations compose to the identity.
In the first case each component closes on itself with that deck
translation. These contractions integrate each boundary field once.
For r=3 the connected purity Tr A²/(Tr A)² is exp(−K(n)).

**Only eight spatial shapes.** Two maps from F₂³ to Γ differing
by changes of copy basis have the same kernel, and conversely an
isomorphism between their images extends to a change of copy basis.
Coordinate permutations also preserve the integral. For rank one
classify by the Hamming weight of the nonzero functional giving
the plane kernel. For rank two use the weight of the unique
nonzero vector spanning the kernel.

| Rank | Weights in order | Number of triples per type |
|---|---|---|
| 0 | all zero | 1 |
| 1 | 1, 2, 3 | 45, 45, 15 |
| 2 | 1, 2, 3 | 630, 630, 210 |
| 3 | independent | 2520 |

Indeed there are 3,3,1 choices of the indicated weight and 15 or
15·14 injections of the quotient. For each row and type choose a
representative h. With multiplicity N_h from the table put

    B_h = (Tr A)^q,
    L_h = ∑_{s∈S}(Tr U_s A)^q + (16−|S|)(Tr A²)^(q/2).
    e = [∑_h N_h (16 B_h − L_h)] / [∑_h N_h L_h].

The numerators 16 B_h−L_h are nonnegative by column maximization.
Consequently the qualitative vanishing in (6a) is equivalent to
vanishing of each of the eight contributions with the **same**
denominator along a common subsequence of even multiples, with
cutoff limsup first. Do not replace this by eight independent
subsequences or by ratios normalized separately on each shape.

**Obstruction at a single period.** Even requiring (8) in every axis
does not improve the abstract determinant threshold of YM-R4C1.
Assign weight 1 to every singular tuple and ρ ∈ (0,1) to full rank.
For r ≤ 2 take A=[1], for r=3 take a positive matrix with trace
one and purity ρ. Such a matrix exists by interpolating between
the uniform distribution on k ≥ 1/ρ points and a point mass.
Use trivial deck action on the support in all cases. The same
assignment works for every triple and choice of time. These are
abstract operators at one period, without a common local action.

**Half-period obstruction and its quantitative form.** Put
r₀ = Z₃/Z₂² and ρ = Z₄/Z₃² = exp(−K(n)). A determinant law as
above would have r₀=1. For an even n ≥ 4 take any integer l
with 1 ≤ l < n/2. Define

    X = Z(n/2,n,2n,2n),       Y = Z(n/2,2n,2n,2n),
    H = Z(l,n,2n,2n) / Z₂^(l/n),        a = n/(2(n−l)).

We claim

    (r₀/ρ)^(1/4) ≤ X / √Z₂ ≤ 1 + H^a (1−r₀)^(1−a).               (8a)

For the lower bound, doubling the second length gives Y ≤ X².
Log convexity on the first axis at n/2,n,2n gives Z₃³ ≤ Y² Z₄,
so X⁴ ≥ Z₃/ρ. For the upper bound use a common positive transfer
spectrum on the transverse box (n,2n,2n). Normalize the eigenvalues
to the n-th power to probabilities p_i in descending order. Then
∑p_i²=r₀, ∑p_i^(l/n)=H, and ∑√p_i=X/√Z₂. The leading square
root is at most one and ∑_{i>0} p_i ≤ 1−r₀. Apply Hölder to the
tail using 1/2=a l/n+(1−a). All steps work on common finite
approximants and pass to the limit at positive integer lengths
(ledger/evidence/YM-R134L/Matrix.lean:39–47 and
Realization.lean:67–81). In particular the shorter moment H controls
a tail that could otherwise disappear between moments.

If K(n) ≥ τ > 0, considering r₀ ≤ exp(−τ/2) and its complement gives

    1−r₀ ≥ min(1−exp(−τ/2),
               [(exp(τ/8)−1)/H^a]^(1/(1−a))).                    (8b)

Thus r₀=1 is impossible. This lower bound can degenerate without a
uniform estimate on H. One can take l=n/4 when available, giving
a=2/3 and a ratio independent of any extensive linear term in the
log partition.

**A strict lower bound on the winding excess.** Set

    A = (W₃−W₄) + (3/8)(W₂−W₃) + (1/32)(W₁−W₂) + (1/1344)(W₀−W₁).

Then

    e ≥ 315 A / (1024 W₄ + 709 A).                                 (8c)

Indeed 16⁴ e M₄ is the sum over h,g of W(h,0)−W(h,g), all terms
nonnegative. Keep only triples with independent nonzero columns
and zeros otherwise, and fourth columns outside their span. For
r=3,2,1,0 the numbers are 2520·8, 630·12, 45·14 and 1·15.
These give exactly 20160 A. Also Section 4c of YM-R4C1 gives
ν(D) ≥ (315−709e)/1024 by its rank-three bound and final escape
estimate. Substitute ν(D)=(315/1024)W₄/M₄ to obtain (8c) if
e < 315/709. Otherwise (8c) is automatic.

Since W₂/W₃=1/r₀², (8a) makes (8c) strictly stronger than the
first inequality in (1) for K(n)>0 and even n ≥ 4. This sharpens
a necessary bound at finite cutoff. It gives no cutoff-independent
improvement without further control.

### 7. Uniform control on triangularly shifted tori

Here is a consequence beyond the sixteen sheets. It extends the
shift insertion argument of notes/YM-R141-signed-shear.md:43–64,
113–125 to arbitrary triangular shifts, unequal sides and local
observables. Keep β fixed. Let m ≥ 128, L_i ≥ 2m integral, and
use the quotient with relations

    L_i e_i = ∑_{j>i} b_{ij} e_j,      b_{ij} arbitrary integers.

Its digit representatives have 0 ≤ x_i < L_i. The shifts are
spatial translations in the appropriate slice, with any carries.
They are not twists by central gauge elements. Set V to the product
of the largest three ratios L_i/(2m), and assume

    B = (11/10) V K(m) ≤ 1/40.                                     (9)

Then the shifted integral Z_sh and ordinary rectangle Z_rec satisfy

    0 ≤ log(Z_rec/Z_sh) ≤ 12 B².                                  (10)

For any three such spatial axes with triangular shifts, the
one-step time transfer T on that spatial graph, with no temporal
insertion, satisfies

    ∑_{j>0} (λ_j/λ₀)^m ≤ 2 B,    log(λ₀/λ₁) ≥ log(1/(2B))/m.        (11)

Here V need only include the three spatial ratios for (11), and
λ₀ is the largest eigenvalue. Read the log bound at B=0 as absence
of any other positive eigenvalue. For the four-dimensional tori,
embed a bounded observable F in a common patch inside the digit box
with coordinate extent at most m in each direction, including the
endpoints of its links. Then

    |⟨F⟩_sh − ⟨F⟩_rec| ≤ 30 B ‖F‖∞.                               (12)

**Unshifted rectangles.** To bound the cost of doubling a length m
with all transverse lengths at least 2m, increase the latter one at
a time from 2m to their final lengths. In one change from 2m to
2mr, r ≥ 1, let p be the current short cost and E_j(r;y) the log
dilation cost r log Z(y) − log Z(R_j y). Only endpoints must be
integral. By the trace power norm inequality E_j ≥ 0. Then

    p_new = r p − 2 E_j(r;y) + E_j(r;D_i y).

Along axis j in D_i y normalize the eigenvalues to the m-th power
to probabilities p_k, largest p₀. By symmetry their collision
probability is exp(−p). Thus p₀ ≥ exp(−p). The positive term is

    r log ∑ p_k² − log ∑ p_k^(2r)
    ≤ r log(1 + ∑_{k>0}(p_k/p₀)²) ≤ r (exp(p)−1)².

For p ≤ 1/40 this is at most rp/36 since exp(p)−1 ≤ p/(1−p).
Hence p_new ≤ (37/36) r p. At every stage the product of the
ratios is ≤ V and (37/36)^3 < 11/10, proving the bound B by
induction. This argument uses the same transverse transfer at the
three lengths m, 2m and 2mr.

**Insert the shifts from right to left.** For any slice graph in
this construction the Wilson kernel is as in YM-R141, equation (3).
It is real symmetric, positive semidefinite, strictly positive
pointwise and invariant under graph translations. This follows from
the exponential inner-product kernel for temporal plaquettes and
gauge averaging on the slice. Its continuous kernel is Hilbert–Schmidt.
A top eigenfunction can be chosen positive and is unique up to
scale by strict positivity, so every translation fixes it. For
lengths ≥ 2 the trace with a translation is obtained by splitting
the product into two Hilbert–Schmidt factors. The twisted integral
is positive and at most the ordinary integral by diagonalizing
the transfer and bounding each diagonal translation entry by one.

Induct on the number j of inserted rows, simultaneously for all
sides at least 2m satisfying (9). Suppose the loss after j rows
is ≤ 4j B². The next row i is still independent of the remaining
graph: no already inserted relation involves i on its right.
Write y for the m-to-2m cost on this actual transverse graph.
Shorten axis i to m in the numerator. Removing the j shifts only
increases the integral, even at this shorter length. For the
denominator replace L_i by 2m, so V cannot increase, and apply
the induction hypothesis. This gives

    0 ≤ y ≤ B + 4j B² ≤ (6/5)B ≤ 1/32        (j ≤ 2).

In particular the m-th power tail relative to the leading term
is at most exp(y)−1 ≤ 2B, proving (11) when the spatial shifts
are in place. For L_i ≥ 2m the excited fraction of the trace is
at most its value at 2m, bounded by z = exp(y)(1−exp(−y))²
using p₀ ≥ exp(−y) at time m. Inserting a translation preserves
the top term and loses at most twice the excited fraction. Thus
the extra log loss is at most

    −log(1−2z) ≤ (5/2)y² ≤ 4B².

Indeed z ≤ (32/31)y² and −log(1−u) ≤ u/(1−u). There are at most
three rows, proving (10). For (11) use the same comparison with
an independent time direction of length 2m and up to two spatial
shifts. No comparison of different couplings occurs.

**Local insertions.** At one insertion put the temporal seam outside
the patch. A slab of width m containing F has kernel G with
|G(X,Y)| ≤ ‖F‖∞ T^m(X,Y) by integration of the positive density
including its endpoint half weights. In particular
‖G‖ ≤ ‖F‖∞ λ₀^m by applying the pointwise bound to absolute
values. The other L_i−m steps are disjoint from the insertion,
and their trace tail relative to the top term is at most 2B.
After division by λ₀^L_i the numerator with or without the shift
therefore differs from ⟨v₀,Gv₀⟩/λ₀^m by at most 2B‖F‖∞,
where v₀ is the normalized top vector. The corresponding denominator
differs from 1 by at most 2B. The common leading numerator is
bounded by ‖F‖∞. Thus the two expectations differ by at most
8B‖F‖∞/(1−2B) for this insertion. Three insertions give (12).
Equivalently one can center the patch in the digit box by translation
before choosing seams, since the same local links occur in every
quotient. This argument does not concern paths winding across a seam.

**Scaling consequence.** At one fixed β with K(t) ≤ d ≤ 1/18,
t ≥ 128 and d > 0, set c = −log(17d)/t. Equation (4) gives
B ≤ (11/170)V exp(−cm) for m ≥ t. Thus along such spatial slices
with limsup log(V)/m = a < c the lower limit of the lattice
transfer gap is at least c−a. If the three L_i/m stay bounded, a=0.
The same formulas work cutoff by cutoff with c measured in lattice
units. If t_N a_N=L is fixed, m_N/t_N tends to infinity and
log V_N=o(m_N/t_N), dividing (11) by the spacing gives a lower
limit at least −log(17d)/L in physical units. This bounds a family
of finite-slice spectra. It does not construct continuum fields.

For (12), use the four-dimensional V of (9) and assume uniformly
bounded observable norms. At fixed coupling let m tend to infinity
with limsup log(V)/m < c. For the varying cutoffs above require
log V_N=o(m_N/t_N). In either case the comparison tends to zero. At fixed β, one
may combine it with the rectangular convergence statement of
notes/YM-R126-all-periods.md:1–9 under that note's hypotheses.
The aspect restriction in (9) matters. No uniformity for arbitrarily
large volume at a prescribed short length follows.

### 8. A direct comparison to the infinite-volume law, including tilted periods

For t ≥ 128, 0 < d ≤ 1/18 and K(t) ≤ d, put q = 17d < 1.
Fix m ≥ t with L_i ≥ 2m and use V from Section 7. Suppose

    B_* = (11/170) max(8,V) q^(m/t) ≤ 1/40.

Then at this fixed coupling the infinite-volume limit ω along
ordinary cubes exists on bounded functions of finitely many links.
For the common patch of (12),

    |⟨F⟩_sh − ω(F)| ≤ 150 B_* ‖F‖∞.                              (13)

This version of local convergence restricts the growth of the
aspect factors. The rectangular theorem of YM-R126 has no such
restriction and uses a different seed allowance.

To see (13), first remove all shifts for a cost at most 30 B_*
in units of ‖F‖∞. Reduce the four sides one at a time to 2m.
At any one change the transverse graph is fixed. The two
comparisons to the same leading numerator in the proof of (12)
work for two different time lengths ≥ 2m with no shifts. This
costs at most 10 B_* per side. Starting from the 2m cube,
double all four sides in turn and repeat, at step j using the
interval [2s,4s] for s = 2^j m. The three transverse ratios have
product at most 8. The four changes together cost at most

    40 B_* (q^(m/t))^(2^j − 1).

Since q^(m/t) ≤ 170/(40·11·8) < 1/2, the entire doubling tail
costs at most 80 B_*. Arbitrary intermediate cube sizes in each
interval admit the same comparison to its lower endpoint. Thus
all integer cube sizes converge to one limit and the bounds add
to (13). The estimates are uniform over bounded F on the patch,
so the limiting finite-link laws are countably additive by
total variation convergence and are consistent under restriction.

**Example.** In units of an even integer M ≥ 2t take periods
(3,4,0,0), (−4,3,0,0), (0,0,5,0), (0,0,0,5). They are orthogonal
and all have length 5M after scaling. The first two generate the
same lattice as (1,−7) and (0,25) in their plane. Indeed these
are minus the sum and the combination with coefficients 4,3,
respectively, a unimodular change. Thus the triangular sides are
M,25M,5M,5M with shift 7M in the second direction on wrapping
the first. For m=M/2, V=625. Whenever B_* qualifies, (13) holds
for this tilted torus with no parameter change. It holds also
on the ordinary 5M cube with the same upper bound.

In particular, along any sequence of seed couplings with the
same d and with M/t tending to infinity, a bounded characteristic
function exp(i F_N) of a real observable on the patch has the same
limiting expectations on the two geometries whenever either limit
exists. This compares the same microscopic observable on two
quotients. It does not compare it to a rotated observable, or prove
rotational covariance. That step needs an independent comparison of
the field definitions. Compare the two-dimensional source discussion
in notes/YM-R04-n3-gap-and-uniqueness.md:605–608.

### 9. What the common rate gives for the gap

Let R denote the common dimensionless rate in (6). Keep the reference
lengths m_N from Section 4 with m_N a_N=L fixed. For the spatial
transfer choose potentially different comparison lengths s_N with
s_N/m_N → ∞ and three triangular spatial sides at least 2s_N.
Take V_N to be the product of their ratios to 2s_N. Assume
log V_N=o(s_N/m_N). Then the physical transfer gaps obey

    liminf_N log(λ₀/λ₁)/a_N ≥ R/L.                                (14)

For R=0 this is automatic. Otherwise fix any finite 0 < u < R.
Choose a fixed j so large that C_j < exp(−ju) < 17/18. Eventually
K(j m_N) ≤ exp(−ju)/17 by the definition of C_j. Apply the scaling
bound of Section 7 with t_N=j m_N, d=exp(−ju)/17, m=s_N and
t_N a_N=jL. This gives u/L. Now take the supremum over u. This
order of choices works also when R is infinite. No fixed physical
normalization of Z besides cancellation of its bulk term is needed.

For a block-field continuum interpretation assume all the hypotheses
of notes/YM-R110t-continuum-limit.md:103–122,193–203 for the same
sequence, including the locality, covariance, density and kernel
convergence inputs. Under them the gap on the vacuum complement
of a subsequential limit is at least R/L when R>0. To see the
quantifiers, first choose one j with C_j < 17/100. Use
Proposition 9 at j m_N with a uniform bound strictly below 1/100.
Keep its infinite-volume state at every sufficiently large cutoff.
All larger dyadic multiples of this j give tails of precisely the
same sequence of cubes. For each u as above choose such a multiple
k so large that C_k < exp(−ku)/2 and exp(−ku)/34 < 1/100.
Then eventually K(k m_N) ≤ exp(−ku)/34. Proposition 9(a) bounds
the centered reflection inequality at physical distance D by the
factor

    [(40/34) exp(−ku)]^(D/(kL)).

For each fixed k this bound passes to the same continuum subsequence
on admissible local block observables as in YM-R4C1, Section 5.
Let k tend to infinity through these multiples, then let u increase
to R. This gives exp(−RD/L), using continuity in time for the
semigroup. In case R is infinite the bound for all finite u forces
a trivial vacuum complement by strong continuity at zero. The
argument furnishes no lower bound on a nonzero correlation.

### 10. Pressure comparison in the small-seed regime

Use the pressure convention of notes/YM-R168-pressure.md:17–35,
105–113 at the same coupling β. Write G(n) for log Z on the n-cube
and P∞ for the limit of G(n)/n⁴. This limit exists since normalized
log traces decrease in each length by the power norm inequality
and the action gives a lower bound. Put

    D_c(n) = G(n) − n⁴ P∞,
    E_s(n) = log Z(n,2n,2n,2n) − 8n⁴ P∞,
    J(n) = 16 G(n) − G(2n).

These are nonnegative. In particular J(n) is a sum of four
nonnegative side costs with multipliers 8,4,2,1, ending with K(n).
For m ≥ 128 and x=K(m) ≤ 1/45,

    K(2m) ≤ J(2m) ≤ 50.34 x²,
    K(2m)/16 ≤ D_c(2m) ≤ (16/5)x²,
    x/2 ≤ E_s(m) ≤ x/2 + (8/5)x².                                (15)

For the first upper bound use J(2m)=log(W₀/W₄) at n=2m
and the sum L₀ of Section 3. Its ratio to x² is increasing for
positive x and below 50.34 at 1/45. For the second, telescope

    D_c(2m) = ∑_{i≥0} J(2^{i+1}m)/16^{i+1}.

The remaining term tends to zero by the definition of P∞, at
fixed m and β. Equation (4) gives K(2^i m) ≤ x (17x)^(2^i−1).
Consequently D_c(2m) ≤ 50.34 x²/[16−(17/45)²] < (16/5)x²
for positive x. At x=0 all three quantities vanish.
The last comparison follows from 2 E_s(m) = K(m)+D_c(2m).

As in (6), both min(1,J(n)) and min(1,D_c(n)) on even multiples
have the same cutoff-upper-limit rate R, using K(n) as a lower
bound up to constants and (15) at the preceding half-length.
For min(1,E_s(n)) the same conclusion uses the last line of (15) at n
itself. These inequalities have a smallness hypothesis. They
do not contradict the large-cost examples of
notes/YM-R168s-thermal-product.md:15–30. In particular, the
pressure at infinite volume is never inferred from just one cube.

## Not done / not checked

**GAP:** No estimate establishing K(m) ≤ 1/45 or small e at a
physically bounded scale on the desired Wilson sequence. No new
continuum field construction, proof of a nontrivial vacuum
complement, or identification of either rate with a particle mass.
The transfer inputs were read at the indicated declarations.
No Lean recompilation was performed.

## Resume here

Read (6a) first. For the fine conditional law the open estimate is
on one fixed nontrivial character at a sequence of physical scales.
Section 6 splits the numerator into eight nonnegative contributions.
The rank-three term is the first target because its connected spatial
slice is the ordinary doubled cube. To bound a contribution from
above it is legitimate to drop positive terms from the denominator.
A lower estimate requires the opposite direction.
Compare the corresponding connected spectra using (8) and (8a).
A bound obtained by assuming those spectra already have a uniform
gap would be circular.

When using coarse data, keep the survival error from (7) separate
and specify the common coupling. A plateau at fixed bar that lies
inside this error is inconclusive. For a continuum conclusion one
also needs evidence of a nontrivial limit in the chosen fields,
for instance a positive limiting connected correlation at positive
physical separation.
