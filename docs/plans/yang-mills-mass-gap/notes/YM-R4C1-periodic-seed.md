# YM-R4C1 | One winding probability sufficient for the periodic seed

## Result

For the 16-copy group on paper, a single coarse component winding
return probability ≤ 0.0629 implies the 1/45 seed when survival is
at least 0.9999 (Section 4c). The return bound is open.
Cutting the fine Wilson cover in half gives conditional Fourier
positivity. With this input the fine probability threshold (8) is sharp
among abstract laws satisfying the stated symmetries and positivity.
Without it even uniform triple marginals do not determine the sign.
Sections 1–4 give the slope repair, a 32-copy fallback and a separate
four-line test. Section 5 handles the conditional continuum passage.

## Labels

**Conjectured** throughout for the paper deductions, conditional on the cited
inputs. **Source-claims** for the existing Lean declarations and earlier
paper results. **Reproduced** for finite arithmetic only. No new Lean check.

## Evidence

Source citations are relative to docs/plans/yang-mills-mass-gap in
mathphysics@6ef1eb116. The new evidence files are in this packet. Prefix Lean paths by ledger/evidence/.
From this directory run `python3 ledger/evidence/YM-R4C1/check.py`.
Expected stdout is [output.txt](../ledger/evidence/YM-R4C1/output.txt).
The script independently enumerates binary subset sums, convolves rational
edge laws and checks inequalities by exact arithmetic. For K = 16 it
also inverts and reapplies the full channel on all 65,536 tuples with
λ = 101/100, ℓ₀ = 1/7, P = 4. It also checks (5) pointwise and enumerates
all 4,096 inputs in Section 4b. Section 4c checks include the
two rational thresholds, a finite Gram identity and every conditional
Fourier sum for one determinant tilt in a fixed direction. The script
samples no gauge field.

### How to read the reduction

For the shortest route use Sections 1–3, then (2) only for the
definition of Y and (3) for survival. Go directly to Section 4c
and the first route of Section 5. The auxiliary coarse line records
the permutation of the 16 copies on going around a period. Its
return event means that this permutation is the identity. The
fine partition functions in (1) are ordinary periodic SU(2) integrals.
The four-line estimator and the second decay route are optional.

### 1. Which histories and which periods?

Fix r = 4 or 5, K = 2^r, Γ = F₂^r and the regular wreath group
SU(2)^Γ ⋊ Γ acting by block monomial matrices. The component map reads
the translation of block indices. Invertible nonzero blocks determine
it uniquely, multiplication adds translations and the fibers are compact
and open. Use the entire translation group even for r = 5, so the action
on copies is transitive. The price is the mean Wilson price on the
identity component and 1 elsewhere. See YM-R110x/lean/Copies.lean:556–612.
The copy and power hypotheses in YM-R110xy/lean/CopyCasimir.lean:158–180
are exactly the first two witnesses in wreath_simple (power K).

Fix a Selected history, penalty 3, frame cut ≤ 1/5, predictor cut ≤ 1,
bar b sufficiently large for this fixed group. Fix one period P divisible
by four. Set d₀ = 1, d_{j+1} ≥ 3d_j, h_N = P d_N. Write β_j for the
coupling at level j of the **N,p** history, suppressing both indices.
All limits below keep b and P fixed. In particular, the coarse law μ₀
can still vary with N. It is the normalized pushed law, not a fresh
Wilson measure at b (YM-R110x/lean/SectorWeights.lean:165–190).

For the constructed histories the period caveat of
notes/YM-R110x-one-cube.md:194–196 can be removed. See
YM-R110x/lean/HypothesisS.lean:19–27 and Clauses.lean:379–388.
For arbitrarily large bars the first period is at most C(log b)^q
with fixed C,q and the subsequent periods advance by four. Thus for
any fixed α > 0 we can take P in [exp(αb), exp(αb)+4). This says
nothing about an arbitrary Selected history or the success of the test.

### 2. Retaining the scale dependence

By coupling_lower and den_ge (YM-R110x/lean/SectorWeights.lean:226–249),
for j ≤ N we have β_j ≥ b + s log d_j with
s = 11K/(3π²) − 1/16 > 1393/240 = 5.80416… using π² < 10.
For K = 16, π > 3 also gives s < 9. The old proof uses 9 both in the
sum over levels and to pay for d_N⁴ after losing up to half the exponent
(YM-R110s/lean/SectorWeightsSharp.lean:54–80,90–116,131–154,181–198).
For K = 32, slope_nine applies without alteration. For both groups
use instead the following bounds.

* Let F_N be the probability of nonflat components at the finest level.
  Apply finest_bad (YM-R110x/lean/SectorWeights.lean:40–42) with
  large_beta_eta (YM-R110s/lean/SectorWeightsSharp.lean:19–22) at η = 1/5.
  Then F_N ≤ 6P⁴ exp(−4b/5) d_N^(4−4s/5) ≤ 6P⁴ exp(−4b/5) d_N^(−1/2).
* Let ℓ_j = exp(−3β_{j+1}) / penaltyZ at step j+1 → j.
  By penaltyZ_lower (YM-R110x/lean/SectorWeights.lean:69–71), its log is
  at most −3β + 3/2 + D log(4√β), D the fixed real matrix-space dimension.
  The last two terms together are ≤ β/3 for all sufficiently large β.
  Thus ℓ_j ≤ exp(−8b/3) d_{j+1}^(−15), since 8s/3 > 15.

The chance of any nonidentity component noise at steps with j ≥ m
is bounded by the sum of 4P⁴ d_j⁴ ℓ_j, hence by

    R_m = 4 P⁴ exp(−8b/3) 3^(−15) d_m^(−11) / (1 − 3^(−11)).

Indeed d_{j+1} ≥ 3d_j and d_j ≥ 3^(j−m)d_m. For every set of
holonomies, the absolute difference between its flat-sector masses
at levels 0 and N is ≤ F_N + R₀ by coarse_good
(YM-R110x/lean/SectorStep.lean:19–23,65–108) applied step by step.
This is an alternative to the b^96 estimate, without its precise
polynomial prefactor. Uniformly in N it tends to zero for α < 1/5
as b grows. Taking N to infinity **first** leaves only R₀, small
for α < 2/3. Neither comparison supplies a lower bound on sector mass.

### 3. Aggregate the covers at the fine end

Let D mean four independent columns in Γ, and B exactly one zero
column with the other three independent. Use all four positions of
the zero. Write p_D,p_B for the probabilities of flatness **and**
the corresponding event on the fine winding tuple. Put u = K/16,
c = (K−8)/4. At Wilson coupling β_N/K let κ_N be twice the log
partition function on (h_N,2h_N,2h_N,2h_N) minus the log partition
function on (2h_N)^4. Then

    c p_B / p_D = exp(u κ_N).                                      (1)

Proof. Every flat component assignment with prescribed windings can
be put on the four closing seams by a unique based translation gauge
change. Indeed subtract the seam field and integrate the difference
from the origin. Flatness and zero periods give path independence.
This gives K^(h_N⁴−1) assignments per tuple. Haar gives equal component
weights and product SU(2) Haar on the remaining blocks. Relabel the
copy on crossing seam i by adding column i. This bijects the link
variables with links of the cover and carries each plaquette to its
lift, with coupling divided by K. In D the orbits have size 16, one
doubled period per axis. In B they have size 8 with just the zero
axis undoubled. Thus the respective products are Z_large^u and
Z_short^(2u), with a common positive factor. Axis permutation preserves
the isotropic integral. There are T = (K−1)(K−2)(K−4) triples, giving
(K−8)T tuples in D and 4T in B. This proves (1). In particular c is
2 or 6, and u is 1 or 2. Rank three alone would include tilted covers.

Compare notes/YM-R110x-one-cube.md:174–192 for single tuples.
YM-R110xy/lean/PairCover.lean:45–53,109–111,384–386 requires one
sheet in directions 3,4 and a twist there. It cannot supply this
untwisted identity directly.

### 4. A test without a coarse flatness restriction

Fix N ≥ 1. Let Y be the four straight based winding sums of the
level-zero component links, even for nonflat configurations. Let X be
the same tuple for the prediction immediately before the final noise,
including the random choice of predictor. For τ > 0 set

    λ = exp(u τ),     f = λ 1_D − c 1_B,     a = (1−ℓ₀)^P.
    U_i averages a function over column i uniformly in Γ.
    g = ∏_{i=1}^4 [ U_i + a^(−1)(I−U_i) ] f.                       (2)

Then E[g(Y) | X] = f(X), hence E_{μ₀} g(Y) = E f(X). This is
a forward conditional identity. The estimator need not equal the
posterior mean of f(X) given Y. To see this, condition on the full
prediction. Each edge noise has mass ℓ₀/K in each nonzero component
by Haar invariance and price 1. Its law on components is therefore
(1−ℓ₀)δ₀ + ℓ₀ Uniform(Γ), with ℓ₀ < 1 by Section 2. The factors
are independent given the prediction and step choices by the product
kernel (YM-R110s/lean/PushCoupling.lean:87–113 and
YM-R110x/lean/SectorStep.lean:107–126). The four loops use disjoint
directed edges. Convolving P times retains the point mass coefficient
a, since uniform averaging is idempotent. Each column channel is
U_i + a(I−U_i), with inverse as in (2). These operators commute.
In particular ‖g‖∞ ≤ max(λ,c)(2/a−1)^4. Do not impose a coarse
flatness indicator on g. Doing so changes the channel being inverted.

Let q_N be the probability of zero component noise on all edges at
steps j = 1,…,N−1. It is the product over those steps of
[1−(1−1/K)ℓ_j]^(4(P d_j)^4), with empty product 1. At each step
the conditional probability is constant given the incoming field and
choices, so survival is independent of the finest field by iteration.
On survival and fine flatness, X equals the fine winding tuple by
coarse_good, using the prediction itself at the final step. Thus

    E g(Y) = q_N (λ p_D − c p_B) + z_N,
    −c δ_N ≤ z_N ≤ λ δ_N,      δ_N = 1 − q_N(1−F_N) ≤ F_N + R₁.   (3)

Only the range of f enters this error. In particular, there is no
inverse-channel norm in the bias bound. It may matter for variance.
A sufficient last-lattice inequality for κ_N ≤ τ is

    E g(Y) ≥ λ [ 6P⁴ exp(−4b/5) d_N^(−1/2) + R₁ ].                (4)

Indeed q_N and p_D are strictly positive. For fixed history and period,
it suffices that limsup over N of E g(Y) exceed λ R₁ strictly.
Use only the resulting infinite subsequence. A bare non-strict limiting
inequality would not give this implication. For a tighter version one
can replace R₁ by 1−q_N in (4). The formula uses the known step
parameter β₁, which can depend on N. The observable uses 4P links
instead of all 4P⁴, but evaluating its expectation under the pushed law
is still an infrared problem.

### 4a. Two character averages for 16 copies

Here is a more specific target for an infrared estimate. Choose an index
i uniformly among the four, independently of X. Let A be the event that
the other three columns of X are independent. On A let ν be the unique
nonzero linear functional annihilating them, χ_w(x) = (−1)^{w(x)}.
For a positive probability p = Pr(A), define

    m = E[χ_ν(X_i) | A],
    n = E[(1/14) ∑_{w ≠ 0,ν} χ_w(X_i) | A].

The normal ν depends on the other columns. Neither independence of the
windings nor permutation invariance of the coarse kernel is assumed.
There is an exact identity

    E g(Y) = (p/2) [ λ − 1 − (λ+1)m − 14n ].                       (5)

Indeed on A the indicator of D is (1−χ_ν(X_i))/2. Averaging
1_A 1_{X_i=0} over i gives 1_B/4 pointwise. Expand 16 times the
zero indicator as the sum of the 16 characters by pairing terms with
opposite signs at each nonzero argument. Substitution into f proves
(5). Equivalently the three unnormalized quantities p, pm, pn can
each be recovered from Y by the same inverse operator in (2).

For example, along an infinite subsequence it suffices to have
p ≥ p_* > 0 and m,n ≤ ρ with

    p_* [λ − 1 − (λ+15)ρ] > 2λ R₁.

The strict surplus absorbs the vanishing fine error. This is only a
sufficient bound. A cancellation between m and n is allowed in (5).

### 4b. Uniform triples cannot certify the sign

Take three independent uniform vectors x,y,z in Γ = F₂⁴. Let σ swap
0 and a fixed v ≠ 0, fixing everything else. Use the tuple

    (x, y, z, σ(x+y+z)).

Every triple is uniform on Γ³. Indeed, knowing the fourth entry
and two inputs determines the missing input uniquely. Yet D never
occurs. If the first three are dependent their rank can increase
by at most one. Otherwise their sum is nonzero, and the last entry
is either that sum or zero. In the latter case B occurs. If one
of the first three is zero, either the sum is zero and their rank
is at most one, or the fourth lies in their span. Thus B occurs
exactly for independent triples summing to v. There are 2520/15 = 168
of these by transitivity on nonzero vectors. Hence E f = −336/4096
for every λ. For the fully uniform law with the very same triples,
E f = 20160(λ−1)/65536 > 0.

One can average the example over all column permutations and linear
automorphisms of Γ, then mix in a sufficiently small positive fraction
of the fully uniform law. This preserves the uniform triples and the
negative sign while giving full support and both symmetries. Passing
the two distributions through the same independent final noise keeps
all triples uniform, and (2) still separates them. This rules out
deductions from those marginals and symmetries alone. The counterexample
is an abstract probability law. It need not be a Wilson measure.
In fact if the uniform fraction is ε ∈ (0,1], the ratio 2 Pr(B)/Pr(D)
is 1 + (4/15)(1−ε)/ε. Even imposing that this ratio is at least
one allows every finite value from one upwards.

### 4c. Wilson positivity reduces the sufficient test to one winding

The preceding obstruction disappears for a specific reason on the
**fine** Wilson torus. For the rest of this section K = 16. Write ν
for the probability law of the winding tuple H conditioned on flat
components at level N. All its atoms are positive. We claim that for
every axis i, every fixed choice h of the other three windings, and
every linear functional w,

    ∑_g χ_w(g) ν(H_i = g, H_{−i} = h) ≥ 0.                        (6)

**Proof by cutting the cover.** Use the based seam reduction of Section 3,
which works without independence of any columns. Its common positive
factor cancels. Take i as time. A spatial slice is the graph of all
spatial sites with a copy label in Γ, adding the corresponding fixed
h-column on crossing each spatial seam. It can be disconnected. The
time direction consists of h_N such slices. It closes by translating
the labels by g, a graph automorphism T_g commuting with every spatial
seam. Use Haar measure on all spatial SU(2) links per slice.

Let A(U,V) be the integral over a cylinder of h_N/2 time steps
with boundary spatial link fields U,V. Include every temporal
plaquette and every interior spatial plaquette at full weight in
the action and the two boundary spatial sums at half weight.
Integrate all temporal links and interior spatial links. This kernel
is real and bounded. It is symmetric by reversing time and inverting
temporal links, which reverses temporal plaquettes up to conjugacy
and preserves both their real traces and Haar. The kernel commutes
with simultaneous translations of copy labels. Gluing two halves
gives the twisted integral exactly as

    Z_h(g) = ∫ A(U,V) A(V,T_g U) dU dV
           = ⟨A, L_g A⟩,       (L_g A)(U,V) = A(T_g U,V).

Indeed the boundary fields are integrated once each. The translated
boundary has the same spatial action and the free closing temporal
links keep product Haar. The L_g are measure-preserving translations.
Thus (1/16)∑_g χ_w(g)L_g is an orthogonal projection by the group
law, and the Fourier sum of Z_h is 16 times the squared norm of
the projected kernel. This proves (6) using only an even temporal
extent and the Wilson action on the lifted links. No reflection
positivity of the pushed law or inverse operator is invoked.

**Excess return probability.** By axis symmetry let

    e = 16 ν(H_i = 0) − 1.

It is nonnegative by (6). For any event E determined by the other
columns and any subspace S depending on them of fixed size k on E,

    ν(E, H_i ∈ S) ≤ (k/16) [ν(E) + e].                              (7)

Indeed the subspace indicator is k/16 times the sum of characters
annihilating S. For each conditioning triple the nonconstant terms
are nonnegative by (6). Their restricted sum is bounded by including
every nontrivial character at every triple, giving exactly e.

There is also a short proof of (7) without Fourier expansion.
Cauchy–Schwarz on the two halves gives Z_h(g) ≤ Z_h(0). Hence for
each conditioning triple, every atom is bounded by the zero atom,
whose excess over 1/16 is nonnegative. Sum over the k possible
values, integrate on E and bound the integrated excess by e/16.
This argument alone suffices for (8).

Let d_j' be the probability the first j columns are independent.
Starting from d₀' = 1, (7) applied to their span gives
d_{j+1}' ≥ (1−2^j/16)d_j' − (2^j/16)e. Consequently

    d = d₃' ≥ (315 − 197 e)/512.

Indeed d_j'+e is at least (1+e) times the product of the j uniform
independence factors. With E the independence of the first three,
apply (7) to the fourth column with S the zero space and then
their span. The numerator below is at most (d+e)/2 and the
denominator at least (d−e)/2. By (1) and axis symmetry, for d > e,

    exp(κ_N) = 8 ν(E, H₄ = 0) / ν(D) ≤ (d+e)/(d−e).

In particular, with λ = exp(τ), a sufficient condition is

    e ≤ 315(λ−1)/(709λ+315).                                      (8)

This bound ensures d > e. Replacing λ by 1+τ on the right is
conservative by monotonicity. Conversely, e = 0 forces all conditional
nontrivial Fourier sums to vanish, so every column is conditionally
uniform and the joint law is uniform. This explains precisely why
Section 4b does not contradict (8).

**Equivalent fine estimate in terms of transfer kernels.** Write
Π_w for the projection in (6) and A_h for the half-cylinder kernel.
The same count of based gauges applies for every spatial triple,
including tilted ones. Taking the ratio of the nonconstant Fourier
sums to the constant sum gives the exact expression

    e = ∑_h ∑_{w≠0} ‖Π_w A_h‖² / ∑_h ‖Π_0 A_h‖².                 (9)

The norms are in the product boundary Haar spaces, equivalently
Hilbert–Schmidt norms of projected half-time kernels. This uses
the original, unnormalized half integrals at β_N/16. Normalizing
each spatial sector separately would change (9). Relabeling copies
by GL(4,2) permutes the h sum and acts transitively on nontrivial
characters, so each contributes equally after the h sum. For
τ = 1/45 it therefore suffices for one fixed w ≠ 0 that

    ∑_h ‖Π_w A_h‖² ≤ (21/46789) ∑_h ‖Π_0 A_h‖².                  (10)

Indeed 315/(1024 × 45 + 709) divided by 15 is 21/46789. This
fine criterion needs no coarse survival hypothesis. It still has
to hold on a sequence at bounded physical size.

**Sharpness for these probability assumptions.** Weight the uniform
tuple law by 1 + t (−1)^det(H), with 0 ≤ t < 1 and determinant over
F₂, then normalize. This is symmetric in the axes and invariant under
linear changes of copy labels. For fixed other columns the determinant
is a linear functional, possibly zero. Thus every conditional Fourier
sum in (6) is nonnegative. Full rank has uniform probability 315/1024,
so the normalizer is 1 + 197t/512. With any one column zero the
determinant vanishes, giving

    e = 315t/(512+197t),       2 ν(B)/ν(D) = (1+t)/(1−t).

At t = (λ−1)/(λ+1) this saturates (8) and the rank ratio bound.
Both quantities increase strictly with t. Hence even with full
support, the constant in (8) cannot improve using only (6), symmetry
and the single return probability. This does not assert a Wilson
realization of the extremizers.

**If the triple rank is known too.** There is a gain when d exceeds
its minimum. Put Δ = d − (315−197e)/512. For e < d,

    exp(κ_N) ≤ (d+e−Δ)/(d−e+(32/11)Δ).                             (11)

To verify this, let b_j sum the joint Fourier terms in (6) for
axis 4 over triples with their first j columns independent and over
nonzero w annihilating those j columns. Then e = b₀ ≥ b₁ ≥ b₂ ≥ b₃ ≥ 0
by nesting. In the recurrence above the exact correction uses b_j
in place of e by symmetry between columns j+1 and 4. Thus

    512d = 315 − 21e − 48b₁ − 128b₂,      2ν(D) = d−b₃.

It follows that 512Δ ≤ 176(e−b₃). For the numerator condition on
H₄ = 0. The other columns retain (6), so by dropping their nonnegative
corrections the conditional independence probability is at most 315/512.
Thus 16ν(E,H₄=0) ≤ (1+e)315/512 = d+e−Δ. Combining gives (11).
Here d is a fine conditional probability. A measured coarse triple
rank cannot be substituted without accounting for transport.

The checker also tests equality at positive Δ. Give each tuple
weight 32 minus three times its full-rank indicator, minus the number
of w evaluating to one on all four columns. These weights are
positive and symmetric. On a fixed slice, subtracting the full-rank
term adds a nonnegative nonconstant Fourier coefficient by the
determinant calculation. Each subtracted all-one term either vanishes
or contributes the same sign since −1_{w(x)=1} = (χ_w(x)−1)/2.
The enumeration gives Δ = 330/30863 and equality in (11).

**One line at level zero.** The coarse event is simply Y_i = 0. It
requires neither coarse flatness nor knowledge of β₁. On fine
flatness and survival down to the prediction X, H_i = X_i. It is
enough now for the final noise to stay in component zero on the P
edges of this line. These survival probabilities are independent of
the fine input as in (3). With

    J_N = (1−F_N) q_N [1−(15/16)ℓ₀]^P,

we have 16 Pr_{μ₀}(Y_i = 0) ≥ J_N (1+e). Other paths contribute
nonnegative probability. By Section 2,

    1−J_N ≤ 6P⁴ exp(−4b/5) d_N^(−1/2) + R₁ + P exp(−8b/3) d₁^(−15).

In particular if J_N ≥ 9999/10000, either row is sufficient.

| Upper bound on Pr_{μ₀}(Y_i = 0) | Implied bound on κ_N |
|---|---|
| 629/10000 | 1/45 |
| 635/10000 | 591/10000 |

For each row, 16 times the left entry divided by 0.9999 minus 1
is below 315τ/(1024+709τ). The second row uses YM-R138 only for
the subsequent decay step. For any fixed 0 < α < 2/3 choose a
sufficiently large constructed bar and period as in Section 1.
Then the last two errors sum to less than 1/20000 and the first
is eventually below 1/20000 at this fixed bar and period. The
table requires a return bound on infinitely many cutoffs, for just
one direction. Neither row is a measurement or a proved return bound.

### 5. Passing between thresholds

Let L = h_N a_N be fixed, with lattice spacings a_N → 0. Apply
each estimate below at fixed N and its **same** bare coupling for all
volumes. Assume the continuum passage of
notes/YM-R110t-continuum-limit.md:193–203, including suitable local
block fields, covariance, uniform densities and converging kernels
(lines 103–122). The lattice sizes used for that passage may be dyadic
multiples of h_N. They need not be periods of the auxiliary history.

* For τ = 1/45 use YM-R56/WilsonDyadic.lean:28–32. The bound at
  64 h_N is (44/45)^64 / 44 < 1/100. For example (45/44)^64
  exceeds 1 + 64/44 > 100/44. Proposition 9 now applies with
  physical length 64L, giving at least log(5/2)/(64L).
* Alternatively assume the paper inequality (1) of
  notes/YM-R138-sharp-entropy.md:5–18 for periodic Wilson measures.
  For 0 < τ ≤ 591/10000 and h_N ≥ 2048, put Q = 16.9 τ ≤ 0.99879.
  The cost at 2^j h_N is ≤ Q^(2^j)/16.9. At j = 11 this is
  below 1/100 even at the endpoint. Expand (1/Q)^2048 through
  degree three in (1/Q−1) to get a lower bound above 100/16.9.
  Hence Proposition 9 applies with physical length 2048L.

There is no need to lose the dyadic multiplier in the final rate.
In either route write the bound at 2^j h_N as Q^(2^j)/A, where
(Q,A) = (44/45,44) or (16.9 τ,16.9). Apply Proposition 9(a) for
each sufficiently large j. All give the same infinite-volume state
at that cutoff because they use tails of the same dyadic sequence.
At physical separation t (t/a_N an integer),
the centered reflection inequality has factor

    (40/A)^(t/(2^j L)) Q^(t/L).

Taking j to infinity **at fixed cutoff** gives Q^(t/L). This passes
along a single continuum subsequence by the same argument as Theorem 5(d)
for admissible block observables, using strong continuity to extend
from the dense translation times. The conditional spectral lower bound
on the vacuum complement is therefore −log(Q)/L. No interchange of
subsequences from different invocations of Proposition 9(b) is required.

## Not done / not checked

**GAP:** Neither return bound in Section 4c nor a margin in (4) is
established at a fixed physical scale. Neither the count of covers nor
the small error fixes the sign. In particular the history construction
does not select a physical Yang–Mills scale by itself.

**GAP:** Nontriviality of the limiting vacuum complement, identification
with a particular continuum SU(2) theory, full rotations and uniqueness
of the limit are outside this deduction. A law of coupled block fields
for multiple copies must not be identified with a single-copy theory
without a separate argument (notes/YM-R110tr-second-reading.md:66–68).

Lean work remaining includes the wreath component map, the periodic
cover integral, the weakened slope estimate for 16 copies, (2)–(11)
and the continuum passage. No source rebuild, empirical measurement
or independent proof of YM-R138 or YM-R110t was performed here.

## Resume here

The most direct open target is Section 4c with τ = 1/45. For one
fixed large constructed history and one period, bound the probability
of zero total component along a single straight coarse winding by
0.0629 on infinitely many cutoffs. Equivalently, the average of the
15 nontrivial character expectations on that line must be at most
(16 × 0.0629 − 1)/15 = 4/9375. This is a nonlocal observable.
The cutoff-uniform control of small local plaquettes alone does not
estimate it. An alternative is (10) on the fine torus.
The next issue is control of the charged projected norm on spatial
covers with different ranks. Retain their weights in (9). A uniform
estimate over all h would suffice but is stronger than necessary.
An upper estimate must use more than positivity, as the determinant
tilt demonstrates. Keep (5) as an alternative if a joint correlation
estimate is easier than the marginal bound.

For formalization, split level_bounds into the fine and noise terms.
Use s ≥ 5 and η = 1/5 for a uniform fine bound, or s ≥ 45/8 for
both the decaying fine bound and the stated noise exponent. Instantiate
the regular wreath component map before tackling the integral in (1). The 32-copy check isolates the
cover question from the change in the slope premise.
