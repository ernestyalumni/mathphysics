# YM-W5r — Independent review of the defective split and local oscillation argument

**Verdict:** REVIEW accept, as a conditional paper reduction at 4bb05631bcf934c63ba754d9c13cc28a39b9055a. The local weak inequality and bounded-observable approximation remain separate proof obligations. No numerical or Lean run was needed.

## 1. Split and tower

I reopened Hexagon v7 main.tex:8955–9020. The exact projection identity
there gives the cross term \(-2\langle W,k\rangle/n'^4\) and the nested
conditioning bound on the fiber form. W5 keeps both. Its Young inequality
uses
\[
 2|\langle W,k\rangle|/n'^4\le
 \|k\|^2/(2C_F)+2C_F\|W\|^2/n'^8.
\]
The defective fiber bound rearranges to
\(\Phi\ge a/C_F-d_F O^2/C_F\). Substitution gives the joint coefficient
\(q=1-\rho^2-2C_Fd\) on S and the displayed total defect. The touched-set
factor agrees with the source proof. In the conditional maximal
correlation example, the good event must indeed be measurable for
the coarse exterior, which is a sub-sigma-algebra of the fine
exterior. Under that condition the good bound weights conditional
variance correctly and the bad conditional norm costs at most \(O^2\).

The upward tower calculation agrees with source main.tex:8202–8232.
I reexpanded a two-step tower to check the weights. It gives
\[
 E_2+\bigl(\delta_2+\delta_1/B_2+\epsilon_0/(B_1B_2)\bigr)O^2
 \ge a_2/A_2+a_1/(A_1B_2)+\omega_0\operatorname{Var}(f_0)/(B_1B_2).
\]
The same conditional mean is used at each step. Repeating this
identity gives (2), including the variance decomposition and
oscillation contraction. Neither this expansion nor W5's examples
supply a local oscillation tower estimate.

## 2. Local oscillation growth

I reopened the directed adjacency, dependency count, finite-speed
coupling and local covariance pairing in Hexagon v7
main.tex:5918–5958 and 5970–6060. The source's pointwise adjacency
uses an exterior link read by the updated cube. Its predecessor
count is at most \(Q=(2n+1)^4=q_n n^4\) on the periodic lattice.
The neighbor count and the proof apply to arbitrary fixed
configurations. No averaged influence assumption is used.

For W5 (5) start the two full Poisson chains with an initial
disagreement contained in one cube \(V_x\), which is not itself
required to have a clock event. If a discrepancy survives from
the initial state to the observed link support S, either it was
already in \(S\cap V_x\), or trace it back to its most recent
disagreeing update. Whenever the read exterior agrees, the common
draw gives agreement on the update cube. Otherwise some
disagreeing exterior link supplies an earlier update or the
initial \(V_x\). Iterating this argument produces a directed
chronological path \(x\to y_1\to\cdots\to y_m\) with exactly m
clock events and \(y_m\) touching S. The possibility that two
updates overlap does not add a dependency edge if their read
exteriors agree.

For each specified label sequence the ordered event count has
expectation \((\tau/n^4)^m/m!\), by the Poisson factorial moment
measure. Repeated labels contribute distinct points of the same
Poisson process, whose factorial moment measure is the same
product intensity. Summing over x and backward paths yields
\[
 \sum_x a_x(\tau)\le |Z(S)|\sum_{m\ge0}
 \frac{(Q\tau/n^4)^m}{m!}=|Z(S)|e^{q_n\tau}.
\]
Thus the coupled expectation difference is bounded by
\(\operatorname{osc}(f)\min(1,a_x)\), and
\(\min(1,a_x)^2\le a_x\) gives (5). I also checked the limiting
case \(\tau=0\), when it reduces to the direct support count.
The bound remains valid if some initial discrepancies are
immediately overwritten, since the path union bound only
overcounts. This is independent of beta, positive density and
the number of cubes; the specification needs to be local as
stated in W5.

For continuous f the resampling of each cube is a continuous
function of its read exterior, by the finite positive Wilson
conditional density on the compact group. Its normalizer is
positive and continuous. The finite product configurations
are compact, so the Markov semigroup on continuous functions
can be obtained by uniformly convergent Poisson series. It
preserves continuity, boundedness and gauge invariance. Hence
the hypothesis (4) is applicable to \(T_\tau f\) throughout
the variance differentiation.

## 3. Local covariance and returned continuum step

The two sides of (3) use the same Wilson specification outside
the skipped update cubes. The chronological path count has
one additional clock event at its root, since here the initial
configurations agree. Summing backward yields
\(|Z(S)|Q^{m-1}(\tau/n^4)^m/m!\), as displayed. The source
distance argument for truncating to \(Y_{k-1}(S_f)\) is unchanged
at continuous time because the support dependency holds for
each finite sequence of retained moves. The generator annuls a
function independent of an updated cube when it is paired
against that cube's Dirichlet difference.

The generator is a finite sum of self-adjoint nonnegative
projection differences. Therefore
\(\partial_\tau\operatorname{Var}(T_\tau f)=-2E(T_\tau f)\).
Inserting (5) into (4) gives the scalar differential inequality.
Its integrating factor \(e^{2\omega\tau}\) gives precisely
(6). The covariance decomposition and factorial tail bound
follow from the source estimate, with the uniform physical
support counts \(s_f,s_g\) in place of elementary-link counts.

For the local-defect implication the length scales have both
an upper and a positive lower bound on \(n a\). These control,
respectively, the decay rate and the support counts and
propagation time at any fixed physical separation. On the
outer periods large enough to contain both supports and their
translations, there is no wrap-around in their separation.
The returned hypothesis on epsilon is used as vanishing
upper limit along the actual ordered filter at every fixed
separation. The cutoff and period limits are taken before
letting that separation grow. This is why (6)'s increasing
factor \(e^{q_n\tau}\) poses no extra uniform-in-time condition.
The final rate follows from \(q_n\le625/16\) and the upper
length bound exactly as in W5. I also checked the continuum
step in Hexagon v7 main.tex:6109–6125. Its strong-BP argument
uses the lattice transfer gap to avoid the new approximation
obligation. W5 correctly records that a local weak condition
does not itself provide that step for unbounded renormalized
words.

The spectral conclusion is valid on a dense centered span
where the bounded approximations and the exact OS pairings are
available. Finite linear combinations remain supported in
a fixed box and have uniformly bounded supremum norm for
each fixed combination. For a band strictly below the stated
rate, its spectral projection kills every vector of that dense
span by the positive diagonal spectral integral, and hence
kills the whole centered space. The centered zero space is
excluded by the same limit. The source's nontriviality
requirement remains necessary.

The accompanying separate conditional approximation argument
uses native higher reflected absolute powers. This avoids a
separate construction of continuum limits of clipped
observables, without proving those absolute-power estimates
from the November source.

No defect estimate along the tuned Wilson trajectory is
established by this review.
