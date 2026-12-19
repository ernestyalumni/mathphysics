# YM-LEM8zr. Adversarial audit of the adaptive observed-collar comparison

## Verdict

**REVIEW accept with local conditioning and support clarifications**,
restricted to the ordinary Wilson one-step input and the conditional
fixed-stage hypotheses of LEM8z at b12db6e29. The hereditary small-pin
reset, local TV comparison, adaptive marginal construction, complete
dummy-tag separator and path-probability argument survive this
same-family review. I found no counterexample to the coupling under
its stated and clarified local estimates. Cross-family proof review
remains necessary, especially for the local reset and good-chart
comparisons in its dependencies.

I used LEM8y at 66dcf37fb, the joint observed-tail proof LEM8yr at
162d2ca0d, LEM8k at 6ae7807d7, and R473 (1) as the expressly stated
prior inputs. November source locations refer to
c1bb5a5566b2bad9d593980d470439f815895317 under lean/YM.
No measurement, Lean execution or hosted model call.

## 1. Actual partially observed posterior

RG/Block.lean 27–46 gives the product site tag masses and conditionally
product predictor tag masses together with connector dependence on
the endpoint frames. Lines 63–74 give the exact noise density and
push, and 109–130 the conditional mass-one choices. Each noise
factor integrates to one on its unobserved output link, by its
normalization against probability Haar. Thus deleting likelihood
factors on the unobserved bonds of the two ordinary partially
observed posterior laws is exact. The latent frame/predictor factors
are retained; they cannot be deleted merely because their named
output is unobserved.

Use the gauge-fixed input representative from LEM8y Section 1 and
sample the actual source tags at that representative. Equivariance
of the integrated kernel (RG/History.lean 117–119) under transformations
equal to identity at the coarse roots preserves the output law, and
the gauge-tree Haar coordinates separate from the active field.
Individual original tag identifiers need not transform equivariantly:
the tagged law in tree gauge is this valid sampling representation of
the original output, rather than a claimed gauge transformation of
fixed tag labels.

For fixed collar observation \(c\) and distant \(d\), the two
posterior hidden laws in Section 1 of LEM8z preserve the ordinary
factorization with exactly the factors missing on their unobserved
coarse bonds. Around any comparison region entirely in the observed
collar, all observation factors used in the estimates agree across
the two laws. At the far side they can differ without a ratio of
their global likelihoods.

For the marginal probability estimates, the key identities are
\[
 \begin{split}
 \int \nu(dc,dd)\,\pi_1(dU,dt\mid c,d)
                       &=\nu_{\rm joint}(dU,dt,dc)
                             \quad\hbox{after marginalizing }d,\\
 \int \nu(dc,dd)\,\pi_2(dU,dt\mid c)
                       &=\nu_{\rm joint}(dU,dt,dc).
 \end{split}
\]
These use the actual \(c,d\) law and the exact recovered individual
posterior marginals of the adaptive construction. In particular the
second distribution need not remain independent of \(d\) in the
constructed *joint coupling*, provided its individual law is
unchanged for each fixed \(c,d\). Events for intrinsic failures depend
only on the fine field of that marginal and common observed collar
values, so these identities suffice for their probability bounds.

## 2. Hereditary common-small-pin reset

I checked the extension of LEM8y (4) to arbitrary whole-cell pins in
the finite reset zone. Choose target threshold \(b_g>0\) first.
At every free violating cell the tagged witness inequality LEM8y (2)
is a pointwise lower bound of the local nonnegative fine/noise
energy for every allowed tag, including fallback branches. Its
noise witnesses must be observed. This is ensured by the full
local comparison patch lying inside the collar, rather than
by omitting unobserved terms in a required witness.

Select expanding radii using
\(M_j=\sum_{i\in B_{2jR},\,i\ {\rm free}}w_i\),
with the violating cell free, \(M_0\ge b_g^2\).
The upper bound on this mass at any candidate radius is unchanged
by removing pinned cells. Thus the finite radius selection of
LEM8y Section 4 using \(M_{j+1}-M_j\le\eta M_j\)
continues to hold. Sum the original witnesses only for free inner
cells as in the original lower bound. For the reset, replace the free
coordinates of the chosen block, leaving common pinned cells fixed.
LEM8y (3) adds the charged pinned deviations
\(C\sum_{i\in B^+,\,{\rm pinned}}w_i\) to the shell, free reset
and curvature charges. There are only a fixed number of cells in
the largest reset neighborhood, depending on \(b_g,L,J\). Choose
\(b_0\) after determining this radius, small enough that the
aggregate cost of all pins with \(w_i\le b_0^2\) is less than a
fixed fraction of the strictly positive original margin
\(\gamma b_g^2\). This works for every pin subset, not merely a
sparse one. If the violating cell itself is pinned there is no such
event since \(b_0<b_g\). All free Haar factors still have an
independent product replacement ball of fixed positive volume
(at least the volume for the largest possible number of factors).
The pointwise energy ratio and the finite union of candidate radii
give (1) with adjusted fixed constants.

The local tag normalization in LEM8y Section 4 is essential.
Fixing exterior tags is permitted only when they cannot read a
changed free coordinate or any affected local frame tag, including
through a connector. Include every affected frame site in \(A\)
and every affected bond in \(E\), with the needed observed witness
bonds. The factor outside these sets is unchanged, and summing
the \(E\) predictor masses conditional on frame tags and then the
\(A\) frame masses uses the normalized products of Block.lean
118–130. Fine pins do not themselves pin their tags, so this
remains valid with common small fine pins. Unobserved noise factors
in the local normalization are absent from the energy; the required
witness bonds are observed and the reset upper bound may harmlessly
overcount nonnegative terms. The number of local variables and the
enlargement radii are fixed at \(b_g,L,J\), hence the comparison
window of side order \(\ell=\lceil K\beta\rceil\) contains them for
large \(\beta\). No lower bound on an individual tag mass is used.

The intrinsic-failure seed threshold \(b_0\) only uses the
*unpinned* local reset bound at that target, for the recovered
individual marginal. Its fixed radius and the required observed
goodness threshold may differ from the \(b_g\) hereditary bound;
take the common observed threshold and a sufficiently large
\(\beta\) after both radii are fixed. This avoids the circular
and generally unjustified assumption of hereditary error
suppression at precisely the common pin threshold.

## 3. Exact conditional comparison inside a good shell

Here is a precise interpretation of LEM8z (2) that avoids fixing a
tag in the part of the reset sum that must be normalized. First
fix any outer fine and tag values being conditioned on outside the
large window \(W\), with the full reset neighborhoods sufficiently
far inside it; the already exposed fine pins inside \(W\) are
as above. The tags reading the inner comparison and reset
neighborhoods are not pinned. The hereditary reset bound and a
union bound control the probability of any free chart failure in
the smaller \(W'\) and a shell containing every interacting
factor's fine arguments, with the claimed
\(C\ell^4 e^{-e\beta}\) bound. The common small fine pins are already
inside the product balls. Fix the radius of each product log ball
within the chart's convexity radius and use a cell deviation
threshold no greater than that radius; a failure to lie in any of
the balls is then covered by the target \(w_i>b_g^2\) event.

Next condition on the fine variables exterior to \(W'\), with any
already fixed distant tags retained, but keep every tag that reads
the free coordinates of \(W'\) or their affected frame patches
available in the joint sum. Consider a good shell and an interior
configuration in the product of log balls. Every factor touching the
free interior now lies on the actual smooth deterministic branch.
This follows from the small reference deviations, small observed
local plaquettes, and the deterministic good-branch proof in LEM8y
Section 2. Patch.lean 102–109, 142–149 and 153–174 are explicit:
usesMin makes the frame independent of its tag and frameMass
uniform, usesBest makes the prediction independent of its tag
and predictorMass uniform. All incident branches, including
both endpoint frame patches of a noise bond, must be good
in this isolation argument. Include the complete fine input and
branch-witness neighborhoods, a fixed enlargement at \(L,J\).

Thus all factors touching the varied field are independent of tag
choices on the entire conditional product domain.
The remaining tag sum, whatever its dependence on the exterior
fine values, is a constant for the interior fields.
This proves that the actual conditional fine law restricted to
the product balls has exactly the local smooth conditional action
of LEM8y Section 5. It does not approximate a signed or partially
integrated conditional interaction. The convexity Hessian bound
applies to the free principal submatrix with all common pins
fixed, including arbitrary shapes of the common pin set.

Compare the conditional \(B\) marginal to the one with shell
relative coordinates at their reference values, retaining the exact
same common pins. The interpolations are inside the good log balls.
The shell influence derivative is a local function with size at
most \(C\beta\) per varied shell cell, supported near that cell.
LEM8k (2)'s all-function covariance bound
\(2e^{-ad}\sqrt{\operatorname{Var}f\operatorname{Var}g}\)
then applies to any bounded \(B\) test (by its density extension)
and the local shell score. The \(B\)-to-shell distance is of order
\(\ell\), and there are at most \(C\ell^4\) shell cells.
The total variation change is at most
\(C\beta\ell^4 e^{-a'\ell}\). This bound needs neither an
oscillation sum over the size of \(B\) nor a Lipschitz bound on
the \(B\) test. The fixed common pins themselves do not vary.

Specifically the actual marginal error from this reference is
bounded by
\[
 \mathbb P(\text{bad shell})+
 \mathbb E[{\bf1}_{\text{good shell}}
        \mathbb P(\text{bad product-chart interior}
                       \mid\text{exterior})]
             +C\beta\ell^4e^{-a'\ell}.
\]
The first two terms are bounded by the union estimate obtained
before conditioning on the good shell. No hereditary conditional
failure estimate given a shell already selected to be good is
invoked. The reference law is common to both comparisons, since
the observed c and common pins agree on all involved local
supports. Integrate any initially fixed farther exterior variables
and use a triangle inequality between the two models. For
\(\ell=\lceil K\beta\rceil\), this gives (2).

## 4. Adaptive marginal and separator

The construction does not sample the complete marginal in one
copy and then choose convenient inside pins in the other.
It begins with two specified conditional laws. At every stage
the choice of next block is measurable in the combined history,
but its sampled pair has the two specified marginal conditional
laws given their own pins. For any bounded test \(\psi\) of one
entire hidden field, let its current assigned expectation be the
integral under that marginal's current conditional law
with its exposed pins. Even when the next block was chosen using
the other marginal's revealed history, the conditional expected
new assigned expectation equals the old one, by the conditional
tower identity on the selected block and the prescribed marginal
kernel of its draw. Thus the assigned expectations are
martingales with respect to the joint exploration filtration.
The process terminates in finitely many classifications on the
finite torus; completing the remaining fields under any coupling
of the assigned remaining marginal laws (on failure as well as
success) gives the original assigned marginal expectations. This
proves exact recovery of both posterior marginals.
It does not assume that an unexplored field has already been
sampled and then condition on a convenient stopping event.

Uniform (2) applies at each eligible query with its actual current
pins: every previously exposed insufficiently small or unequal
block has entered the radius-\(R\) expansion of a seed in \(I\),
and a queried \(B\) outside \(I\) cannot have such a pin in its
comparison window. Choose \(R\) to cover the entire comparison
and branch-witness window, not just the positive-link support of
the target block. All other pins in the window are identical and
small. The window's observed goodness is checked for that block
before the query. No tags inside any free region have been
pre-exposed in the exploration.

Every previously revealed block outside final \(I\) remains in its
\(q\)-band, since enlarging \(I\) only decreases distance to it.
Every such block is classified common-good at success. A middle
layer with distance three to \(I\), and \(q\ge5\), is comprised
of blocks with a margin of at least one block on either side
still within that band. Use a block size exceeding not only the
diameter of any formal factor support but also the maximal
fixed branch-witness radius of every factor incident to a tag
in that layer. Then all those factors' fine arguments and branch
witnesses lie in common-good blocks. Their observations are
common and good wherever needed. As checked above, on the
source branch the frame and prediction are independent of tags,
and both masses are uniform. Hence tags based in the middle
layer that enter other factors there are independent dummy
uniforms conditional on the revealed good field, all other fields
and tags, and observations. They can be sampled identically.
Together with the already matched layer fine variables this is
a complete augmented separator.

An explicit obstruction motivates this last requirement.
In an abstract three-region model with a hidden binary tag \(T\)
at the middle, take the visible middle field to be constant,
the exterior observation to fix \(T\), and the hidden inner
sign equal to \(T\). Two exterior observations can disagree while
all visible middle fields match exactly. Equality of the middle
**fine** variables alone then provides no Markov coupling of the
inside. It is the verified uniform dummy property of the
source tags on this good band that rules out this obstruction.

For factors with block support diameter at most one, no factor
can join a block of distance at most two to \(I\) with a block
of distance at least four. Thus the middle layer of distance
three separates every inside component containing the protected
region from the outside infected region. All observation
factors in those protected components and their boundary are
common to the two laws. No incompatible fine values have been
exposed there (all unequal ones are inside \(I\)).
The remaining conditional laws on such a component agree by the
product factor density and the now identical full separator and
inside pins, up to the same normalizer. Even when some tag masses
are zero, the conditional normalizers are positive on the
almost-sure support of the sampled histories. Hence the inside
hidden fields can be sampled identically under the assigned
conditional laws. Every prediction on the unobserved \(V\)
lies inside the protected region by the physical margin;
the independently sampled future noise there can be shared.
This proves the desired output coupling on success.

## 5. Seed probability and combinatorics

I checked LEM8yr (7)'s joint observed-tail argument: every bad
coarse face has a bad fine witness in its bounded dependency
neighborhood or one of its four bad independent relative group
noises. A bounded multiplicity packing separates a fixed
fraction of any deterministic face set into disjoint witness
neighborhoods. The R473 (1) deterministic ordinary fine-face
tail and the independent relative noise bound apply to each
fixed witness choice. Union over these finite choices gives
the exponentially small joint coarse-face estimate.
Finite-volume logarithmic terms in R473 are absorbed for
sufficiently large \(\beta\). This uses only the ordinary
Wilson input.

The intrinsic classification includes the observed-good
condition for each selected block. For deterministic prescribed
blocks, greedily separate the enlarged neighborhoods by a
fixed factor in block-grid cardinality. Fix their potential
bad witness cells. Conditional on the observations with the
requisite goodness, use the unpinned reset tail for each such
cell and condition successively on the exterior of its reset
neighborhood. The other selected witness events are exterior
to it. Thus the stated product upper bound follows, then a
union over at most \(C\ell^4\) possible cells per block.
The adaptive revealed events are contained in the corresponding
events of the recovered full marginal. This argument uses
the exact marginal recovery in Section 4 and the actual
joint law identity in Section 1. It assumes no independence
of the two fine marginals. The observed-bad classification is
paid by the analogous packing and union using the joint
coarse-face estimate.

For the random-failure classification, every eligible query
has conditional probability at most \(\epsilon_\beta\) of
an unequal draw given the combined reveal history.
Fix any deterministic marked seed-index set of size \(k\).
The product of inverse factors \(\epsilon_\beta^{-1}\)
for marked random failures, killed upon any marked eligible
nonfailure, is a nonnegative supermartingale. At a chosen
marked eligible query the next conditional expectation
multiplier is at most one, and all other steps leave it
unchanged. One may also kill it at an observed-bad or
otherwise ineligible marked classification. At termination
the event that all marked blocks were random-failure seeds
has value \(\epsilon_\beta^{-k}\). Thus its probability is
at most \(\epsilon_\beta^k\), without enumerating adaptive
query orders. This remains valid for a finite random stopping
time capped by the number of classified blocks.

For a fixed seed set of size \(k\), allocate its blocks to
one of the observed, first intrinsic, second intrinsic,
or random categories. Intrinsic failures in both marginals
can be assigned either category for this upper bound.
For each fixed allocation use Holder on the four indicator
products, and then sum over at most \(4^k\) allocations.
The fixed packing losses, powers of \(\ell=O(\beta)\),
and this combinatorial prefactor are absorbed for
sufficiently large \(\beta\) into
\(\exp(-c_1\beta k)\). This proves (3) for deterministic
seed-index sets even though the query history is adaptive.

Every new seed was queried within \(q\) block steps of
\(I\) as it existed immediately before its query. Thus it
has a deterministic parent among the earlier seeds within
\(R+q\) steps, or lies within \(q\) of the initial exterior.
A chronological parent path is simple. If the infected
set or its band reaches the protected inner region, such
a path must traverse the initial separation minus a fixed
endpoint margin. Its length is bounded below by a fixed
positive multiple of \(n/\ell\) for sufficiently large
\(n/\ell\). The starts lie along a fixed-width outer layer,
with at most \(C(n/\ell+1)^4\) choices. The enlarged
neighbor relation has bounded degree. Take a prefix of
the requisite length and union over its possible paths;
the joint deterministic-seed estimate just proved pays the
entire prefix. This gives (4). Finally
\(\beta/\lceil K\beta\rceil\ge1/(K+1)\) when \(\beta\ge1\),
so the physical collar probability bound in (5) follows
after adjusting constants and prefactors.

## Scope

The accepted conditional proof controls mean TV of an actual
output collar comparison at one ordinary Wilson input step,
without requiring all collar blocks to be good simultaneously.
Its common-pin estimate needs the local hypotheses above, and
the exponential constants can depend on fixed \(L,J\).
It does not establish the comparable local posterior reset and
convex comparison for induced intermediate native laws, or
the remaining variance premise of R552an. This is same-family
review and cannot substitute for independent model-family
acceptance of those deductions.
