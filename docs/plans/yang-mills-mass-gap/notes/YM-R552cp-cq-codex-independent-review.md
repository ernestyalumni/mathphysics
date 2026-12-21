# Independent review of R552cp and R552cq

**Verdict: accept both as scoped conditional paper reductions.** Reviewed CP
at 836b195f1 and CQ at 59b1a6679. Same-family independent review.
For CQ the normalized face deletion input CH (1) is a dependency.
The CM and CL score identities enter the weighted consequences, as
specified in the notes. I checked the relevant source formulas
below. No numerical calculation, simulation, or hardware run.

## 1. CP spatial swap obstruction

1. **Pair extraction and conditional product.** At side lengths at least
   four, distinct selected links on one face cannot share a second face.
   Each candidate selected link deletes at most \((1+4\cdot3)4=52\)
   spatial candidate faces. Thus the greedy rule on two selected links
   yields at least \(F/104\) pairs and no face contains selected links
   from different pairs. The temporal neighbors are part of the common
   exterior and contribute separate linear quaternion fields. The
   pair density CP (1) is exactly of the stated form after fixed
   orthogonal changes with \(|b|,|d|\le5\).

2. **Uniform transverse noise and affinity.** CK Section 1 gives
   \(r_j=I_{j+1}/I_j\) as a tilted coordinate mean and Section 3
   describes the radial/tangential Hessian. The Bessel recurrence
   \(I_1-I_3=4I_2/t\) and \(I_3/I_2\le1\) give the stated lower
   tangential Hessian bound \(\beta^2/(4+6\beta)\ge\beta/10\).
   I independently derive the perpendicular-coordinate density by
   conditioning on its value \(s\): the Haar coordinate density
   is proportional to \(\sqrt{1-s^2}\), and the residual unit
   two-sphere tilt integral is \(\sinh(t\sqrt{1-s^2})/
   (t\sqrt{1-s^2})\). The ratio to the central density is therefore
   the claimed hyperbolic-sine ratio. On the specified central
   interval it is at least \((\sqrt3/2)e^{-1/4}>1/2\), giving density
   upper \(2\sqrt{1+t}\). Conditioning on \(x,y'\) leaves \(x'\)
   with the specified positive spherical tilt. A unit vector
   perpendicular to the two fields exists in four dimensions. The
   resulting small-interval probability is bounded by
   \(4\sqrt7/48<1/4\). Exchange gives the second endpoint result.
   The parallelogram area is constant on the chord, and the
   larger endpoint radius bounds every intermediate radius.
   Hence the second derivative along the chord is at least
   \(\delta^2/10\) on the good event. A midpoint convexity deficit
   of \(\delta^2/80\), squared affinity exponent \(\delta^2/40\),
   and good-event probability at least one half give exactly CP (4).

3. **Full kernel and entropy.** For fixed two remaining-link
   variables \(l_0,r_0\), the selected pair square-root kernel
   has fourth Schatten norm at most \(\sqrt{\sigma_0(l_0,r_0)}e^{-ck}\).
   Expanding the fourth power of the *full* kernel uses one
   such operator at each corner in \((l_0,l_0',r_0,r_0')\).
   Schatten Hölder bounds the alternating trace by the product
   of the four fourth norms. The leftover four-corner integral
   is the fourth power for the marginal square-root kernel,
   bounded by its unit Hilbert--Schmidt norm to the fourth power.
   No independent marginal \(l_0,r_0\) premise is introduced.
   The singular-value rank consequence follows by Cauchy--Schwarz.
   The overlap/affinity comparison against arbitrary product laws
   still holds for singular pieces by their Lebesgue decomposition
   relative to Haar. Binary data processing of KL onto the
   likelihood comparison event gives CP (5), including its
   \(\log2\) term. Independent preprocessing preserves product
   law across the two resulting sides at the same pins. A
   completed discrete transcript factors into constraints on
   each party's input and private randomness, which proves the
   stated conditional independence and entropy bound. This does
   not grant independence to an arbitrary jointly computed
   gauge frame.

4. **CO sign histories and weighted exception.** I checked CO
   at 906d60411 Sections 1--2, including the sorted unordered
   pairs \(B\), the even sign law, and the involutive prefix flip
   in CO (3). The exact Radon--Nikodym ratio for the physical
   swap on two copies is the ratio for the induced conditional
   sign law because the unordered data are preserved. Its
   inverse after the flip follows from involution. Thus the
   maximum-ratio event in CP Section 5 indeed implies the
   observed ratio at least \(e^{-2ck}\), and the finite-menu
   union bound applies even if selection uses \(B\). The
   weighted estimate CP (7) uses CM (7), which I checked in
   Section 4. The event is invariant under exchanging the two
   copies and independent of the choice of CL probe parameters
   when the menu is fixed or depends only on common \(O\).
   Integrating out the other copy gives a fixed-field weight in
   \([0,1]\). The level-set extension of CM (7) applies, and
   the squared triangle inequality contributes factor four.
   The bound has no relative force for an arbitrarily small
   \(U_i\); the requisite additional lower scale is correctly
   stated.

CP requires its fixed spatial cut and actual common exterior. A
successful interacting buffer repair, common-frame adaptation, or
projected observable may evade the independent-sides premise. The
rank is a total cut rank of the classical square-root density.
No physical transfer gap or claim about individual tensor bonds is
inferred.

## 2. CQ mean repair with all temporal links observed

1. **Source and rare bad regions.** I checked CH Section 1
   (equations (1)--(2) and successive axis repetition). Positivity
   of the normalized spin coefficients and the trace comparison
   imply the simultaneous deletion bound with the homogeneous
   normalized reference, which is the exact input required by CQ
   (3). The backward reference links are obtained by parallel
   transport of the preceding spatial links, so reference
   plaquette chords have the preceding plaquette chords exactly.
   The forward/backward mismatch and the intrinsic deviation
   each witness a large actual temporal plaquette. Selecting
   disjoint enlarged neighborhoods gives distinct witnessing
   faces, with the stated fixed factor of candidate choices.
   This source must concern the full law, not a one-sided
   conditional deletion bound with arbitrary pins. CQ averages
   each witness event in that law and does not assume conditional
   independence.

2. **Geometric reset, including preexisting holes.** The event in
   Section 3 has \(D_0\ge a^2\). If every \(j<J\) had
   \(D_{j+1}-D_j>\lambda D_j\), then the geometric lower bound
   \(a^2(1+\lambda)^J\) would exceed the elementary volume upper
   \(12(2J+1)^3\) for sufficiently large fixed \(J\).
   For the selected index \(j\), all affected terms include the
   backward-face energy \(D_j/2\). In the replacement product ball
   each changed link lies within \(\epsilon\) of its reference.
   Every spatial face touching those links uses only the ball
   and its one-layer shell. A free shell variable's deviation
   appears in the shell difference, and all previously pinned
   variables near the reset are small. Bounded multiplicity and
   the reference plaquette bounds then give the stated
   \(C(J+2)^3\epsilon^2+C(D_{j+1}-D_j)\) upper energy.
   The choices of constants in the note give a fixed positive
   energy reduction. For each \(j\), fix the outer variables:
   every old configuration in the event with that \(j\) has
   affected energy at least \(a^2/4\) higher than every
   replacement in the ball. Integrating the comparison and
   dividing by a uniform positive product Haar mass gives the
   exponential bound. Sum over finitely many \(j\). This argument
   needs no estimate about the law of a previously successful
   reset, and holes do not increase the multiplicity or lower
   the replacement mass.

3. **Neumann covariance proof.** The backward reference term
   gives Hessian at least \(\beta I\) on the fixed small cube.
   The forward term is uniformly near it and the spatial face
   Hessian is a nonnegative first-derivative Gram plus a bounded
   second-derivative error proportional to its small face chord.
   Bounded incidence pays all these errors including the Haar
   potential. This is a mass of the conditioned slice with both
   temporal links fixed. It cannot be passed to an induced law
   with those frames removed. The Neumann problem exists in
   weighted \(H^1\) by the variational energy at each finite
   mesh. Testing with the reciprocal weight times an unweighted
   test gives the ordinary Neumann Laplacian with \(L^2\)
   right-hand side. The rectangle cosine expansion supplies
   \(H^2\) convergence, as used in CQ Section 4. For approximating
   cosine polynomials the normal gradient vanishes at its own
   faces and its normal derivative vanishes on tangential faces.
   Differentiate the generator, integrate by parts, and use the
   exponential diagonal weights. For the limiting differentiated
   generator term integrate back in direction \(j\) before
   passage to the limit, with zero normal component boundary
   term. The undifferentiated generator converges in \(L^2\),
   and the other factor in \(H^1\). Bounded row/column sums of the
   weighted Hessian perturbation are \(C\beta(e^\alpha-1)\);
   this is absorbable into the lower mass \(c\beta\) at small
   fixed \(\alpha\). This proves (5) with ambient graph distance.
   I find no uncharged smoothness assumption at cube corners.

4. **Local TV interpolation.** Choose the convex chart first,
   then reset target small inside it, then pin/reference
   threshold from Section 3; the order is necessary. The
   one-layer shell and free interior chart failure costs are
   paid in the local marginal, then averaged when conditioning
   on the shell. There is no uniform good-shell conditioning
   assumption. Along the linear interpolation the differing
   shell links stay inside convex chart cubes. The potential
   derivative \(D\) is on the inner boundary of \(W'\) and
   has gradient norm at most \(C\beta\ell^{3/2}\). For a
   bounded test on \(T\), its conditional expectation given
   the remaining chart variables depends only on neighbors
   of \(T\). Differentiating that normalized finite conditional
   integral introduces only the bounded number of energy terms
   incident on each neighbor and changes the derivative by
   at most \(C\beta\). Since \(D\) is already exterior to \(T\),
   this replacement preserves the covariance exactly. Applying
   (5) between the separated supports and integrating parameter
   length one gives the second error in (6). Common fixed pins
   and the identical local reference give the same ending
   conditional comparison law. The logarithmic \(\ell\) choice
   with fixed sufficiently large \(K\) is enough for the stated
   exponential-in-\(\ell\) bound. The dimensions here are of
   spatial cells, not a four-dimensional local reset.

5. **Adaptive exploration law and path count.** At each fixed
   \(H_0,R=r\) and for each copy, the algorithm is a lazy
   revelation of that law. For an arbitrary bounded final test
   \(f\) let \(M_j\) be its conditional prediction under the
   copy's own law given its own revealed values. At a joint
   history, the next index is fixed and the marginal of each
   new draw is the corresponding own-law conditional kernel.
   Hence \(E[M_{j+1}\mid\text{joint history}]=M_j\). This
   martingale argument, followed by completion with that law,
   proves marginal preservation even when the order uses the
   other copy's revealed data. It does not assert equality of
   the own conditional prediction and a conditional prediction
   given all joint history. On success the two outer bands are
   common, and no unequal revealed cells are outside the
   expanded set \(I\). Range-one factorization across that
   band gives identical laws for the unexposed region beyond
   it, allowing an identical completion. All observed R values
   are inside the initial \(I\); all extra original pins are
   common data. Every eligible queried block window avoids
   the original R values and all earlier bad queried blocks
   by the fixed expansion radius. Previously sampled cells
   there are common and small. The hypotheses of (6) are
   therefore valid for that query with no inspection of
   unexposed cells.

   For specified bad blocks, the observed diagnostic and
   either copy's intrinsic-value causes are events in their
   proper completed marginal. Choose a deterministic separated
   subfamily of the specified blocks and pay distinct original
   face witnesses using (3). The unequal-draw cause has the
   conditional probability bound at each eligible query; a
   nonnegative stopped product with one compensating factor
   per required successful unequal query bounds that event.
   Fixed finite volume gives bounded number of queries and
   no optional stopping integrability problem. Classifying
   causes and applying Hölder before a finite union gives
   the claimed exponential cost in the number of distinct
   bad blocks, without independent failures. On failure
   every path of expansions from R to L crosses at least
   \(c w/\ell\) distinct required bad blocks, by choosing
   the connecting predecessor chain. The bounded grid degree
   and \(O(n^3)\) root count suffice. This yields exactly a
   *mean* pin bound after actual \(H_0,R\) averaging. The
   proof would not give this rate conditional on every rare
   pin.

6. **Buffer repair and score transfer.** Appending the same
   conditional buffer kernel preserves TV and both KL
   divergences by projection in the opposite direction and
   direct integration. Changing R multiplies the unnormalized
   other-link density by a factor in
   \([e^{-2\beta N_R},e^{2\beta N_R}]\); normalization doubles
   the log bound, and subsequent projection and mixtures
   preserve the ratio enclosure. This proves (7). The
   conditional-interior Metropolis swap is an involution of
   product Haar and its rejection equals TV between the
   original and swapped interior laws. The product-interior
   reference is exactly swap-invariant, so the triangle
   inequality controls rejection by \(4\eta\). Resampling the
   exact conditional buffer then preserves the full two-copy
   law. No computation-cost inference is needed.

   I checked CM Section 1 and CL (1),(3),(4), CN Section 4
   and its inverse-power consequence in Section 6, and
   CMV6a (1). For an overlapping split the two conditional
   projections in CQ Section 7 are onto the exclusive pieces
   of the opposite update sets. Their cross term is centered
   under the product of their own exact marginals and in
   absolute value at most \(8\|f\|_\infty^2\) times TV,
   including the bound \(2\|f\|_\infty\) per centered
   projection. The factor two in the variance inequality
   gives the stated 16. Taking the CL score as bounded by
   \(e^{48\beta}\), the weighted pin TV is a function only of
   the actual common exterior and deterministic outside-set
   pins. Averaging the CL lifted mixture over its probe
   with density \(q_j\), then histories, recovers the same
   original law for each coordinate. The integration weight
   \(1-\theta\) pays the additional factor one half. This
   proves (8) with the stated volume and score factors.
   The alternating padded intervals at side at least \(32w\)
   give overlapping cuts with separated exclusive sets;
   intervals of one color remain separated after padding.
   Three splits give eight deterministic union-of-box sets.
   Their simultaneous update is the conditional redraw under
   the actual common exterior, hence the energy in (9) counts
   their joint variance once. All comparisons are upper/lower
   in the indicated directions. On the explicit mesh regime
   \(w=\lceil(\log n)^2\rceil,\ \beta=O_p(\log n)\) the paid
   error wins every fixed polynomial volume factor. Nothing
   here supplies the new premise comparing \(D_i\) to \(E_i\)
   or transfers the retained-temporal-link Hessian to the
   time bridge after discarding the other slice fields.

## 3. Independent scope controls

**Adaptive original pin selection.** The deterministic original pin set
restriction in CQ matters. Even independent remote fair bits \(L,R\)
and an independent third bit \(P\) can display a perfect spurious
conditional correlation if the choice of which variables to pin is
allowed to inspect the two hidden bits: fix the index set to be empty
when \(L=R\), or \(\{P\}\) when \(L\ne R\), and observe the selected
values. The observable choice of the index set then alone determines
equality versus inequality, and the conditional joint law of \(L,R\)
has TV distance \(1/2\) from its product marginals. Their original
distance could be arbitrary. This does not apply to CQ's deterministic
original set and its outside-in adaptive queries of exact conditional
own-copy marginals. It shows why those specific choices cannot be
dropped.

**Spatial conditional variance versus original score energy.** Take a
binary score \(g(X)=X\) for a fair sign \(X\), with exterior bit
\(O=X\) flipped independently with probability \(\varepsilon\).
Then the full score variance is one but
\(E\operatorname{Var}(g(X)\mid O)=4\varepsilon(1-\varepsilon)\).
Appending arbitrary independent spatial bits and giving the exterior
no further information about them makes their conditional mixing
exact. It does not repair the vanishing conditional exposure of
\(g\) as \(\varepsilon\to0\). Thus even an exact spatial factorization
cannot by itself turn CQ (9) into the required lower bound on the
unconditioned score energy. This is an abstract calibration, not a
Wilson counterexample. It confirms the unproved premise is essential.

The two reviewed reductions are internally consistent, with the stated
pin-law, finite-cut, and limit restrictions. CQ's conditional result
depends on the accepted full-law deletion bound, and any later
physical use must verify its tuning hypothesis and retained score
exposure on the issued family. CP and CQ together describe an
obstruction to independent sharp cuts and a mathematically exact
interacting-buffer repair. They leave computational cost, temporal
mixing, and the continuum spectral question open.
