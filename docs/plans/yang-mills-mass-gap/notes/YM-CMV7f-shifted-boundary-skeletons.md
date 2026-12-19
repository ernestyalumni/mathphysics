# YM-CMV7f — Shifted boundary skeletons and a conditional finite-width transfer criterion

## Proposed result

The disjoint-cell reduction of CMV7e can be combined with shifted cell partitions. If two interlaced boundary skeletons have a conditional angle bound after their intersection is fixed, the energy controls the variance conditional on the smaller common skeleton. The first removal of one slab family reduces this angle estimate to a transfer comparison on independent columns of one physical cell in each transverse direction. Further removals require genuinely new estimates for wider transverse regions.

This is a paper reduction of the quantitative root patch criterion in R552bg–bh and CMV7c–e. No such conditional angle estimate for the actual weak-coupling root law is proved here. No large-box persistence result or continuum claim follows. Independent review is requested.

## 1. Shift-averaged exact residual estimate

Work at a finite lattice regulator with a positive finite-range trial density in a rectangular pinned patch, or on a periodic torus whose side lengths are integer multiples of the cell side n. Use four coordinate directions, including Euclidean time if the patch form updates it. Coordinates of links, site variables, and other variables carry the product reference measure. Assign each variable a lattice base. Include all supports in the interaction range R, measured in the maximum-coordinate metric, with endpoint conventions absorbed by enlarging R.

For a shift s in {0,...,n-1}^4, partition the lattice into disjoint cubes of side n based at s+nZ^4, intersecting them with the patch if necessary. Define S_{j,s_j} as the variables whose bases lie within R lattice spacings of a cell cut perpendicular to axis j. Let

    B_{J,s}=union_{j in J} S_{j,s_j},    J subset {1,2,3,4}.

When J is the set of all four axes, B_{J,s} includes the full intercell boundary layer of CMV7e. Condition on B_{J,s} and the fixed exterior data. The interiors of the cells are independent by the complete-read-set factorization. Write

    D_{J,s}(f)=E Var(f | B_{J,s}),
    E_s(f)=sum over disjoint cells Q in this partition of E Var(f | Z_{Q^c}).

Here and below the fixed exterior data are implicit. Tensorization inside each partition and averaged monotonicity of conditional variance give

    D_{all,s}(f) <= sum_Q E Var(f | B_{all,s}, Z_{Q^c})
                 <= E_s(f).                                      (1)

Every translated side-n cube occurs once among the shift partitions, with the same boundary intersection convention. Thus

    average_s D_{all,s}(f) <= average_s E_s(f)
           = n^-4 sum_x E Var(f | Z_{(Q_x intersect patch)^c})
           = E_overlap(f).                                       (2)

On a torus the sum runs over all lattice bases. In a patch it runs over all ambient lattice bases whose cube intersects the patch. This convention avoids a fitting-box loss. If the outer boundary is random, the pointwise pinned version can first be averaged over its actual law. Monotonicity then allows any larger unpinned block-energy form, but the resulting variance still conditions on the outer boundary data. Its residual prediction variance must be treated separately.

## 2. Removing one family of slabs

Fix a nonempty J, j in J, and t=floor(n/2). Take n sufficiently larger than R that S_{j,s_j} and S_{j,s_j+t} are disjoint, with the second shift understood modulo n. Two skeletons

    A=B_{J,s},   A'=B_{J,s+t e_j}

have intersection C=B_{J minus {j},s}. Suppose the conditional maximal correlation of the two exclusive coordinate sets A minus C and A' minus C given C is at most theta<1 for almost every admissible value of all the common pins. The bound is a normalized L2 correlation on the actual conditional law under consideration. No restriction to bounded or low-dimensional observables is part of that premise.

Then

    (1-theta) E Var(f | C) <= E Var(f | A)+E Var(f | A').         (3)

To verify it, fix C and center h=f-E[f|C]. Write p=E[h|A] and q=E[h|A'] in the conditional Hilbert space. Both are centered. Their angle bound implies

    ||p+q||^2 <= (1+theta)(||p||^2+||q||^2).

Also ||p||^2+||q||^2=<h,p+q>. By Cauchy-Schwarz this sum is at most (1+theta)||h||^2. Subtracting it from 2||h||^2 and integrating proves (3). Translation of the shift s by t e_j preserves its uniform averaging law even at odd n. Therefore

    average_s D_{J minus {j},s}(f)
                 <= 2/(1-theta) average_s D_{J,s}(f).           (4)

A weak bounded-test version requires less. If the average over C of the conditional total variation between the joint exclusive-coordinate law and the product of its two conditional marginals is eta_s, then

    D_{J minus {j},s}(f) <= D_{J,s}(f)+D_{J,s+t e_j}(f)
                              + 2 eta_s osc(f)^2.               (5)

This is the exact two-projection argument of CMV6 (2), applied with common pins C. Its hypotheses can be phrased as the total variation of the augmented joint law with the conditionally product law retaining those pins. In particular CMV6b (a237b6e79) transfers such an averaged TV estimate from a sufficiently close trial law. A small averaged TV is not a uniform L2 angle estimate. Alternatively, if (3) holds on a set of common pins of probability at least 1-delta, integrate it there and add the bounded-function range defect (1-theta)delta osc(f)^2 to its right-hand side.

## 3. First axis removal reduces to finite-width column transfers

Take J={1,2,3,4}. Fix the common pins C, the union of the three transverse slab families, and any exterior pins. By the same range argument as in CMV7e, the remaining coordinates split into independent columns along axis j. Each column has transverse width at most n in the other three directions. The two exclusive slab families in any one column alternate along j, either on a path in a pinned patch or on a cycle in the fitting torus. Their widths exceed the interaction range, and successive slabs have a free gap of positive width.

Within each column, denote the full exclusive-slab coordinate vectors by a_1,b_1,a_2,b_2,... in alternating order. Integrating all free-gap coordinates gives their exact marginal as a positive nearest-neighbor density along this alternating path or cycle. Indeed, once all slab vectors are fixed no factor can read two distinct free gaps across an entire slab. The conditional free gaps factorize. Each gap partition function reads only the two bounding slabs and the already fixed transverse pins. Factors wholly within a slab give a one-slab weight, and an endpoint gap without two bounding slabs gives a one-slab weight or a constant. Complete read supports are essential for this factorization.

The exact pair kernel K_l(a,b) is a Dirichlet transfer across a gap of order n/2, with fixed transverse boundary conditions. It includes every factor assigned to that gap and all the required pinned data. We make the following sufficient condition for the conditional angle of the alternating marginal.

For each column, every one-slab conditional law changes in event-total-variation by at most tau for the change of a single incident neighbor across a pair kernel, uniformly in the two possible values of that neighbor, every other fixed neighbor, and the common transverse and exterior pins. Count incidence twice if the cyclic path has only two slabs. Assume 2 tau<1. Equivalently, one may directly bound the sum of the corresponding single-factor sensitivity coefficients by 2 tau for every updated slab. A sufficient comparison of exact kernels is the factorization

    K_l(a,b)=u_l(a) v_l(b) exp(phi_l(a,b)),   |phi_l|<=epsilon,

with positive u_l,v_l, uniformly in the complete range of slab coordinate values and in all required pins. The change of a neighboring slab then has a logarithmic conditional tilt of oscillation at most 4 epsilon. Its normalized density ratio lies between exp(-4 epsilon) and exp(4 epsilon). One may take tau=min(1, exp(4 epsilon)-1); any epsilon with this tau<1/2 is sufficient. This is a conservative ratio estimate. Different kernels and one-slab weights can have arbitrary local normalization.

Here is a direct proof that the angle bound in (3) holds with theta=2 tau. In one column write A and B for the entire a and b layers. At fixed A, the B coordinates are conditionally independent slab by slab, and conversely. Compare two initial A-layer configurations. Use maximal couplings in each B conditional, telescoping changes one incident input at a time. The expected number of B mismatches is at most 2 tau times the number of initial A mismatches, because a slab has at most two adjacent incident edges. Apply the reverse conditional update and the same comparison. The two-step kernel on A therefore contracts the expected Hamming distance by kappa=(2 tau)^2<1.

This yields a normalized angle bound, as follows. Let T map an A-layer function to its conditional expectation given B. The A-layer two-step kernel is the positive self-adjoint operator K=T* T. For any bounded centered A function g, couple a deterministic initial A configuration to a draw from stationarity. At the m-th step the expected Hamming distance is at most M_A kappa^m, where M_A is the number of A slabs, hence

    ||K^m g||_infinity <= M_A kappa^m osc(g).

We need no uniform bound on M_A for the following inference. At each finite regulator and column length, take m to infinity. The spectral theorem shows that the spectral measure of every bounded centered g is supported on [0,kappa], since its L2 norm under K^m has this geometric upper bound. Bounded centered functions are dense in the centered L2 space, and K is bounded. Thus the centered operator norm of K is at most kappa, and the centered conditional-expectation operator T has norm at most sqrt(kappa)=2 tau. This is exactly the conditional maximal correlation of the two layers. A vacant layer or a single-variable column only simplifies the argument.

Finally, the fixed-C marginal factors over columns. For finite products of independent column pairs, conditional expectation is a tensor product of the corresponding operators. Decompose the domain into constants and the orthogonal subspaces centered in specified nonempty subsets of the column factors. Every nonconstant such component has norm at most the largest single-column centered norm, since the other factors have operator norm at most one. This proves the full conditional angle bound theta<=2 tau with no factor growing with the number of columns. Equations (2) and (4) now give

    average_s D_{all minus {j},s}(f) <= 2/(1-2 tau) E_overlap(f). (6)

This gate involves physical-cell transverse widths and a finite-length transfer in the normal direction. Each K_l must be the exact conditional kernel of the legal finite-range trial (or the actual law where the finite-range split genuinely holds). A contraction on selected boundary functions, a few favorable pin configurations, or merely the L2 spectral gap of an unpinned column transfer does not certify its all-pin ratio estimate. A possible numerical certificate uses complete boundary-label kernels from CMV7d–e with rigorous bin and density ratio bounds, both directions of the transfer, and full transverse and exterior pin coverage. An averaged version based on (5) could instead estimate the complete exclusive-slab joint marginal with its actual common pins, transferring its bounded-test defect to the actual law. The proof above gives no value of tau or eta for the actual Yang–Mills root.

## 4. Iteration and the remaining physical input

Suppose one proves uniform angle bounds theta_{J,j}<1 for an ordering of the four successive axis removals. Iterating (4) gives a full overlapping-cube seed on the fixed patch,

    Var(f) <= 16 / product_{successive removals}(1-theta_{J,j})
                     times E_overlap(f).                       (7)

With averaged TV as in (5), iterate the corresponding inequalities with additive range defects and the explicit factors 2. Both results remain valid for a class of functions if the corresponding angle or covariance inequalities are proved on the conditional-expectation images of that class.

The first column comparison alone does not furnish (7). After a slab family has been removed, that direction is no longer pinned. For the next removal the independent components with the remaining common pins can span the entire box along the removed directions. Their transverse transfer width is no longer restricted to a single physical cell in all three transverse axes. A repeated application of the finite-width gate would require a new uniform estimate for each such enlarged cross-section, or another bound on the residual common-skeleton prediction variance. Shrinking the relative number of variables in the common skeleton or proving the interaction range is small does not give this angle bound.

This makes the order of remaining tasks explicit. The initial transfer gate may reduce an all-cell computation to a column problem, and prove control of variance off a three-family skeleton. The next gate or residual-variance estimate is a separate quantitative root problem, and the conditional exterior law and large-box persistence input of R552bh and CMV7c also remain. The finite-window trial comparison in the native construction may transfer bounded-test inequalities when the total-variation defects are small enough, but it cannot on its own transfer all-L2 angle gaps.

The decomposition principle is related to Markov-chain projection/restriction gap bounds (Madras–Randall, Ann. Appl. Probab. 12 (2002), 581–606, and Jerrum–Son–Tetali–Vigoda, arXiv:math/0503537) and block factorization of variance (Caputo–Parisi, DOI 10.1007/s00220-021-04237-1). The point of this packet is the exact disjoint-cell independence and the particular shifted-skeleton transfer reduction. No novelty or priority assertion is made.
