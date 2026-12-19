# YM-LEM8z — Mean observed-collar comparison by adaptive good-block separation

## Proposed result

For one ordinary SU(2) Wilson input followed by the actual November tagged block, at fixed L,J and sufficiently large beta, the mean conditional collar error of the output law has an exponentially small bound in the side n of the observed update cube, provided its surrounding observed collar has comparable width. The proof uses local posterior reset and good-chart comparison, joint tails for observed and hidden chart failures, and an adaptive coupling that explores only the exterior-connected bad region. It permits a large physical collar with many individual bad sites, rather than demanding one entirely good annular separator.

The candidate depends on LEM8y, the joint-tail result of LEM8yr, and the hereditary common-good pin extension described below. Its statistical-mechanical proof requires independent review. The input is the ordinary Wilson law for one step. A native intermediate induced input and the coarse weak block Poincare or other covariance premise remain separate.

## 1. Posterior laws to compare

Fix the native StepData with odd L>=3, J>=4 and noise precision rho=beta times the fixed positive kernel penalty. Use all fine active group coordinates in the L-cell root tree gauge of LEM8y, and all latent site and bond tags in the block. Assign each such variable to its coarse base cell. The prior ordinary Wilson action, tag frameMass and predictorMass products, and observed-noise factors give a finite-range factor density in these augmented variables. Integrating unobserved output noise gives one (Block.noise_mass and Block.chosen). Therefore the augmented posterior given any subset of output bonds is the same density with the likelihood factors only for those observed bonds. Tag masses can be zero; the integrated fine posterior remains positive. The local comparison will keep every tag whose factor depends on changed fine variables inside the sum, as in LEM8y Section 4.

Let V be a cube of n coarse cells per side, C its exterior observed collar of width Hn for a fixed H>0, and D all remaining cells of the fitting coarse torus. Interpret each of these as the four positive coarse links at each base cell. Write Y for the native output. The two conditional *hidden* laws at a fixed collar value c and distant exterior d are

    pi_1 = law(U,tags | Y_C=c, Y_D=d),
    pi_2 = law(U,tags | Y_C=c).

They have precisely the same factors on any local region whose full observation support is inside C. They may differ arbitrarily outside the collar. The output bonds of V are unobserved in both. The desired conditional TV is that between their noisy output laws on V. Coupling the full hidden variables in a neighborhood of V allows using the same independent bond noises there.

On averaging over the actual (Y_C,Y_D), the first hidden marginal jointly with c is the actual hidden-output joint law restricted to c. The second, although sampled from pi_2 separately from d, has the same joint marginal in (hidden,c), by conditioning and then integrating d given c. This permits using the actual joint-tail estimates for both hidden marginals of an adaptive coupling.

## 2. Three local inputs, and their fixed-stage derivation

In this section all geometry constants can depend on L,J, and all neighborhoods fit. A small chart pin means that every pinned fine active link is within a fixed small angle of the reference R(c) of LEM8y based on the observed coarse fields; the reference is needed only on wholly observed collar regions. Unobserved exterior output variables do not enter this local reference.

The first input is the joint observed bad-face estimate of LEM8yr (7), based on the ordinary Wilson joint fine-curvature tail of R473 and the independent central output noises. For every fixed small positive threshold delta, there is c_o>0 such that a deterministic set G of distinct output faces has

    Prob(all faces of G have angles >delta) <= exp(-c_o beta |G|)

at sufficiently large beta. This is a statement about the actual output law, including its tags. It holds for any subsets of the observed collar faces.

The second input is LEM8y (4), with its localized proof unchanged when only a subset of output bonds is observed, provided every observation factor needed by the reset region and comparison is actually observed and its local coarse plaquettes are sufficiently good. All other observation factors and tags cancel or integrate in the exterior sum. For a fixed small threshold b>0, it gives

    P(w_i>b^2 | arbitrary fine exterior outside the reset neighborhood,
                   all specified coarse observations)
        <= A_b exp(-e_b beta),                                  (1)

where w_i is the squared reference deviation sum of LEM8y. The same conclusion holds conditional on any prescribed entire fine cells inside the reset zone, if all such pins are sufficiently small depending on b. To verify the additional pin condition, sum the energy witness (2) of LEM8y over the free cells in the inner reset region. Use the expanding-radius selection on their free energy mass. Reset only the free coordinates in the chosen finite block; common pinned cells retain their values. The reset upper bound (3) of LEM8y acquires at most C times the number of pinned coordinates in the fixed reset neighborhood times the square of the pin threshold. Choose the latter after the finite radius and b, sufficiently small to retain the same positive energy margin. The product Haar replacement ball on fewer variables is at least as large as the original full product ball. All affected tags are integrated. Arbitrary pins exterior to the reset zone still cause no extra cost. This proves the hereditary small-pin version under the same localized reference-curvature condition.

The third input is a uniform local TV comparison, as follows. It compares a block B of ell^4 coarse cells with the corresponding free inner variables in a window W enlarged by several multiples of ell. Take ell=ceil(K beta) for a fixed sufficiently large K. Choose a small convex-chart threshold b_g in LEM8y Section 5, and then choose a fixed common-good pin threshold b_0>0 small enough for the hereditary reset estimate at target b_g. Choose delta sufficiently small for every (finitely many) local estimate, including (1) at b=b_0 and b=b_g.

Suppose all observed coarse faces in the fixed larger W neighborhood are <=delta, and all previously prescribed fine cells inside W are common to the two observations and have w_i<=b_0^2. No tag inside the affected free neighborhood has been prescribed. Exterior observations, fine pins and exterior tags may differ outside W. Then the two marginal laws on the not-yet-revealed fine variables of B have TV at most

    epsilon_beta = C (1+beta)^5 exp(-c beta).                    (2)

Here and in (1) the constants are uniform in the fitting volume, all observed patches with the stated goodness, and all common fine pin patterns. To prove (2), use a subwindow W' around B with a buffer of order ell between B and its exterior shell, and with that shell itself a distance of order ell from W's exterior. Condition on every fine coordinate and tag exterior to W, fixing only tags that cannot read a changed variable in the interior subwindow. Apply (1) with the specified common small pins, target b_g, and arbitrary farther exterior, to all free cells in W' and its affected exterior shell. Their probability of any chart failure is at most C ell^4 exp(-e beta). Common pins are already inside the good chart.

Now condition on the exterior of W'. If the relevant shell is good, the actual conditional law restricted to the product of good balls of the free variables in W' is the uniformly convex posterior chart of LEM8y, with the actual previously pinned coordinates held fixed. Enlarge the good shell to include the full endpoint frame patches of every interacting noise factor. All corresponding tag sums are uniform on this good branch. Compare that conditional B marginal to the convex window measure with the same common pins and with its other shell values set to zero relative to reference. Change shell cells along straight log-coordinate segments and use the all-function convex covariance estimate of LEM8k (2) for the derivative of any bounded B test. The entire arbitrary common pin pattern is allowed by the principal Hessian submatrix bound. The sum of the resulting TV changes is <=C beta ell^4 exp(-a ell), as the shell is at distance of order ell from B. Conditioning and then averaging over the actual shell pays its failure probability through (1); no small probability conditional on an already good shell is postulated. The resulting reference marginal is identical for the two laws, since it depends only on c in W' and the common pins there. Integrating the farther exterior gives (2), after a factor two and adjusting constants. The test can be any bounded measurable function of the entire B marginal; its convex covariance bound used only its oscillation, not its number of variables.

A successful equality draw in (2) is not required by that estimate to have all w_i<=b_0^2. We will charge a failure of this stronger smallness by the actual joint marginal tail (1) at b=b_0, not by an unproved uniform conditional estimate at the pin threshold itself.

## 3. Adaptive exploration of a finite collar

Use a deterministic grid of disjoint ell-sided blocks in a coordinate lift containing V and its collar. Consider an inner rectangular block region containing V and a margin of order Hn/4, and an outer rectangular region contained in V plus a margin of order 3Hn/4. Round their bounds to block-grid seams. For n much greater than ell and the source range, they fit and the block distance between the two boundaries is at least c_H n/ell. The intervening annulus is the exploration region. Every W used for a block in that annulus, with its fixed several-ell enlargement, lies in the observed collar C, since n/ell is sufficiently large. Outside the annulus no fine variables are initially revealed. The inner region is protected against exploration.

Assign the augmented variables to blocks by their coarse bases. At sufficiently large beta all actual factor supports meet blocks of max-grid-distance at most one, since their physical support in coarse cells is fixed and ell grows. The posterior factorization therefore gives the ordinary spatial Markov property for a thick separator of complete augmented blocks even if some tag mass factors vanish. More precisely conditional distributions on components are separately normalized products of their within-component factors and their boundary factors with pinned separator values. The integrated fine factor is positive, and the conditional product description applies on the positive-probability support of tag configurations.

Choose a fixed integer R so that the enlarged local test window W for any block meets only blocks at grid-distance <=R, and let q>=5 be a fixed boundary band width in block-grid steps. Let I initially be the exterior of the outer rectangular region. During exploration expand I by the full radius-R neighborhood of each new bad seed encountered. Thus I is monotone, and every revealed unequal or insufficiently small fine block is contained in I. At each step choose any not-yet-revealed or unclassified block B outside I, within grid-distance q of I, in the exploration region. If I or its q-band reaches the protected inner region, declare failure and stop.

If the observed patch of B fails the coarse face goodness test required for (2), classify B as an observed-bad seed, expand I, and keep its fine variables unexposed. Otherwise B's enlarged W contains no previously revealed bad fine block, because B is outside the radius-R expansion of every bad seed. Previously revealed fine cells inside W are therefore common pins with w_i<=b_0^2. Conditional on both current revealed histories, use (2) to maximal-couple the two next fine block marginals. Such conditional marginals are given by the original two posterior laws with their respective revealed fine pins; no tags have been revealed. If a difference occurs, classify B as a random-failure seed. If the draw agrees but some value in either marginal has w_i>b_0^2, classify B as an intrinsic-failure seed. On either event expand I by the radius-R neighborhood of B. Otherwise B is a common-good revealed block and I is unchanged.

For a finite annulus this procedure terminates by monotone growth of classified blocks. It succeeds if no failure of the inner-protection condition occurred and every block of the q-band of final I that is outside I has been classified common-good. This includes all previously revealed blocks outside final I: each was queried in the q-band of an earlier, smaller I. All revealed incompatible pins belong to final I. Thus no incompatible fine data have been revealed inside the separator constructed at success.

The adaptive construction preserves both specified posterior marginals. An explicit justification is to keep the two marginal conditional laws of unexposed variables given their own revealed pins. At every chosen next block, the choice is determined by the joint revealed history and observations; sample its pair from a coupling of these marginal conditional kernels. Update the conditional laws by the corresponding new pins. For any bounded test of an entire marginal, its conditional expectation under that remaining law is a martingale along this finite adaptive sampling by the conditional tower identity. At termination sample remaining variables by any coupling of the remaining conditional laws. Their individual full distributions equal their initial posteriors. This also justifies using unconditional marginal joint probabilities for the revealed large-value events later.

On success the entire outer q-band of I is common-good and c is locally good there. Choose a middle separator layer of this band, e.g. blocks at grid-distance three from I. All augmented factors incident to a frame or bond tag based there only read fine coordinates in the common-good band, after allowing the fixed range smaller than ell. By the local good-branch property of LEM8y every such frame and predictor is deterministic, and their tag masses are uniform. The noise factors depending on these tags are independent of them. These middle-layer tag coordinates are therefore dummy independent uniform variables even conditional on all other revealed fine values, observations, and remaining hidden variables. They can be revealed identically in the two measures. All fine and tag variables of this middle separator are now equal.

This middle separator disconnects the protected inside component containing V's neighborhood from I and the outer region for every factor support (distance from I changes by at most one along a neighboring-block edge). The observations of pi_1 and pi_2 within that component and its separating band are exactly the same. All already revealed pins on the inside side of the separator are common-good, because unequal pins were absorbed into I. Conditional on the full histories and common separator, the hidden conditional law of the inside is thus identical in the two marginals by the finite-range factorization. Sample it identically. The source support of every prediction on V is inside the protected region at the chosen margins. Couple their future noises identically too. Therefore on success the entire output in V agrees.

This construction does not expose all the collar in advance and then condition on a convenient random separator. Only the outer infected region and its bounded frontier are explored. That order ensures that incompatible revealed data never occur on the inner side of the final separator, as required by the Markov comparison.

## 4. Path probability for exploration failure

We bound the probability of any deterministic set of distinct exploration blocks being seeds, under the actual distribution of observations c,d and the constructed coupling. All estimates below allow the finite exploration histories and chosen order to depend on earlier values.

Observed-bad seed: for any k prescribed blocks of this type, greedily choose at least k/K_0 with pairwise disjoint enlarged W neighborhoods (K_0 is a constant from grid separation). For each of these blocks the bad-observed condition supplies a face of angle above delta in a neighborhood with at most C ell^4 possible faces. The selected witnesses are distinct. The joint observed tail of Section 2 and a union over choices give a bound

    P(all k prescribed blocks observed-bad) <= p_o^(k/K_0),

with p_o=C ell^4 exp(-c_o beta) after adjusting integer rounding and taking beta large.

Intrinsic-failure seed: the block was observed-good and its actual sampled fine values exceed the common-pin threshold b_0 in one of the two marginals. For k prescribed blocks in one marginal, greedily separate their neighborhoods and choose a bad witness cell inside each. They lie in wholly observed good patches, with disjoint reset neighborhoods. Sequential conditioning outside a witness neighborhood and (1) at target b=b_0 gives, conditional on the relevant observations, the product bound p_b for each selected witness. This tail requires no previously revealed fine pins in the marginal's original full law; the complete marginal recovered in Section 3 is exactly that law. Union over O(ell^4) witness choices per block gives

    P(all k prescribed blocks intrinsically bad in that marginal,
      with their observed-good condition) <= p_f^(k/K_1),

where p_f=C ell^4 exp(-c_f beta) and K_1 is a fixed separation count. This holds in either marginal under the same observation distribution, by Section 1. We do not assume independence of their failure events.

Random-failure seed: at every eligible block query, conditional on the entire reveal history and fixed observed values, the chance of unequal draws is at most epsilon_beta from (2). For a deterministic set S of k block indices the chance that all are queried and suffer random failure is at most epsilon_beta^k, even under adaptive ordering. Indeed the process equal to epsilon_beta^(-m) times the indicator that all of the m already queried marked blocks failed, initially one, is a nonnegative supermartingale: at an eligible marked query its conditional expectation cannot increase, and at other steps it is unchanged. If a marked block is ruled ineligible or never queried, the desired all-random-failure event cannot occur. At the finite termination on the event all k marked queries failed the process equals epsilon_beta^(-k). This proves the claimed bound without a factorial cost for the query order.

For any k fixed candidate seed blocks, split their possible categories into observed, intrinsic in marginal 1, intrinsic in marginal 2, and random. For a fixed partition of indices use the four probability bounds with Holder's inequality for the product of the four category indicators, each to power four. Union over the at most 4^k partitions. For sufficiently large beta the exponential factors dominate the fixed constants and powers of ell=O(beta). Thus for a constant c_1>0,

    P(all k fixed distinct blocks are seeds) <= exp(-c_1 beta k).   (3)

This is a joint upper bound on seed events in the actual adaptive experiment. No conditional independence of observations, intrinsic fine values, or the two marginal couplings is used.

If the algorithm reaches the protected inner region, there must be a chain of distinct bad seeds connecting to the outer region. Each new seed is within R+q grid distance of an older seed or of the original exterior, since it was queried in I's q-band. Its radius-R expansion can reach toward the inside only by that many block steps at a time. A shortest connecting seed path to the inner protection has length at least c' n/ell. Its starting block lies within fixed graph distance of the outer boundary. The number of possible paths of length m from all such starting blocks is bounded by C(n/ell+1)^4 D_0^m, with fixed D_0 the degree of the enlarged block adjacency. An event of a longer simple path contains a prefix of the required length. Applying (3) and the path count for m=ceil(c' n/ell) (decreasing c' to allow fixed endpoint margins) gives

    P(exploration failure) <= C (n/ell+1)^4 exp(-c_2 beta n/ell)  (4)

once beta and n/ell exceed fixed constants. Since ell=ceil(K beta), this is at most C' (n+1)^4 exp(-c_3 n), with constants fixed at L,J,H and the local kernel parameters. The power-four prefactor is a coarse volume overcount sufficient here.

## 5. Mean collar consequence and limits

For each observed c,d, the conditional output distributions on V have a coupling whose disagreement probability is at most the exploration failure probability under those observations, by Section 3. Taking the actual observation expectation and using (4) proves

    E_nu TV(nu(Y_V|Y_C,Y_D), nu(Y_V|Y_C))
                  <= C' (n+1)^4 exp(-c_3 n).                   (5)

This is the mean collar error of R552aq (1) for the original one-step Wilson input. Unlike a bound using one entire good annulus, it allows observed bad blocks and intrinsic bad fine values throughout a physically large collar, and it controls only paths of exploration seeds crossing the barrier. It uses neither an all-good collar probability nor a lower bound on the likelihood of the entire distant exterior.

At n a_k in a bounded positive physical range and fixed L,J, beta of order log(1/a_k) gives this error smaller than every mesh power. With varying stages the constants can deteriorate. The native numerical DelayLe mechanism in CAL1 permits, at each fixed stage after choosing L,J, finite eventual requirements to make e.g. the right side of (5) smaller than a_k^j if the actual ordinary-input hypotheses remain true. This follows because exp(-c_3 n) beats every fixed inverse mesh power at that stage, in contrast to a single unamplified exp(-c beta) floor. It requires constructing the relevant admissible schedule and verifying the input law at each step. The ordinary one-step output cannot be identified with the actual multilevel native output merely by choosing slower delays.

The principal remaining task for this route is to establish comparable local reset and good pinned-window controls when the fine input is an actual intermediate induced representation, with its regular interactions and signed covered gas, and a physical-scale variance/mixing estimate for the output. The current result is a conditional one-step influence estimate, not a full mass-gap deduction.

## 6. Audit targets

The most sensitive parts are the hereditary reset with small common pins and integrated affected tags, the uniform TV estimate (2) conditioned on exterior tags and arbitrary common fine pin patterns, the adaptive exploration and separator factorization (in particular why mismatched revealed data never remain inside), and the adaptive first-failure probability in (3). Check the ordinary joint observed-tail premise and the use of each marginal's full posterior distribution for intrinsic failures. Check enlarged block supports with periodic fitting and the integer path-length margin. The two posterior laws have only partial output observations, but the full native factors on the exploration windows are identical and every local observation needed there lies in C. All estimates should be verified on this exact partial-observation geometry.
