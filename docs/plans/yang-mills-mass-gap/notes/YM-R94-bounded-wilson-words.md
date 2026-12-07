# Bare Wilson loops conditioned on a collar and its scalar energy

## Result

Consider the actual fundamental four-dimensional SU(2) Wilson law at b≥1 on the November periodic lattice. Embed the cube of YM-R94 and put an oriented loop of m distinct unoriented links in its interior. The loop can wind only if the window is replaced by the entire torus. At every fixed collar, the joint law of its full holonomy W and the scalar interior energy u approaches Haar times the actual energy law in total variation when m grows sufficiently faster than b log(1+b). This applies to a polygon of positive physical perimeter with m comparable to the mesh denominator and b comparable to its logarithm. It holds even for two rows whose scalar energy laws become mutually distinguishable. A separate conditional estimate applies to the actual retained Wilson loops after a positive number of blocking steps.

These conclusions concern ordinary unrenormalized holonomies. Their Haar limit explains why the comparison alone supplies no nonconstant limiting stress correlation.

## A simultaneous one-link response estimate

Let ξ fix the outside links on the collar, and let E be any set of interior links such that each elementary plaquette contains at most one of them. Write V for all non-E links required in the conditional law. The conditional distribution on E given V is product Haar tilted by exp(b Σ q_e·H_e), with |H_e|≤6. The staples depend only on V. This comes from the actual finest law and trace normalization in the previous note, equations (1), (5) and (8), at mathphysics@8968bf4a16c073f14f3520f833c80354df45ae48.

For a single-link field of length t let ρ(t)=E_t X, X=Re U in the central law exp(tX)dHaar/Z(t). If H_e≠0, write U_e=U_e⁰ Z_e, U_e⁰=H_e/|H_e| in quaternion coordinates, with Z_e central of strength t_e=b|H_e|. For H_e=0 use U_e⁰=1 and t_e=0. The mean of U_e or its inverse is its corresponding unit predictor or its inverse times ρ(t_e). Hence for a product of normalized fundamental Wilson traces in which every used link of E occurs just once in total, the mean given V is

    G_b(V) = F₀(V) ∏ ρ(b|H_e|),      |F₀(V)|≤1,                            (1)

where the product is over the used exposed links. Here F₀ substitutes the unit predictors, with the original orientations. Traces may also use unexposed links arbitrarily. The empty product has derivative zero.

For all t>0 one has 0≤tρ′(t)≤1−ρ(t). Positivity is the variance identity. To see the upper bound, t(1−X) has density proportional to exp(−y)√y√(2−y/t) on [0,2t]. When t increases the ratio of the new density to the old density increases on their common support, and the new support extends to the right. This monotone likelihood ratio shows that t(1−ρ(t)) is nondecreasing. Differentiate using the smooth compact integral. Consequently

    b |∂_b G_b(V)| ≤ Σ_i (1−ρ_i) ∏_{k≠i} ρ_k ≤ 1.                         (2)

The sum is the probability of exactly one failure for independent Bernoulli trials of success probabilities ρ_i. The derivative of a constant zero factor with |H_e|=0 is zero. With H=P_B u, equation (2) bounds |Cov_b(F,H | V)| by 1/b independently of the number of stars, the loop length, V, and the collar. Integrating this conditional derivative over actual roots b≤b′ costs at most log(b′/b), tending to zero by the uniform relative running in YM-R69b. Upon averaging over the complement, the law of total covariance leaves Cov_b(G_b(V),E_b[H|V] | ξ). In that second covariance the effective energy is the untouched plaquette cost plus Σ over all exposed links of (6−|H_e|ρ(b|H_e|)). This is an explicit remaining term for fixed-size probes.

### Exactly independent local angles

A single deep interior link gives a nonconstant bounded local control even at fixed spacing. Let q be its unit quaternion and H its staple sum in the convention q·H=Re(qH*), where the star is quaternion conjugation. The matrix A=qH* transforms by conjugation at the base vertex. Choose an elementary based plaquette B there avoiding q, with all its links strictly inside the cube. Put

    D = [Re(A)Re(B)−Re(AB)] / [|Im A| |Im B|].

This is the dot product of the two unit imaginary directions. Given all off-q links and q·H, the direction of Im A is uniform on S². Hence D is exactly uniform on [−1,1] and independent of the whole off-q configuration and the scalar energy u at each collar. Specify an arbitrary value at zero denominator. At every fixed collar the original interior law has positive density against product Haar. With all six stars fully interior and side at least four, a link specific to one staple has a nonatomic Haar coordinate, so H=0 has probability zero. A free coordinate of B likewise makes its two central values null. Given H≠0, Im A=0 requires q=±H/|H|, another null event. These establish the required almost-everywhere statements also after disintegration over u.

The unnormalized numerator is a polynomial combination of ordinary Wilson traces: A is the sum of the six incident based plaquette matrices in the appropriate orientations. Its conditional mean vanishes identically as an almost-everywhere function of the off-link variables and energy. It has positive conditional variance whenever the two imaginary norms are positive, since the uniform D has variance 1/3. This observable tests a contact fluctuation. Its centered correlation with every off-link spectator is zero already on the lattice.

## Suppression in scalar-energy cells

Choose E from the loop itself. At most 18 other links share a plaquette with any link. Greedy selection gives k≥ceil(m/19) plaquette-disjoint loop links. Assume k≥4 below. Given V, the independent central variables Z_e have real parts X_e. Conditioning additionally on all X_e leaves independent uniform conjugacy classes. The whole energy H is determined by V and the X_e because every exposed contribution is 6−|H_e|X_e. Given these data, the law of W is the convolution of the k conjugacy classes, translated by the product in which the exposed links have been replaced by their unit predictors. Conjugation by deterministic intervening factors and reversal preserve each central class.

For irreducible dimension d≥2, the scalar multiplier of the class at X=cos θ is a_d(X)=sin(dθ)/(d sin θ), with endpoint values obtained by continuity. Schur's lemma gives this by tracing the average matrix. Two estimates suffice:

    |a_d(X)| ≤ 1−(2/3)(1−|X|),       |a_d(X)| ≤ 1/[d√(1−X²)].                (3)

For the first, pair consecutive phases in the sum of d unit phases of successive angular difference 2θ. Each pair contributes at most 2|cos θ| in absolute value. At most one phase remains unpaired, and at least 2/3 of the d phases are paired. The second follows from |sin(dθ)|≤1.

Define c₀=1/(4e√π) and C₀=8√2 e. For t≥1, E_t(1−|X|)≥c₀/t. Indeed the shifted Haar density of z=1−X, apart from normalization, is exp(−tz)√(z(2−z)). Restrict the numerator to 1/(2t)≤z≤1/t, where 1−|X|=z. Bound the denominator by √2 Γ(3/2)t^(−3/2). The mean E_t|X| is nondecreasing in t≥0 since its folded density is tilted by cosh(t|X|), with an increasing likelihood ratio. Therefore E_t(1−|X|)≥c₀/max(1,t) for all t≥0. Also E_t[(1−X²)^(−1/2)]≤C₀√(1+t): after cancellation the numerator is ∫₀² exp(−tz)dz≤4/(1+t), and integration over [1/(2(1+t)),1/(1+t)] bounds the denominator below by e^(−1)/[2√2(1+t)^(3/2)].

Let λ be probability Haar and put T=6b. At each fixed collar, one obtains the explicit bound

    TV(law_b(W,u|ξ), λ ⊗ law_b(u|ξ))
      = E_b[TV(law_b(W|u,ξ), λ) | ξ]
      ≤ (C₀⁴/2)(1+T)² (Σ_{d≥2}d^(−2)) exp[−2c₀(k−4)/(3 max(1,T))].       (4)

For each d, the Fourier coefficient at the refined conditioning (V,(X_e)) has operator norm ∏ |a_d(X_e)|. The normalized Haar density minus one is bounded in sup norm by Σ_{d≥2} d² ∏|a_d(X_e)| using the SU(2) character expansion and deterministic translation. Almost surely |X_e|<1, so for k≥4 the series is absolutely summable by the second part of (3), and its Fourier coefficients identify the measure. Use that second bound on four factors and the first on the other k−4. Conditional independence given V gives (4) after averaging and convexity of total variation. The equality is disintegration of the total variation of joint laws with the same energy marginal. All constants are uniform over ξ.

For any measurable bounded reading |F(W)|≤1, its common energy profile g(ξ,u) differs from λF in conditional L¹ by at most twice the right side of (4). Thus the integral of |g(ξ,Q_b)−g(ξ,Q_b′)| under a common uniform quantile is at most twice the sum of the two bounds, at each collar. The conditional mean under either row differs from λF by the same estimate. This pays both energy transport and collar drift in the comparison of an identical bounded loop reading. For a fixed positive physical perimeter and actual b,b′ of order log d_N, these errors decay faster than every inverse power of d_N. The same calculation first bounds TV of the joint law of (W,V,(X_e)) from λ times the law of (V,(X_e)). Projection therefore allows any further spectator measurable in V and the X_e to be carried alongside u at the same cost. In particular a bounded insertion independent of the selected links can be retained, with no regularity in u required. For several edge-disjoint loops and a common spectator off their edges, apply this comparison to one loop at a time and use the triangle inequality. Their joint law is within the sum of their bounds of independent Haar variables times the joint law of the spectator and u. The fundamental traceless character thus has vanishing mixed moments against bounded disjoint spectators. For a cutoff-dependent unbounded insertion one would also have to pay its norm or a suitable uniform integrability estimate.

A uniform supremum over individual energy cells would be false. At identity collar and finite cutoff, take a contractible loop bounding a surface of A distinct interior plaquettes. A product of their parallel-transported holonomies, with a suitable surface ordering on a rectangular spanning disk, gives W. The bi-invariant chord triangle inequality and Cauchy–Schwarz imply 1−Re W≤A H. The event H<ε/A has positive probability by the open set of almost-identity interior configurations. On almost every such cell the loop lies in the shrinking cap Re W≥1−ε. Its Haar probability tends to zero as ε↓0. Equation (4) allows exceptional low-probability energy cells.

## Retained loops

At level j<N the final native step samples independent translated central links, conditional on the whole finer configuration and the sampled tags. Its strength is γ=penalty·β(N,p,j+1). See `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/RG/Block.lean:39–48,63–74,118–149` and `lean/YM/RG/History.lean:209,214–231` in the same tree. For a retained loop of m distinct links, its conditional law is a deterministic translation of the m-fold convolution of this central kernel. Its fundamental conditional mean is ρ(γ)^m times the predicted trace. The proof of (4) gives a uniform full total variation bound from Haar with k=m and T=γ. In this step it holds pointwise given any finer history and selected tags, hence after averaging under any pre-output conditioning, including finest collar and energy. An arbitrary observable of the same retained output may reveal the very links used in the loop and is outside this conditioning statement.

For a physical polygon of positive perimeter resolved with m comparable to d_j, the bound tends to zero uniformly in N>j and p as j→∞. Indeed `lean/YM/RG/History.lean:70,88–90,209` gives γ=O(1+log d_{j+1}), while `lean/YM/Lattice/Scale.lean:32–34,108,122–126` gives log d_{j+1}/log d_j→1 on the gentle schedule. A fixed finite j followed by N→∞ leaves a finite ceiling. This does not establish matching of a fixed-retained-scale nonconstant reading across selected rows. The bare proof above covers j=N.

## Evidence and status

Run `python3 -B ledger/evidence/YM-R94/projected_words.py` from the plan directory. The compact rational angular check directly multiplies noncommuting quaternions, including inverses, and tests the first three nontrivial character multipliers against the predicted convolution on four independent latitude classes. A Haar moment check verifies the finite retuning response on aligned and zero-strength stars. The angular and probability inequalities are separately checked over exact rational inputs. Results are recorded in `ledger/evidence/YM-R94/projected-words.txt`. **Source-claims** for the indicated native definitions, **Reproduced** for the listed controls and **Conjectured** under program convention for the unformalized deductions. Independent review is pending.
