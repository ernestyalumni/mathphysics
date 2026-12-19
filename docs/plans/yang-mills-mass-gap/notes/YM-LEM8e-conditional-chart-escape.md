# YM-LEM8e — Conditional chart removal, escape, and all-function reset criteria

Proposed analytic reduction, December 19, 2026. Follows LEM8c–d (`2557665eb`, `0197b225e)); addresses the missing passage from real convex curvature charts to exact compact conditional operators. Uses the existing rare-event obstruction in YM-R538 and the actual conditional bridge inputs of R524/R533/R535, rather than claiming a new Wilson tail estimate. Paper only. Independent review required.

The following three criteria distinguish what probability bounds suffice for an all-function maximal-correlation comparison. They yield a concrete local escape requirement and clarify a consequence of the exact conditional time-bridge mixing already established on controlled transverse sections, conditional on its source hypotheses.

## 1. A good-event perturbation in operator norm

Let X,Y be the two observation groups under a joint probability law μ, with arbitrary fixed exterior data suppressed. Write r_μ for their centered L² maximal correlation. Let G be any event in the joint probability space (it may involve unobserved intermediate link variables), p=μ(G)>0, b=1-p. Define

```
eta_X=ess sup_x P(G^c|X=x),    eta_Y=ess sup_y P(G^c|Y=y).
```

Let r_G be the maximal correlation of X,Y under μ conditioned on G. Then

```
r_μ <= min(1, r_G + sqrt(eta_X eta_Y)/p).          (1)
```

In particular uniform escape from the bad event conditional on *one* observation group is enough if the other conditional supremum is merely bounded by one. The event G need not be measurable in either observed group.

Proof: let f(X),g(Y) be globally centered with unit L² norms. The bad-event bilinear form satisfies

```
|E[f g 1_(G^c)]| <= sqrt(E[f² 1_(G^c)] E[g² 1_(G^c)])
                     <= sqrt(eta_X eta_Y).
```

On G, the conditional variances are at most 1/p times the original second moments. The conditional means satisfy |E[f|G]|=|E[f 1_(G^c)]|/p<=sqrt(b eta_X)/p, and similarly for g. Hence

```
|E[f g 1_G]| <= p r_G sqrt(Var(f|G) Var(g|G))
                  + p |E[f|G] E[g|G]|
              <= r_G + b sqrt(eta_X eta_Y)/p.
```

Adding the terms proves (1). The argument applies conditionally on any common exterior with the claimed bounds holding uniformly in its values, and integrates to the norm of the conditional expectation innovation product. For a collar application G may be a small-curvature event in an interior buffer. If that event includes admissible bad endpoint configurations observed in both X and Y, both conditional suprema can equal one and (1) gives no improvement.

## 2. Allowing persistent bad states with a quantitative escape bound

There is a more useful criterion when both endpoints have their own bad states. Let B_X,B_Y be bad sets of their respective observations, good sets their complements G_X,G_Y. Let b_X=μ(X in B_X), b_Y=μ(Y in B_Y), p=μ(X in G_X,Y in G_Y)>0. Define

```
eta_Y = ess sup_(x in G_X) P(Y in B_Y|X=x),
eta_X = ess sup_(y in G_Y) P(X in B_X|Y=y),
gamma_X = ess sup_(x in B_X) P(Y in B_Y|X=x),
gamma_Y = ess sup_(y in B_Y) P(X in B_X|Y=y).      (2)
```

An empty state class contributes zero to the corresponding estimates. Write r_G for the correlation under the good-good joint law. Then a sufficient operator-norm bound is

```
r_μ <= min(1, || A + u v^T/p ||_2),
A = [[ r_G,          sqrt(eta_Y) ],
     [ sqrt(eta_X),  sqrt(gamma_X gamma_Y) ]],
u = [eta_Y, sqrt(b_X)]^T,    v=[eta_X,sqrt(b_Y)]^T.            (3)
```

Here ||·||_2 is the ordinary Euclidean matrix operator norm. A simpler bound for the same right side is

```
max(r_G,sqrt(gamma_X gamma_Y))
+ max(sqrt(eta_X),sqrt(eta_Y))
+ sqrt((eta_Y²+b_X)(eta_X²+b_Y))/p .              (4)
```

Proof: split a globally centered f into f_G and f_B according to its X state, and similarly for g. The good-good covariance contribution (apart from means) is bounded by r_G ||f_G||||g_G||, using the domination of the good-good second moments by the full restricted second moments. For the bad-bad block apply Cauchy-Schwarz inside the bad-bad joint event and (2), to get sqrt(gamma_X gamma_Y)||f_B||||g_B||. The good-X/bad-Y block is bounded by sqrt(eta_Y)||f_G||||g_B||, and the bad-X/good-Y block by sqrt(eta_X)||f_B||||g_G||. Each estimate follows by bounding the conditional event probability on the side concerned and using at most one on the other.

Global centering also gives

```
|E[f 1_(G_X,G_Y)]| <= sqrt(b_X)||f_B|| + eta_Y ||f_G||,
|E[g 1_(G_X,G_Y)]| <= sqrt(b_Y)||g_B|| + eta_X ||g_G||.
```

For the first identity subtract f's bad-X integral from its total zero mean, then subtract the good-X/bad-Y integral, whose absolute value is bounded by eta_Y||f_G||. The good-good product of conditional means is the product of these bounds divided by p. The two norm vectors (||f_G||,||f_B||) and (||g_G||,||g_B||) have Euclidean norm equal to their full L² norms. This proves (3), and (4) follows by splitting the diagonal, off-diagonal and rank-one terms.

The marginal bad masses can also be bounded by the conditional leakage and escape rather than assumed small in advance. By total probability,

```
b_Y <= eta_Y + gamma_X b_X,   b_X <= eta_X + gamma_Y b_Y.
```

If gamma_X gamma_Y<1, this gives

```
b_X <= (eta_X+gamma_Y eta_Y)/(1-gamma_X gamma_Y),
b_Y <= (eta_Y+gamma_X eta_X)/(1-gamma_X gamma_Y).              (5)
```

Thus if r_G<=rho_0<1, sqrt(gamma_X gamma_Y)<=rho_1<1, and eta_X,eta_Y are sufficiently small uniformly in the conditioning, the full conditional correlation has a strictly subunit bound by (3)–(5). One does not need the persistent-bad probabilities gamma_X,gamma_Y to vanish at a single step. This is an explicit escape condition that excludes near-invariant rare-state channels. In a chain of successive conditional Markov transitions with a subunit bound rho for each pair under the actual intermediate marginals (for example all at a fixed terminal state), the conditional expectation maps on the centered L² spaces compose. Their norms contract by at most rho per step. This produces a vanishing correlation across many reset windows. Establishing the conditional probabilities in (2) uniformly, including under the terminal conditioning used in the chain, is the missing estimate in any proposed application.

Small unconditional bad mass is insufficient even with strict positivity of the joint density relative to its product marginals. The two-state example in R538 makes this explicit. Let X,Y both have stationary Bernoulli mass b at state 1, take P(Y=0|X=1)=epsilon and P(Y=1|X=0)=b epsilon/(1-b), with b<1/2 and 0<epsilon<1. The normalized centered indicator correlation is exactly 1-epsilon/(1-b), so can approach one at arbitrarily small b. The good-good law on the constant states has zero correlation, and the probability of any bad state is b(1+epsilon), but gamma_X=gamma_Y=1-epsilon approaches one. Thus an ordinary joint tail or a total-variation-small change of the entire law alone cannot replace a conditional escape estimate.

## 3. A uniform TV row diameter already implies all-L² contraction

There is a complementary way to avoid a separate good-good conditional correlation computation when a reset compares actual channel rows. For the true conditional transition K from X to Y with marginals μ_X,μ_Y, write

```
delta = ess sup_(x,x') TV(K(x,·),K(x',·)).
```

TV is normalized here as the supremum of probability differences over events. Then

```
r_μ(X,Y)^2 <= delta.                             (6)
```

If the reverse transition has row diameter delta', the right hand side can be delta delta'. In particular this statement concerns a bound uniform over input states, rather than total variation between approximate joint laws.

For proof, let T:L²(μ_Y)→L²(μ_X) be the conditional expectation, T* its reverse. The reversible Markov operator P=TT* on X is positive self-adjoint, and has row diameter at most delta by postcomposition of K with the reverse channel. The Dobrushin product bound gives delta delta' when both diameters are supplied. For bounded centered f(X), the oscillation of P^n f is bounded by delta^n osc(f) (or the improved product), and P^n f remains centered. Thus ||P^n f||₂ <= delta^n osc(f). By the spectral theorem the spectral measure of such f is supported in [0,delta]: any positive spectral mass at an eigenvalue or interval strictly above delta would contradict the bound as n tends to infinity. Bounded centered functions are dense in L²_0, so ||P|| on that subspace is at most delta. The squared maximal correlation equals this norm, proving (6). Essential row diameters suffice because the stationary marginals prevent a positive-measure set of rows from assigning mass to an exceptional null set in the reverse channel.

For a reset which compares every output row to a common law to precision delta_0, (6) gives r≤sqrt(min(1,2delta_0)). This applies to a directed inhomogeneous transition and does not need the original transfer kernel to be self-adjoint.

## 4. What the existing compact results give, conditionally on their own inputs

R524 proves arbitrary-exterior small-chart tails for an interior region of a small-curvature *straight-path hard fiber* W. R533 uses them and convex-chart comparison to give a common middle-plane law, uniform even over arbitrary fixed endpoint fine states; its TV radius is

```
delta_0 = C V ((k+1)e^(-a beta) + beta e^(-c k)).
```

Here V is the transverse fine site count. R535 Section 1 transfers that middle-plane comparison to an inhomogeneous good coarse window by reflection completion, and Section 2 composes the TV row diameters under a fixed terminal plane. These are precisely the actual row comparisons needed for (6). For k=ceil(A beta) and log V<=theta beta with sufficiently small theta, each good window therefore supplies a conditional all-L² contraction at most sqrt(2delta_0), including for observables unbounded in normalized L². This is an alternative conclusion of the bridge proof, not a new local-reset bound. For two planes on a circle both arcs are required, as shown by R535r. If c_I=min(1,2delta_0) for good windows and c_I=1 otherwise, its two-arc row comparison gives at fixed W

```
r_(nu_W)(X,Y) <= min(1,sqrt(prod_(I in arc1)c_I + prod_(I in arc2)c_I)) .     (7)
```

The same statement covers finite time bands provided the chain factors through the indicated endpoint planes and the two arc comparison is made for their associated conditional joint kernel. Holding outside fine variables fixed can change the row estimates and requires the corresponding uniform bridge construction. The proof only uses the exact hard-fiber law at the given coarse data.

R487's joint curvature tails at flat W are ordinary conditional probability bounds for deterministic selected marks. They do not by themselves prove the supremum in (1) or the escape terms (2) under extra endpoint conditioning. R524 is useful precisely because it supplies an arbitrary-exterior reset for an interior region at good coarse data. R479 gives fixed-block connection stiffness at flat boundary, not an all-function transition estimate. R542 removes the cutoff of the harmonic Gaussian pressure using convex partial restrictions, while R543 treats the exact Wilson pressure on controlled transverse sections using actual time-bridge bounds and bounded score cumulants. These pressure results do not supply a uniform correlation over all coarse histories.

R535 Section 3 bounds the annealed bad coarse-window probabilities. In particular (7) has an annealed expectation decaying exponentially in time past a length of order beta by Jensen and that joint-tail estimate. This bounds the expectation of the *conditional operator norm*. It is stronger than an annealed covariance bound for bounded marks but does not control the essential supremum over W. For arbitrary marks whose conditional variances can concentrate on rare coarse histories it does not imply a normalized annealed all-L² inequality. If the global marks instead have finite L^p norm for p>2, Hölder does give an annealed covariance estimate with the factor ||r_(nu_W)||_{L^(p/(p-2))(W)} and ||f||_p||g||_p. Thus the bounded-mark results are compatible with the stronger criterion and retain a quantitative integrability-dependent version. The rare-event example of Section 2 shows why p=2 alone needs additional information.

## 5. Concrete outstanding weak-coupling targets

For a compact chart extension of LEM8c/d, one possible route is to establish (1) with a good event confined to an interior resetting buffer, plus an all-function estimate r_G for the two actual observations under that restriction. Uniform conditional removal of the interior bad event under at least one observed group suffices; restricting the endpoint variables themselves can defeat that uniformity. Alternatively (2)–(5) allow endpoint chart failures if their conditional persistent-bad block has product substantially below one and the leakage from good endpoints is small. A third route is a uniform TV row reset for the exact conditional mixed chart, to which (6) applies. All these routes require some control at arbitrary input states and not just a typical-field moment estimate.

The existing controlled-section, good-coarse-data R524/R533/R535 mechanism verifies a form of the third route for conditional fine planes with fixed W. Its area cost V and restriction to small-curvature coarse windows remain substantial. To use these criteria for the program's averaged (X)-Wilson and layer estimate, one must establish the corresponding conditional channels for the coarse marginal or the coarse-interior/fine-exterior pair, uniformly in the conditioning needed for the projection inequality. An annealed small bad-coarse event cannot be substituted into that operator inequality without further control. No mass-gap conclusion follows from the criteria alone.

## Review request

Check the rank-two block-and-means comparison (3), the centered spectral argument for the directed channel (6), and the precise conditional status of (7) against R535 and its audit. The key open estimate is a uniform local conditional escape or reset for the *needed* coarse channels at weak coupling, with a cost compatible with removing transverse-volume and scale cutoffs. The existing hard-fiber inputs and probability tails should retain their own review and geometry qualifications.
