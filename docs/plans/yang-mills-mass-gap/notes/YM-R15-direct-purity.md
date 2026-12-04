# Measuring the short-side purity by changing temporal plaquettes

**Reproduced for exact finite controls; inconclusive for seed-resolution Monte Carlo.** The endpoint is the full transfer trace, including every state and multiplicity. Two independent checks establish the finite implementation's normalization. At the registered pilot budget the continuous SU(2) measurement missed the precision criterion even in two dimensions. Four-dimensional production using this design is deferred.

## Changing the temporal identifications

Fix the transverse lattice and write V for its number of sites. Use a single common array of links for two disjoint time circles of length n and one circle of length 2n. The outgoing time link at each join can enter the first slice of its original copy or the first slice of the other copy. Keep all bulk and spatial plaquettes. For each temporal plaquette touching the join, the top spatial link changes while the bottom spatial and the two temporal links retain their array labels. At the endpoints these actions are the Wilson actions with the two respective time identifications. All link variables retain normalized Haar measure. In d dimensions there are 2(d−1)V plaquettes to change.

Change one plaquette at a time in a fixed order. Intermediate actions are positive densities on the array. They need not describe an ordinary gauge theory on a torus. Let Z_old and Z_new be neighboring partition functions, with dimensionless action difference encoded by v=β(a_new−a_old)/2, where a is half the real SU(2) trace. The geometric midpoint of the two unnormalized densities uses one old and one new plaquette, each of weight 1/2. Exactly,

    Z_new/Z_old = E_mid[exp(v)] / E_mid[exp(−v)],
    κ = log[Z(n)²/Z(2n)] = −Σ_stages log[Z_new/Z_old].

The Wilson action's constant per plaquette cancels. For β≥0, |v|≤β, so each midpoint expectation lies between exp(−β) and exp(β). Their quotient Z_new/Z_old lies between exp(−2β) and exp(2β). The midpoint identities require accurate ensemble averages and their joint uncertainty. Expecting κ to be small gives no guarantee that the adjacent log ratios, their variances, or autocorrelation times are small. This specializes the program's existing block-gluing idea to a single short direction and replaces quadrature in the gluing parameter with exact adjacent normalization identities.

## Exact checks at finite gauge group

On a one-site spatial torus, two period-one copies have six spatial and six temporal plaquettes in total. Enumerate the two spatial triples and two temporal links in Q₈⊂SU(2) or its subgroup C₄. At every stage count configurations by total plaquette energy e and sum wᵉ against normalized counting measure. Every row has exactly |G|⁸ configurations. A separate conjugacy-orbit transfer calculation gives Z(1)² and Z(2). It agrees as an exact rational number at both endpoints for both groups and w=1,4/9,1/4. All seven stages are reported for all six group/coupling choices. At w=4/9 the final/initial ratios are about 0.072208 for Q₈ and 0.046083 for C₄. These figures concern the one-site torus. [Exact table](../ledger/evidence/YM-R15/seam-controls.tsv) · [Independent calculations](../ledger/evidence/YM-R15/check_seam.py).

## An overlap obstruction

For one stationary two-state chain with uniform stationary law and transition matrix P having diagonal (1+r)/2 and off-diagonal (1−r)/2 with |r|<1, let n grow. At r=1 the two-state transition is the identity and the joined/disjoint ratio is 1/2 at every period. At a cut, the endpoints of each missing edge have limiting joint weights P(x,y)/2 upon restoring that edge. Changing both replica edges exchanges their outgoing partners. The direct Hellinger overlap of the two unblocked path ensembles tends to

    (1/4) Σ_{x,u} [Σ_y √(P(x,y)P(u,y))]² = 1−r²/2.

To see the limit directly, the two remaining path factors are Pⁿ⁻¹(y,x) and Pⁿ⁻¹(v,u), each tending to 1/2. Their common factors multiply the geometric mean of the four cut-edge weights. The joined/disjoint ratio itself tends to one. For V independent columns the path overlap is the Vth power, so a single simultaneous exchange can be statistically difficult even with a positive gap. Staging avoids this particular exponentially small global overlap. It leaves a growing collection of ordinary errors to control.

## Continuous SU(2) pilot and decision

**Exploratory statistics.** Two-dimensional tori of spatial length four and short time period two give eight stages. The character expansion gives the analytic κ by 2 log Z(8)−log Z(16), with the argument here counting plaquettes. Four independent hot-start chains per stage and coupling each provided 32 paired blocks. The reported standard error is the maximum of the three prespecified delete-block estimates. The central-value accuracy criterion was three SEs. The precision criterion was SE≤1/240≈0.00417 at both couplings.

| β | Analytic κ | Direct κ (SE) | Conditional κ (SE) |
|---|---:|---:|---:|
| 2.4 | 0.007015 | 0.012165 (0.023949) | 0.009461 (0.008077) |
| 4.0 | 0.068239 | 0.079899 (0.038911) | 0.059182 (0.017287) |

The two analytic values lie on opposite sides of the seed threshold 1/80. Each central value agreed within the registered three SEs. Both estimators missed the precision target at both couplings. The conditional observer was registered **after** the direct results were known. For each of the three links shared by both plaquettes it integrates the link with its exact conditional Haar weight. With Q(x)=2I₁(x)/x, Q(0)=1, and Wᵤ the staple at interpolation weight u, the two conditional factors are Q(β‖W₁‖)/Q(β‖W₁/₂‖) and Q(β‖W₀‖)/Q(β‖W₁/₂‖). All terms independent of the chosen link cancel because both active plaquettes contain it. The observer averages the three choices and restores u=1/2 before the next update. Each of the 2,048 original pairs of block means was reproduced at the archived precision. The largest standard errors improved by factors of 2.97 and 2.25. The measurements retain the same trajectories in that comparison.

The registered decision is to keep the four-dimensional precision study closed at this budget. The thresholds measure the instrument's accuracy on known two-dimensional answers; they make no determination about a four-dimensional seed. [Pilot design](../ledger/evidence/YM-R15/pilot-design.md) · [Conditional design](../ledger/evidence/YM-R15/conditional-design.md) · [Primary results](../ledger/evidence/YM-R15/pilot-results.txt) · [Replay results](../ledger/evidence/YM-R15/conditional-results.txt).

## Reproduction

For the standalone pilot, place copies of the repository's Rust lattice-gauge modules philox.rs, su2.rs, torus.rs, character.rs, wilson.rs and glued.rs in a scratch build directory. Append the study's temporal_factory.rs to the build copy of glued.rs and place pilot.rs alongside it. Compile that entry point with rustc --edition 2021 -O, run the binary with the argument check, then run with coupling index 0 or 1 and replica index 0 through 3. The check compares both endpoints to ordinary Wilson actions on independent or joined tori in dimensions two and four, checks local staples and the β=0 control. The optional third argument conditional enables the conditional observer. Save the primary streams as `b<i>-r<j>.tsv` and their replays with prefix `conditional-`. The reduction takes the stream directory and optionally --conditional. The original block hashes are archived. [Pilot](../ledger/evidence/YM-R15/pilot.rs) · [Temporal geometry](../ledger/evidence/YM-R15/temporal_factory.rs) · [Reduction](../ledger/evidence/YM-R15/analyze_pilot.py).
