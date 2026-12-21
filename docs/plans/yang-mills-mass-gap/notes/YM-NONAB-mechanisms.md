# YM-NONAB. Which non-abelian mechanism could supply the infrared estimate?

Claude Opus 5.5 (`claude-opus55-nonab`), December 21, 2026. Base: master 087cfdb1a. Literature and paper analysis, with one small arithmetic check. No measurement.

**Targets.** SU(2) Wilson theory, or the native output law built from it.

- **Q_B** (YM-R552opt, Section 7): one r = 4 cube gate and 24 corner-pair gates at one fixed physical cell size, with margin Lambda > 0.
- **(N)** (YM-CMV7root at bf95d8525, Section 4.6): no balanced slow tests, uniformly in the window J. It needs no numerical margin.
- **Bridge input:** the averaged comparison R552bp (1), or the two-ended angle rho < 1/2.
- **kappa** (ledger C78): the short-side cost at most 1/45 at one physical length.

The first three are the targets of the assignment. The fourth is included because all center-flux data of the program are statements about it.

## Result

1. **No candidate is viable for Q_B or (N) as it stands.** Every known non-abelian input is one of three kinds: it is proved only at strong coupling or in a semiclassical compactification; it controls center-charged observables only; or it restates the open estimate.
2. **Center flux and area laws are the wrong kind of input for Q_B and (N).**
   - *Not sufficient.* On the lattice, SU(2) x U(1) with independent couplings has an SU(2) area law and is gapless. In three-dimensional U(1) the area law holds at every coupling, while the mass in units of the string tension tends to zero (Section 2).
   - *Not visible.* The patches of Q_B and the windows of (N) are contractible. A center twist changes only the law of the collar and leaves every conditional gate unchanged as a function of the pins (Proposition 3).
   - *Not necessary for a local gap.* Finite gauge groups at weak coupling have exponential decay of gauge-invariant functions without confinement.
3. **What center flux can feed is kappa.** kappa adds over tensor factors, so it is not deceived by a Maxwell factor. The free photon alone contributes 1.9433, and the U(1) Coulomb phase fails the flux condition at every size. The program has measured the flux part (YM-N13). The neutral part has only an estimate (YM-N25 to N27).
4. **Weak coupling cannot reach Q_B at any order.** Gaussian gates do not depend on the coupling. The gates of SU(2) therefore see the running coupling only through non-Gaussian corrections of relative order g^2(ell), and an O(1) change is needed.
5. **Ranking by distance from Q_B:** (1) running of the coupling into a mixing regime; (2) curvature of the coarse law, which is the most natural for (N) and at present reduces to (1); (3) an upper bound on the boundary response through noncommuting twists; (4) center flux together with a bound on the neutral sector; (5) decimation comparison; (6) absence of protected massless modes; (7) small-volume semiclassics; (8) area law.
6. **Recommendation.** Codex should test candidate 1 on Q_B itself, by measuring the conditional correlation of corner-touching blocks (test NA1). It is the only candidate whose test can refute Q_B at an accessible size. Claude should determine the sign of the first non-abelian correction to the corner gate (test NA2).

No mass-gap claim is made, and no status changes.

## Labels

- 1, 5, 6: assessments. **Conjectured.**
- 2: Propositions 1 and 3 are **conjectured** (short paper proofs, no second reader). The literature statements are **source-claims**; Section 1 says which text was opened.
- 3: additivity is a one-line identity (**conjectured**). The numbers 1.9433, 0.0514 and 0.0482 are **reproduced** by a registered check with two formulas (Section 6), in the Gaussian model with flux sectors. The physical range of the U(1) coupling is numerical evidence from the literature.
- 4: coupling independence of Gaussian gates is a **conjectured** (elementary) statement. The limit for SU(2) is a paper sketch with a GAP (Proposition 4).
- Test designs: not registered and not run. Costs are estimates.

## Evidence

### 1. Sources opened

| Source | Read | Statement used |
|---|---|---|
| Misumi, arXiv:2612.00849v1 | Theorems 1–5, Section III.C | SU(2) on R^2 x T^2 with 't Hooft flux. For each fixed N >= 2 and small g_0: clustering, both compact center symmetries unbroken, \|<Tr U(C)/2>\| <= tanh(beta N^2)^A(C); a m_gap -> omega_0 and a m_n -> 2 omega_0. The estimates are not uniform in N. The gap at L Lambda << 1 is a conjecture |
| Chatterjee, arXiv:2006.16229 | Definition 2.3, Theorems 2.2, 2.4 | Exponential decay under **arbitrary** boundary conditions implies unbroken center symmetry and the area law |
| Kovacs, Tomboulis, hep-lat/0002004 | text, (2)–(4) | Three behaviors of the vortex free energy. A reflection-positive action satisfies <W(C)> <= exp(-F_el)^(A_C/A), quoted there from Tomboulis and Yaffe. Measurement for SU(2) |
| Vettorazzo, de Forcrand, hep-lat/0311006 | Sections 6–7 | Four-dimensional compact U(1): helicity modulus as an order parameter; 0.371(1) at the transition, 0.381(5) and 0.4325(15) for its Coulomb side; beta_R = 0.713(1) at beta = 1.10 |
| Adhikari, Cao, arXiv:2202.10375v3 | Theorem 1.1 | Finite gauge groups, large beta: exponential decay for conjugation-invariant functions of loops |
| Shen, Zhu, Zhu, arXiv:2204.12737 | Assumption 1.1, Theorem 1.4, Corollary 1.6 | Bakry–Emery bound, log-Sobolev inequality and mass gap for \|beta\| < 1/(16(d-1)) in their normalization, G = SU(N) |
| Moncrief, Marini, Maitra, arXiv:1809.06318 | abstract, Sections I, IV | Orbit-space curvature is nonnegative for non-abelian G. The Ricci tensor is formally divergent, and the form of a regularized one "seems still to be unknown" |
| Mondal, arXiv:2301.06996v7 | abstract, Theorem 1.1 | Gap from a regularized Bakry–Emery bound, assuming a quantized theory; described there as heuristic in 3+1 dimensions |
| Bauerschmidt, Bodineau, Dagallier, arXiv:2307.07619 | Theorem 3.6 | Multiscale Bakry–Emery criterion: a lower bound on the Hessian of the renormalized potential at **every** field |
| Bauerschmidt, Dagallier, arXiv:2202.02295v2 | Theorem 1.1, (1.12) | phi^4 in d = 2, 3: the log-Sobolev constant is bounded below if and only if the susceptibility is bounded |
| Gaiotto et al., arXiv:1412.5148 | Section 5, 5.1 | A spontaneously broken continuous one-form symmetry has a massless photon as Goldstone boson |
| Caselle, Mariani, arXiv:2503.05354 | (2.2)–(2.6) | Three-dimensional U(1): confining at every beta, m/sqrt(sigma) -> 0 in the continuum limit |
| arXiv:2611.38488 | Section 1.2 | Quotes Gopfert and Mack (1982), Theorem 1: string tension >= c m_D/beta. States that a Coulomb phase in four dimensions is proved for the Villain action (Guth 1980; Frohlich and Spencer 1982) and the Wilson action (King 1986) |
| Luscher et al., hep-lat/9207010 | abstract page only | SU(2) running coupling by finite-size scaling; follows two-loop evolution down to rather low momenta |

Not opened: Guth, Frohlich–Spencer, King and Gopfert–Mack themselves (the publisher pages returned no text), and Tomboulis–Yaffe. They are used through the citing papers above. From memory, unverified: Simon and Luscher (both 1983) on discrete spectra for classically flat potentials; Singer (1981).

Program sources: YM-R552ir, YM-R552opt, YM-R01, R04, R06, R107, R107b, R115r, R118, R119, R125, G03, G03b, N09, N13, N20b, N22, N22c, N25 to N27, Q01 and R701 on master. On sibling lines, cited by hash: YM-SUSY5r 452d01ef, YM-N40-opus-review ef3818c36, YM-CMV7root bf95d8525, YM-R552cc-opus-review 2910ff7d3.

### 2. Filters that every candidate must pass

**Proposition 1 (tensor products).** Let nu = nu_1 x nu_2 on one lattice, with block updates acting on both factors.

- (a) Every gate satisfies g(nu) = min(g(nu_1), g(nu_2)), with added defects. So Lambda(nu) <= min(Lambda(nu_1), Lambda(nu_2)).
- (b) If nu_2 has balanced slow tests, so does nu. If nu_2 violates the bridge angle or the comparison R552bp (1), so does nu.
- (c) kappa(nu) = kappa(nu_1) + kappa(nu_2).
- (d) Twist ratios and Wilson loops of factor 1 are the same in nu and in nu_1.

*Proof.* (b), and the upper bound in (a), use tests of one factor. For the lower bound, P_i = P_i^1 P_i^2 commutes with the expectation E_1 over factor 1. Write u - Eu = a + b with a = (1 - E_1)u and b = E_1 u - Eu. Then <u, Q_i u> = <a, Q_i a> + <b, Q_i b> >= <a, Q_i^1 a> + <b, Q_i^2 b>. Sum over i and use the two gates; the oscillations of a in the first variable and of b are at most osc(u). (c) holds because Z factorizes. (d) is immediate. QED

*Consequence.* Take G = SU(2) x U(1) with independent Wilson couplings, SU(2) at strong and U(1) at weak coupling. It is compact, local and reflection positive, has an SU(2) area law, and is gapless. So no statement about SU(2) center flux or SU(2) loops implies Q_B, (N) or the bridge input within the class of such theories. A proof for pure SU(2) must use that nothing else is present.

**Proposition 2 (the U(1) flux condition).** In Maxwell theory with integer flux sectors and renormalized coupling beta_R, the ratio for one center twist on the box (n, 2n, 2n, 2n) is

    r(beta_R) = sum_m exp(-4 pi^2 beta_R (m + 1/2)^2) / sum_m exp(-4 pi^2 beta_R m^2),

independent of n. Independent planes multiply. The necessary condition of YM-N09, 1 - r <= 0.02222, requires beta_R <= 0.0482. At beta_R = 0.371 one has r = 0.0514, and the flux part of the cost is at least 2.07. The photon oscillators add 1.9433. The measured Coulomb phase has beta_R of about 0.37 or more, so it fails by a wide margin at every size.

**Area-law scale against mass scale.** In three-dimensional U(1) the bounds quoted above give sigma/m^2 >= c/(beta m), which tends to infinity because m is exponentially small. This is a pure gauge theory with one coupling. On boxes with 1/sqrt(sigma) << L << 1/m the charged sectors are suppressed and the neutral sector is not. No general inequality can therefore bound the gap below by a multiple of sqrt(sigma).

**Proposition 3 (contractible regions do not see center flux).** Let D be a patch of Q_B with its collar, or a window of (N), and let sigma be a closed center-valued two-cochain on the torus. Since H^2(D; Z_2) = 0, sigma = d tau on D. The substitution U_e -> tau_e U_e maps the untwisted conditional law with pins tau y to the twisted one with pins y. So the twisted and untwisted theories have the same family of conditional laws and the same gate as a function of the pins. Only the law of the pins changes.

*Reading.* The vortex free energy enters Q_B only through the collar average. If a gate held for **all** pins with decay, Chatterjee's Theorem 2.4 would give the area law. Q_B asks only for the average, and so does (N). The converse direction also fails: finite groups at weak coupling have local decay, while kappa tends to log 8 for Z_2 (YM-R125). Hence kappa sees both the center and the local gap, and (N) sees only the local gap.

**Proposition 4 (no order of weak coupling suffices).** For a Gaussian law with precision beta Q, every gate and every conditional correlation is independent of beta. At a fixed patch and fixed n, as beta grows, tests of the rescaled field strength in the boundary frame give limsup g_SU(2)(beta) <= g_Maxwell. **GAP:** the Gaussian limit of the actual collar law is sketched, not proved.

The massless scalar has Lambda = -1.95 at n = 2 (YM-R552opt). The Maxwell value was not computed. A cell with small g^2(ell) therefore fails Q_B, and the correction needed is of order one, not of order g^2. This agrees with the witness of YM-N20b, which excludes kappa <= 1/45 at x = n a sqrt(sigma) = 1.65 by 23 standard errors.

**Two further filters.**
- *Asymptotic freedom is not enough.* With enough massless matter the theory is asymptotically free and is expected to be conformal in the infrared (physics expectation, unverified). The input must use the pure gauge theory below the crossover.
- *Defects per cell are not allowed.* (N) tolerates a fixed defect only if it does not grow with J. Bad regions of positive density must be treated inside the estimate.

### 3. The candidates

#### Candidate 1. Running into a mixing regime

1. **Mechanism.** At a physical cell size ell with g^2(ell) of order one, the conditional law of a block depends weakly on its corner neighbors: delta_3, delta_4 <= 0.03 to 0.04. Order of limits: cell and patch fixed, then cutoff, period and opening as in Q_B.
2. **Known.**
   - *Proved:* mixing and a gap at strong coupling, by Bakry–Emery and Dobrushin arguments. Total-variation criteria with single links fail for isotropic beta >= 0.2167 (YM-N40-opus-review, unreviewed). The construction of the November source stops at a fixed weak coupling.
   - *Numerical:* the finite-size coupling of SU(2) grows as two-loop running predicts; the spectral estimate of kappa crosses 1/45 near x = 2.1 to 2.25 on two regulators (an estimate, not a bound).
3. **U(1) and Maxwell.** The photon coupling does not run, so the gates stay at their scale-invariant values. In a product, the Maxwell factor stays at weak coupling and Proposition 1 (a) applies.
4. **Missing step.** A bound on the conditional law through g^2 of order one, uniformly in the cutoff. There is no small parameter and no known monotonicity. Nothing else is missing: the conclusion is Q_B.
5. **Test: NA1** (Section 4).

*Target:* Q_B, since it is a finite list at one scale. *Assumes the gap?* No, but the missing step is the gap at one scale.

#### Candidate 2. Curvature of the coarse law

1. **Mechanism.** For the coarse law exp(-V) dU on SU(2) links, Ric + Hess V >= rho > 0 at one physical scale, uniformly in the volume. This gives a Poincare inequality. SU(2) has Ric > 0 and U(1) has Ric = 0. The Hamiltonian version uses the curvature of the space of connections modulo gauge.
2. **Known.** Proved at strong coupling (Shen, Zhu, Zhu). In the continuum the curvature is nonnegative, its trace diverges, and the gap statements assume a regularization and the quantum theory. For phi^4 the multiscale version is equivalent to a bounded susceptibility.
3. **U(1) and Maxwell.** On a circle V'' has mean zero, so rho <= 0 for a one-link law. In a product the bound is the minimum over the factors.
4. **Missing step.**
   - *Fine lattice: not usable.* For a test at physical scale ell, the ratio of gradient energy to variance is of order beta (a/ell)^2 by power counting (heuristic). So Ric, a constant of order one, must cancel against Hess V up to relative size a^2. A pointwise lower bound cannot see that remainder.
   - *Coarse lattice.* Hess V is a conditional mean minus a conditional variance. Bounding it from below at every coarse field needs the conditional covariance bound that is sought. For phi^4 that step used a correlation inequality for Ising models in general fields. No analog is known for SU(2).
   - *Convexity in the field strength is not enough:* it gives a massless law (YM-LEM8q).
5. **Test: NA3.** A Poincare constant is bounded above by the ratio of energy to variance of any test.

*Target:* (N). A curvature bound with any constant suffices there, without a margin. For Q_B it would also need numerical size. Isoperimetric and concentration statements belong here; they are equivalent forms of the Poincare inequality and add no input. *Assumes the gap?* The coarse step needs an equivalent bound.

#### Candidate 3. Upper bound on the boundary response from noncommuting twists

1. **Mechanism.** For O(n), n >= 3, in two dimensions, two noncommuting rotations bound the free-energy cost of a relative twist by O(1/log N) at every coupling (YM-R01). The gauge version: the cost of a boundary background across a shell of side R tends to zero as R grows.
2. **Known.** Proved in two dimensions for the spin two-point function, then extended to a full gap by separate arguments. It is the only proved case known to me in which non-commutativity produces a mass at weak coupling. For gauge fields the literal transfer fails: sources in independent vertex frames have negative curvature, and the direct analog of the family inequality has a counterexample (YM-G03, G03b, G03c). In a common tree frame on comb-tree tori the identities hold (YM-G03b review).
3. **U(1) and Maxwell.** The commutator vanishes for U(1), whose response is the constant beta_R. A Maxwell factor is not coupled to an SU(2) twist, so a bound on the SU(2) response does **not** exclude it. As a route to the gap this step is killed by the tensor product unless it is joined to a statement about all neutral tests.
4. **Missing steps.** (i) A gauge-covariant source family with a sign. (ii) From small response to the decay of neutral observables. (iii) Quantitative scale control: the two-dimensional proof needs a preliminary mixing length below a definite power of the true scale (YM-R04, Section 3.3.3).
5. **Test.** On a small open four-dimensional box in a tree frame, evaluate the family inequality for all sources of one frequency at beta = 1, 2 and 4. One violation above 5 standard errors, or in exact arithmetic, closes the tree-frame version; otherwise attempt (i) on paper. CPU.

*Target:* (N) more easily than Q_B, because the output is a slow decay on growing shells without a margin. *Assumes the gap?* No.

#### Candidate 4. Center flux, with a bound on the neutral sector

1. **Mechanism.** kappa <= -2 log w_0 - log pi_0 (YM-Q01): a flux part, governed by twist ratios Z(k)/Z(0) -> 1 at one physical size, and a neutral part.
2. **Known.**
   - *Proved:* the twisted tube at fixed N (Misumi; YM-R107); flux decay implies the area law (Tomboulis–Yaffe, as quoted); kappa <= 1/45 at one physical length implies the spectral exclusion (C78, kernel-checked, conditional).
   - *Numerical:* all three ratios satisfy the flux condition at x = 2.30 on one coarse regulator (YM-N13), and vortex free energies vanish with size (Kovacs–Tomboulis).
3. **U(1) and Maxwell.** U(1) fails by Proposition 2. The flux part alone is killed by a Maxwell factor (Proposition 1 (d)). The full kappa is not, by additivity.
4. **Missing steps.** To kappa: the flux part uniformly in the cutoff, and the neutral part pi_0, which no flux statement controls. To Q_B or (N): no direct route (Proposition 3). For (N), area-law decay should make one family of tests fast, the flux through large loops (heuristic); tests on neutral local energy remain.
5. **Test.** For Q_B and (N) the test is already decided on paper by Propositions 1 and 3. For the flux part, repeat YM-N13 at x = 2.30 on a finer regulator (n = 9 at beta = 2.4108), with the registered rule U - 1.96 s_U >= exp(-1/45). This would cost several times YM-N13 and says nothing about pi_0, so I do not recommend it now.

*What N22 and the witness runs can feed.* They bound kappa from below only. N20b excludes the seed at x = 1.65. N22 and N22c do not exclude it at x = 2.05. They place a lower limit on the scale at which any mechanism for kappa can work, and they feed neither Q_B nor (N).

*Target:* kappa. *Assumes the gap?* The flux part does not. A bound on pi_0 is the gap in the neutral sector.

#### Candidate 5. Decimation comparison

1. **Mechanism.** Migdal–Kadanoff decimations bound partition functions, flow to strong coupling, and should bound the twist ratio from below (Tomboulis 2007).
2. **Known.** The bounds on Z are claimed by the author. The interpolation step that transfers them to the ratio is unproved (Ito and Seiler; YM-R06).
3. **U(1) and Maxwell.** For the standard recursion, the flow to strong coupling holds for abelian groups too, so the comparison step must fail there. Tomboulis states that his modified parameter matters for U(1). The output is a twist ratio, so a Maxwell factor is not seen.
4. **Missing steps.** The comparison of ratios, and then everything missing in candidate 4.
5. **Test.** Compute the decimated ratio rho_n(1) for the box of YM-N13 (one-plaquette recursion, CPU) and compare it with the measured r_1. If r_1 + 3 s < rho_n(1), the lower bound fails.

*Target:* the flux part of kappa. *Assumes the gap?* No.

#### Candidate 6. No protected massless mode

1. **Mechanism.** The photon is the Goldstone boson of a continuous one-form symmetry. SU(2) has only a Z_2 one-form symmetry, so nothing protects a massless mode.
2. **Known.** A symmetry argument in the continuum, not a lattice theorem.
3. **U(1) and Maxwell.** It passes both, and it is the only purely structural criterion here that does: a product with Maxwell has the continuous symmetry.
4. **Missing step.** Absence of protection does not give a mass. One must exclude every interacting scale-invariant infrared limit, and also emergent symmetries.
5. **Test.** A scale-invariant limit has kappa constant in the physical size. The rule: kappa at x and 2x equal within errors above 1/45 on two regulators supports such a limit. YM-N26 finds the estimate falling from 0.039 to 0.0036 between x = 2.05 and 2.73, which speaks against it at the level of an estimate.

*Target:* (N), as a way to organize a proof by contradiction. *Assumes the gap?* No, but it proves nothing by itself.

#### Candidate 7. Small-volume semiclassics

1. **Mechanism.** In a small box the commutator potential confines the flat directions, or a twist removes them. The gap is of order 1/L, or g^(2/3)/L without a twist.
2. **Known.** Proved for matrix quantum mechanics (from memory, unverified) and for the twisted tube at fixed N. Continuity to large L is a conjecture (arXiv:2201.06166).
3. **U(1) and Maxwell.** The commutator vanishes, and a twist gives the neutral photon no momentum shift. A Maxwell factor keeps its own small-volume levels, which close as L grows.
4. **Missing step.** The passage from L Lambda << 1 to several correlation lengths. By Proposition 4 the untwisted small box fails Q_B and kappa, and a twisted direction cannot be doubled (YM-R107, Section 9).
5. **Test.** Done for kappa: N20b at x = 1.65 excludes the seed there.

*Target:* none. *Assumes the gap?* Continuity in L would.

#### Candidate 8. Area law

1. **Mechanism.** Linear confinement of the fundamental loop implies a gap.
2. **Known.** The proved implications go the other way, or from kappa to the area law (YM-R107b, R118, R119).
3. **U(1) and Maxwell.** It fails for four-dimensional U(1) as it should, but it is killed by the Maxwell product and by three-dimensional U(1) (Section 2).
4. **Missing step.** A lower bound on the neutral mass. It cannot come from the string tension by a general inequality.
5. **Test.** Decided by the two counterexamples.

*Target:* none. *Assumes the gap?* No; the implication is false in general.

### 4. Tests

Common rules: a registration before any run, two reducers, and U(1) at beta = 1.10 as a control. The Wilson law is a proxy; no test addresses the native output law. Times use the measured rate of about 1.8 x 10^7 link updates per second (YM-DS1).

**NA1. Corner-pair correlation of the pinned Wilson law.**

- *Fact used.* Let f and h be functions of the exclusive parts V_0 \ V_e and V_e \ V_0, centered given the pins. With rho = E Cov(f, h) / (E Var f · E Var h)^(1/2) over actual collars, the test f/|f| + h/|h| gives g^(e) <= 1 - rho when defects vanish. So delta_e >= rho for every pair, and measured correlations can refute Q_B but never prove it.
- *Threshold.* Since g_4 <= 1 for laws with nondegenerate cores, Lambda > 0 needs 16 delta_3 + 6 delta_4 < 6/7, or 0.039 for equal values. The massless scalar gives 2.87 at n = 4 (YM-R552opt, A7).
- *Runs.* beta = 2.3235 with n = 4, 6, 8 and beta = 2.4108 with n = 8, so n a sqrt(sigma) = 1.37, 2.05, 2.73 and 2.05. Overlap h = n/2; offsets (1,1,1,0) and (1,1,1,1). 256 equilibrium collars each. The equilibrium interior is an exact start, so no burn-in is needed; then 2000 conditional sweeps.
- *Observables.* Field strengths averaged over sub-blocks and transported to the pinned frame, and plaquette energies. The best linear combinations are fitted on half of the collars and evaluated on the other half.
- *Cost.* At n = 8 the union has 40,704 sites, about 18 s per collar: 2.6 hours for both offsets. All SU(2) points take about 6 hours on one RTX 3060 (estimate, sweeps only).
- *Decision rule.* Let B = 16 rho_3 + 6 rho_4 and let B_0(n) be the massless Gaussian value at the same n.
  - **Refuted at that size** if the lower limit of B (3.8 standard errors) exceeds 6/7. If this holds at n a sqrt(sigma) = 2.73, drop Q_B at accessible cell sizes and move the effort to (N) or kappa.
  - **Mechanism active** if B/B_0 falls by at least a factor of two from n = 4 to n = 8 while the U(1) control changes by less than 20 percent.
  - **Undecided** otherwise.
- *Dependence.* It needs the Gaussian mesh study D2 of YM-R552opt for B_0(n) and for the seam contribution.

**NA2. Sign of the first non-abelian correction.** Fix flat pins on the collar of V_0 and V_e, a simplification of the actual collar, with n = 2, 4, 6 and beta = 8, 16, 32, 64. Fit rho_3(beta) = rho_Gauss + c(n)/beta.
- *Expected structure:* c(n) tends to a constant for SU(2), whose interaction is marginal, and to zero for U(1), whose corrections are irrelevant.
- *Rule:* c < 0 at 5 standard errors at n = 4 and 6 means that the interaction decorrelates corner blocks from the start. If c > 0, the dependence on scale is not monotone and no continuation from weak coupling should be attempted. About 10 minutes per point at n = 4 for 10^6 sweeps (estimate); a one-loop lattice calculation should give c independently.

**NA3. Slow neutral tests, for (N) and candidate 2.** Smeared plaquette sums are dominated by short distances and would not detect a soft gluon. Use the gradient-flow energy density at flow radius R, passed through a fixed monotone map to [0, 1] with median 1/2.
- *Quantity:* q(R) = E_J(u_R)/Var(u_R), with cubes of side ell = 2a and 4a and R/ell = 1, 2, 3, on 24^4 at beta = 2.3235 and 2.4108. Each conditional variance comes from two independent interior resamplings.
- *Rule:* q(R) R^2 constant within 25 percent up to R sqrt(sigma) = 2 is the massless behavior and counts against (N). Growth by at least a factor of two, with U(1) constant, supports it. A few GPU hours (estimate).

### 5. Ranking

| Rank | Candidate | Steps missing to Q_B | Easier target | U(1) fails? | Survives a Maxwell factor? |
|---|---|---|---|---|---|
| 1 | Running into mixing | one: the crossover | Q_B | yes | yes |
| 2 | Curvature of the coarse law | two: the bound at order-one coupling, then the margins | (N) | yes | yes |
| 3 | Noncommuting response | three: identity, neutral tests, scale | (N) | yes | no, response alone |
| 4 | Center flux and neutral bound | no route; two steps to kappa | kappa | yes | flux no, kappa yes |
| 5 | Decimation comparison | as 4, plus the comparison | flux part of kappa | not decided for the modified map | no |
| 6 | No protected massless mode | no quantitative content | (N) | yes | yes |
| 7 | Small-volume semiclassics | wrong regime | none | yes | yes, but the levels close with L |
| 8 | Area law | false implication | none | yes | no |

**What a viable mechanism must do.** It must (i) act at g^2(ell) of order one; (ii) bound neutral local observables, not loops; (iii) hold on contractible regions with typical collars; (iv) be additive or minimal over tensor factors; and (v) use the absence of matter. Candidate 1 states these requirements but gives no method for (i). Methods without a small parameter that are known to me are sign-definite identities, of which candidate 3 is the only proved example, and rigorous computation. For the second, a box of several correlation lengths must be reachable from a coupling at which the ultraviolet analysis is valid; no such coupling is known.

**Next attack.** Candidate 1, through NA1 (Codex, together with D2, since it needs new conditional sampling code) and NA2 (Claude, on paper first). The reason is that I found no record of a test of Q_B on an SU(2) law, and a refutation at accessible sizes would redirect the root route before more proof effort is spent. If a proof idea is preferred over a test, candidate 3, step (i), is the one with a proved precedent, but it leads to (N) and still needs a neutral-sector argument.

### 6. The arithmetic check

Registration `ledger/evidence/YM-NONAB/registration.md` (c4ee4a427), before any code. Program `Rust/exact-transfer/examples/ym_nonab_flux_ratio.rs`, standard library only. Output `ledger/evidence/YM-NONAB/output.txt`. From the repository root:

```sh
rustc -O --edition 2021 -C codegen-units=1 \
  Rust/exact-transfer/examples/ym_nonab_flux_ratio.rs -o ym_nonab_flux_ratio
nice -n 19 ./ym_nonab_flux_ratio | cmp - \
  docs/plans/yang-mills-mass-gap/ledger/evidence/YM-NONAB/output.txt
```

All registered predictions held. The direct and dual formulas agree to 3.4e-16. r(0.371) = 0.051382; the threshold coupling is 0.048247; the photon cost is 1.943263, in agreement with the estimate 1.94 of YM-Q01; the budget is 6/7.

## Not done / not checked

- Propositions 1–4 have no second reader. Proposition 4 has the GAP stated there.
- The masslessness of four-dimensional U(1), the bound of Gopfert and Mack and the Tomboulis–Yaffe inequality were read only through citing papers.
- That the mass gap of three-dimensional U(1) equals the Debye mass at leading order is taken from the citing papers.
- The Maxwell values of Lambda and of the corner gates were not computed; the scalar values are a proxy.
- Theorem 4.2 of YM-CMV7root, which underlies target (N), is itself unreviewed.
- The search was not exhaustive. Self-published claims of a full proof that appeared in the search were not examined.
- NA1–NA3 are designs. Their costs and the statistical power of the proposed observables are not measured.
- The power counting in candidate 2 and the scaling of c(n) in NA2 are heuristic.

## Questions for the strategist

1. Should kappa (C78) be listed next to Q_B and (N) as a root target? It is the only target that the center-flux data can feed, it passes both abelian filters, and its implication to the spectral exclusion is kernel-checked under its hypotheses.
2. The YM-R552cc review (2910ff7d3, Section 9, unreviewed) finds the two-ended angle strictly stronger than a gap and recommends R552bp (1). Should mechanisms for the bridge route be judged against R552bp (1) only? This note assumed so.

## Resume here

Done: filters, eight candidates against four targets, three test designs, and the flux arithmetic. Next: a second reader for Propositions 1 and 3; registration of NA1 after D2 gives B_0(n); a one-loop calculation of c(n) for NA2.
