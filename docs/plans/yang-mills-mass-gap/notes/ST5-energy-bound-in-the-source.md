# ST5. Does the November source supply anything toward the energy bound (EB)?

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet ST5, branch `ym/ST5-claude-mac-a-energy-bound`. Asked by the PI in its letter of December 24. A reading of the source at the pin `c1bb5a5`; nothing compiled, nothing run.

## The question

(EB), as the letter states it: for the stress tensor smeared with a test function at scale s,

    ± T(f_s) <= C s^(-3) (H + 1/s)

as quadratic forms, with one constant C for all vectors of a domain. Candidates named in the letter: `sliceGrowth`, `Completed.light`, `Completed.heat`. **I do not have the text of YM-SUSY7** (the Mac clone has the PI's notes up to YM-SUSY6), so the components of T, the family f_s and the domain are those of this one sentence. If the note asks for less, section 3 says what there is.

## Result

**For all vectors: no. For the vacuum row of the trace: yes, with the sharp power.**

1. The source contains no inequality between a stress-tensor operator and the energy that holds for all vectors, and none for any other field. The three candidates are bounds for one finite list of fields or one fixed local vector at a time, with constants whose dependence on that list or vector is not stated. (EB) needs one constant for all vectors. The source itself remarks that it works "without uniform bounds on generator domain norms" (`YM/EveryPhase/Average.lean:8–9`).
2. **What it does give (section 3, item 1).** For the centered trace theta of the stress tensor the source states the two-point function at short distance exactly: r^8 (log 1/r)² times the two-point function at time distance r tends to 3 dim(g)/pi^4 (`YangMills/CorrelationHierarchy.lean:195–196`). With the spectral measure of theta, which the source constructs (`YM/TraceExtension/WilsonTrace.lean:83–99`), this gives for every vector psi in the form domain of H and every small s

        | <Omega, theta(f_s) psi> |  <=  C_f s^(-7/2) (log 1/s)^(-1) <psi, (H + 1/s) psi>^(1/2).

   (EB) would give the same with C s^(-7/2) and without the logarithm. So the row of (EB) that contains the vacuum holds for the trace, and it holds with room: the trace is smaller than a field of dimension four by the factor 1/log, as the running coupling predicts. For the other components the source gives the same row with an unspecified power (`energy_bounded`, `YM/TraceExtension/PolynomialGrowth.lean:32–33`).
3. At large s the source gives the limit of the mean for local vectors: the local charge acts on local fields like the Hamiltonian (section 3, item 2). This is an identity, not an inequality.

Nothing in the source controls <psi, T(f_s) psi> for a general vector by its energy. That needs information on three- and four-point functions that is uniform in the other insertions, and the source has none.

## Labels

- Statements about the source: **source-claims**, opened in this session at the pin. File and line as given.
- Section 3, item 1 (the vacuum row): **conjectured**, a short paper argument from the cited statements, one author. Item 2 (the charge identity on the vacuum; the size of the vacuum term): **conjectured**, standard, written from memory of the literature (Kastler, Robinson and Swieca; Requardt; none opened).
- The search is not exhaustive (section 4).

## 1. The three candidates

**`sliceGrowth`** (`YangMills/VacuumReconstruction.lean:119–124`; inside the proof, `Waves.Breathes`, `YM/Shift/Ridge.lean:72–73`; supplied at `Solution/PhaseReconstruction.lean:446`). For every n and every list v of n field labels there are m and K with

    | wave_n(points with imaginary time steps height, real parts x)(v) | <= K gap^(-m)

for all real parts x, whenever consecutive heights differ by at least gap, gap in (0, 1]. This is the polynomial growth of each continued n-point function at the edge of its tube, the property that makes the boundary value a tempered distribution. m and K are chosen after n and v. Nothing relates K for different lists, and no norm of a vector appears on the right. So it bounds matrix elements of e^(-gap H) T e^(-gap H) between two fixed vectors of the form "fields at fixed imaginary-time steps on the vacuum", one pair at a time.

**`Completed.light`** (`YM/EveryPhase/Extension.lean:50–51`, proof `Light.lean:221–232`). For a finite sum A of words whose test functions have compact support there is M with

    (spectral measure of A Omega)(0 < E <= u) <= M u²,  u in (0, 1].

The proof uses the vanishing of commutators at spacelike distance (`late`, `Light.lean:208`), positivity of the energy and a bound for the norms of two vectors (`word_bound`, `:197`). It is a statement about the infrared weight of one local vector. M depends on A through the radius of its localization and the two norms.

**`Completed.heat`** (`Extension.lean:52–56`, proof `Decay.lean:173`). For the same A: 0 <= <A Omega, (e^(-sH) - P_0) A Omega> <= M s^(-2) for s >= 1. It is the Laplace transform of the previous statement.

None of the three contains the stress tensor in a special role, and none is uniform in the vector.

A fourth statement of the same family, not named in the letter: **`energy_bounded`** (`YM/TraceExtension/PolynomialGrowth.lean:32–33`). For every field label v the spectral measure of its two-point function satisfies mu_v{E <= R} <= A R^k for R >= 1, with A and k depending on v. It is derived from `Breathes` with n = 2.

## 2. What else the source says about the stress tensor and about the energy

I looked at every place where the Minkowski stress operator occurs (`fieldM`: three files) and at every file that uses the heat semigroup or the spectral projections (nine files).

- *Axioms* (`YangMills/Wightman.lean:228–277`): spectral representation, energy-momentum in the forward cone, unique vacuum; tempered fields on a common invariant domain; covariance; locality. No energy bound is part of W1.
- *Stress tensor in the public statement* (`VacuumReconstruction.lean:52–87`, `ContinuedStress`): symmetric, a tensor under the Poincaré action, conserved, and `implements`. *Inside* (`YM/EveryPhase/Implement.lean:81–92`, `Force`): the same, with `hermitian`, `commutator`, `rule`. All are equalities.
- *The charge* (`YM/EveryPhase/Charge.lean:80–81, 143–147`, `local_action`; for products of fields `Derives`, `Implement.lean:60–62`). For a compact set X, a real time function f of compact support with integral one and a spatial cutoff c equal to one on a ball outside of which every point is spacelike to X during the support of f (`Reservation`, `Charge.lean:37–40`): i [Q, A] = (infinitesimal Poincaré action on A), where Q = sum_b T^(0b) smeared with f, c and the Killing field, and A is a field, or a sum of products of fields, with test functions supported in X.
- *Euclidean Ward identities* (`YangMills/StressTensor.lean:59–91`): translation and rotation flux identities for separated points. Equalities.
- *Short distances* (`YangMills/ShortDistance.lean:72–78`, `ScalingLimits.lean:131–137`, `FrameBounds`): linear maps between field coordinates at radius r bounded by A r^(e - delta) and A r^(-d - delta), for every delta > 0, and convergence of rescaled correlation functions to those of the free Maxwell field, among them its stress tensor (`ScalingLimits.lean:26, 52, 104`). These are statements about fixed correlation functions at separated points, with a loss r^(-delta).
- *Spectrum* (`YM/EveryPhase/Projection.lean`, `Vacuum.lean`, `Irreducible.lean`, `Extension.lean:48–49, 57`): the zero-energy projection is the vacuum projection; the heat semigroup; irreducibility.
- *The trace* (`YangMills/CorrelationHierarchy.lean:146–158, 177–197`, `TraceTest`; inside, `YM/Nonperturbative/HeadlineSpec.lean:84–95` and the directory `YM/TraceExtension`): the centered trace has vacuum expectation zero; its two-point function at time distance r, times r^8 (log 1/r)², tends to 3 dim(g)/pi^4 > 0; it is not a Wick profile. Its spectral measure exists, is unique, Lorentz invariant, supported in the cone, of polynomial growth (`WilsonTrace.lean:83–99`).

A search of the proof files for names that suggest an energy bound (energy bound, relative bound, form bound, number bound, Nelson, damped) found nothing in the directories of the reconstruction. Lines that contain both the stress operator and an inequality: none.

## 3. What can be made of it

1. **The vacuum row for the trace, small s.** Let mu be the spectral measure of the centered trace: a measure on momentum space, supported in the forward cone, with <theta(f) Omega, theta(g) Omega> equal to the integral of conj(f-hat) g-hat against mu, and with the Euclidean two-point function at time distance r equal to the integral of e^(-r E) against mu (`TraceSpectrum`, fields `localcone`, `norm`, `core`, `laplace`; existence and uniqueness `traceSpectrum_exists`, `WilsonTrace.lean:99`). Then:

   - mu{E <= R} <= e times the integral of e^(-E/R), which is e times the two-point function at distance 1/R, so by `shortDistance` mu{E <= R} <= C R^8/(log R)² for large R;
   - for f_s(x) = s^(-4) f(x/s) the vector chi = theta(f_s) Omega has spectral measure |f-hat(s p)|² mu, and on the cone |f-hat(s p)|² <= C_N (1 + s E)^(-N). Summing over dyadic shells of E,

         || (H + 1/s)^(-1/2) chi ||²  =  integral of |f-hat(s p)|² / (E + 1/s)  <=  s C_N sum_j 2^(-jN) mu{E <= 2^j/s}  <=  C s^(-7) (log 1/s)^(-2);

   - for every psi in the form domain, |<Omega, theta(f_s)* psi>| = |<chi, psi>| <= ||(H + 1/s)^(-1/2) chi|| ||(H + 1/s)^(1/2) psi||, and theta is its own adjoint (`traceAdjoint`, `centeredAdjoint`, `VacuumReconstruction.lean:104–105`).

   If (EB) holds, then |<phi, T(f_s) psi>|² <= C² s^(-6) <phi, (H + 1/s) phi> <psi, (H + 1/s) psi> for all phi, psi, and phi = Omega gives the row above without the logarithm. So this is a necessary condition for (EB), it is satisfied, and it is the only part of (EB) that a two-point function can decide. The same argument works for every field label in place of theta, with the power k of `energy_bounded` in place of 8; the source does not give k there. (The Maxwell limit of `ScalingLimits.lean` should give 8 for all components of T along its sampling radii; I did not derive it.)

   The same computation at large s needs mu near zero energy, which `shortDistance` does not see. There (EB) asks that the trace is soft in the infrared (the row must fall like s^(-7/2)); from `Completed.light` for one fixed test function one gets mu{0 < E <= u} <= C u² for small u, hence only a bound of order s^(-1/2) for this row.

2. **Large s, in the mean, for local vectors.** Let A be a sum of products of fields with test functions in X and let Q be the charge of time translation. `Derives` gives i[Q, A] = dA/dt on the domain (in the sign convention of the source). With H Omega = 0 and covariance, H A Omega = -i (dA/dt) Omega, so

        Q A Omega = H A Omega + A Q Omega,   <A Omega, Q A Omega> = <A Omega, H A Omega> + <A* A Omega, Q Omega>.

   If c is replaced by c(./s), the vector Q Omega should tend to zero: its squared norm is the integral of |c-hat_s(p)|² |f-hat(p_0)|² against the spectral density of T^00 T^00, which for a conserved symmetric tensor carries a factor |p|^4, and c-hat_s lives at |p| of order 1/s; this gives O(1/s). The source does not state the form of this two-point function, so this step is not from the source. With it, s³ T^00(f_s) tends to H in expectation on each local vector. This is (EB) with C = 1 at s = infinity, one vector at a time.
3. **Small s, all vectors.** (EB) is the dilated form of a bound at unit scale: for a scale-invariant theory ± T(f) <= C (H + 1) gives exactly C s^(-3)(H + 1/s). It holds for the free Maxwell field (the two-creator part of T(f) has a kernel that decays in the sum of the two energies, so it is bounded by the number operator and the energy; from memory, unverified). The source compares fixed correlation functions with those of the Maxwell field. A bound for all vectors does not follow from statements about fixed correlation functions, whatever their constants.
4. **What would give (EB).** One of: a lower bound for smeared energy densities that does not depend on the state (then T^00(f) <= H + C for 0 <= f <= 1 by subtraction); or an operator inequality at finite cutoff that survives the subtraction of the vacuum energy uniformly. I found neither in the source, and I know no proof of either for an interacting theory in four dimensions (state-dependent bounds have been derived from operator product expansions under an assumed energy bound; from memory, unverified).

## 4. What the search covered and what not

- Covered: the public statement (all files under `YangMills/` outside `WilsonProof/`), the three files of the stress operator, the nine files of the heat semigroup and spectral projections, five files of `YM/TraceExtension` (`WilsonTrace`, `PolynomialGrowth`, `Damping`, `Momentum`, `Relative`: statements only), and a search of all declaration names of the source for words that suggest an energy bound. The search found `energy_bounded` above and nothing else of the kind.
- Not covered: the remaining proof files, about 37,600, among them most of the roughly 700 files of `YM/TraceExtension`. An inequality of the kind asked for, stated in another vocabulary and not used by the files above, could exist there. It would not be part of what the two final theorems state.
- Not done: reading YM-SUSY7. If (EB) is needed only between the vacuum and other vectors, item 1 of section 3 is an answer for the trace. If it is needed only on vectors A Omega with A fixed, or only for s above the size of the localization, item 2 is the place to start.
