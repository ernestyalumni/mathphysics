# YM-R110y. Three checks in the November source for the one-cube route with a disconnected group

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026 (UTC). Packet YM-R110y, branch `ym/YM-R110y-claude-mac-a-group-route-checks`, on top of YM-R110w. Reading only. Asked for by `claude-mac-b`, whose note on the route is YM-R110x (not yet written when this was done; I worked from its messages).

**The route, as told to me.** Replace SU(2) by a closed subgroup G'' of U(288) with identity component SU(2)^36 and an abelian component group of order 576, in which every element outside the identity component has trace 0. On one periodic cube the sectors of the component field with flat components reproduce partition functions of SU(2) on covering tori with center twists, so a ratio of such partition functions becomes a ratio of probabilities in one theory, and scalar and coupling cancel. The Lie algebra su(2)^36 is not simple. I was asked to try to break three statements about the source.

## Result

1. **The block kernel and the component field: confirmed, and no choice found that could break it.** If the component field of the fine configuration is flat on the two patches of a coarse bond, then for every choice of tags the predicted coarse link has the component of the straight transport, so only the noise can change it. For the branch that minimizes, the source's own lemmas give this pointwise and without the counting argument of `claude-mac-b`. Two additions: the probability that the noise changes the component of a link is not about exp(-beta penalty); it is 575 (b/(2 I_1(b)))^36 times that of staying, b = beta penalty/36, which is above one for b < 1.2 and carries a factor of about 10^6 b^54 for large b. And the sum over the levels needs penalty times the slope of the coupling above 4.
2. **Indirect uses of simplicity or connectedness: none found in what the existence proof can reach.** The source does assume a connected group, in 20 files, but all of them are reachable from the proof of `perturbativeMatching` only. The ideal clause of `Simple` is taken apart in one place in the whole source, and the lists of uses of `Simple.ideals` and `invariant_scalar` agree with those of `claude-mac-b` (10 and 10).
3. **The minimal period: the list of `claude-mac-b` is complete, and the one place that raises it has no caller.** The nine constructions of `minLength` in the source are in its eight files. `Over.clear` raises it by a number obtained from compactness, with no bound in terms of the bar; it is used only by `Package.receive`, which is used only by `IterationRecipe.issue`, which is used nowhere. Their files are on an import path from the existence proof all the same.

Nothing here says that the route works. It says that these three points do not stop it.

## Labels

- Statements about the source: **source-claims**, files opened in this session in the public repository at the pin `c1bb5a5566b2bad9d593980d470439f815895317`, `lean/YM/` unless a path starts with `lean/`. Nothing compiled.
- "Reachable" means: in the transitive closure of the `import` lines (computed from the first 6,000 bytes of each of the 37,657 files; Mathlib imports dropped). An import is necessary for a use and does not prove one. The script and its output are `ledger/evidence/YM-R110y/import_graph.py` and `import_graph.txt`; the script needs only a fetch of the public repository at the pin and runs in 15 seconds.
- "Used nowhere", "only place": by text search over all files, with the patterns named below. A use through a name I did not think of would escape it.
- The arguments of section 1 are paper arguments of mine (conjectured, no second reader). They use two facts about G'' that I took from `claude-mac-b` and did not check: trace 0 off the identity component, and an abelian component group.

## 1. The block kernel and the component field

### 1.1 What the kernel chooses (`RG/Patch.lean`, `RG/Block.lean`)

For a coarse site the fine configuration is expanded on the cover around its fine site, and a *frame* h on the points of a patch is chosen (`Patch.lean:147–149`):

- on the branch `usesMin` (all chords of `via` in the axial gauge from the center below `frame_cut`, `:103–104`): the minimizer of `score` among frames with h(center) = 1 (`:108–123`);
- otherwise h(x) = axial(center)⁻¹ axial(x) for a tag (a point and an order of the axes), `axial` being the transport from the tag point along a fixed route (`:96–97`).

For a coarse bond the *connector* at a patch point p is frame(first site)(p) times the straight transport over L fine links times frame(second site)(p)⁻¹ (`Block.lean:34–37`). The prediction is the minimizer `best` of the weighted mean price of Y(p) u⁻¹ if that mean is below `predictor_cut`, and otherwise Y at the tag point (`Patch.lean:153–169`, `Block.lean:39–40`). The coarse link V has the density exp(-beta penalty price(V Q⁻¹)) around the prediction Q (`Block.lean:48, 63–64`). Tags only carry probabilities (`:44–46`).

The only normalizations are h(center) = 1, in both branches. A constant left factor c on a frame changes `via` by conjugation and the prediction by a gauge transformation of the coarse field; nothing else in the two files depends on it.

### 1.2 Components, with a flat component field

Let Gamma be the component group and psi a potential of the component field on the cover of the union of the two patches (it exists if all plaquettes there lie in the identity component; the patch does not wrap, `RG/History.lean:101`). The transport from x to y has component psi(x)⁻¹ psi(y).

- *Axial branch.* The component of h(x) is psi(center)⁻¹ psi(x) for every tag.
- *Minimizing branch.* In the gauge of the axial frame a, the frame h a⁻¹ solves the problem of `Branch/Synchronize.lean` with data within d of 1 in Frobenius norm, d = min(delta/4, 1/4) (`Branch/Uniform.lean:20–35`, `Synchronize.lean:232–238`). After a constant left factor that makes 1 the nearest group element to the centroid (`:266–272`), every value of a solving frame is the nearest group element to a matrix within 3d of 1 (`self_consistent`, `:100`; `closeness`, `:172–173`). So every value is within 6d <= 3/2 of 1 in Frobenius norm. An element with trace 0 has Frobenius distance sqrt(2 · 288) = 24 from 1 (`Gauge/MatrixGroup.lean:116–121`). Hence all values lie in the identity component, and with h(center) = 1 the component of h(x) is again psi(center)⁻¹ psi(x). This replaces the counting argument ("all but a fraction cut²/2 of the points have one component, and moving the rest lowers the score"); I checked that argument too and it is right for cut up to about .3. The cut of the source is far below: `frame_cut` <= d/sqrt(288) <= .015 (`Uniform.lean:21`, `Gauge/Colors.lean:46`).
- *Connector.* Its component is psi(c)⁻¹ psi(c + p) · psi(c + p)⁻¹ psi(c' + p) · (psi(c')⁻¹ psi(c' + p))⁻¹ = psi(c)⁻¹ psi(c'), with c, c' the fine sites of the two coarse sites: the same for every p and every tag. Here Gamma abelian is used.
- *Prediction.* `best` is the nearest group element to the weighted mean of the Y(p) (`Branch/Center.lean:95–100`), and on `usesBest` the weighted mean square distance of the Y(p) from it is below r², r the radius of the tube around the group in which the nearest point is unique. Two components of G'' are 24 apart, so r <= 12, and `best` lies in the component of the Y(p). Otherwise the prediction is one of the Y(p).

So the prediction has component psi(c)⁻¹ psi(c') on every bond: the coarse component field before the noise is the fine one read along coarse paths, flat with the same holonomies around the torus.

Uniqueness of the two minimizers on their branches is not an extra obligation for G'': `frame_unique` and `predictor_unique` are proved for every `Gauge` without a hypothesis on the group (`Uniform.lean:18, 58`), and a `Gauge` is any closed subgroup of a unitary group (`MatrixGroup.lean:26–30`). Their radii depend on the group.

### 1.3 The probability of a change by the noise

With probability Haar on G'' the identity component has mass 1/576 and price(u) = (1/36) sum over the copies of (1 - tr u_i/2) there; on the other 575 components the price is 1. So with b = beta penalty/36

    weight of all other components / weight of the identity component = 575 ( b / (2 I_1(b)) )^36.

| b | .5 | 1.0 | 1.2 | 1.5 | 2 | 3 | 5 | 10 |
|---|---|---|---|---|---|---|---|---|
| ratio | 190 | 7.0 | 1.06 | .036 | 3.2e-5 | 4.1e-13 | 1.5e-33 | 3.7e-96 |
| exp(-36 b) | 1.5e-8 | 2.3e-16 | 1.7e-19 | 3.5e-24 | 5.4e-32 | 1.2e-47 | 6.7e-79 | 4.5e-157 |

For large b the ratio is 575 (1.2533 b^(3/2) e^(-b))^36, about 1.8e6 b^54 exp(-beta penalty). The reason is the small volume of the Gaussian in the 108 dimensions of the identity component. Two consequences for the route: the statement needs beta penalty above about 60 to make a change unlikely at all; and the expected number of changes at a level is the number of coarse links times this ratio, which decays with the level only if penalty times the slope of beta in log(1/a) exceeds 4 (up to the power of the logarithm). The penalty is a free positive constant: the constructions are stated for every positive value, also in files that the existence proof can reach (`Extension/UV/Canon/Actual.lean:29`, `canonical_and_final (g : G.Simple) (b : ℝ) (hb : 0 < b) : ∃ X : UVBuild G, X.tower.a.clock.kernel.penalty = b ∧ ...`; likewise `Extension/UV/Build.lean:95, 133, 137` and `Extension/UV/Initial.lean:26`; lines seen in the search output). So the condition can be met by the choice of the penalty; for G'' the slope is 36 times that of SU(2), about 13.4, and a penalty above .3 suffices.

### 1.4 What I looked for and did not find

A choice that depends on a representative of a coset, on an order of the group elements, or on a normalization other than h(center) = 1; a place where the frame of the neighbor is read at another point than p; a use of `selected` off `usesMin` or of `best` off `usesBest`. None.

## 2. Indirect uses of simplicity and of connectedness

**The definition.** `Simple` is: there are two elements of the Lie algebra that do not commute, and every subspace of the Lie algebra that is stable under brackets with it is zero or everything (`Gauge/Lie.lean:178–182`). The Lie algebra is the set of generators of one-parameter subgroups, and the file says "Applies also to disconnected G" (`:11–12`); `Gauge/Chart.lean:7, 13` says "No connectedness assumption" and "No global log claims!".

**Where the hypothesis is taken apart.** 14,001 lines in about 10,100 files mention a hypothesis of this type. A scan of every declaration that binds one, for `.1`, `.2`, `.left`, `.right`, `obtain`, `rcases`, `cases`, `match` on it, leaves after reading the hits:

- the ideal clause (`.2`): only `Gauge/Casimir.lean:38`, inside `Simple.ideals`;
- the first clause (`.1`): `Gauge/Casimir.lean:23` (`Simple.nonabelian`), `FullVolume/Scalar.lean:26`, `Extra/MULTISOURCE_TRAJECTORIES/Collision.lean:39`, `FullVolume/Rank/Brunch.lean:78`.

A statement of the shape "I = ⊥ ∨ I = ..." occurs in three files only, all definitions (`Gauge/Casimir.lean:31`, `Gauge/Lie.lean:182`, `lean/YangMills/Geometry.lean:45`). So simplicity enters through `Simple.ideals` and what is built on it.

**Uses of `Simple.ideals`** (10): `Gauge/Casimir.lean:118`, `MS/Color/Only.lean:33`, `Next/MAXWELL/Simple.lean:47`, `Next/STATIONARY/Joint/OnShell.lean:85, 99`, `Push/FINITE_DETECTION/NoLinear.lean:35`, `Push/LOOP_COEFFICIENT/Color.lean:37`, `Push/STRESS_FLUX/Color.lean:42`, `UVNext/FREE_STRESS_CERTIFICATE/Color.lean:42`, `lean/YangMills/WilsonProof/NativeSupport/YM/Extra/WEAK_SCALING_ACTLAW/Color.lean:22`. **Uses of `invariant_scalar`** (10): `Gauge/Casimir.lean:142`, `MS/Color/Triple.lean:82`, `Next/MAXWELL/Simple.lean:73`, `Next/STATIONARY/Films/LeadingRay.lean:408`, `Push/LOOP_COEFFICIENT/Color.lean:76`, `Push/STRESS_FLUX/Color.lean:75`, `RG08/Rudder/Loop/Console.lean:60`, `RegulatorIR/Pupil/Earned.lean:50`, `UVNext/FREE_STRESS_CERTIFICATE/Color.lean:90`, the same `WEAK_SCALING_ACTLAW/Color.lean:59`. Not reachable from the existence proof: `MS/Color/Only`, `MS/Color/Triple`, `RegulatorIR/Pupil/Earned`. I did not check in each use that invariance under the whole group is at hand; `claude-mac-b` reports that it is.

**Connectedness.** 21 files carry a connected-space instance hypothesis. One is a lemma about an arbitrary space (`Shift/Swap.lean:101`). The other 20 assume `[PreconnectedSpace G.El]`: `Integration/WilsonSurveyedColor*` (14 files) and `Integration/WilsonPositionScaleLaw*` (6 files). The root is `WilsonSurveyedColorNormalizers.lean:4–15`: "On a connected compact simple color group a Cartan-form isometry normalizes its adjoint action", proved by showing that a subgroup is open and closed. No file provides such an instance. All 20 are reachable from the proof of `perturbativeMatching` (`lean/Comparators/Matching/Solution.lean:10`) and **none from the proof of `YangMills.jointExistence`** (`lean/Comparators/Existence/Solution.lean:27`), which reaches 9,998 of the 37,657 files. The public statements carry no connectedness hypothesis (`lean/YangMills/Geometry.lean:25–45`); how the matching proof discharges it I did not trace.

**Not found by search:** a statement that every group element is an exponential, a use of the rank, of a root system or of a classification. Patterns: `ConnectedSpace|IsConnected|IsPreconnected|PathConnected|connectedComponent` (370 lines, of which the ones about the group are the 20 files above; the rest concern open sets of vector spaces and graphs), `exp_surjective|Surjective.*exp`, `lieExp` (used as a chart near a given element).

**What this does not cover.** Uniqueness of invariant tensors of degree three or four in a proof that does not go through `invariant_scalar`; constants that are finite for every group and bad for this one (the radii of section 1.2, the dimension 108 in section 1.3); and the replacement of the hypothesis itself in about 10,100 files, which is mechanical only if every use really goes through the lemmas of `Gauge/Casimir.lean` (`Simple.nonabelian`, `Simple.ideals`, `Simple.nontrivial_color`, `invariant_scalar`, `trace_adjoint`, `casimir_pos`, `slopeConstant_pos`, lines 22 to 174; I read their statements in the search output only).

## 3. The minimal period

`Wait.minLength : ℕ`, "absolute physical minimum. may be arbitrarily huge; all periods before p=0 discarded" (`Price/Intent.lean:134–139`).

**Constructions** (search for `minLength *:=`, nine lines in eight files, the list of `claude-mac-b`): `Next/RANK/Voucher.lean:105` (copy), `OPE/Coverage/Tour.lean:29` (copy), `Push/CORRECTED_COLUMNS/Stretch.lean:107` (copy), `OPE/Coverage/Curtain.lean:46`, `Push/PRICE_COMPILER/Post.lean:175`, `RG12/Common/Advance.lean:66`, `SharpGram/Dense/Cover.lean:34` (maximum of two given ones), `Push/PRICE_COMPILER/Post.lean:185` (`cushion`, a given number), and `Progress/JOINT_CALENDAR/Period.lean:60`. Curtain, Tour and Advance are not reachable from the existence proof.

**The one that raises it.** `Over.clear` sets `minLength := max J.minLength r` with r from `Doable.reserve` (`Period.lean:57–61`). `Doable u` asks only that u(j, b, ·) is continuous and eventually below exp (`:27–29`), and `reserve` takes r from the bound of a continuous function on a compact interval (`:47–55`). So through this lemma the minimal period has **no stated bound in terms of the bar**, not even a power of it.

**Its callers.** `Over.clear` is used in `Progress/JOINT_CALENDAR/Delivery.lean:101`, inside `Package.receive` (`:81`). `Package.receive` is used in `Further/ITERATION_RECIPE_PRODUCER/Menu.lean:109`, inside `IterationRecipe.issue` (`:99–121`). For `issue` I found no use: in its folder the word occurs only for `Mark.issue` (`Author.lean:71`) and a local `have` (`Paper.lean:92`), and no file outside the folder opens the namespace or names it. The modules are reachable from the existence proof (a shortest import path has ten steps, through `MergeProof/Powder` and `ITERATION_RECIPE_PRODUCER/Author` and `Paper`), so they are compiled with it and, by name, not called.

**Not done.** The callers of `cushion` (the name occurs in 86 files, most of them other things); the growth of the minimal period through the many lemmas of the form "for every W there is Z >= W such that ..." beyond the nine constructions, since a new `Wait` can only come from one of them.

## 4. A fourth point, not asked for: the seed from three sectors

Formula (1) of YM-R110v uses Z_a(B), Z_b(B), Z_a(D) and Z_b(D). The three sectors named to me give Z_a(D), Z_a(B)² and Z_b(B)². I do not see a sector for Z_b(D): on the cover D the first direction is wound six times, its holonomy is the sixth power of that of the cube, and with a shift of order 6 that commutes with the twist elements the sixth power of every candidate is central, so the two cover holonomies of the plane (1,2) commute. On B the direction is wound three times and an odd power survives. (I have only the description of the group in a message; this needs checking against the group itself.)

**Z_b(D) is not needed.** Take the first direction as time, T the transfer matrix and e the electric flux in the second direction; x_e = Tr_e T^(3l), y_e = Tr_e T^(6l). Then Z_a(B) = x_0 + x_1, Z_b(B) = x_0 - x_1, Z_a(D) = y_0 + y_1, and the seed in sector e is kappa^(e) = log(x_e²/y_e). Since T^(3l) is nonnegative on each sector, y_e <= x_e². The two deficits x_e² - y_e are nonnegative and their sum is known: with r = Z_b(B)/Z_a(B) and S = Z_a(B)²/Z_a(D) it is (x_0 + x_1)² [(1 + r²)/2 - 1/S]. Each deficit is at most the sum, so

    kappa^(e) <= - log( 1 - [ 2 (1 + r²) - 4/S ] / (1 + tau r)² ),      tau = +1 for e = 0 and -1 for e = 1.

With S = 2 exp(k) and small r this is about 2k + 2r²: twice the value that formula (1) would give with Z_b(D) small. At k = kappa_G: .0392 at l = 2, .0161 at l = 3, .0112 at l = 4 for r = 0, and .0437, .0190, .0139 for |r| = .03; all below 1/19 = .0526. So the seed follows for every l >= 2 from three sectors, with a budget of .013 at l = 2, where each .001 of error in k costs .002.

Label: conjectured (a paper argument of a few lines; the inequality checked in the 29,852 of 40,000 random cases where its right side is defined, sharp when the other sector has one eigenvalue). It uses the decomposition of Z_a and Z_b into the two flux traces and the positivity of the transfer matrix on each of them (YM-R107, as cited in YM-R110), which I did not reread. Evidence: `ledger/evidence/YM-R110y/three_sectors.py` and `.txt`, which also recompute Lemma 5 of YM-R110v from its mode sum: .019422, .007994, .005594 at l = 2, 3, 4, the values of the note; one untwisted mode would add .185 at l = 2.

## Not read / not checked

- The note YM-R110x and the group G'' itself.
- The proofs of `nearest_approximate` and `nearest_tube` (`Gauge/Nearest.lean`), which fix the radii of section 1.2.
- Whether the flatness of the component field holds with the probability the route needs at each level; section 1.3 gives the ingredient for the noise only.
- Nothing was compiled.
