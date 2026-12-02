# December 1 consolidation register

This register covers each of the 52 packets from R15 through R66. The PI series is frozen at `59a24b4` and the Claude R66 submission at `13e3835`. “Hold” retains the work for further review. “Accept” applies only to the stated scope and leaves the existing truth labels in place. A paper derivation remains **conjectured** under the program standard. A finite experiment remains exploratory. The local tracker numbers below are comments on item 13.

Independent Claude reviews cover ten Codex packets. Independent Codex review covers Claude's R66. R17, R18, R21 and R53 have narrower cross-family checks. For the other packets the PI team inspected the source and dependencies within the Codex family. This cannot confer independent acceptance on its own work. The corrections branch begins at the submitted PI tip, so fast-forwarding it would also integrate every held packet. Defer that integration.

| Packet | Subject | Independent review evidence | Disposition and limiting condition |
|---|---|---|---|
| R15 | Direct purity / path exchange | Outstanding | Hold. Two-coupling precision gate failed. The stationary two-state limiting calculation needs \|r\|<1. |
| R16 | Single Wilson sheet | Outstanding | Hold the paper uniform estimate. A single sheet can pass while the multiplicity of a stack destroys the seed. |
| R17 | Transverse response | Partial referee checks in note | Hold the original-Wilson expansion. For positive coupling and even n ≥ 18 its leading sign opposes initial monotone lowering. |
| R18 | Anisotropic window | Partial referee checks and finite product lemma in note | Hold. The shrinking transverse coupling and joint marginal estimates do not reach the isotropic point. |
| R19 | Conditional concentration | Outstanding | Hold. A zero-free estimate for each conditional component can fail after averaging. |
| R20 | Fisher-zero corridor | Outstanding | Hold. Corridor is a sufficient hypothesis. A successful two-dimensional control can have nearby zeros. |
| R21 | Wider seed | Separate finite collision proof by Neon | Hold paper-to-regulator steps. Keep the finite collision and exact cube controls. |
| R22 | Positive truncation | Outstanding | Hold finite contraction as missing input. The stated rank upper bound scales as exp(Θ(n³ log log n)) for logarithmic cutoff. |
| R23 | Continuous cube | Outstanding | Hold compact min–max comparison. A failed upper estimate at β=0.060 cannot exclude the seed. |
| R24 | Same-period vacuum | Outstanding | Hold original-family identification. Error control is conditional on impurity at the same period. |
| R25 | Dyadic family | Outstanding | Hold family/geometry hypotheses. A chosen common regular family precedes L. |
| R26 | Smooth-source chamber | Outstanding | Hold application. The chamber bound assumes attachment and is stronger than the band statement alone. |
| R27 | Integrated endpoints | Outstanding | Hold physical oracle. Both registered two-dimensional precision checks passed on original groups. |
| R28 | Boundary covariance | Outstanding | Hold dynamical expectation. Raw microscopic sheet estimator at β=4 missed precision; conditioning passed. Mixed derivative requires b≥2 as stated. |
| R29 | Six-color observer | Outstanding | Hold physical variance inference. Both variance comparisons passed, paired-mean replication inconclusive. |
| R30 | Smooth-source gap | Outstanding | Hold application. Formal implication still needs a bound for the named original smooth-source integrals. |
| R31 | Slab-source gluing | Outstanding | Hold application. Gluing, integer physical shifts and finite fixtures cover different parts of the argument. |
| R32 | Small-coupling influence | Outstanding | Hold physical application. Exact widths use the conservative rational threshold 1/46 and require β<1/18. |
| R33 | Compound sources | Outstanding | Hold. Reflected four-source convergence and fixed physical width enter separately. |
| R34 | Individual-link influence | Claude #109 | Accept the reviewed obstruction. It blocks this norm comparison, with a concrete link witness. |
| R35 | Original source traces | Outstanding | Hold. Common finite-regulator traces alone give no convergence of finite ground amplitudes. |
| R36 | Quadrature transfer | Outstanding | Hold physical hypothesis. Control of the complete excited spectrum gives a conditional band; vacuum-vector convergence is a separate issue. |
| R37 | Rectangular heat | Outstanding | Hold. One arbitrary time period and cubic transverse torus here. R54–55 treat unequal transverse periods. |
| R38 | Nested four-source limit | Outstanding | Hold. Choose the test before the regulators. A quadrature threshold may depend on the source. |
| R39 | Scalar Wilson moments | Outstanding | Hold. The four normalized moment limits are hypotheses for every admissible pair. |
| R40 | Smooth gauge observer | Outstanding | Hold full application. The witness varies by ordered pair of links and obstructs this elementary comparison. |
| R41 | One-step kernel diameter | Claude #110 | Accept the reviewed one-step obstruction and product control. Complete long-time purity has different behavior. |
| R42 | Original matrix variance | Outstanding | Hold operator identification. The finite variance uses a normalized top mode and permits multiplicity. |
| R43 | Pinned spectral margin | Outstanding | Hold its input. The small half-square ratio controls powers and total excited mass at the same coupling. |
| R44 | Common source family | Outstanding | Hold. Finite periodic first moments converge under the stated hypotheses. Finite vacuum entries require an additional impurity argument. |
| R45 | Coherent centering | Outstanding | Hold. Pair interference terms need a common vacuum index and phase convention. |
| R46 | Original periodic errors | Outstanding | Hold. The distinguished basis index must have normalized eigenvalue one. |
| R47 | Endpoint affinities | Outstanding | Hold physical estimate. The native half-slab needs an even short period for the stated positive pointwise kernel. |
| R48 | Rectangles to selected band | Outstanding | Hold. For every tolerance the good regulators must be frequent in the original ordered filter. R56 supplies this input conditionally. |
| R49 | Winding-sign falsifier | Claude #116 | Accept with corrections to the reviewed reduction. Specify even period and connected defining SU(2) in the no-ties argument. R65 addresses the abstract compact partition. |
| R50 | Fixed-box flat limit | Claude #116 | Accept with corrections to the reviewed paper argument. At fixed even size take β→∞. Cube symmetry permits an orbit of size four at (i,i,i). Compact identifications retain their paper label. |
| R51 | Necessary seed growth | Outstanding | Hold Wilson composition. The 1/64 obstruction assumes defining SU(2), even n and transverse sides 2n. |
| R52 | Sufficient coarse endpoints | Outstanding | Hold physical estimate. Finite cycle compression needs entrywise trial estimates and non-null bins. |
| R53 | Open Wilson seed | Normalization inspected in #118 | Hold full packet. At zero dressing use unit integrand on one Haar slice. Monotonicity alone does not give a useful reference at prescribed T=2t. |
| R54 | Unequal Wilson transfer | Outstanding | Hold for cross-family correspondence review. Fixed positive periods, β≥0, same quadrature at t,2t,4t. |
| R55 | Common Wilson box | Outstanding | Hold for cross-family correspondence review. A single Haar integral works for all axis permutations. |
| R56 | Dyadic seed to band | Outstanding | Hold for cross-family review. Conditional on ordered geometry, hierarchy, attachment and seed. Band excludes E=0. |
| R57 | One open ratio | Claude #118 | Accept with corrections in the reviewed scope. The open dressing may vary by regulator; the positive physical length is common. O₀=1. |
| R58 | Open seam observer | Claude #118 | Accept with corrections in the reviewed scope. Reuse the same conditional temporal link or integrate both kernels. The near-zero whole-seam overlap is real. |
| R59 | Positive-coupling control | Outstanding | Hold for independent correspondence review. The fixed interval 0≤β≤1/4320 does not run to weak bare coupling. |
| R60 | Centered starting box | Outstanding | Hold for independent correspondence review. The original dyadic control needs 576β²≤1/45 at nonnegative β. The SU(2) matching refinement remains a paper estimate. |
| R61 | Three winding bits | Claude #119 | Accept the reviewed finite law and sampled flag. Nonlinear plug-in bias is visible in the null control. |
| R62 | Seven shifts | Claude #119 | Accept reviewed finite inequality and exploratory linear diagnostic. It assumes equal true coordinate means. |
| R63 | Walsh witness | Claude #119 | Accept the finite threshold for the average coordinate mean. The eight outcomes are winding-sign differences. The numerical optimizer does not establish equality. |
| R64 | Midpoint experiment | Claude #119 | Accept with provenance correction. The primary discrimination failed. Report the separate R63 flag and the inconclusive R62 check. |
| R65 | Compact Borel binning | Outstanding | The original R65 compact integral is formalized. A later Codex composition at `17e9ced` identifies the original full-link opposite-slice law, doubled-time strip quartic and exact-real winding bins. Hold for cross-family source review. Sampling and the physical seed remain open. |
| R66 | Interacting staged seam | Codex O08 | Accept with corrections. Rust and Python tables agree. Separate three total-variation bounds, their domains and their actual numbers. |

The [December 1 numerical readout](YM-O08-day-readout.md) records the fresh dispersion predictions, independent fits and final cross-hardware replay coverage.

## Reproduction and merge decisions

- Thirty-one archived arithmetic output files from R16 through R60 matched their replay byte for byte. The R60 offline Docker replay returned 213 named declaration checks, R63 returned eight and R65 returned six. Some packets occur in more than one dependency replay. These are counts within a run. The reports in each packet list the names. The fresh replay checks the formal statements as written. Across the Lean 4.32 queues, 267 distinct names passed. A separate pinned Lean 4.35 suite checked 206 declarations with only the three ordinary axioms. The two counts have different scopes. Another machine independently reproduced all 15 assigned arithmetic output files.
- The scoped measurement and ledger corrections are on `ym/YM-O08-codex-pi-corrections`. The R66 corrections are on `ym/YM-O08-codex-r66`. Both author branches remain available at their frozen tips. The combined, linear review candidate for L01, N07b, R66 and this audit is `ym/YM-O08-codex-reviewed`. The broader PI correction branch still awaits cross-family review. Ernest owns integration.
- Priority for the next independent reviewer is R54–R56, R59–R60 and R65, with R53's fixed transverse geometry and R57's regulator quantifiers cross-checked. A favorable review would clear the principal formal chain. Then assess which earlier packets supply an indispensable assumption. R15–R23 are assigned to the other Claude session on the local tracker. An assignment is not a completed review.
- For R65, `ym/YM-O08-codex-binning-check` at `de53522` contains the checked declarations `YM.BinningReview.two_bin_mass`, `four_partition` and `strip_purity_upper`. For transverse side $s$ and positive integer half-period $h$, the true joint law of opposite Borel bins at time $2h$ upper-bounds $Z_{s,4h}/Z_{s,2h}^2$ through the coarse Gram purity. The spatial side stays fixed. R49 uses $s=4h$. At `f1f684a` the same branch adds `full_chart_volume`, `full_chart_energy`, `r49_full_two_slab` and `r49_full_bin_mass`. The full Wilson product Haar measure and pointwise action now enter the opposite-slice identity directly. An independent offline replay matched all 86 named declarations in the dependency transcript, including 23 in the new namespace. The [winding source review](YM-O08-winding-recovery.md) checks the program’s mathematical sign convention. The extension at `17e9ced` checks nine exact-real winding labels, including ties, the pointwise single-plane sign flip for a central element represented by $-I$, and the full-link mass of each pair of bins. A 29-file source extraction reproduced all 97 declaration receipts. The exact-real statement now names the observable. Gibbs-law invariance and null ties have a separate finite-volume paper derivation. The compiled floating-point dynamics, uncertainty in the sampled law and a physical lower bound remain separate. This bridge stays on the held PI dependency branch pending cross-family source review.
- The accepted negative controls rule out specific routes: the whole-seam estimator can have catastrophic overlap, a small conditional-block budget is sufficient but unnecessary, a near-zero center-twist cost cannot certify the center-neutral spectrum, and a constant action minimum cannot determine a free-energy ratio. The small physical seed of the original Wilson trajectory remains open.
