# YM-R195 | Finite checks for the sphere, matching and width estimates

## Result

The algebra packet compiles in Lean 4.35.0 with 48 named theorem reports. It includes the complete sixteen-vertex matching check, explicit three-coordinate tensor identities, the integrated scalar implication with the \(21/704\) remainder, local route and corner estimates, endpoint coefficients and the last numerical comparison for \(m\ge512\). The theorem stripWidth accepts an upper bound on a real number \(K\). It does not establish that upper bound for Wilson fields.

## Labels

**kernel-checked** for the stated finite algebraic implications. **conjectured** for the applications in YM-R190, YM-R192 and YM-R196. The compiler inputs use mathlib alone and carry no earlier Yang–Mills formal development. Independent reproduction is requested in YM-R195r.

## Evidence

### 1. Statement audit

* CubeColor defines a vertex as four Boolean values and the color as one of four axes. The face count takes the two sides at the base vertex and one parallel side across each transverse change. The kernel checks consistency under a bit flip on the edge, exactly one incident axis per vertex, and exactly one selected edge on every face with two different axes. The lift to even periods uses the parity argument of YM-R190 on paper.
* SphereTensors uses three real components of a vector and the six entries of a symmetric matrix. It proves the trace-free projection identities and both square completions. The theorem weightedMean takes the integrated trace, divergence, Bochner, expansion and nonnegative remainder relations as scalar hypotheses. It returns the exact bound in YM-R192 (2). The last theorem productGain accepts the diagonal and Ricci comparisons. There are no differential operators or manifolds in this module.
* RouteAlgebra checks the common-frame cross-product identity, change of velocity variables, determinant, Young inequality and route and vertex estimates. The quantity called J in routeUpper is an allocated scalar contribution after weighted Cauchy. One branch allows a nonpositive contribution at the maximum. On the other branch \(k>0\) is explicit. At coincident transports the paper argument uses nonpositivity of the whole sum and a nonnegative majorant, so one can allocate zero to every route. The vertex calculation is one real component at a time. The final \(107/5\) comparison assumes the global six-occurrence and corner sums. Assigning the velocity frames on a torus, weighted Cauchy and the route incidences remain paper arguments.
* Marginal checks the tilt and per-occurrence bound with \(t^2\le60/473\), the diagonal and full prices, positivity in the strict interval, a quadratic inequality for the two sphere modes and the total variance calculation. The bounds for the two mode energies, including the Haar comparison with the tilted operator, are premises. The conditionalSphere lemma uses the narrower range \(r\le21/10\), obtained at the endpoint \(t\le7/20\) from \(r\le 6t\). The theorem varianceConstant yields \(1/2+(3-473t^2/20)^{-1}(1+27t^2/2)<27\) at \(0\le t\le7/20\).
* StripWidth bounds \(\cosh(13/50)-1\) by \(7/200\) using an exponential series with remainder. It proves the lower rate, the height and prefactor bounds, then the inequality \(2^{16}m^3\exp[-(13/100)(m/2-2)]<1/20\) for real \(m\ge512\). Its last theorem accepts \(0<t\le7/20\), \(0\le h\le e^{3t}\), \(k\ge\operatorname{arcosh}(1+1/(3t\cdot27))\), and
\[
 K\le 72\cdot11(2m)^3 t^2\sqrt{18\cdot27}\ h \exp[-k(m/2-2)/2].
\]
It concludes \(K<1/20\). The paper argument sets \(h=\sqrt{H_t}\), \(k=\kappa\), \(K=K_m\). The Hodge estimate and the information inequalities supplying these inputs have no proof here. The later width 224 of YM-R198 is a different estimate and outside this packet.

### 2. Reproduction

Use the five sources, check.sh, verify.py, registration.md and lean-audit.txt in ledger/evidence/YM-R195. The registration preceded testing. Use the pinned offline Lean 4.35.0 mathlib image with identifier sha256:024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa. Give the driver the absolute name of the read-only evidence directory inside the container. It uses a fresh temporary build and a single thread. Give verify.py the evidence directory and fresh output, in that order. It reconstructs every required byte from the fixed source hashes, ordered declaration names, compiler banner and exact expected axiom lists. An identical copy passes the byte comparison. Freshness must be checked separately from the compilation record.

| Source | SHA-256 | Reports |
|---|---|---:|
| CubeColor | 29ca04e71ddb98815793855cc96dd4d0e2c565c47cb354c6ec4325e22b3d536d | 3 |
| SphereTensors | 983f23171f7504d317c471f4c910a9f5b82007328b31426ffe24fe35bc9abede | 11 |
| RouteAlgebra | 715e056071df0cb1685f7e676543514ea129d82331157a31accfe8cd5c158312 | 14 |
| Marginal | 0164c16988450bf162a4041280e7d7e06411becf997d1c344a6c09b609cfaed6 | 11 |
| StripWidth | 13e2b682b035a6b842dac194bf255e6f8113bc8f90ff0bbde3cd0992d0d5c5c9 | 9 |

The clean 60-line transcript has SHA-256 73ca0d42530c172a65884c8ccc10f783daa1e0c2b17578147199011efd214457. All reports name only propext, Classical.choice and Quot.sound. Separately replacing a source hash, dropping the tensorSquare line, changing the weightedMean name, substituting a dependency on stripWidth, omitting the last line and adding a trailing line were rejected. The author used a clean stage with no development object files.

Earlier development diagnostics included a generated finite enumeration instance that failed to elaborate, a probe of library names and two failed normalizations in the last module. The release uses an explicit finite enumeration witness and the corrected arithmetic. No diagnostic log or development proof with errors is counted. The first clean release run passed.

## Not done / not checked

GAP: the statements belong to different parts of an analytic calculation. They do not compose into a formal theorem about the Wilson measure. There is no kernel check here of the Hodge identities, heat flow, tilted sphere spectrum, conditional measures or physical seed.

## Resume here

For an analytic proof, separately verify the operator identities and the conditional information bound before applying stripWidth. Retain the release as a small self-contained reference for the algebra.
