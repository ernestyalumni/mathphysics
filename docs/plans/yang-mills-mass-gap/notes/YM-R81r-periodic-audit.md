# Independent audit of the fixed periodic four-torus purity order (request R-34)

Audited note: `notes/YM-R81-periodic-weak-coupling.md` at b5936b3 (cited below as R81 with its line numbers). Earlier comparison: `notes/YM-R50-flat-center-limit.md` at 0dcd4a7 (cited as R50).

## Result

1. **Verdict: accept. No counterexample was found, and every step was re-derived independently.** For isotropic SU(2) Wilson theory on the periodic L³×n lattice (L≥3, n≥2, distinct positive links, normalized Haar measure), Tr Tⁿ ≍_{L,n} β^{3/2} log β holds separately at n=m and n=2m. Hence for every fixed L≥3 and m≥2, H_m = (3/2) log β + log log β + O_{L,m}(1), so P_m ≍ β^{−3/2}/log β, and the coefficient of log log β is exactly one.
2. The logarithm is genuine. It comes only from the sixteen central four-tuples {±I}⁴. Independently of R81, A(δ) = (2/π²) δ⁶ log(1/δ) + O(δ⁶) (pencil); importance sampling over δ=10⁻²,…,10⁻¹⁰ gives a slope of 0.2035 ± 0.0005 against log(1/δ), compared with 2/π² = 0.2026.
3. The four strongest challenges all fail to break the argument: rank jumps, doubled seams, temporal extent two, and probability versus trace normalization. The action comparison is global and uses no Hessian. The flat seam assignment holds exactly with V₄/(L_μL_ν) commutator faces, including n=2. P_m is invariant under T→cT, so every per-link, per-face, per-slice and Haar-volume normalization cancels.
4. The explicit loss H_m ≥ (3/2) log β − 61 mL³ + log c holds with absolute c and β_*, since 48+3 log 64 = 60.48.
5. Neither bound assumes a mass gap. Fixed size and the physical running coupling are strictly separated: the comparison constant itself degrades with volume (S/D can be as small as 3/(V₄/L_μ−1)), and the 61 mL³ bound becomes nontrivial only when log β > 40 mL³.
6. By-product: R81's own bounds force R50's limiting law to be uniform on the eight central spatial classes. Each class has mass 1/8 ≤ 1/4, so there is no conflict with 0dcd4a7.

## Labels

- Result 1, the two-sided order of Tr Tⁿ and of H_m including log log β: **conjectured**. It is a paper proof, and this note is the independent cross-family review R81 asked for, with verdict accept.
- Result 2: the constant 2/π² is **conjectured** (a Laplace computation in the scaling window). Its numerical support is **reproduced** in `ledger/evidence/YM-R81r/periodic-audit.txt`, where two estimators agree at δ=0.5 and δ=0.3.
- Result 3: tree and chord counts, the flat seam assignment and the commutator multiplicities, including n=2, are **reproduced** (checker Part 1 and the author's script). The global comparison S ≍ D at fixed geometry is **conjectured**: a paper argument that I checked line by line. The numerical probe (Part 2) is consistent with it but is not a proof.
- Result 4: **conjectured** (paper); its arithmetic was checked by hand below.
- Result 5: no mass-gap assumption is **conjectured**, by inspection of every step. The volume example is an elementary paper computation (**conjectured**) and agrees with the minima in Part 2.
- Result 6: **conjectured** (paper consequence of R81's bounds and center symmetry).

## Evidence

### Commands and outputs

From the plan directory, each run under the shared low-priority lock and single-threaded:

    python3 -B ledger/evidence/YM-R81/torus_control.py
    rustc --edition 2021 -O -C codegen-units=1 ledger/evidence/YM-R81r/periodic_audit.rs -o <scratch>/periodic_audit
    <scratch>/periodic_audit > ledger/evidence/YM-R81r/periodic-audit.txt

The author's script reproduced `ledger/evidence/YM-R81/torus-control.txt` line for line: chords 163, 325 and 385; maximum tested fillings 51, 81 and 93; 25 exact commutator identities. The audit checker (standard library only, fixed seed, about 25 s) writes its three parts to `ledger/evidence/YM-R81r/periodic-audit.txt`. An earlier run of the checker computed √(1−t²) from t=1−s. At δ=10⁻⁸ the transverse component was then lost to rounding, because s ≈ 10⁻¹⁶ there, and the row was displaced by about six standard errors. The committed code computes √(s(2−s)), and that row now lies on the line. The earlier output is kept in the private record.

### 1. Transfer normalization; probability versus trace normalization (R81 lines 15–23)

- **The kernel.** The electric one-link kernel e^{−β(1−τ(g))}/J_β is a class function. By the character expansion of e^{β cos θ}, it acts on d-dimensional matrix coefficients by I_d(β)/I_1(β) ∈ (0,1]. Hence K is a positive contraction that commutes with the slice gauge average P. With 0<M=e^{−βS_mag}≤1, the operator T=M^{1/2}KPM^{1/2}=PTP is positive and trace class with ‖T‖≤1. Its L² trace is therefore the trace over gauge-invariant states.
- **The trace formula.** Integrating the L³ temporal links of one step produces the projection P. The E_s=3L³ temporal faces of that step give J_β^{E_s}. This yields R81 line 21: Tr Tⁿ = J_β^{−nE_s} I_n.
- **Invariance under normalization.** P_m(T)=Tr T^{2m}/(Tr T^m)² is homogeneous of degree zero in T. Three normalizations multiply the one-step kernel by a constant and therefore cancel exactly in H_m:
  - a Haar volume v per link (a factor v^{4L³} per step);
  - the shift of the action (e^{6L³β} per step);
  - J_β^{E_s}.

  The only normalization choice that changes H_m is a rescaling of the coupling, for example Tr instead of τ=Tr/2 in the action. That maps β→2β and shifts H_m by (3/2) log 2+o(1), which leaves the order unchanged.
- **Which purity.** R49 line 3 and R51 line 5 define the program's complete purity as P=Tr A⁴/(Tr A²)²=Z_{2n}/Z_n² with A=T^{n/2}. R81 uses this quantity with period n=m. The probability normalization (the law of the two slices) and the trace normalization (the Rényi-2 purity of ρ_m=T^m/Tr T^m) therefore coincide. For odd m only the trace form is meaningful, with A taken as the positive square root; R81 uses traces only.

### 2. Tree Haar measure and gauge volume (R81 line 25)

The comb tree assigns to each site v≠0 the parent v−e_k, where k is the last axis with v_k≠0. It is the tree used by the author's script, and it uses no seam edge.

At fixed tree links, each chord holonomy Y_e=h_x U_e h_{x+μ}^{−1} is a two-sided translate of U_e. Under product Haar measure the Y_e are therefore independent Haar variables, independent of the tree links. For gauge-invariant integrands, ∫f dU=∫f(tree=I, chords=Y) dY. With probability Haar measure no gauge-volume factor appears, and the root conjugation stays inside the integral.

The chord count is M=4V₄−(V₄−1)=3V₄+1=nE_s+1. Part 1 confirms with a union-find check that the tree is spanning, and finds 163, 244, 325 and 385 chords for (3,3,3,2), (3,3,3,3), (3,3,3,4) and (4,4,4,2).

### 3. Seam assignments, fillings, doubled seams, temporal extent two (R81 lines 25 and 31)

- **Flat values and doubled seams.** Assign U(x,μ)=W_μ^{a_μ(x)} with a_μ(x)=1 exactly when x_μ=L_μ−1. A step along μ does not change the ν coordinate, so the face is U_p=W_μ^a W_ν^b W_μ^{−a} W_ν^{−b} with a=a_μ(x) and b=a_ν(x). It is therefore the commutator [W_μ,W_ν] exactly at the V₄/(L_μL_ν) faces where the two seams intersect (the "doubled seams"), and the identity elsewhere.
- **Part 1 check.** With Haar-random W, the nontrivial faces are exactly these: 45, 54, 63 and 72 faces in the four shapes, with maximum angle error at most 6×10⁻¹⁷. The per-plane counts match V₄/(L_μL_ν); for (4,4,4,2) they are [8,8,16,8,16,16] in the planes (01,02,03,12,13,23).
- **Orientation.** Every seam chord crosses in the positive direction, so F_e=W_i and never W_i⁻¹. The selected chord at (L_i−1)e_i has as its tree loop the straight winding loop.
- **Temporal extent two.** The time cycle is a 2-gon: two distinct edges join the two times. The four-dimensional complex is still a regular cell structure of the torus. The faces (x,i,4) and (x+e₄,i,4) are distinct, and each carries its own two temporal links. With this convention Tr T²=J_β^{−2E_s}I_2, which is the convention behind A=T^{n/2} at n=2 in R49 and R51.
  - The tree contains the t=0→1 edges, and every t=1→0 edge is a seam chord: V₄/2 of them, which is 27 and 64 in Part 1.
  - The (i,4) intersection faces number L² for each i (9 and 16).
  - Fillings are built on the universal cover Z⁴, where period two plays no role.

### 4. Global comparison of the compact action with the chord and commutator cost; rank jumps (R81 lines 27–31)

- **Upper inequality.** θ_p is at most the sum of the four link deviations, plus d([W_μ,W_ν],I) on an intersection face. By Cauchy–Schwarz, S ≤ ½Σθ_p² ≤ (5/2)·max(6, max V₄/(L_μL_ν))·D. Tree links contribute nothing.
- **Lower inequality.** Three kinds of based loop have zero winding:
  - γ_e for a nonseam chord;
  - γ_eγ_{e_i}⁻¹ for a seam chord, with holonomy Y_eW_i⁻¹;
  - the six commutator loops.

  Each lifts to a closed path in Z⁴. Each interchange of adjacent steps on different axes changes the holonomy by a conjugated face holonomy, which by bi-invariance has the same angle; free cancellations change nothing. Hence d(Y_e,F_e) ≤ Σ_{faces of the filling} θ_p. Then θ² ≤ (π²/2)(1−cos θ) and Cauchy–Schwarz give D ≤ C S, with C depending only on the finitely many fillings.
- **Rank jumps.** Neither inequality uses a Hessian, a chart or a nondegeneracy condition. Both hold on all of SU(2)^M, including:
  - the central flat configurations, where the commuting variety of four-tuples is singular and the stabilizer jumps from U(1) to SU(2);
  - the Haar equator.

  The rank jump is felt only inside A(δ), where it produces the logarithm (§6).
- **Numerical probe (Part 2; not a proof).** Each geometry received 576 random probes. The holonomies were of six kinds: Haar, near-central at 10⁻² and 10⁻⁵, exactly central, commuting, and equatorial. The scales were ε=1, 10⁻¹, 10⁻³ and 10⁻⁶. Over all probes S/D lies in [0.0247, 7.20]. The minimum at fixed ε is essentially constant from ε=10⁻¹ to ε=10⁻⁶ in every shape, with no trend toward zero. On (3,3,3,2) the minima at ε=1, 10⁻¹, 10⁻³ and 10⁻⁶ are 0.054, 0.111, 0.109 and 0.102. On (4,4,4,2) they are 0.025, 0.052, 0.053 and 0.048. For the central kinds alone at ε=10⁻⁶ the minimum is 0.132 on (3,3,3,2). Hill climbing (3000 steps, minimizing and maximizing) from central, near-central, commuting and generic starts stayed within [0.545, 4.738] on (3,3,3,2) and within [1.158, 4.226] on the other shapes.
- **Volume dependence (exact).** Set every link to I except the selected chord W_μ=exp(θξ), with |ξ|=1 and 0<θ≤π. Then:
  - D=(V₄/L_μ−1)θ², because every other seam chord in direction μ deviates by θ and commutators with I vanish;
  - S=6(1−cos θ), from the six faces of that link.

  Hence the best constant in S ≥ c D satisfies c ≤ 3/(V₄/L_μ−1). At fixed geometry this is harmless. It does show that the comparison constants, and with them the O_{L,m}(1) this method produces, necessarily depend on the volume. The overall minima in Part 2 fall accordingly with volume: 0.0535, 0.0489, 0.0325 and 0.0247.

### 5. Upper bound for A(δ), including the Haar equator (R81 lines 41–49)

The radius r=|Im W|=sin θ has law (4/π)r²(1−r²)^{−1/2}dr on [0,1], counting both signs of Re W; the total mass is (4/π)(π/4)=1. The direction is uniform and independent of r. The density is singular at the equator r=1 (Re W=0), but integrably so.

- **One other vector of radius u≤r.** With a=(ru/δ)², its angular average is at most (1−e^{−a})/a ≤ δ²/(ru)². Its radial integral is (4/π)(δ²/r²)arcsin r ≤ 2δ²/r, which holds all the way to the equator.
- **Largest radius r≥√δ, for a fixed index.** The contribution is at most ∫_{√δ}^1 (4/π)r²(1−r²)^{−1/2}·8δ⁶r^{−3}dr = (32/π)δ⁶ log[(1+√(1−δ))/√δ] ≤ (16/π)δ⁶ log(4/δ).
- **All radii at most √δ.** The probability is at most ((4/π)δ^{3/2}/(3√(1−δ)))⁴, which is at most 0.13δ⁶ for δ≤1/2.

Summing over the four possible largest indices gives the explicit bound A(δ) ≤ δ⁶[(64/π) log(4/δ)+0.13] for 0<δ≤1/2. This confirms R81's O(δ⁶ log(1/δ)). The equator enters only through the integrable factor (1−r²)^{−1/2} and needs no separate treatment.

### 6. Lower bound from shells near central holonomies; where the logarithm lives (R81 line 51)

- **The shell construction.** On the positive-real chart the Haar density of x=Im W is (2π²)⁻¹(1−|x|²)^{−1/2} ≥ (2π²)⁻¹. Take the shell s≤|x₁|<2s with √δ≤s≤1/8, and write the other three vectors as x_j=a_jê+p_j with a_j∈[0,s/4] and |p_j|≤δ/(8s). Then:
  - |x₁×x_j| ≤ δ/4;
  - |x_j×x_k| ≤ δ/16+δ²/(64s²) ≤ 5δ/64, using s²≥δ;
  - the exponent is at most 0.21δ²/δ'², which is bounded when δ' is a fixed multiple of δ.

  The set has volume (28π/3)s³·[πδ²/(256s)]³, a constant times δ⁶ independent of s. The dyadic shells s=2^{−k} with k≥3 and s≥√δ number at least ½log₂(1/δ)−3. This confirms R81's lower bound.
- **Where the logarithm lives.** If max|x_i| ≥ ε, the other three vectors are confined to tubes of width ≍δ/ε around that axis, so the contribution is O_ε(δ⁶). Only the window √δ ≲ max|x_i| ≲ 1 near the sixteen points {±I}⁴ produces the scale-invariant measure δ⁶dρ/ρ. The commuting variety is a cone exactly there, which is the rank jump.
- **Leading constant (pencil).** In the window write x_i=a_iê+p_i with ê∈S², a∈R⁴ and p_i⊥ê. Lagrange's identity gives Σ_{i<j}|x_i×x_j|² = |a|²|p|²−|Σa_ip_i|²+O(|p|⁴). Separate the rotation mode p∥a; it carries the Jacobian |a|²dΩ, and (ê,a) and (−ê,−a) give the same point. The Gaussian integral over the remaining six directions then gives ½·4π·π³δ⁶|a|^{−4}d⁴a. Each vector has density π^{−2} in x near {±I}, counting both hemispheres, and ∫_{√δ<|a|<1}d⁴a/|a|⁴ = π² log(1/δ). Together these give A(δ) = (2/π²)δ⁶ log(1/δ)+O(δ⁶).
- **The sampler (Part 3).**
  - *Construction.* Fix the largest vector along one axis, with log-uniform proposal in its polar angle on [10⁻²√δ, π/2]. Give the other radii uniform proposals in angle below it. Give each polar cosine a truncated exponential proposal in s=1−|t| with rate a. All weights are bounded.
  - *Control.* At δ=0.5 plain Monte Carlo gives A/δ⁶=0.4804±0.0011 and the sampler 0.4839±0.0025; at δ=0.3 the values are 0.643±0.006 and 0.649±0.003.
  - *Small δ.* For δ=10⁻²,…,10⁻¹⁰, A/δ⁶ grows from 1.410 to 5.169. The remainder A/δ⁶−(2/π²)log(1/δ) stays in [0.477, 0.503], each value within ±0.011. The decade slopes lie between 0.195 and 0.210.
  - *Fit.* Unweighted least squares over the nine points gives slope 0.20346±0.00045 and intercept 0.475, with residual scatter 0.008, against 2/π²=0.20264. This excludes a δ⁶ law without the logarithm and a log² law. It cannot exclude a subleading correction at the 0.5% level.

### 7. Both periods and the log log β term (R81 lines 53–59)

A(δ) does not depend on n. The per-chord factors give δ^{3(M−4)}, and dividing by J_β^{nE_s} ≍ δ^{3nE_s} leaves δ^{3(M−4)+6−3nE_s} = δ^{−3}. Hence Tr Tⁿ ≍_{L,n} δ^{−3}log(1/δ) at n=m and at n=2m. The ratio uses the lower bound at m together with the upper bound at 2m, and the reverse, so no cancellation of leading constants is assumed. The coefficient of log log β is 2−1=1. Replacing δ by a fixed multiple, as R81 line 55 does, changes only O(1).

### 8. The explicit loss 61 mL³ (R81 lines 63–69)

The constants check:

- J_β ≤ (2/π)∫₀^∞θ²e^{−2βθ²/π²}dθ = π^{5/2}/(4√2)·δ³ = 3.09δ³ ≤ 4δ³.
- A Haar cap of radius δ≤1 has mass at least 8δ³/(3π³) = 0.086δ³ ≥ δ³/16.
- On each product set every face angle is at most 4δ, so βS ≤ 6V₄·8 = 48V₄.
- The factors combine as 16^{M}·4^{mE_s} = 16·64^{3V₄}, so the per-site loss is 48+3 log 64 = 60.48 < 61.

The grid of commuting centers has c δ^{−6} points, with c absolute, because the inverse map (u,θ₁,…,θ₄) ↦ (W₁,…,W₄) is Lipschitz on a compact patch with θ₁ away from 0 and π. The product sets are disjoint. The step H_m ≥ log Tr T^m uses only T≥0 and ‖T‖≤1.

The bound is correct with absolute c and β_*, but it is ineffective: it is positive only when log β > (2/3)(61mL³ − log c). Since c<1, at L=3 and m=2 this requires log β > 2196 at least. R81 line 69 states this.

### 9. Mass gap and the separation from the physical running coupling

**No mass gap is assumed.** The upper and lower bounds on Tr Tⁿ use only:

- product Haar measure and tree gauge;
- bi-invariant triangle inequalities on SU(2);
- the two elementary integrals G(δ)≍δ³ and A(δ).

The passage to H_m uses only the definition, and the 61 mL³ bound adds only positivity and ‖T‖≤1 (reflection positivity). No spectral gap enters anywhere. The conclusion points the other way: at fixed box and weak coupling, about β^{3/2}log β transfer eigenvalues lie within O(1) of the top.

**Fixed size and the running coupling are strictly separated.** The theorem is an ordered limit β→∞ at fixed (L,m). Its constants depend on the geometry, and §4 shows that the comparison constant must degrade at least like L_μ/V₄. On the intended physical line β is of order log L (R81 line 69), so (3/2)log β + log log β = O(log log L). Neither the O_{L,m}(1) term of this method nor the explicit 61 mL³ loss is controlled there. R81 lines 9 and 75 state that neither estimate settles the seed at fixed physical size, which is correct.

### 10. Comparison with the center-orbit conclusion at 0dcd4a7

R50 lines 4 and 6 bound lim sup P ≤ 1/4 on n×(2n)³ and leave the limit open. R81 covers this geometry (L=2n≥4, m=n≥2) and identifies the limit as 0 with a rate, so there is no conflict.

R81's own bounds also identify R50's limiting law μ. Combining §5 restricted to max r_i ≥ ε with §6 for the total gives, under the Gibbs law at fixed geometry, P(max_i |Im W_i| ≥ ε) ≤ K_{L,n} log(2/ε)/log(1/δ) → 0. The four-holonomy law is invariant under the sixteen center flips W_i → −W_i (R50 line 14 for the spatial flips; the temporal flip works the same way). It therefore converges to the uniform law on {±I}⁴. The spatial triples at the base slice are exactly the R50 classes, so μ is uniform on the eight central classes, each of mass 1/8. That is the identity orbit of size eight in R50 line 16. The cell bound of R50 would then read 1/8, while the actual purity tends to zero: the coarse bound is far from sharp.

## Not done / not checked

- Nothing was kernel-checked; no Lean or Docker was used. The comparison constants C and c were not computed explicitly beyond the volume example and the numerical probe.
- The exact O_{L,m}(1) term of H_m was not identified. Doing so would need one-loop determinants on the toron valley and its central cones.
- The leading constant 2/π² of A rests on a Laplace computation in the window together with numerical support; its error term was not bounded rigorously. R81 does not need it.
- Twisted sectors, L∈{1,2} and m=1 were not examined; R81 makes no claim about them. Neither the R50 Lean files nor the R49 coarse inequality were re-audited.
- No Monte Carlo of the full lattice partition functions was run. Parts 2 and 3 concern the comparison and the four-holonomy integral only.

## Questions for the strategist

1. Should the by-product of §10 (R50's limiting law is uniform on the eight central classes) be recorded on the R50 thread?
2. Any later use of R81 along growing boxes will meet the representative-chord loss c ≤ 3/(V₄/L_μ−1) of §4. A comparison measured against an average over all seam chords of each direction, rather than one selected representative, might remove it. This was not attempted.
3. Heuristic, from memory and unverified: at fixed L the limit β→∞ also drives the coupling at the box scale to zero, which is the small-volume toron regime. Along the physical line that box-scale coupling is held fixed. The divergence of H_m found in R81 is therefore expected not to persist on the physical line, and it neither supports nor refutes the seed there.
