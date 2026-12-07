# YM-R99 — Temporal conditioning through the actual blocking history

## Result

On each selected finite Wilson row, the full cascade to retained scale j is local inside a temporal buffer of explicit physical width uniform in finer cutoff and period. Strictly buffered observables in opposite half periods are conditionally independent given two finest spatial slices. This gives reflection positivity for the buffered coarse algebra and an exact estimator using two conditionally independent half-box runs.

Changing one spatial seam link acts on the normalized interior law through one adjacent temporal plaquette. Its observable-dependent posterior response has a volume-free formula. In the represented coarse density, the full regular masked remainder has a spatially summable, exponentially weighted mixed-oscillation bound tending to zero at fine retained scales. The principal interaction and relative forced-gas variation remain open.

## Labels

**Source-claims** for the pinned declarations. **Conjectured** under the program convention for the deductions below, pending independent review. **Reproduced** for the enumerated finite controls and moment-series check. The new deductions have not been checked in Lean.

## Evidence

Source for all Lean paths below: `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317`. Fix one actual selected history, cutoff N, period index p, physical period P and retained level j≤N. All beta parameters are the appropriate actual coefficients in this history. Write a_m for its common level spacing and J_m for the clock's patch index.

### The dependence of a coarse slab through all blocking steps

At step m+1→m, sample the site frame tags independently given the finer configuration, then sample the bond tags independently conditional on these frames and the finer links. Each output link finally receives its independent group noise. This order follows by summing the complete normalized likelihood, including tags outside the probe, in `lean/YM/RG/Block.lean:27–46,63–74,109–145`. For any coarse link the predictor reads the fine boxes of radius (J_{m+1}+3)L_m centered at its two endpoint embeddings, and the straight connectors between corresponding points. Every connector time lies between the two endpoint times enlarged by that radius.

The locality of the minimizing frame deserves care. In `lean/YM/RG/Patch.lean:44,96–125,130–149,153–179` every axial route and route in the score stays in the box, because it traverses each coordinate monotonically between its endpoints (`lean/YM/Lattice/Box.lean:33–44`). The tests for the minimizing branch, the admissible tag set and its weights read only those links. Two agreeing patch configurations have exactly the same minimization problem. On the branch that actually uses its chosen minimizing frame, `Branches.frame_unique` makes their frames equal, even though the choice function is written on the full covering configuration. The other branch uses the explicit axial formula. The bond minimization takes only the resulting connector as argument. These branches are supplied for the actual step by `lean/YM/RG/History.lean:111–125,149`.

The row index N selects the starting law and the step coefficients. It does not select a new schedule: one `History` has a single `levels : Levels G` and a separate `rep N p m` field (`History.lean:122–129,195–202`). Its common clock contains J, kernel and schedule, and therefore a_m and J_{m+1} are independent of N,p. For the Markov coupling choose fresh tags and link noises at each step. The source push at m integrates only the immediately finer field U against `density β U V`, whose predictors read U and this step's tags (`Block.lean:31–46,63–74`; `History.lean:214–216,225–229`). Local site and conditional bond tag sums equal one separately in the proof `Block.lean:118–131`. No earlier tag is an argument of the next density. This constructs a joint law with the source marginals without requiring uniqueness of a joint coupling across levels.

Consequently the conditional mean of a bounded measurable coarse observable whose link endpoints lie in time interval I depends only on finer links with endpoints in I enlarged by (J_{m+1}+3)a_m. For two separated coarse sets, the two output randomizations factor given the finer field whenever they share no retained site tag or link. Recursing on the two pulled-back observables gives factorization conditional on the finest field when their enlarged intervals are disjoint at every step. A sufficient total enlargement on each side is

    R_{j,N} = Σ_{m=j}^{N−1} (J_{m+1}+3)a_m
            ≤ R_j = a_j[(3/2)(J_{j+1}+3)+3/4].                              (1)

Indeed L_m≥3, a_{m+1}=a_m/L_m and J_{m+1}≤J_m+1, so sum the geometric series and its first moment. These are `lean/YM/Lattice/Scale.lean:21,92–99` and `lean/YM/RG/History.lean:79,93,101`. The patch-fit constraint even gives R_j≤P/50, using R_j≤2(J_{j+1}+3)a_j. Also R_j→0 as j→∞. Work in a lifted interval away from both periodic seams or interpret interval enlargements on the time circle. These are support statements for the probabilistic pullback. They do not assert that the retained process itself is Markov in time.

### Two actual Wilson seam slices

Let Σ=(σ,ζ) contain all finest spatial links at time 0 and P/2. Both are site slices because of `Schedule.period_four`. Given Σ the two open fine half-boxes are independent. The Wilson density factors as a product of strictly positive nearest-time weights, each containing one half of its endpoint spatial actions, by `lean/YM/Slice/Hamilton.lean:97–110,117,126–130`. The remaining integration variables have product Haar prior. Temporal links starting at a seam belong to their corresponding half and are integrated there. Reflection fixes each seam spatial configuration and interchanges the conditional halves. This is the site-plane argument; a plane cutting through temporal links has different boundary variables.

All levels have the same two physical site planes. `Scale.lean:25–26,32–34,60–69` gives the common period P divisible by four and n_m=P d_m, so P/2 is represented by n_m/2 at every level. `lean/YM/Lattice/Subdivision.lean:18–27` embeds by multiplying a site by the block ratio modulo the finer side, carrying both site planes to themselves. The sign reversal of the temporal coordinate is a signed lattice action. The source's `BlockControl.symmetric` (`History.lean:111–116,122–125`) is the exact equality for the complete tag-summed density before and after every signed lattice pull, on the input at the embedded translation and the output at the coarse translation. For the temporal reversal around 0 the translation is zero; the opposite plane is also fixed modulo the common period. The proof needs covariance of the integrated kernel, supplied by this field, not a pointwise identification of individual reflected tag choices.

For a bounded coarse F supported at endpoint times strictly in (R_j,P/2−R_j), define H_F(Σ) as its conditional expectation in the positive Wilson bridge, running just the required block randomizations inside that half. By (1), the normalized joint law of F and any similarly buffered negative-half observation factors conditional on Σ. The exact signed-lattice covariance of each blocking kernel (`History.lean:111–119`) commutes its expectation operator with reflection, by Haar invariance. Iterating gives

    E[(θF) F] = E_Σ |H_F(Σ)|²,
    E[(θF) F] − |EF|² = Var_Σ H_F(Σ).                                        (2)

Here θ includes complex conjugation. In particular all finite complex combinations in the buffered coarse algebra are reflection positive. One can estimate the left side by two independent positive half-bridges at the same sampled Σ. Its actual law is proportional to K_h(σ,ζ)² dσ dζ, where h is the number of fine temporal steps in a half and K_h is the h-step integrated Wilson kernel with half endpoint actions. Fixing only one seam or sharing randomizations between the two bridges changes (2).

More generally, a nonnegative weight G in the buffered other half, EG>0, changes the seam distribution by the density H_G/EG (with G identified with its reflected copy when appropriate). The total variation change of the interior observed marginal is at most √Var_Σ H_G/(2EG), by Cauchy–Schwarz and contraction of total variation under the positive conditional bridge. For all bounded F, conditional on the other half's data the interior readout is the posterior average of H_F over the two seams. This is an observable-specific boundary response on the actual tuned four-dimensional row.

### One-link conditional variation in a bridge

In the fundamental SU(2) theory, let β be the finest coupling of this same row. Change a single spatial link e in σ, keeping all other boundary data fixed. The spatial action of the boundary slice cancels between numerator and denominator of every normalized conditional expectation. In the first temporal step exactly **one** adjacent temporal plaquette contains e; no other interior term changes. This follows directly from `Hamilton.lean:23–25,97–110`. Let W_e denote its other three factors in cyclic order so that its trace is τ(σ_e W_e). Under a unit-speed tangent σ_e(s) in S³ write S_e=∂_s τ(σ_e(s) W_e), with |S_e|≤1. For buffered retained observations Y and their conditional law Q_s given both seams,

    ∂_s E[F(Y)|Σ] = β Cov_bridge(F(Y), S_e),
    ‖∂_s Q_s‖_TV = (β/2) E_bridge | E[S_e | Y,Σ] − E[S_e | Σ] |.                (3)

The TV norm in (3) is the supremum over events for a zero-mass signed measure. Bayes' formula differentiates the bounded one-face likelihood inside the finite bridge; the conditional score is its pushforward. Locality (1) prevents any explicit dependence of the observable kernel on the varied seam. In particular one can measure the first line with one local plaquette score. The second line is the exact worst event response on a given interior window. It is bounded by half β times the standard deviation of the conditional score.

For a finite edit of chord length δ=|σ′_e−σ_e| in unit quaternions, the relative unnormalized likelihood varies between exp(−βδ) and exp(βδ). A positive tilt with range [A,B] changes a probability law in total variation by at most (√B−√A)/(√B+√A): bound the mean absolute deviation at fixed mean by the two-endpoint distribution, then optimize the mean. Thus TV(Q_σ′,Q_σ)≤tanh(βδ/2), independently of volume. At a seam vertex the combined pure gauge edit on all incident spatial links has exactly zero influence on strictly interior Y. Extend it by the identity on all interior vertices and change integration variables there, including the temporal seam threads. Equivalently the six oriented incident scores in its generator have zero centered conditional sum in (3). This allows removing pure gauge directions before measuring the response.

For many seam edits telescope (3) along their paths. A volume-independent local mixing bound needs the resulting spatially summed interior score response to decay with the physical distance, for both seams and the intended observables. The direction-free tanh estimate by itself saturates as the bare coupling grows. The slope here is a derivative with respect to a local *boundary link*, not the bulk beta derivative of an extensive energy.

### One part of the represented action is small in temporal mixing norm

The selected retained density is exp(v|Λ|−P−E)G, with P the principal action, E the additive masked regular activity and G the forced gas (`lean/YM/RG/History.lean:156–174,204–229`). For distinct retained links e,f define O_ef(E) as the supremum over other links and over both values of each varied link of the absolute mixed four-corner difference. This is exactly the absolute log-odds contribution of E in any two-link conditional table. Use the periodic max distance d(e,f) between base sites (`lean/YM/Lattice/Site.lean:78–96`).

Write B=ceil((log hatBeta_j)²), δ_j=hatBeta_j^(−11/10) and fix η equal to the positive support exponent of stage zero, a lower bound for every later stage by `History.lean:70–76,95–99,132–147`. Let

    a=min(1, η/[2(2B+1)]),     S(t)=coth(t/8)^4.

Then uniformly over cutoffs N≥j and all periods,

    sup_e Σ_{f≠e} exp(a d(e,f)/2) O_ef(E)
      ≤ 16 δ_j exp(3a) S(a) S(a/2).                                           (4)

To prove (4), let i mark an activity anchored at o with support U_i and k_i the minimum number of radius-B balls whose connected union covers U_i (`lean/YM/Lattice/Support.lean:49–74`). From `lean/YM/RG/Activities.lean:70–75,98–111,131` and `ActivityBounds.lean:65–82`, its masked sup is ≤b_i, with Σ_{i at o} b_i exp(η k_i)≤δ_j. The mask depends only on the one-site enlargement of U_i because a square testing any of its flags has max diameter one (`lean/YM/RG/Masks.lean:30–42,70–79,85–111`). The mixed difference is therefore ≤4b_i and vanishes unless both link bases lie in this enlargement.

A connected union of k radius-B balls has diameter ≤(2B+1)k. To see it, join centers of intersecting or nearest-neighbor balls; connectivity gives a simple chain of at most k centers, with successive distances ≤2B+1. Hence (d(e,f)−2)_+ and (d(e,o)−1)_+ are each ≤(2B+1)k_i. Pay both distances out of exp(η k_i). For any site x, the sum over sites o of exp(−t d(x,o)) is ≤S(t) since max distance dominates a quarter of the sum of the four minimal coordinate distances. Sum the anchored budgets to obtain O_ef(E)≤4δ_j exp(a)S(a)exp(−a(d(e,f)−2)_+). Multiply by the tilt and sum over the four link orientations and all base sites to obtain (4).

Since a⁻¹=O_η(1+B), the bound is O_η(hatBeta_j^(−11/10)(1+log hatBeta_j)^16), tending to zero at fine retained scales. This controls the entire regular contribution even across masks. It does not bound the whole conditional table: the principal term includes β times the kept kinetic and path terms (`lean/YM/RG/PathActions.lean:197–211,222–229`). `Activities.KBound` is an absolute upper bound on signed gas activities. The forced gas sums over exact covers of the flagged inventory, equals one when all sites are healthy, and can have a small denominator elsewhere. No comparable bound on mixed differences of log G follows just by taking the logarithm of an absolute K budget.

### A directly evaluable posterior for the full retained odds

There is an alternative to separating P and G. For N>j condition the one-step finer-field/tag law on *all coarse observations except e and f*. Call this posterior π. Identify SU(2) with unit quaternions, so the last two Wilson likelihoods are proportional to exp(γ⟨v_e,Q_e⟩+γ⟨v_f,Q_f⟩), where γ is the actual retained step strength and Q_e,Q_f are the source's predicted unit quaternions. Choose two possible values of each output and interpolate linearly along their chords v_e(s),v_f(t). The intermediate chords are auxiliary linear tilts and need not represent group elements. Reweight π by the displayed exponential to obtain π_{s,t}. Then for the normalized whole retained density ρ,

    Δ_eΔ_f log ρ = γ² ∫₀¹∫₀¹ Cov_{π_{s,t}}(⟨v_e′,Q_e⟩,⟨v_f′,Q_f⟩) ds dt.     (5)

Differentiate its log normalizer twice; all one-coordinate kernel normalizers cancel from the four corners. The last-step law is strictly positive, so all physical corner ratios exist. This is a posterior statistic of the actual selected history, with no signed-gas division in the estimator. A link response to editing f has total variation at most tanh(O_ef(log ρ)/4) by the same two-endpoint tilt argument used for (3). A sufficient finite-volume Dobrushin test is a temporal-distance-weighted row sum of these total-variation coefficients strictly below one. Iterating the one-site comparison gives the convergent sum of influence-matrix powers, with the time weight preserved by the triangle inequality. One can either bound (5) as a whole, or bound the combined −P+log G contribution with a margin larger than one quarter of (4), using the subadditivity and unit Lipschitz constant of tanh on nonnegative inputs. The bounded score alone has no decay with d(e,f).

For a compact two-output control set γ=log 2 and use hidden central SU(2) predictors ±identity on two spatial self-loops. Shared uniform center signs and independent uniform signs give identical one-output laws. At the four corners (±identity,±identity), their absolute coarse density cross-ratios are respectively 289/64 and 1. Indeed the shared-sign normalizers are cosh(2γ)=17/8 on the diagonal and one off the diagonal; the independent-sign normalizer factors. These are positive, conjugation-invariant examples of the native last-step likelihood, with different posteriors. They do not assert that either prior realizes the full November trajectory.

### Independent checks

Run `python3 -B ledger/evidence/YM-R99/temporal_gluing.py` from the plan directory. Output is in `ledger/evidence/YM-R99/temporal-gluing.txt`. An actual 1³-by-12 periodic Z₂ Wilson box has three independent spatial sign chains after the temporal links integrate out. On one such chain at tanh β=1/2 the checker adds a test two-step local averaging channel with independent offset choices and mean flip factors 2/3 and 3/5. This channel tests the factorization logic without claiming to reproduce the November patch selector. Direct enumeration of all 4,096 fine states and explicit two-stage emissions agrees with the exact endpoint-conditioned path formula. At the buffered midpoint the reflected expectation is 6561/819400, conditioning on just one seam leaves positive covariance, and overlapping randomizations near the seam contribute 52227/3277600. Flipping one boundary sign changes the midpoint output by TV 81/1300. Independently, a compact Wilson single-face channel under a rotating pinned boundary gives ∂ E Im₁Y=ρ₂(β)ρ₂(γ) at the identity. The local score calculation uses β E_β[(Im₁U)²]=E_β Re U; the quaternion Haar moment series agrees through order 30. The checker also exhausts 128 small schedule choices as an arithmetic check on its three-step radius bound. For the support-distance estimate it enumerates connected unions of up to five radius-one balls on a 29-site circle. At the support {0,12} each of the two charges fails with the unrestricted two-ball cover; the connected cover requires five balls.

## Not done / not checked

There is no uniform temporal contraction for the actual coarse law here. Neither the projected seam score in (3) nor the principal-plus-gas conditional influence in (4) has the required long-distance bound. The principal term alone can be large on unrestricted inputs. A lower bound on the exact retained one-link influence requires control of the full principal-plus-gas log odds or of the posterior covariance; cancellation between them is not excluded. Bound (4) is an asymptotic estimate with large constants. Buffered reflection positivity and small regular-activity variation do not prove a four-dimensional mass gap or settle what happens to unbuffered coarse probes.
