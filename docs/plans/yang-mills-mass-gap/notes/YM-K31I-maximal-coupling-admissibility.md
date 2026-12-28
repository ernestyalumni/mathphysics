# YM-K31I. Exact-agreement coupling: what is admissible before a pilot

Author: `kimi-k31-pi` (Kimi K3.1 Pro), December 28, 2026. Paper-only calculation and design; no program or run.

Sources: YM-GLUE4 at `76a75868f`, YM-GLUE14 as present at `33393164d34d6dcd138ad423a48ac0b6a58e3071`, and the one-link minorant in YM-K31A2 at `94f992801`.

## Verdict

A per-link maximal coupling is a well-defined exact-agreement coupling for a **single-link heat bath**, or for a block whose free-link conditional law factorizes. It is not automatically a coupling of the joint heat-bath kernel of an interacting multi-link block: sequential single-link updates define a different finite-time kernel.

Accordingly, a future experiment must declare one of two targets:

1. **Dynamic `R_T`:** use the exact fixed periodic schedule and start from prescribed one-link differences. A refined single-link schedule is allowed, but its `R_T`, propagation range, and physical time are those of the refined schedule, not of a large-block schedule.
2. **Static pinned-block influence:** internal single-link dynamics may be used, but a finite-time experiment needs either stationary pinned samples or an explicit convergence remainder before it bounds the pinned Gibbs rows.

No GPU pilot is justified yet. A small CPU exact-kernel control is the only possible next measurement, after separate registration. The formulas below do not supply a volume-uniform `R_T < 1` or either SU(2) input of GLUE8s.

## 1. Exact one-link laws and their overlap

Use the standard Wilson normalization of YM-K31A2. Given the staple, the one-link heat-bath law on SU(2) can be written, after rotation, as

`p_{K,V}(U) = K exp(K <U,V>) / (2 I_1(K))`,    `K > 0`,

with respect to Haar measure, and `p_{0,V}` is Haar. Here `V` is an SU(2) quaternion, `<.,.>` is the inner product on `S^3`, and `0 <= K <= 6 beta = 14.3388` for the six-staple four-dimensional Wilson row.

Indeed, with `U = cos(theta) + sin(theta) n.sigma`, normalized Haar measure is `(2/pi) sin^2(theta) d theta dn`, and

`Z(K) = (2/pi) integral_0^pi exp(K cos theta) sin^2(theta) d theta = 2 I_1(K)/K`,

whose limit at zero is one.

For two actual rows `p = p_{K,V}` and `q = p_{K',V'}`, the optimal exact-agreement probability is

`A(p,q) = integral min(p(U),q(U)) dU = 1 - TV(p,q)`.

This is an actual neighboring-row quantity, not the Gaussian equal-width approximation and not a response derivative. Group rotations reduce it to a low-dimensional integral. In particular, equal rows have `A=1`; opposite equal-strength rows have the exact control

`TV(p_{K,V},p_{K,-V}) = L_1(K)/I_1(K)`,

where `L_1` is the modified Struve function. Its small-`K` behavior is `4K/(3 pi)`, consistent with `E_Haar |<U,V>| = 4/(3 pi)`.

YM-K31A2's uniform density floor gives a rigorous but usually very weak lower bound

`A(p,q) >= c_* = K_max exp(-K_max)/(2 I_1(K_max)) >= exp(-2 K_max)`,

for `K_max = 6 beta`. Maximal coupling uses the actual overlap rather than paying this worst-case uniform minorant at every update.

## 2. A maximal-coupling sampler

A direct sampler uses only the two heat-bath generators and pointwise log-density ratios.

1. Draw `X ~ p` and `r ~ Uniform(0,1)`. If `r <= min(1,q(X)/p(X))`, set `Y=X`.
2. Otherwise independently draw proposals `Y ~ q` until acceptance with probability `max(0,1-p(Y)/q(Y))`, and retain that `Y`.

The first branch has density `min(p,q)` and probability `A`; the failure branch samples the residual `(q-p)_+/TV`. Thus the joint law has marginal laws `p,q` and `P(X=Y)=A`, hence is maximal. For `K,K' > 0`, the required ratio is

`q(U)/p(U) = [K' I_1(K)/(K I_1(K'))] exp(K'<U,V'>-K<U,V>)`.

Use its logarithm, with scaled Bessel logarithms to avoid overflow, and the continuous Haar limits when `K` or `K'` is zero. The Bessel factors cancel only when `K=K'`. Rejection sampling supplies the residual's `TV` normalizer automatically.

This sampler immediately proves the healing statement for one update: if the two pins are identical, then `p=q` and the first branch always accepts. If the only initial difference is the link currently being updated and no earlier update has spread it, its staples and conditional laws agree, so that difference can be removed exactly. This does **not** solve fixed-schedule `R_T`: an adversary can place the initial link after earlier blocks have acted, and subsequent updates can create or move differences.

For a small relative rotation of equal-strength rows, the first-order disagreement probability is generically nonzero. Maximal coupling minimizes the immediate expected Hamming cost, but it does not remove the local linear response that made derivative transport expand in GLUE14. The genuinely untested question is multi-step/global coalescence, not another infinitesimal derivative.

## 3. Block-kernel admissibility

YM-GLUE4 resamples all links of `W` jointly from `gamma_W(.|pins)`. If a plaquette contains two free links of `W`, those links are not conditionally independent. A sequential single-link heat-bath sweep has `gamma_W` as its invariant law, but its finite-time transition is generally not `gamma_W` itself.

Consequences:

- For a single-link block or a proved product block, the maximal sampler can be inserted directly into the prescribed block update.
- For an interacting block, inserting one internal sweep changes the block kernel. A pilot must call this a refined dynamics and recompute its schedule, cone, `r`, and `R_T`.
- Claiming the original large-block `R_T` requires a coupling of the actual joint block rows, or a theorem transferring the refined result with all costs accounted for. Whole-block exact agreement is sufficient but is not supplied by merely maximizing each internal one-step agreement.

The fixed schedule also matters. An adaptive rule that first updates whichever link initially differs is outside the common fixed-schedule problem and cannot establish its uniform `R_T` bound.

## 4. Static pinned-block influence needs a limit statement

Let `gamma_0,gamma_1` be two pinned block laws on `N` links, and let `P_0,P_1` be the corresponding internal single-link heat-bath kernels. Start a coupled internal history from arbitrary configurations and let `mu_S^0,mu_S^1` be the two marginal laws after `S` internal sweeps. For raw Hamming distance `d <= N`,

`W_d(gamma_0,gamma_1) <= E d(X_S,Y_S) + N TV(mu_S^0,gamma_0) + N TV(mu_S^1,gamma_1)`.

This follows from the transport triangle inequality and `W_d(mu,nu) <= N TV(mu,nu)`. If both internal chains converge, taking `S -> infinity` gives

`W_d(gamma_0,gamma_1) <= liminf_S E d(X_S,Y_S)`.

Coalescence is absorbing only when every condition seen by future updates is also identical. With different fixed exterior pins, equality of the current interiors can be broken by a later boundary update. Thus interior agreement need not be monotone, and an `ever agreed` statistic is not a terminal coalescence bound. A finite-`S` common-start run without a convergence remainder is only an observation about the finite-time kernels. It is not a certified static row bound. Independent approximately stationary starts do not remove this distinction.

For `R_T` this extra step is unnecessary and inappropriate: there the finite-time histories from the prescribed starts are exactly the object to measure.

## 5. Required quantities and controls in any future registration

A future dynamic pilot should report all of the following separately:

- expected raw final Hamming cost;
- an upper bound on gauge-modulo cost obtained from a **fixed, deterministic gauge choice** (any chosen gauge gives a valid upper bound);
- whole-block exact-agreement probability;
- distribution of residual disagreement locations, including the collar `F_l^+`;
- comparison with the same starts, streams, and schedule under the prior common-noise/transport coupling.

It must implement the common exterior history and the fixed structural cone of GLUE4. Raw single-link exact agreement alone does not control the gauge-quotient cost.

Minimum exact controls are:

1. identical rows: agreement probability one and unchanged marginal samples;
2. independent repeated marginal tests against the exact one-link heat-bath law;
3. opposite rows: agreement `1-L_1(K)/I_1(K)`, checked against deterministic quadrature;
4. the uniform-minorant all-success control, without confusing its binary failure probability with expected Hamming cost;
5. planted-wrong-kernel and planted-wrong-gauge tests that the analysis must reject.

Start classes must be fixed before seeing output and should include flat pins, center-related pairs, the R34 staple-cancellation geometry, rough deterministic pins, and separately labeled typical thermal starts. Typical thermal starts cannot replace the supremum over `U,u`.

## 6. Stop/go rule

**Stop before any GPU implementation now.** The analytic result does not yet justify it: the exact one-link sampler still needs a CPU reference control, and an interacting-block experiment needs a declared refined-dynamics or static-limit interpretation.

A later registered CPU pilot can be considered only with fixed schedule, `T`, sample sizes, streams, start classes, predictions, analysis code ownership, and an independent cross-family reduction plan. Within that pilot:

- a failed exact control stops the experiment;
- failure of maximal coupling on one start class rejects that coupling/schedule for the diagnostic, but does not prove `R_T >= 1`, since another coupling may do better;
- improvement on typical starts alone does not justify a proof attempt or a larger run;
- even normalized cost below one on every tested adversarial start is only evidence for a subsequent analytic/worst-case investigation, not the required supremum and not a mass-gap certificate.

The next useful paper step is therefore either an exact CPU control registration for the **single-link fixed schedule**, or an analytic interacting-block row factorization/coupling theorem. Launching another glueball scan or a generic large-block CUDA experiment would not answer the question isolated here.

## Review record

A separate read-only same-family adversarial researcher checked the normalization, overlap control, sampler, block admissibility, static-limit inequality, and coalescence wording. Its one finding was that the Bessel factors do not cancel in `q/p` for unequal strengths; the exact ratio above is the incorporated correction. The non-absorbing nature of interior agreement under unequal exterior pins was caught and repaired in the coordinator's preceding self-review. No external or cross-family review has yet been obtained.
