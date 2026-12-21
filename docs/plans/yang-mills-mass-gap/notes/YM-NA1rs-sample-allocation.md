# YM-NA1rs. Pre-acquisition power and sample allocation design

## Result and objective

The sealed pilot at 7c4ab7cb05f643807eca8e45ee73fbe0538c5a66
provides a conditional-energy gap estimate and paired error for the
fixed broad observable. Its point gap is 18.4% of the lower endpoint,
above the registered 10% narrowness criterion. The sample size alone
cannot close a genuine gap of this size. This design proposes a
bounded screening stage to examine longer inner evolution and a
cube/outer allocation calculation before spending on precision.
No additional acquisition or variance decomposition was executed in
preparing this design.

## 1. Margin and pilot-based size projection

Keep the NA1rp empirical decision rule. Define the raw-energy
narrowness margin

    M = 0.10 L - G,       G = U - L.

At a positive lower endpoint, the registered rule is equivalent to

    M_hat >= 3 (s_G + 0.10 s_L),
    L_hat - 3 s_L > 0,

with REVIEW first if G_hat < -3 s_G. This uses the paired gap errors
and separate lower errors, exactly as registered. An exact
jackknife of the difference M could improve planning, but it does
not replace the existing decision threshold.

The pilot has N_0=300, C_0=8, inner length 20, and

    L_hat = 10.1321699343,    s_L = 0.7824393207,
    G_hat = 1.8664069129,     s_G = 1.3117080157,
    G_hat/L_hat = 0.1842060413,
    M_hat = -0.8531899195,
    S_0 = s_G + 0.10 s_L = 1.3899519478.

The target currently requires M_hat >= 4.1698558434.
The pilot cannot distinguish a truly wide gap from a fluctuation;
the negative point margin means the point-based sample-size
projection at inner length 20 is infeasible, however large N.

For planning only, assume a fixed cube count, inner length,
outer sampling law and effective error coefficient, with
s_L(N),s_G(N) proportional to sqrt(N_0/N). If the true
planning gap fraction is r=G/L<0.10 and L remains near the
pilot value, the number of configurations for an expected point
margin to clear the three-error criterion is

    N_threshold = ceil[N_0 {3 S_0 / (L(0.10-r))}^2].

If r>=0.10 there is no finite sample size under this model.
A second condition is N > N_0(3 s_L/L)^2, giving N>=17 at
the pilot coefficient and lower value, so the gap is the dominant
cost here.

For a planning probability of about 80% of clearing the empirical
threshold under a hypothetical normal margin fluctuation, a conservative
standard deviation for M_hat is S(N) by the covariance inequality.
Replace 3 by 3+0.842 in the formula. This is a working planning
approximation, with no assigned coverage for the actual Markov chain
or the registered empirical criterion.

| Assumed true r | N_threshold | N at 80% planning target |
|---:|---:|---:|
| 0 | 5,082 | 8,334 |
| 0.010 | 6,273 | 10,289 |
| 0.025 | 9,034 | 14,816 |
| 0.050 | 20,325 | 33,335 |
| 0.075 | 81,298 | 133,337 |
| 0.090 | 508,111 | 833,357 |
| 0.100 or larger | infeasible | infeasible |

Numbers are deterministic arithmetic projections using the pilot
errors, rounded up to whole configurations. The values in the 80%
column are planning magnitudes, and any actual run count is rounded
up to a multiple of 25. At the measured t=20, C=8 rate (approximately
0.085 s/configuration after about 7 s burn-in), even a zero-gap
N_threshold run would take about 439 s, whereas the 80% planning
size would take about 715 s. The latter exceeds a 600 s run cap.
At r=0.05 the expected-threshold size alone would take about 29 min.
There is no justification to fund this variance-only extrapolation
at t=20 from the current point estimate.

## 2. Allocate cube draws by conditional variance

The current 25-block SE combines within-configuration cube/fork
noise with variation and correlation across outer configurations.
Simply multiplying cube draws by four cannot guarantee a factor
two reduction in SE.

For either quantity H=L or G, write H_ij for the signed weighted
contribution of cube j at outer configuration i, and use the
same raw values and weights as the registered reducer. The translate
is shared within a configuration. With the same conditional
independent-draw idealization as NA1rp, conditioning on the whole
outer field and translate gives

    Var(Hbar_i) = Var(E[H_ij | outer_i, translate_i])
                  + E[Var(H_ij | outer_i, translate_i)]/C.

The conditional centered contribution has no serial covariance
between outer configurations if their auxiliary streams are
independent. At a fixed inner length and geometry, this motivates

    N s_H(N,C)^2 approximately A_H + B_H/C,

where A_H includes the long-run outer-field/translate variation
and B_H is the expected conditional cube/fork variance. The
sealed t=20 raw file already has eight contributions per
configuration. An offline analysis of that file can estimate

    B_hat_H = (1/N_0) sum_i [sum_j (H_ij-Hbar_i)^2/(C_0-1)],
    A_hat_H = N_0 s_H(N_0,C_0)^2 - B_hat_H/C_0.

No new Markov-chain data are needed for this analysis. The within-
configuration variance estimator and the same signed per-cube products
should be independently replayed as a separate analysis before relying
on the allocation result. The finite-block estimate of A_H may be
negative through noise. Keep and report that raw estimate, use zero as
a lower planning floor only, and also evaluate sensitivity to the
no-cube-reduction case. The signed energies themselves are never clipped.

For a candidate C, define

    K(C) = sqrt(A_G+B_G/C) + 0.10 sqrt(A_L+B_L/C).

The empirical threshold cost at positive planning margin M_plan
is approximately

    N(C) = ceil[{3 K(C)/M_plan}^2],

or replace 3 with 3.842 for the hypothetical 80% planning target.
The positivity check additionally requires
N > [3 sqrt(A_L+B_L/C)/L_plan]^2. For a fixed time budget, minimize
N(C) times the marginal cost per configuration over C=8,16,32,64,
subject to the registered memory and runtime limits. The candidate
count is selected by this cost model before any confirming data.
Use measured screening rate for the chosen t and C; for other cube
counts use a transparent workload projection and disclose uncertainty.

As a sensitivity calculation only, suppose the same fraction phi of
N_0 s_H^2 comes from cube noise for both H=L,G at C=8.
Then N(C)/N(8) is approximately 1-phi+phi*8/C.
At r=0 and unchanged L the 80% planning sizes are approximately:

| Cube draws C | phi=0 | phi=0.5 | phi=0.8 | phi=1 |
|---:|---:|---:|---:|---:|
| 8 | 8,334 | 8,334 | 8,334 | 8,334 |
| 16 | 8,334 | 6,251 | 5,001 | 4,167 |
| 32 | 8,334 | 5,209 | 3,334 | 2,084 |
| 64 | 8,334 | 4,688 | 2,501 | 1,042 |

Thus an increased cube count can be valuable only to the extent that
the measured error is from within-configuration draws. For the fixed
geometry the outer work per measurement is about 33.18 million
torus link updates, independent of C. The copy flow work is about
327,680*(C+1) link steps, and the conditional update work is
4*3*t*C*64 link updates. Larger C raises the flow/update cost, so
the marginal gains at C=64 are not free. The count-based cost proxy
assumes common throughput per link purely for screening a handful
of candidates; actual per-link costs and GPU occupancy differ.
The calibrated producer already supports these cube counts with
the same label batching and four-fork logic.

## 3. Proposed bounded staged design

These are candidate acquisition tables for PI review and separate
registration. They are not execution authorization.

1. **Offline allocation calculation.** Apply the estimate above to
   the sealed t=20 pilot and replay it independently. Compute
   the cost proxy with the t=40 workload for C in {8,16,32,64};
   use both the fitted and conservative cube variance fractions.
   As a robust first screening default choose C=32 if the fitted
   G cube-noise share is at least one half and the cost proxy
   predicts no more than 1.6 times the C=8 workload, otherwise
   C=8. This rule is made before the added decomposition is read.
   The prediction that C=32 is preferable is conditional on the
   cube-noise share, not asserted from the current block SE.

2. **Longer-inner screens.** Keep beta=2.3235, n=2, W=8, L=24,
   fixed broad X at step 5, eps=0.25, therm=500, separation=5,
   outer_or=4, inner_or=2, single precision and the same six
   component output. First screen t=40, N=600,
   C chosen by step 1, on a newly checked/registered seed pair.
   Use an acquisition cap of 600 s, no retry if capped. If it is
   not eligible for the confirming run below, screen t=80,
   N=600, same C, disjoint new seed pair, and the same cap.
   There is no automatic third screen. The exact seed pairs and
   CLI are frozen in each acquisition registration before launching.

   The physical reason to lengthen t is the NA1r identity
   G=(m-a_t)^2+Var_pi(K^t f) in expectation at equilibrium.
   The retained equilibrium-start variance decreases under the
   invariant Markov contraction. Exterior-start predictor bias
   need not decrease monotonically, so the combined gap is measured
   again at each screen. A longer chain can reduce a true gap,
   whereas more outer observations only improve its estimate.

3. **Eligibility and confirmation.** For each longer-inner screen,
   run the registered three-reader gate and calculate its own
   L_hat,G_hat,s_L,s_G. If the primary is already EMPIRICALLY
   NARROW, report that screen by its own registered decision
   and stop. If REVIEW or schema/reader failure, stop for
   instrument/sampling review. Otherwise define

       M_plan = (0.10 L_hat - G_hat) - (s_G+0.10 s_L),
       L_plan = L_hat - s_L.

   This deliberately uses a one-error conservative planning margin,
   not a confidence interval. Only consider confirmation if
   M_plan>0 and L_plan>0. Calculate screen-specific A_H,B_H from
   the raw cube contributions and block errors using the
   independently replayed procedure. Using the 3.842 planning
   factor, compute N(C) for each candidate. Round up to multiples
   of 25 and require N>=300, with an outer separation at least
   the registered 5 composites. Incorporate burn-in and measured
   screening per-configuration time plus a 20% planning reserve;
   reject a projected run over 600 s. Choose the eligible
   C and N with smallest projected wall time (ties choose smaller C).
   If no candidate is eligible, advance to the second and final
   screen or report UNRESOLVED if already at t=80. Do not spend
   merely reducing SE at a nonpositive or impractically small
   planning margin.

   Confirmation uses the single selected t,C,N, fixed observable,
   independent seed pair and specified geometry in a new,
   pre-data-reviewed registration. The screening samples are
   not pooled into the confirming estimates. This avoids reporting
   a data-selected t as though it were chosen before the confirming
   data. One acquisition and the unchanged raw-energy empirical
   rule, with both independent readers and the same tolerance.
   If the confirming run fails the criterion, preserve UNRESOLVED
   or REVIEW and stop. No sample-size top-up based on a nearly
   passing result.

4. **Autocorrelation check.** The N scaling above assumes stable
   per-configuration long-run variance. Recompute empirical
   margin and lower block errors on the new screens; include a
   comparison at 12 and 25 contiguous blocks as a diagnostic,
   and inspect whether the estimated variance coefficients have
   stabilized. Do not change the registered 25-block decision.
   If the 12-block error of either L or G exceeds 1.5 times
   its 25-block error, a separate outer separation/thermalization
   experiment is needed before using the power projection; do
   not increase N automatically. All statistical errors here
   remain empirical.

## Scope and stop condition

The prior pilot shows compatibility of the paired gap with zero
but insufficient precision for the 10% narrowness statement.
These proposals are designed to test and possibly reduce the finite
inner residual, then acquire precision only if the measured margin
and attainable error warrant it. The root-N and normal calculations
are heuristic allocation tools, with no proven coverage, target
equilibrium error, or continuum consequence. No acquisition was
started for this design. The next concrete action is PI review,
then offline analysis of the sealed pilot under an independently
replayed variance decomposition.
