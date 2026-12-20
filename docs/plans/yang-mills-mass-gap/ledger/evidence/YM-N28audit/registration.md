# YM-N28audit — registration of two small checks

Registered before either program was run. Both programs use only the Rust
standard library, run on one core at `nice -n 19`, under 0.5 GB, with no GPU
and no access to any Monte Carlo stream. Neither touches archived data; they
inform the audit note `notes/YM-N28audit-opus-review.md` and change no
registered decision of N28, N28b or N28c.

## Check A — end-to-end counterexample search for the N28 and N28b witnesses

Source: `Rust/exact-transfer/examples/ym_n28audit_witness_search.rs`.

Design. Finite positive transfer models at n=6, T=24, with a unique vacuum
(eigenvalue 1) and excited states distributed over the four charge sectors of
Z2 x Z2 (sector 0 neutral, holding the vacuum). Excited n-step weights x_i are
drawn so that g = sum x_i < g_* and the seed condition
kappa_n = 2 log(1+g) - log(1+sum x_i^2) <= d holds; spectra failing it are
discarded. Draws favor the adversarial region: g close to g_*, one or two
dominant states, and degenerate states placed in different sectors so that a
nontrivial observable can couple them (zero transition energy). For each
nontrivial charge c there is a class whose real symmetric observables connect
sector s to sector s+c only, so the vacuum couples to sector c only and every
diagonal element vanishes; they are normalized so that the largest row
Euclidean norm is 1 (a hypothesis weaker than operator norm 1, which is all
the proof uses). The rest-scalar class uses charge-preserving real symmetric
observables with diagonal entries, normalized by the largest absolute row sum
(so operator norm at most 1), with the exact thermal mean subtracted. Vacuum
couplings are log-uniform over seven decades so that the vacuum signal ranges
from far below to far above the nuisance allowance. Each class has two
candidate observables. Correlators are the exact periodic traces; interval
enclosures are either exact or randomly widened (still valid). The reduction
is the registered one: t=0..3, allowance Delta (g_*^4 nontrivial,
4(g_*^4+g_*^8) rest), grid 10^-8, largest grid x with r_t(x) <= (L-Delta)/U,
class weight x^n maximized over candidates and t; N28b stages with
q = g_* - S + m, H = q^3 g_*, allowance H or 4(H+H^2), at most ten stages.
Floating point (f64) throughout; this is a search, not an exact proof.

Also run the YM-N25r three-level example (energies 0, 2, 2.5; odd observable
coupling only the two excited states, plus an optional vacuum coupling
epsilon) through the same reduction with the registered allowance and with
the allowance set to zero.

Recorded quantities: number of legal trials; maximum of certified class
weight over the true largest weight of its sector; maximum of S/g_*; minimum
of q minus the largest true weight over all stages; maximum nuisance over
allowance; number of interval incompatibilities.

Decision rule. Any trial with a certified weight above its sector maximum by
more than relative 10^-6, S >= g_*, q not above the largest true weight, a
nuisance above its allowance, or an incompatibility, is a candidate
counterexample; it is printed in full and must be rechecked in exact rational
arithmetic before any verdict relies on it. Otherwise the search is recorded
as numerical evidence only (no proof).

Predictions. No candidate counterexample for either N28 or N28b. In the
N25r example the zero allowance produces a false exclusion of d=1/45 (one
certified weight near e^-3 > g_*), and the registered allowance produces zero
weight.

## Check B — calibration of the registered pooled standard error

Source: `Rust/exact-transfer/examples/ym_n28audit_se_coverage.rs`.

Design. For four stream layouts taken from the blind reader's reported
retained bins (G6: four streams of 176 and two of 320 bins, group size 16;
c: 96, 96, 144 bins, group size 16; d: 24 bins with group size 8 and 80 with
group size 16; e: three streams of 12 bins with group size 4 and two of 32
with group size 16), simulate bin means of one statistic with true mean 0 as
a stationary Gaussian AR(1) per stream with lag-one coefficient rho in
{0, 0.5, 0.8, 0.9, 0.95, 0.98}, streams independent. Compute the registered
standard error exactly as in the N28 registration (per stream: maximum over
group sizes B in {1,2,4,8,16} up to B_j of the sample variance of contiguous
group means over the group count; pooled weights proportional to retained
bins; within = sum w_j^2 times the largest stream variance; between =
K/(K-1) sum w_j^2 (mean_j - pooled)^2; SE = sqrt of the larger) and record the
two-sided noncoverage frequency of the interval pooled +- k SE for k = 3, 6,
10. An alternate model uses unit-variance Student-t (3 degrees of freedom)
innovations at rho = 0.9. Replications: 10^6 per layout and model.

Decision rule. Descriptive only. The results enter the audit's statement
of how the uncertainty event is calibrated; they do not alter any registered
decision.

Predictions. At rho = 0 the k=6 noncoverage is below the resolution of the
run for G6 and c. Noncoverage increases with rho. For the few-group layouts
d and e the k=6 noncoverage at rho >= 0.9 is at least 10^-4 per statistic.
