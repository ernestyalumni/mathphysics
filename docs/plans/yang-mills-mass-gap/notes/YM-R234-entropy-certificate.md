# YM-R234 | Formal finite recursion from a cost profile to the Wilson ratio

## Result

Under the numerical cut assumptions below, one finite weighted bound implies
\[
       50 Z_t(m,2m,2m,2m)^2<53 Z_t(2m,2m,2m,2m).
\]
Here the two terms are the actual Wilson partition integrals of YM-R168. A common dyadic profile, bounded and vanishing at each fixed dyadic index as the length multiplier grows, suffices for the frequent Six test at **one fixed integer multiplier**. This is an implication from numerical hypotheses. It does not construct their realizations on Wilson fields.

## Labels

**kernel-checked** for the conditional consequences of the stated Lean predicates. **conjectured** for their use with the analytic optimizers, actual mutual informations and physical heat costs. The mathematical sources are YM-R227 (1) and (9), the residual variant YM-R232 (5) and (7), and the prior partition and growth statements of YM-R168. No new sample of a Wilson law. The separate replay and statement review are assigned to YM-R234r.

## Evidence

### 1. A one-step estimate

The additions use namespace YMR234. In EntropyStep.lean the predicate Step with real arguments \(t,q,C,a,b\) permits different witnesses at every error \(\varepsilon>0\). The data of a Cut are positive reals \(d,Q\) and real numbers \(D,E,P\) with
\[
 \begin{split}
    (qd)^2 E&\le t Q D,\qquad
       D\le (qd)^2 E/(2tQ)+ C,\\
    P&\le dD,\qquad
       d(b-\varepsilon)-qd a\le P-qdD .
 \end{split}
\]
In the intended application \(a,b\) are input and output mutual informations, \(D,E\) are the mean entropy and square-root gradient energy at an optimizer, \(P\) is its observation objective before subtracting \(qdD\) and \(C\) is an upper bound for an additive defect. The first two inequalities concern the same optimizer. The last comparison includes the passage from an actual family of labels to the optimized objective. If an approximating cost differs from \(C\), the Cut inequality must still be satisfied. For example, for an untruncated weight limit with a continuous positive-time cost one can use the limit of the aggregate numerical estimates or pass to a common upper bound with slack.

For this last point there is an elementary numerical conversion. If the first three inequalities hold at \(C+\eta\), \(0<q<1\), and the last holds at error \(\varepsilon/2\), subtract \(2\eta\) from \(D\), \(2tQ\eta/(qd)^2\) from \(E\) and \(2d\eta\) from \(P\). Then both optimizer inequalities with \(C\) and the projection inequality hold. The final right side decreases by \(2d(1-q)\eta\), at most \(d\varepsilon/2\) if \(\eta\le\varepsilon/4\). These variables are numerical only. The Cut predicate does not require their nonnegativity or the existence of probability laws representing them. This optional conversion is a paper observation.

At \(t>0,\ q\le1\), optimizer_entropy and information_step yield
\[
                    D\le2C,\qquad b\le q a+2(1-q)C,
\]
where the first assertion refers to any one Cut. For ResidualStep the observed weight \(\omega\le16\) enters the Fisher inequality, \(D\ge0\) and \(qd\ge400(t+\sqrt t)\). At \(\theta=(qd)^2/(32t)\) the numerical premises include
\[
      E_x+E_y\le E,\quad E_y\ge0,\quad
      D\le D_x+8E_y,\quad E_W\le E_x+E_y/2,\quad D_x\le\theta E_W+C .
\]
Here step_of_residual proves Step with \(Q=16\). The proof uses \(\theta\ge5000\) and needs only \(\theta\ge16\) to combine the split bounds. Separately spin_oscillation proves \(72\pi t/(qd)<\log2\) under the size bound. The estimate of the derivative by \(72t/(qd)\) and the origin of the split inequalities remain analytic inputs.

### 2. Costs on one finite ring

In StripCost.lean, Chain numbers the values \(A_j\) **backwards** from the last observation. The \(j\)-th step takes \(A_{j+1}\) to \(A_j\). Let \(0\le q<1,\ t>0,\ V=(2m)^3\). For \(j<J\) assume Step at \(C_j\), and for \(J\le j<J+N\) assume Step at \(C_J\). In addition require
\(z\le2A_0,\ A_{J+N}\le12tV\). Then strip_budget gives
\[
 z\le 24tVq^{N+J} + 4(1-q)\sum_{j<J}q^j C_j
                         +4q^J(1-q^N)C_J .
\]
The left side can use any real number with the stated upper bound. The endpoint comparisons stand for the affinity and deletion bounds of YM-R227. If the last observation precedes the opposite layer, data processing is included in the first comparison. The proofs include empty groups of steps. The same conclusion follows by residual_budget for a list of ResidualStep witnesses.

In EntropyWilson.lean use \(z=\text{kappa}\ G\ t\ m\), given by twice the log of the short integral minus the log of the long integral. At \(m>0\), wilson_strict proves the strict ratio when the right side above is at most \(1/20\). It uses the positivity of both integrals and the rational lower bound \(2(x-1)/(x+1)\) for \(\log x\) at \(x=53/50\). Theorems wilson_six and residual_six give Six, and later gives CubeTest at \(1200m\) and StripTest at \(600m\) if \(m\ge512\), at the same parameter. For the numerical Witness the theorem frequent preserves the multiplier. No identification of the data with gauge-invariant observations is a field of that predicate.

### Scope of the numerical predicates

The distinction is exact. The following converses are paper observations originating in the YM-R234r scope audit. For \(t>0,\ 0<q\le1\), Step is **equivalent** to \(b\le qa+2(1-q)C\). In the reverse direction take any \(d,Q>0\), \(D=2C,\ E=2tQC/(qd)^2,\ P=dD\). These values work at every positive error. At \(q=0\), allowed by Chain, the Fisher condition reduces to \(0\le tQD\) and the entropy condition to \(D\le C\). Step is then equivalent to \(C\ge0,\ b\le C\), using \(D=C,\ P=dC,\ E=0\).

At \(m>0,\ t>0\) the unstructured Witness is equivalent to \(\mathrm{kappa}\le1/20\). For the converse, put \(J=0,\ N=1,\ V=(2m)^3\). Choose \(0<q<1\) sufficiently small that \(24tVq<1/20\). Take \(A_1=12tV,\ A_0=1/40,\ C_0=(1/20-24tVq)/(4(1-q))\), and extend the lists arbitrarily. The scalar Step holds with equality and the budget is \(1/20\). Thus a search for unrestricted witnesses alone cannot advance the Wilson estimate. The extra content needed for an application is a bound obtained independently from the laws on the cuts, with a common profile at the required scale.

### 3. The order of the limits

ProfileHits.lean takes \(q=1/64,\ 100\le m,\ t\le m,\ m\le 2^N\). Then first_term bounds the initial charge by \(1/40\) using \(m^6 q^{N+J}\le1\). Suppose \(C_j\ge0\) and
\[
          4q^jC_j\le f(L,j)\qquad (0\le j\le J)
\]
for a nonnegative family dominated by a common summable sequence in \(j\), with \(f(L,j)\to0\) at each fixed \(j\) as \(L\to\infty\). Theorem fixed_multiplier uses dominated convergence of the entire series and bounds both finite groups of costs by this series. It selects one positive integer \(L\) before testing frequency at the fine index. The hypothesis is that for arbitrarily large \(L\) there are frequent hits of the numerical tests at \(m=L M_i,\ t=\beta_i\) along the specified filter. The profile must work on the same hit as every other hypothesis, for the whole list on that hit. All lengths and numerical data can vary from hit to hit. The conclusion is Often with Six in the notation of YM-R168. It holds for arbitrary filters and functions \(M\). Passing to the later pressure tests needs the size threshold on the relevant hits, for example by \(M\to\infty\). For a physical application the interpretation of frequency as arbitrarily fine mesh requires that the chosen filter actually tends to fine meshes.

GateSplit.lean takes \(N=2^J,\ 16N\le m\le2^N\), still with \(100\le m,\ t\le m\). The elementary theorems lengths and fit give
\[
 d_j=\lfloor m/(8\cdot2^j)\rfloor\ge1,\quad
 8\cdot2^j d_j\le m\le16\cdot2^j d_j\quad(j\le J),\qquad
 1+Nd_J+\sum_{j<J} d_j\le\lfloor m/2\rfloor .
\]
For \(0\le C_j\le16^j F(L,j)\) the choice \(f(L,j)=4\cdot4^{-j}F(L,j)\) suffices. Theorem dyadic_often proves the conclusion for uniformly bounded nonnegative \(F\) tending to zero at each fixed \(j\). Neither lengths nor fit is called in dyadic_often. The length calculation and the bound on \(C_j\) are separate statements. The formal Step can use any positive real \(d\). No code identifies it with a distance or a heat time. In particular the lattice geometry, the conversion of a heat bound into \(16^j F(L,j)\), and the existence of eligible measurements or analytic estimates are outside the kernel check.

### 4. Reproduction

Use the five sources, schedule.md, release.md, check.sh, verify.py and lean-audit.txt in ledger/evidence/YM-R234. The driver requires a fresh YM-R134L stage at October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464, and the prior evidence tree specified in the driver. It uses a fresh temporary directory, pinned offline Lean 4.35.0 mathlib, and one compiler thread. The verifier takes both inputs and the transcript.

The first clean compilation passed 42 sources and 151 axiom reports. The restored 37-source baseline reproduced SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. The 28 new axiom reports list propext, Classical.choice and Quot.sound only. The complete 237-line log has SHA-256 33310530bf7e97a35363594340d04de3996fcef8d42982eaaa35de8e6a7750cb. All six alterations of the transcript listed in release.md were separately rejected. These checks of the verifier complement the compilation and do not replace it.

## Not done / not checked

GAP: the conditional optimizer, Fisher bounds, endpoint comparisons and a uniformly adequate profile are numerical premises. The kernel has not checked the analytic proofs leading to those quantities or produced the physical input. This result alone supplies no physical strip, continuum construction, continuum uniqueness or mass gap.

## Resume here

Test the residual bound on the actual maximizing families. A bound only on mean information along a heat transition cannot replace the asserted entropy-cost estimate in this generality, as illustrated by YM-R229.
