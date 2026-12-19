# YM-CMV4. Posterior tail conditional information pays averaged coupling

## Proposed result

An exponentially small conditional mutual information between a changed
coarse cube and the entire distant fine field, given the other coarse
coordinates, suffices for the *averaged* local posterior coupling
premise of CMV2. The proof does not assume uniform mixing at all
fine pins. It uses conditional information on the actual joint
fine–coarse probability law, including the unobserved native tag
mixture and noise.

This gives an averaged alternative to the hereditary score bound
in CMV3. It pays the coarse update energy in CMV2. If that coarse
inequality has a nonzero oscillation defect, the separate coarse
conditional-mean oscillation comparison is still required.
Neither the joint conditional information bound nor the other
physical inputs of CMV2 are established here.
Paper candidate pending independent review. No measurements or
Lean execution.

## 1. Tail information condition

Use the actual one-step two-level joint law of CMV2 Section 1,
with a coarse cube \(W_y\) and its chosen near fine cube
\(V_0\). Use the disjoint partition \(T_j\subset V_j\)
from CMV3, assigning \(T_0=V_0\).
All other pieces cover the exterior of the near cube.
Write
\[
  A=Y_{W_y},\quad B=Y_{W_y^c},\qquad
  D_r = F_{\cup_{\|j\|_\infty=r}T_j},\qquad
  C_r=F_{\cup_{\|j\|_\infty>r}T_j}.
\]
Here \(r\ge1\) is an integer shell radius, in units of the fine
cube side. Empty shells are allowed and give zero information.
The maximal radius is finite on each fitting torus.

Assume the following tail information estimate, uniformly in
the choice of coarse base and with \(\mathfrak a\ge0,\kappa>0\):
\[
   I_\nu((C_r,D_r);A\mid B)
                    \le \mathfrak a\, e^{-2\kappa r},
                        \qquad r\ge1 .                           \tag{1}
\]
Mutual information is in natural-log units, with conditional
information defined as the expected relative entropy of the
two conditional marginal laws. In particular
\[
 I_\nu((C_r,D_r);A\mid B)=
   \mathbb E_{A,B}\operatorname{KL}
        \left(\nu(C_r,D_r\mid A,B)\ \Vert\
                                      \nu(C_r,D_r\mid B)\right).
\]
The posterior conditionals in this formula are the ordinary
fine conditionals after averaging over the native unobserved
tags and noise. They are not a posterior with independent tag
seeds or with imposed exterior fine pins chosen adversarially.

Then CMV2's averaged disagreement hypothesis, in the disjoint
piece version of CMV3, holds with
\[
           \alpha=\kappa/2,\qquad
           \delta=\frac{\sqrt{2\mathfrak a}}{1-e^{-\kappa}} .     \tag{2}
\]
These constants are independent of the size of the fitting torus
and the number of distant pieces. In particular a vanishing
\(\mathfrak a\) along a family with common positive \(\kappa\)
gives vanishing \(\delta\) for the reverse variance comparison.

## 2. An average comparison at common revealed values

First sample \(B\) from its actual marginal, then sample the
two coarse cube values \(A,A'\) conditionally independently
given \(B\). This is exactly the coarse heatbath pair of
CMV2. Its two components have the correct coarse marginal.
We will couple the actual finer posteriors given
\((A,B)\) and \((A',B)\).

Consider any stage with exterior shell coordinates \(C_r\)
already sampled in both fine configurations. On the event
that they agree, denote their common value by \(c\).
For each fixed coarse resampling pair \(a,a',b\), the measure
\(\lambda_{a,a',b}(dc)\) of their common exterior value
on the event of agreement is a subprobability measure.
Since the two fine marginals are the corresponding posteriors,
\[
 \lambda_{a,a',b}\le \nu(C_r\in dc\mid A=a,B=b),\qquad
 \lambda_{a,a',b}\le \nu(C_r\in dc\mid A=a',B=b).                 \tag{3}
\]
The domination concerns the shared reveals before the first
mismatch; their distribution need not be either posterior
conditional law normalized on the event.

Let \(p_{a,b,c}\) denote the law of \(D_r\) conditional on
\(A=a,B=b,C_r=c\) and let \(p_{b,c}\) denote the conditional
law given \(B=b,C_r=c\) in the *original joint law*.
The latter is well defined on the relevant common support.
On the no-previous-mismatch event, use maximal coupling
of \(p_{a,b,c}\) and \(p_{a',b,c}\). Its mismatch probability
at that stage is their total variation distance.
By triangle inequality through \(p_{b,c}\) and (3), the
conditional expected probability of a first mismatch there
is at most
\[
 \int \nu(dc\mid a,b)\,
                    \mathrm{TV}(p_{a,b,c},p_{b,c})
 + \int \nu(dc\mid a',b)\,
                    \mathrm{TV}(p_{a',b,c},p_{b,c}).              \tag{4}
\]
Integrating over the coarse resampling pair turns each
term into the same actual average over \((A,B,C_r)\).
This step requires the coarse observations' correct
marginals, and does not require independence of
\(A\) and \(C_r\) after conditioning on the other observation.

Pinsker's inequality in event-total-variation convention
is \(\mathrm{TV}(p,q)^2\le\operatorname{KL}(p\Vert q)/2\).
For completeness it follows by applying the relative entropy
inequality to the partition consisting of an event and its
complement. Binary relative entropy as a function of its first
probability has second derivative \(1/[x(1-x)]\ge4\),
with value and derivative zero at the second probability.
Thus it is at least twice the squared event-probability
difference. Taking the supremum over events gives the stated
bound, including endpoint cases by limits.
By Pinsker and Cauchy–Schwarz the averaged expression (4)
is bounded by
\[
               \sqrt{2\,I_\nu(D_r;A\mid B,C_r)} .               \tag{5}
\]
This proof avoids estimating a covariance under a worst
pin value or a path of intermediate observations.

## 3. Simultaneous coupling on outer shells

Sample the far shells in order of decreasing radius;
each shell consists of the **entire** collection of
fine pieces at that radius. Before the first mismatch,
use the conditional maximal coupling just described.
After a mismatch, choose any conditional coupling of the
two individual posterior shell laws given their respective
reveals; this retains the exact two marginals.
Finally sample the near piece under each posterior conditional
given its full sampled exterior. Sequential conditional
sampling provides a coupling of \(\nu(F\mid A,B)\) and
\(\nu(F\mid A',B)\) with measurable conditional choices,
for example using the minimum and remaining residual densities.

The chain rule for the conditional information in (1)
gives
\[
    I_\nu(D_r;A\mid B,C_r)
         \le I_\nu((C_r,D_r);A\mid B)
         \le \mathfrak a e^{-2\kappa r} .
\]
This follows directly by expanding the log likelihood ratios
of the joint pair \((C_r,D_r)\) into the marginal ratio
for \(C_r\) and the conditional ratio for \(D_r\), and
averaging; conditional information is nonnegative.
Equation (5) bounds the probability of the first mismatch
at shell \(r\) by \(\sqrt{2\mathfrak a}\,e^{-\kappa r}\).
For a piece \(T_j\) of radius \(r\), any mismatch requires
a first mismatch at some shell of radius \(s\ge r\).
Consequently
\[
 \mathbb P(F|_{T_j}\ne F'|_{T_j})
       \le \sum_{s\ge r}\sqrt{2\mathfrak a}e^{-\kappa s}
       \le \frac{\sqrt{2\mathfrak a}}{1-e^{-\kappa}}
                                      e^{-\kappa r}.             \tag{6}
\]
This proves the averaged coupling condition of CMV2 with
(2). Coupling a whole shell at once is important: (1)
bounds the information of the whole exterior tail, and
no extra multiplicity for the number of pieces inside one
shell is needed in (6). The later weighted oscillation
charge of CMV2 still has its finite \(K_\alpha\) constant.

The exact posterior marginals are used twice: to justify
the subprobability comparisons (3), and to pay the
local near-cube energy in CMV2 (9). The actual output
law is used in choosing the heatbath pair and in
averaging (4). No equality of a marginal with the
coarse input of some different history is required.

## 4. Consequence and limits

With the posterior and ordinary coarse variance inequalities
of CMV2, (2) replaces the averaged coupling constant in
its fine variance comparison. In particular if the coarse
inequality has zero defect, the fine defect charge from
distant disagreement is bounded by
\[
       \frac{a}{\omega_c}\,
           \frac{\sqrt{2\mathfrak a}}{1-e^{-\kappa}}\,
                       K_{\kappa/2}^{\,2}
\]
in units of \(\varepsilon/\omega\) in CMV2 (7).
No growth in the number of outer cube bases is present;
the fine-grid shift averaging of that comparison is unchanged.

Information control in (1) is an average in the actual joint
law. It does not bound the worst possible prescribed pair of
observations and therefore cannot by itself bound the coarse
oscillation term in (4) of CMV2 when its defect is nonzero.
The defect may in practice vanish after the ordered returns,
but a volume-growing worst-oscillation coefficient cannot
be ignored without a separate bound or a sufficiently
strong specified decay of that defect.

The tail estimate (1) is a distinct missing input from
CM1's local output influence, which concerns dependence of
different coarse variables. It asks for information about
the full distant fine configuration remaining in a coarse
cube after observing the rest of the coarse field.
The interpolation covariance of CMV3 would provide a
strong pointwise alternative, whereas (1) could be easier
to establish with averaged posterior entropy estimates.
Forward locality alone does not give it, as shown by
the two-spin control in CMV2.
