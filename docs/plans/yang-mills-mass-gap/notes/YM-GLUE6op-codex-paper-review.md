# Independent paper review of GLUE6op

**ACCEPT**, as a quantitative conditional-moment lower estimate, with the signed-witness wording clarification below. Reviewed `b19cf93bc`, the source's GLUE6o factorization and signed-correlation estimate, and the normalized arbitrary-prior and conditional-moment statements of GLUE6j. No numerical experiment, GPU or acquisition. The review does not establish failure of either proposed moment threshold.

## 1. Pin graph and tree

Use offsets relative to h, so b = -t+x. The 19 edges left after omitting the six cotree links can be ordered by their attachment to the growing component:

| Group | Edges added (unoriented) | Newly reached vertices |
|---|---|---|
| Shared negative x of D | 0 to -t, -t to b | -t, b |
| Negative u of D | b to b-u, b-u to x-u, x-u to x | b-u, x-u, x |
| Negative v of D | b to b-v, x to x-v | b-v, x-v |
| Negative transverse of X | 0 to -u, 0 to -v | -u, -v |
| Negative transverse of T | -u to t-u, t-u to t, -v to t-v | t-u, t, t-v |
| Positive time of X | x to x+t | x+t |
| Negative time of the R links | -t to -t+k, -t+k to k, for k=u,v | -t+u, u, -t+v, v |
| Negative other transverse of the R links | u to u-v, v to v-u | u-v, v-u |

Starting with 0, the 19 newly reached offsets are distinct on the fitting tori. The complete 25-link graph has precisely these 20 vertices. The retained graph is connected and acyclic because each edge attaches a new vertex. The six omitted links are distinct. In their displayed order they occur respectively in the negative-v square of D, negative-u and negative-v squares of X, negative-v square of T, negative-v square of R_u, and negative-u square of R_v. These are six different marked plaquettes. The first, third, fifth and sixth carry precisely the required negative reference signs; the other two carry positive signs. No cotree link occurs in a second marked square. Its incidence in unmarked action terms is allowed.

GLUE6o's anchor and separator membership checks carry through for every mask containing the eight required pin cells and leaving Y free. Rooted tree transport uses only these pinned links, so all local changes of frame are fixed in the conditional experiments. Gauge at a vertex of the free set presents no further condition on its links: the corresponding Haar-preserving coordinate change is still fixed by the common data. The rooted cotree variables change by common conjugation at h, and chordal caps about the center are invariant. The exact gauge-invariant odds in GLUE6j allow transporting all separator reference values and priors by the same fixed gauge.

## 2. Corrected experiment and true conditional weight

The six replacements are only in their six marked action terms. Left and right multiplication and inversion preserve quaternion chord, so the scalar-part changes are bounded by the six individual radii. Their sum times beta bounds the exponent difference before normalization, pointwise on source, hidden and separator values in the experiment. Keeping the other action terms with their actual pins is important. In particular all three positive spatial squares through D remain, and no additional unaccounted square can read D. With the six marked corrections the remaining negative-square contributions and four W,J Haar integrations are exactly the conditions needed for GLUE6o (3); conjugation of the three positive spatial squares through X,R removes X. Integrating X,T,V with Haar in the base experiment leaves the full F, with the only D dependence through those three remaining staples. Its conditional field has length at most 3 beta, giving the required mean bound even with the arbitrary unmarked factors. Opposite V reference values are then implemented as in GLUE6o (7), using the true integrated source weight on normalization. No conditioning of a free source on fixed D was used in the application to odds.

For any real observable f, applying the unnormalized density bounds to the integral of (f-a)^2 for all constant centers a proves (4) by minimizing. Applying the two directions to the sum and difference of the reference unit-variance observables gives the displayed ratio. If it is below one, the covariance in the true law is positive and
\[
\operatorname{Corr}_P(f,g) \ge
\frac{2\operatorname{Cov}_P(f,g)}{\operatorname{Var}_P(f)+\operatorname{Var}_P(g)}
=\frac{1-\operatorname{Var}_P(f-g)/\operatorname{Var}_P(f+g)}
       {1+\operatorname{Var}_P(f-g)/\operatorname{Var}_P(f+g)}.
\]
The hyperbolic subtraction and the zero-cost case yield (6).

For precision in the paragraph following (5), use the supremum of **signed** correlations in GLUE6o (8), since that equation upper bounds a signed integrated covariance and its lower bound is positive. The pointwise covariance is bounded above by the signed supremum times its positive standard-deviation factors, and the same Cauchy bound holds once the supremum is known positive. This yields a positive-correlation witness r > 97/521. Alternatively the absolute supremum suffices by changing the observable sign. Thus there is no sign-selection gap or adverse change to the odds.

## 3. Conditional probability and moment

Conditioning on all links except a selected cotree link freezes the 19-edge tree and every other cotree condition. Its rooted-coordinate map acts by left and right unit factors and is Haar preserving. The single-link tilt length is at most 6 beta on the stated nondegenerate tori. The pointwise conditional density at every quaternion is bounded below by exp(-6 beta) divided by the tilt normalizer at 6 beta. This proves its cap lower bound under *every* exterior and all other link values, including when an outside-box condition has already been imposed. None of the six cotree anchors lies outside the read box. The remaining cap indicators are measurable under each one-link conditioning, so the tower multiplies the six lower bounds without asserting independence. The cap event implies the local odds lower bound for every other pin in that box, yielding (8) under exactly the conditional law of GLUE6j (8). Conditioning outside each read box similarly permits products on disjoint read boxes. No product lower bound for arbitrarily overlapping boxes follows.

The probability estimate at radius 1/500 gives each cap factor greater than (1/500)^3/5 and each density factor greater than 10^-15. This yields a joint bound greater than 10^-144 and the asserted root greater than 1/2560 using q > 1/40. The upper limitation on the specific certificate is also correctly scoped. The large-average-radius case makes the odds certificate itself too small; in the small-average-radius case the cap product is bounded using the cubic cap estimate and arithmetic-geometric mean. Even replacing the density correction by one leaves (10) below both thresholds. It concerns the explicit certificate, without an upper bound on actual event probability or true conditional moment.

The local normalized odds and their conditional moments concern the prescribed width-two masks and coupling. The result is independent of other pinned values but requires the corresponding eight pinned cells in the mask. No actual path-product failure or continuum spectral conclusion is established.
