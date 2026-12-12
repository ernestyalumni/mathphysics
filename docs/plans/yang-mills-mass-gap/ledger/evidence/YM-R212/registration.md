# YM-R212 | A second finite algebra packet

## Design

Use the program's pinned offline Lean 4.35.0 mathlib image with a single CPU. This development needs no external source development. In particular the older YM-R195 replay is separate. Register the following symbolic targets before any testing. They refer to the paper estimates YM-R201 and YM-R209. All variables standing for norms, energy prices or time scales are real unless a counting parameter is specified. Include the nonnegativity and denominator checks needed to avoid vacuous division by zero.

## Predictions

* TiltLevels. Check the coefficient identities of the two angular factorizations, the admissible parameter update, the nonnegative remainder and the ordered radial comparison by induction from the ground and deletion inequalities. Predict a strict bound except for the constant at positive tilt, under the strict premises in YM-R201.
* JointCost. Check the joint six-route local estimate. Use \(-4\le c\le6,\ z^2\le(6-c)(4+c)\). Verify the rational weights, the \(43/8\) loss from two completed squares and the polynomial positivity in YM-R201 (9), including \(c=6,z=0\). Predict that no extra sign assumption on \(c\) or strict lower bound on \(z\) is necessary.
* JointSum. Check the finite sums in the upper estimate \(173t^2/8\) with the signs for variable route factors. Check the Poincaré descent arithmetic \(1/3+(1+9t^2)/(3-173t^2/8)\) and the endpoint bound \(19/3\). Include the large-parameter obstruction using the stated diagonal and row prices.
* ThinStrip. Predict the implication \(K<1/20\) for all \(m\ge96\) using the estimate YM-R198 (6) and the thinner list and conditional bounds in YM-R201. Check the numerical bounds for the hyperbolic cosine and the exponential quantities used at the endpoint. Separate geometric counts, spherical moments and the heat estimate from algebra.
* ScreenBudget. Check the scalar screening comparison with the exceptional information charge and the cubic spatial factor of YM-R209. Predict that any common finite reference bound, a fixed positive rate in the physical units of that note and an exceptional budget of \(1/40\) permit a single fixed multiplier at arbitrarily fine hits. Encode the relevant order of quantifiers. A small bound on a density alone is outside this assertion.

## Decision and evidence

Development compilations are allowed. Correct failures, freeze the exact five modules, driver, verifier, named reports and hashes, and run the release from a new clean stage. Require the pinned compiler, no diagnostics, all declarations as stated, no proof holes, native evaluation or added axioms, and only subsets of propext, Classical.choice and Quot.sound in the dependency reports. One report per theorem. A failure or missing target remains open until corrected, frozen again and successfully replayed. Record any narrowed statement in the report.

Predict that the exact transcript check separately rejects a changed source hash, dropped report, altered declaration name, unauthorized dependency, missing final count and added trailing line. An identical copy is indistinguishable to the verifier. Require a recorded new build directed by a separate model family, the same transcript hash and six control rejections, and an independent reading of the formal statements and premises. This packet does not establish the angle-domain identifications, differential geometry, conditional laws, transfer comparisons, information identities, field estimates, physical seed or mass gap.
