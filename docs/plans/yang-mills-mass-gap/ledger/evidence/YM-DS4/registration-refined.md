# DS4b refined coefficient registration

Analytic refinement at 10c2d24b0. Original exact outputs at e28e444a2 remain frozen. Before calculation, define the radius partition for (2): 64 equal rational intervals on [0,5 beta], use lower endpoint for the decreasing linear-Hessian factor with square-root enclosure and upper for the increasing polynomial, take maximum, then min with original distinct-staple coefficient evaluated with the new tilt. For tilt use min of original and radial oscillation estimates, and the same rational upper e^x<=1+x+x².

Targets:
- universal perfect one-per-plaquette pattern of the original result, unit weights: .29, .30, .31, .32, .33, .34, .35, .36. Independently verify exact row formula against geometry on sides four and six. Search is unnecessary for that fixed certificate. Prediction: .30 and .31 pass, .34+ fail.
- G116 periodic candidate search (same seeded greedy/local scheme as DS4, search point .33): .30, .31, .32, .33, .34, .35, .36. Prediction: .31/.32 pass, .35+ likely fail.
- W4F same candidate search (search point .37): .35, .36, .37, .38, .39, .40. Prediction: .36 passes; .37 close, .39+ fail.

Every selected candidate must pass independent-set geometry and exact Fraction row equality on sides four and six, as in DS4. Retain every failed target and exact fraction. A passing upper bound is solely a sufficient condition; independent-family mathematical and arithmetic review still required.

One niced desktop CPU, BLAS thread count one, <100 MB and timeout 300 s, no GPU. Fresh ym-mon, STATUS claim/release. Two-packet comparison controls retain original design and exact outputs unchanged.
