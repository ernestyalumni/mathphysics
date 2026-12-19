# YM-DS4 independent-elimination candidate search registration

Proof of sufficient column function at fe2bb4305, larger-radius derivative bound at 4c802f6b5. This design precedes any search or exact check.

Test three periodic base patterns: no fixed links (universal), G116, W4F. Candidate J consists of independent period-two free residue classes. Use existing independent geometry side-four plaquette enumeration and separately reconstruct final passing/candidate rows on side-six. Search with deterministic seed 20261219, fixed greedy random-order proposals (including partial independent sets), and local removals/additions of promising sets. For each pattern evaluate at a representative search point with normalized damped nonlinear Perron iteration on the positive homogeneous column map. Retain 12 candidate sets, re-optimize at target endpoints and round positive survivor weights to integers of maximum 100000. The candidate generation is floating point only; every reported sufficient verdict uses exact Fraction arithmetic with outward rational bounds for vMF constants, the exponential tilt, and exact integer weights.

Targets:
- universal .24, .25, .26, .27, .28, .29 (search point .26);
- G116 .25, .26, .27, .28, .30 (search point .28);
- W4F .3163, .32, .33, .34, .35, .36, .38, .40 (search point .34).

Predictions: expect to attain strict certificates at least at W4F .32, G116 .26 and universal .25; uncertain .33-.35 W4F, .27-.28 G116 and .26-.27 universal. W4F .38,.40 and universal .29 expected to fail. All targets and failed predictions must be retained. The empty J single-site baseline is an additional control. For each selected candidate verify all independent-set plaquette constraints on the actual stencil and side-six response row equality. An intentional mutation adding an adjacent class must be rejected by the geometric gate.

Decision rule: a strict exact upper alpha<1 passes the sufficient hereditary comparison condition; failure of an upper bound or search never counts as an obstruction. The parameter r_h is the number of original chosen eliminated partners of survivor h, held at that maximum across truncations; the exact positive-part column maximum in DS4 (1) is evaluated after all replacements. Use beta endpoints <=.40, r=6 beta<=2.4, hence r²<=12 for the larger-radius derivative bound. For r<=2.088 take the minimum of that bound and DS2's sharper source bound.

Resource: one nice-19 desktop CPU, BLAS thread count one, target <100 MB, bounded candidate count and no GPU. Expected 1-3 minutes, timeout 300 s. Fresh ym-mon and claim before run, release afterward. No statement relied on pending proof audit and a model-family-independent exact check.
