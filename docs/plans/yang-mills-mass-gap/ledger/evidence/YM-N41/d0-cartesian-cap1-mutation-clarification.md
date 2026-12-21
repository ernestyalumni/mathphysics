# D0 Cartesian control clarification and frozen rerun

The first frozen independent reader `556b32336ea65e9694e1c9e21805420e51d46c77` ran after primary freeze `db0d460837328ed4377ea08ca685be14087297fb`. It preserved 288 exact raw rational results (CSV SHA256 `76eb5b39c811e3bb48e03cca63386a1ad22d6c79184cc0bb5cc4dc373e23c2d2`) before testing them. It passed all mandatory algebraic assertions before exiting 1 at the extra assertion `mutated_collinear == mutated_crossed`. The CPU was released; elapsed 1.83 seconds and maximum resident 26656 KiB. The original CSV, log and exit status are retained. No primary result was opened.

The extra assertion is stronger than the registered mutation check and is mathematically wrong. Under separate output rotations, a Haar-magnetic two-replica rim factor reduces to `1+4 alpha_1^6 h_0 h'_0`, where h=g^(-1)x and h'=g'^(-1)x. For collinear and crossed input fixtures the first moments of h_0 vanish. The quadratic product over rims still contains a correlation through the common input frame g in each replica. The crossed covariance vanishes by odd vector moments. The collinear covariance is the second Cartesian vector moment `(1-alpha_2)/4` of g, and independently the same for g'. Thus the mutated collinear-minus-crossed U0 difference is

    (4 alpha_1^6)^2 [(1-alpha_2)/4]^2 = alpha_1^12 (1-alpha_2)^2.

The crossed mutated U0 is exactly one. The registered correct contrast is `alpha_1^12 (4+(4/3)alpha_2^2)`, which differs from this surviving scalar contribution. Separate Haar rotations therefore fail the registered relative-mode test even though they retain some shared-frame dependence. The corrected extra assertion checks these exact statements. The raw moment implementation, fixture order, coefficients and all original mandatory assertions are unchanged.

Freeze this control-only correction before a fresh run using the same execution limit and a fresh output filename. Predict that the raw CSV is byte-identical to the original failed run, all mandatory controls again pass, and the amended mutation assertion passes. Preserve the initial failure and the rerun separately. No primary results are to be used for source modification.

After the correction and this derivation were drafted, the PI reported that the primary's 111 controls passed and its raw SHA256 equals the initial independent output. This was received before the correction-only commit. The actual primary source and per-key output were still unopened. The raw CSV equality is also to be checked explicitly after the corrected run.
