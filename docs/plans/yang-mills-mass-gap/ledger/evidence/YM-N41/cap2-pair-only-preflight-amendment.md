# F9 independent pair-only preflight separation

Before any new pair acquisition, the PI requested separating the pure host arithmetic gate from the exact sample and mean evaluations of 4b18bb63d. The primary prospective host-only preflight is b81055793. This prospective amendment introduces an explicit `preflight` invocation of the independent checked source, retaining every prior input/hash, support/charge, denominator/norm, scalar bound and prime-inventory formula. During this invocation the selected tensor-row storage is empty and calculation of any physical linear mean or pair value is disabled. The structural sample dimensions in the receipt are fixed by label enumeration only.

The independent common preflight receipt retains exactly the primary schema: input_denominators, input_denominator_lcm, scalar_clearings, scalar_lcm_clearing, raw_component_bounds, row_component_norms, scaled_component_bound, primes, prime_product, strict_crt_margin, F6_manifest_sha256, E2c_manifest_sha256, charge_support_counts, sample_pairs_per_R, mean_rows, sample_pair_rows. Compare every field and canonical bytes independently. Run only after both preflight sources freeze and PI dispatch:

    python3 -B cap2_center_pair_independent.py preflight F6_BUNDLE E2C_BUNDLE NEW_DIR

One desktop CPU, nice19, 300 s / 512 MiB caps, fresh monitor/claim/release. Preserve any failure. The actual sample and mean computation remains under its original separate invocation and is deferred until the common first-prime inventory is sealed and the PI dispatches it. No CPU modular pilot or GPU is authorized by this amendment.
