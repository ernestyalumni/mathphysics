# YM-LEM8zr2 — Independent Opus source and adaptive-coupling review

**Verdict:** REVIEW accept with precision changes, conditional on the ordinary one-step posterior and joint-tail hypotheses. Reviewed b12db6e29 (YM-LEM8z). This is an independent Claude Opus paper review conducted through the local Claude Code subscription. The reviewer read the pinned predecessor and source, did no Lean or numerical run, and produced an independent read-only report. The present note records its findings and verdict in repository-relative form.

The reviewer reconstructed the inference V,C,D -> mean collar TV in the regime of fixed odd L>=3, fixed J>=4, fixed H>0, sufficiently large beta and n>=C beta. It accepted the hereditary small-pin reset and local TV step conditional on the original reset and convex product-domain covariance premises. It checked the following source contracts at OpenAI-YM-20261104 pin c1bb5a5566b2bad9d593980d470439f815895317:

1. RG/Block.lean 63--68 and the per-factor identity inside noise_mass 143--146 establish independent observation noise, also when individual unobserved factors are integrated to one.
2. Block.chosen 118--131 and RG/Measurable.lean 127--146 establish the order of tag normalization, first bond predictor tags at fixed site-frame tags and then site tags. Zero-mass tags do not require a ratio.
3. RG/Patch.lean 144--149 and 167--174 establish that both values and weights of the frame and predictor tags are dummy uniform on the stated good branches.
4. RG/History.lean 117--119 supplies integrated gauge covariance. The conditional augmented model after root-trivial tree gauge can be sampled with the same output density.
5. The finite patch radius and the larger endpoint support of a predictor yield nearest-neighbor adjacency in maximum-distance block units when the mesoscopic blocks are sufficiently large.

The reviewer confirmed the conditional joint-law distinction: the first recovered hidden marginal with (c,d) has the actual joint law, while the second recovered hidden marginal is actual jointly with c alone. Intrinsic-failure bounds in the second marginal read only the wholly observed collar. Adaptive selection of query locations preserves the marginal conditional expectations of any bounded full test by the finite martingale identity. In success, all incompatible revelations belong to the infected exterior and all already-revealed blocks outside it lie in the common-good frontier. A middle dummy-tag layer provides the full augmented separator. The conditional inside laws coincide and the output bonds can share their noises.

For the probability bound, the reviewer verified the deterministic disjoint-witness packing, both intrinsic marginal tail uses, the nonnegative supermartingale for adaptively queried random-failure sites, Holder over the four seed categories, and the simple-path count. This yields the n-exponential averaged TV bound under the stated assumptions.

Two independent adversarial controls were tried. First, a hidden bit h directly observed as d has a conditional sample from the d-unobserved marginal whose joint law with d differs from the actual hidden-observation joint law. Consequently a witness that also read d would invalidate the intrinsic failure estimate. The reviewed construction uses only c in its windows. Second, a latent separator tag that is either nonuniform or acts in a crossing factor can mediate a binary dependence through coincident fine separator values. The good Min/Best branch makes the separator tags both uniform and independent in the involved factors; hence the counterexample does not apply.

Precision changes requested:

- F1. State a beta-independent prefactor only when n>=n0(beta)=C beta, or use a beta-dependent prefactor outside this regime.
- F2. Specify max-distance (diagonal-inclusive) block adjacency throughout; other adjacency choices could invalidate the one-layer separation.
- F3. Require a fitting outer lift and sufficient additional margin for all test windows. D empty is trivial.
- F4. A q-band of width five is sufficient, with layers two through four common-good for the middle tag layer.
- F5. The all-function convex covariance estimate must include product log balls, arbitrary common pinned cells and bounded measurable local tests. The separate product-Neumann vector-form proof and same-family review at 39a682961 are relevant.
- F6. The joint observed-face tail only needs to hold for deterministic witness sets from separated windows; the stronger R473/LEM8yr input is sufficient.
- F7. Cite the individual noise normalization identity at Block.lean 143--146 for partial observation, rather than only the whole-product noise mass statement.

The review used the joint fine/observed curvature bound, local reset and product-domain convex covariance estimates as explicit conditional premises. It did not independently prove those premises, verify the source branch construction, establish the induced-input extension or prove a continuum result.
