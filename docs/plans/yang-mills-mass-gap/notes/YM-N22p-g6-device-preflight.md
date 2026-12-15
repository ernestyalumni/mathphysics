# YM-N22p. G6 out-of-band device compatibility

The two independently built CUDA sm_86 binaries from the exact N22 crate tree 74af687fbffda0629cb3c0f1f08793d425baab5f at df997725 pass the deterministic audit. The sampler source has the registered SHA-256 504e65678b972b77f92d686cf41541c3a606483924764644525a5abb8dc3a913. The RTX 3060 and RTX 3070 runs both produce all 512 records and the exact header, size and update counters in the registered out-of-band fixture. Their raw streams are byte-identical, length 923,725, digest SHA-256 78b10a2743c275899333abc5ba3e83ffc63cd5d5c354e28800bc287234f76588.

| Build | Rust compiler | CUDA | Binary SHA-256 | Fixture seconds |
|---|---|---|---|---:|
| RTX 3060 | 1.97.1 | 13.0.48 | 8251ea936ffd664ca75a2f5257e64b853c63a927917b8628dac1aeb8fe64dc39 | 16.604 |
| RTX 3070 | 1.91.1 | 12.6.85 | b2c72ddf640df59eb7df07c274680ff524d3703be3b151d831230de97af70f44 | 10.664 |

Design 6736d841 and structural verifier 3e909736 preceded the fixture. No observable values were interpreted. This check removes the specific device-compatibility issue on the pinned source. It acquires zero N22 production streams. G6 still requires the owner's frozen conventions and acquisition ordering, Haar choice, seed collision record and independent reducers. Its eigenvalue or seed status is unchanged.
