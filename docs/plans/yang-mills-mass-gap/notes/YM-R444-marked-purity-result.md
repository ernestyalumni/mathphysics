# YM-R444. Exact single-omission correction to the fitted gauge trace

On the existing interacting periodic two-cube Z2 gauge transfer, the marked omitted-state moment increases the exact lower purity certificate of the fitted projector from **0.061663369414** to **0.067585413418**. The exact full purity is **0.070403831605**. The same correction improves the plain projector's bound from **0.027334882580** to **0.048150904432**.

| Projection | Lower bound from once-retained mass | With marked omission | Marked lower bound using the already known full second trace |
|---|---:|---:|---:|
| Plaquette even | 0.027334882580 | 0.048150904432 | 0.055753836180 |
| Thermal fit | 0.061663369414 | 0.067585413418 | 0.069866548891 |

The new numerator is four times the matched mixed trace minus three times the retained fourth trace. In each sector the mixed trace is at least the retained fourth trace, and the corrected numerator is at most the known full fourth trace. The earlier compressed purities do not themselves bound the exact full value from below.

**Reproduced:** independently written original-coordinate and Fourier-dual CUDA paths give matching 24 first-prime records and all 224 production records across the two GPUs. Design 15d95560, original a505e32e, independent e7a7cce9 and reducer f6b7c547 preceded the pilot. The total command times were 2.28 and 2.93 seconds in the pilot, and 18.71 and 25.64 seconds at all 14 primes on the RTX 3060 and RTX 3070, respectively. The independent input also validated the two-moment reference identities and direct spectral band samples. No hardware remains claimed.

This settles the fixture test of the one-marked-term bound. A physical Wilson application still needs the omitted-state moment and the original thermal retention on the same cutoff, volume and coupling.
