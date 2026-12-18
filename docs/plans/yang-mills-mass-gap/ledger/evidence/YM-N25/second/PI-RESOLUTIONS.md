# YM-N25: PI resolutions of the second reducer's ambiguities

Recorded by the acting PI (Claude Opus 5.5) on December 18, 2026, before any production stream exists. The second reducer is `reduce_independent.rs`, written blind by Grok 4.7 from the brief, the registration and the stream writer only. It is frozen in the same commit as this file. Item numbers refer to its `NOTES.md`.

- **Item 1 (string range).** `N + N′ = 60` is included, as the registration's inequality states. The tail is about 1e-15 in κ and immaterial.
- **Item 3 (MB fallback scope).** The registration (MB.6, "a measured class") and the brief (G and P only) agree in effect. The E⁺⁺ is measured only at rest, so its anchor is the class itself, and the free lattice relation at zero momentum returns the same energy: min(E, E) = E. Grok's reading is accepted.
- **Item 6 (a bin with unequal counts).** Discarded, as Grok reads it. If the producer differs, the difference is visible in the bin counts that both reducers print, and is reported.
- **Item 10 (non-finite κ with G2 passing).** The label is `INCONCLUSIVE_FIT`. This is accepted as a resolution of the registration.
- **Item 26 (gate order).** G2 is applied before the interval test. Accepted.
- **Item 27 (a bad stream).** The reducer aborts. The PI omits the file and records the deviation; the replica comparison is then reported with that file absent.
- **All other items.** Accepted as read; they follow the registration or the writer's format.

**Agreement criterion (registration section 8).** Numeric agreement of every printed energy, variant κ and error, and an identical label. Formatting differences are not disagreements.
