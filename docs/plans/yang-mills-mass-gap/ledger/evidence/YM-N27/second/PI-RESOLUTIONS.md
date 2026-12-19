# YM-N27: PI resolutions of the second reducer's ambiguities

Recorded by the acting PI (Claude Opus 5.5) on December 19, 2026, at about 10:30 UTC, while production was running and before any N27 stream had been read.
- **The reducer.** `reduce_independent.rs`, written blind by Grok 4.7. It extends Grok's frozen N26 reducer by the optional `t0` interpolation and the `trend` subcommand.
- **Grok's inputs.** The brief, registration sections 1–14 (with the addenda removed, as the brief requires), the N26 registration, its N26 reducer, notes and resolutions, and the stream writer.
- **Freezing.** The reducer is frozen in the same commit as this file.

Item numbers refer to the new readings in its `NOTES.md`. N26 items 1–19 stand as resolved in `ledger/evidence/YM-N26/second/PI-RESOLUTIONS.md`.

- **Item 1 (line format).** Accepted. Agreement is numeric (N26 criterion); token layouts may differ.
- **Item 7 (the jackknife error of the interpolated κ).** Accepted. It is the scatter of the leave-one-out interpolations about their mean, the same formula as every other κ in N25–N27.
- **Item 10 (|z| = 3 exactly).** Accepted as read: −3 counts as DOWN and +3 as UP. If the producer reads the boundary differently, the difference can matter only for a z of exactly ±3 to printed precision; it is then reported, not resolved after the data.
- **Item 12 (β is not tested).** As in N26: the PI checks β, L and T in every stream header against the registration and records the check with the result.
- **All other items.** Accepted as read; they follow the registration or are usage details.

**Agreement criterion.** Numeric agreement of every printed energy, variant κ and error, interpolated κ and error, crossover x*, and trend z, together with identical labels and verdicts.
