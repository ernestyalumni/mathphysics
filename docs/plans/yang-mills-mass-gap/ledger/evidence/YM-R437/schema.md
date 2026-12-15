# R437 exact output schema

Each line is whitespace delimited with no header. Use the integer transfer scale of R435 throughout and serialize rational numbers canonically as Fraction strings.

- For each coupling, free then interacting, emit eight rows: `block COUPLING P COMPLEMENT A D C H`. P is the compact 4-bit patch pattern in increasing physical link-bit order with bit zero the pivot. Iterate P in increasing even order. The complement is P XOR 15. A, D, C are the global integer density-block entries and H the fitted integer tilt.
- For the same coupling emit eight rows: `trace COUPLING S Z2 P0 PPLUS FIT`. Iterate S from 0 through 7. Z2 and P0 are absolute integer second traces of R435, and PPLUS and FIT are the exact absolute repeated compressed second traces as rational numbers.
- End the coupling with `retention COUPLING PPLUS FIT`, the two normalized single-step thermal retentions as exact fractions. No rounding enters a comparison.

Read both files and require 34 canonical rows, data-equivalent across implementations. An observed repeated trace at this phase is not a fourth trace. If a failure occurs, preserve both runs and identify the first failed proof or data check before adjusting a reader.
