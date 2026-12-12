# Clean release of the rectangular propagation certificate

Preserve the ordered 37 sources and 123 reports of YM-R168. Build them from an empty temporary directory in the pinned offline Lean 4.35.0 mathlib image with a single CPU, then these four additions in order.

| Module | SHA-256 | Dependency reports |
| --- | --- | ---: |
| RateAxis | d89e75c37f25c50ee8f9edf687f54d0033d288c1a898bc9c4ef49a034ccd79ae | 9 |
| Propagate | 206458ed4f626c418768fbf07032840122afb60e5121ce3083bda5a67c354fa4 | 6 |
| TraceLimit | 711cc584b9f45633179850cdbd3a3284203849d803fe3512a1c4de779b4d5fbd | 5 |
| WilsonStretch | cb8e9e85a19eee4e11737653c5967c1fbe9dc6d3e285134e621dcd7f4126b66f | 5 |

Run check.sh with the combined evidence directory and the source stage as arguments. Supply both to verify.py followed by the complete compiler log. Require 41 sources and 148 reports, 232 lines in total, with no extra output. Restore the footer of the 37-source prefix and require SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. The additional 25 reports must match their source declarations and show propext, Classical.choice and Quot.sound only, in that order. No warnings or proof admissions in the additions are acceptable.

Require the following six separate changes to the transcript to be rejected by the verifier.

1. Change the first source digest.
2. Change the RateAxis source digest.
3. Replace propext in rem_symm by an extra axiom.
4. Drop the wilson_price report.
5. Drop the final line.
6. Add a second final line.

The checks concern the verifier. Require independent fresh compilation and review by a separate family with byte equality between the two complete logs. The four sources passed incremental compilation during development. Unused terminal tactics flagged by the linter were removed. The clean run must use none of that session's output.

The first four Wilson statements require nonnegative coupling and the indicated lengths. The common lower estimate in the latter bounds is explicit. The final price theorem assumes upper and lower estimates at the original scale. No magnitude of either estimate is predicted by this check.
