# Clean release design for the binary test

Build with the YM-R168 pinned source stage and its exact 37 modules, then the three additions below in order. Use a fresh temporary directory in the same pinned offline Lean 4.35.0 mathlib image and a single thread. The driver check.sh takes the evidence directory and stage as arguments. Pass both to verify.py followed by the new log.

| Module | SHA-256 | Dependency reports |
| --- | --- | ---: |
| BinaryCuts | e732aa95b497776b584be5603ce8d1ce8f0764cecb420b045a5bc9a591d31975 | 4 |
| CutTest | f3e7d2fd50bb9e8cb86743f92cfa4691118e0ba5e16fe147fe52bded53cffca6 | 4 |
| WilsonCuts | 55e94d4c7bb75ff1fc8402ddf4c30d2d224ac674058a76556c0372759a5425f3 | 5 |

Require 40 files and 136 reports, including exactly 123 from the YM-R168 baseline. Its transcript with restored footer must hash to 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. Every added report must have the expected name and only the standard list of propext, Classical.choice and Quot.sound in this order. Reject warnings or admissions in the added files. Require six separate log alterations to be rejected by the verifier.

1. Change the first source hash.
2. Change the BinaryCuts hash.
3. Replace propext in the binary_strict report by an extra axiom.
4. Delete the entire wilson_strict report.
5. Drop the final line.
6. Append a second final line.

The controls test the log reader. They cannot replace the full compiler replay or the mathematical review. The second model family must initiate a separate clean build and check the full log against the archived output.

In development a scratch query used a nonexistent indicator lemma. It is not used in the proof. A first draft of the finite sum bound left the arithmetic equality five times four equals twenty after clearing denominators. The corrected version closes it by normalization. All three final modules compiled incrementally. The clean release must be independent of that state.

The formal assumptions, including the differential identities and the fourth-power comparison, are part of the statement. See tasks/YM-R185.md and corollaries.md. No test of a physical sample is involved.
