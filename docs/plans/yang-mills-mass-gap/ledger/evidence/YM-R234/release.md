# Clean release of the ensemble cost certificate

Preserve the ordered 37 sources and 123 reports of YM-R168. Build them from an empty temporary directory in the pinned offline Lean 4.35.0 mathlib image with a single CPU, then these five additions in order.

| Module | SHA-256 | Dependency reports |
| --- | --- | ---: |
| EntropyStep | 1e30ee5a2471901977af6441cf566778f28acdd7eecf7e1b9ef3c7f2ff1cb4c0 | 7 |
| StripCost | 9ff353f3bf7bf1644bbbc156887ced02605c05367b45b2c57f4daf34c210475a | 5 |
| EntropyWilson | 98940eecb55b885c024cfcfaa012080b27d7410b1b57797b6409f348b2fe840c | 7 |
| ProfileHits | 3c8b8c90a28f32449c93ccb7d46b35146db09e2e561849320af27292f936d6de | 4 |
| GateSplit | 69e910b555f07baab9af046fd5ad7e31ed9b5dde865bfbdeb8a7b1e84d40cea1 | 5 |

Run check.sh with the combined evidence directory and the source stage as arguments. Supply both to verify.py followed by the complete compiler log. Require 42 sources and 151 reports, 237 lines in total, with no extra output. Restore the footer of the 37-source prefix and require SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. The additional 28 reports must match their source declarations and show propext, Classical.choice and Quot.sound only, in that order. No warnings or proof admissions in the additions are acceptable.

Require the following six separate changes to the transcript to be rejected by the verifier.

1. Change the first source digest.
2. Change the EntropyStep source digest.
3. Replace propext in information_step by an extra axiom.
4. Drop the wilson_strict report.
5. Drop the final line.
6. Add a second final line.

The checks concern the verifier. Require independent fresh compilation and review by a separate family with byte equality between the two complete logs. An incremental session successfully compiled all five additions during development. A separate scratch query asked for a nonexistent Real.sum_le_tsum. The proof uses Summable.sum_le_tsum. The scratch session and all of its compiled output are excluded from clean testing.

The numerical hypotheses include an abstract entropy and Fisher bound, the variational comparison with the original law, the deletion and affinity bounds and a simultaneous envelope for the asymptotic test. The finite statements allow numerical data varying with the error of approximation. No existence of such physical data is predicted.
