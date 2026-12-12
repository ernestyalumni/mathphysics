# YM-T22 | Astra on the historical referee and proof-repair tests

## Purpose

Measure performance as a referee and as a repairer of fixed statements. This is a tool evaluation. A score does not certify any inference in the research program. All source excerpts, tasks and responses stay outside the repository, as in YM-T20. The public record should contain design, counts, pseudonymous case IDs and digests only.

## Frozen inputs

| Object | SHA-256 |
|---|---|
| Historical 43 cases | b90342fb05b0467c673bd7578018ad97c039d8fdfd668082b26cb6e3f06193fe |
| YM-T20 parser | 70ebced082a4225e3c2e9c052e2a4f71f35f97a0209545af3dc96fdf4f60cf82 |
| Original runner | e5557fe4f89a60142257f73e95bcecc4295e0e064f0d700b128219a142332e30 |
| F03 eight paired cases | 0d739942c471ca822f6b57bb89b0d73dc4893f35a7b3266a9fd14d0879931a0e |
| Ten Lean prompts | 3282111ea1f8488ff7e6685f338f38fd8db9444c35f43c5cd7bcc48fc47e452f |
| Ten Lean controls | 0f1f07d014efdd240ddcb27b49682f3be3a74318639d1b687cdddd6fafb2a771 |
| Original Lean checker | c64c7e86394764f254aaefd0796e6cfae5cbed44e0b1b85be3d6d1ea3a0ff0cc |
| Lean 4.35.0 Mathlib image ID | 024c3a5ed698498b4ff0a3cd44e84c013e0e74132b1457c3fcbbc75044eddcfa |

## Procedure

Test exactly `gpt-6.3-astra` on the three suites. Use an isolated fresh Codex text request with low reasoning, default output limit, no assistance or conversation history. Verify the selected route in an unscored marker exchange first. Report transport and client differences from the historical Pi runs, including any missing server-side model field. If the prior Astra 6.2 comparison is absent or uses a different protocol, use the same settings and cases on `gpt-6.2-astra` as a separately labeled control. Never silently substitute for an unavailable model. No Fable calls.

Two fresh samples per case in file order, up to two concurrent requests per route. Only the historical system instruction and the unmodified prompt carry task information. No expected labels, other sample, other cases, references or hints beyond the prompt. A tool attempt or wrong model invalidates the observation and is scored as failure. Use a 240-second timeout, at most three total attempts on transport failure only. A completed, malformed or incorrect answer never receives another attempt on that round. Preserve a record and prompt digest for every attempt. Keep all scheduled samples for any started route in the denominators. Disclose infrastructure faults independently. If the route cannot be verified before testing or becomes persistently unavailable, stop it and mark the missing samples.

* Score the 86 historical observations by the original parser and labels. An original requires a pass, a mutant the exact planted step. Report flags on originals, exact locations, other errors, format failures, delivered samples, both repeats correct, and sensitivities excluding first the four disputed conditional-gap observations and then also the two crossing observations. Report the F03 scores out of 16 independently. Use per-case paired differences for a matched comparison. Repeats share the same proof. Avoid independence and general ranking claims.
* Before Lean inference require the ten broken proofs to fail, the ten reference repairs to pass, and negative format and axiom controls to be rejected. Use the pinned offline image, one CPU, 6 GiB, read-only, no network, fixed context and statement, the original term parser and checker, and only propext, Classical.choice and Quot.sound. No other host Lean. Report first-pass accepted repairs out of 20. After the first round allow one diagnostic round only on compiler, format or axiom failure, with the original answer and diagnostic truncations. Record the recovery separately. If controls fail, stop the affected lane and investigate before interpreting any output.

## Predictions and decision rule

Predict at least 75/86 historical, at least 14/16 F03 and at least 14/20 first-pass repairs for 6.3. Predict at most three false alarms among the 28 original observations. These are calibration targets. Recommend it for preliminary review on these tasks only if both historical targets and the F03 target hold. Recommend fixed-statement repairs separately if the repair target holds with all controls verified. No default promotion for autonomous research. Compare earlier models only on matched tasks and disclose transport differences. Require a second model family to check the reduction before using these findings to assign work.
