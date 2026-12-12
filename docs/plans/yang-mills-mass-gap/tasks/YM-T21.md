# YM-T21 | Weekend source checks for small models

## Assignment

Build a packet of independent, single-excerpt checks for a future technical account of the mass-gap program. Targets include the signs and assumptions in R134, the information loss in R135 and R135b, the exact statements proved in A07 through A10, and the limits of inference in the numerical program. The deliverable is an index of claims, exact source locations and proposed corrections. A T2 or stronger reader adjudicates every flag and every proposed use in a paper.

## Worker contract

Give a T0 or T1 worker only the single card. No repository navigation, commands, tools, code execution, measurements, writes, external messages or web searches. Each response is one short JSON object giving its card ID, a verdict on a proposed sentence, a source line, a verbatim substring of that line and a short reason. Use a separate session for each card. A model response never counts as a proof, test log or approval. Responses remain unreviewed even after mechanical acceptance.

## Coordinator design and acceptance

Pin the public Git blob, line numbers, statement and allowed evidence in each assignment. Keep the answer key separate. Include both accurate and erroneous proposed sentences to detect a worker that simply agrees. Reject altered inputs, unknown or repeated fields, ambiguous identifiers, out-of-range citations, wrong decisions and invented quotations. No worker-supplied string is executed. File outputs stay in a separate data directory. The machine check can establish only literal agreement with a frozen key. When a worker disputes the key, route the dispute to an independent T2+ reader. Do not alter a key after seeing a response.

Before use run the deterministic verifier self-test against every card. Predict acceptance of the canonical answer derived from the registered excerpt and rejection of a fabricated quote, opposite decision, shifted line, changed prompt, repeated key and additional instruction in a field outside the schema. Hold the deck on any discrepancy. As a separate usability check, pilot the first accurate and first inaccurate cards in the first track on one hosted small model, one attempt each, with no retries for a low score. Predict at least one mechanically acceptable answer. If either fails, preserve the failure and require first-card qualification for that route before further assignments. A transport failure is unscored. This pilot has no physical or mathematical evidentiary role.

For on-device models apply the admission probe in the agent protocol before assigning work. Use one local slot at a time. Avoid machines reserved for acquisition. All model outputs, including accepted cards, are candidates for the index only.
