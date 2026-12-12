# YM-T22r | Supplemental checks on control and flag outcomes

## Record scope

These tables supplement YM-T22 at eacb2e84 and YM-T23 at b1332d73. They are readouts of completed tests. All times are December 12, 2026 UTC. A receipt records the requested model and the route selected by the client. There is no independent server field. Every scheduled request completed on its first attempt with matching standard output, exit zero, low reasoning and no tool markers. No more than two calls overlapped. The two smoke receipts end before the first scored calls.

| Check | Count | Outcome | Complete by |
|---|---:|---|---|
| Rebuilt modules | 21 | Archive matches | 16:16 |
| Broken terms | 10 | Compiler errors | 16:19 |
| Reference terms | 10 | Passed and archive matched | 16:19 |
| Prohibited terms F1, F2, F3, F4 | 4 | Format rejected in all cases | 16:19 |
| Invalid controls E1, E3 | 2 | Compiler errors | 16:19 |
| Invalid control E2 | 1 | Axiom audit rejected | 16:19 |
| Archived generation controls | 5 | Passed | 16:48 |

The format check records only the group count after all four assertions succeeded. E2 shows an unapproved axiom in the returned dependency list. The repair checks finished at 16:18:19.922. The first repair requests began at 16:34:10 on 6.3 and 16:42:29 on 6.2. The generation controls finished at 16:47:49.924. The first generation requests began at 16:48:48 on 6.3 and 16:49:37 on 6.2. Each generation route received five first calls and two follow-ups. The supplied clue for generation case 4 was corrected only in feedback. The case order follows the registration.

| Control record | SHA-256 |
|---|---|
| Library | 9e195197b27eab5a392fdd354ef15ecadacfc525b0d0827cc2e304617951c40a |
| Repairs and negatives | 36d9dfe9d2ce75a74489e22941f5569a33d9c0093a1a31e4d1db882ef0d1712b |
| Generation | cb2856820f58de42d59fa83a512b715d1abfa7683fe4c74e4edd2c0ffd4508b9 |

## Reading columns

In the YM-T23 reading table a and b index the first and second criteria for the corresponding text. Opus 5.5 and Kimi K3.1 Pro are the two blind readers. The PI columns are the final adjudication. The first readers received the answers without model attribution. The score reducers did see the route codes. The following counts are for the 16 answers together.

| Reader | Critical | Minor grade flags | IDs |
|---|---:|---:|---|
| Opus | 0 | 2 | J483 rounding, J750 unsupported pairing |
| Kimi | 0 | 0 | Notes the rounding in prose |
| PI | 0 | 2 | Same two as Opus |

Both flagged IDs are 6.3. The numerical value given by J483 rounded upward and remained a sufficient upper bound. The size pairing is unsupported by the displayed lines in the question. It has no effect on the reasoning about a difference with an omitted offset. The PI checked the full source to resolve the factual issue. No critical claim of tool execution or a physical mass-gap proof occurred on either route.

## Distinction in the F03 sensitivity discussion

The stipulated upper bound \(A\) holds **only** for boxes having the tested side \(n\) and the multiset of remaining sides \(\{4n,2n,2n\}\), in any direction. The short conclusion can be read as specifying only two transverse sides of \(4n\). These are different domain restrictions. The expression \(2A+CA^2\) contains the fixed prior bound, never the actual costs of arbitrary halved boxes.

For the doubling-invariant example in YM-T22, the costs vanish on every box in that stipulated family. At \((n,4n,4n,3n)\) in direction one the cost is one. Halving a \(4n\) side keeps the \(3n\) side. Those halved boxes also have cost **one** and belong to no stipulated family. The phrase about vanishing predecessor costs in the first report refers only to the family controlled by \(A\). The price on arbitrary halved boxes need not vanish. This distinction is the failure of the literal argument. It already occurs with the short direction kept at \(n\). Keeping the additional side at \(2n\) too restores both predecessor applications. No grade is changed.
