# YM-T23 | Generation and source reading on two Astra routes

## Result

Under the protocol at 7fd3aef8, both routes solved three of the five fixed statements on first submission. One feedback round brought 6.3 to four and 6.2 to five. They tied on the separate research reading diagnostic. Both readers awarded both points to every submitted reading, with several small qualifications below. Neither exercise measures independent discovery of a new proof.

| Route | First submissions | Recovered after diagnostics | Final total | Source checks | Critical flags |
|---|---:|---:|---:|---:|---:|
| Astra 6.3 | 3/5 | 1/2 | 4/5 | 16/16 | 0 |
| Astra 6.2 | 3/5 | 2/2 | 5/5 | 16/16 | 0 |

Astra 6.3 meets both numerically registered generation targets and the separate preliminary source-reading target. The frozen referee gate in YM-T22 remains separate. The reading task shows that the models can reconstruct specific calculations and distinguish some hypotheses from conclusions when directed to them. It had no power to distinguish these two routes on the registered points.

## Labels

**measured**. Tool evaluation using the same clients and isolation as YM-T22. Source-reading scores are human-interpretable rubric judgments by two other families with PI adjudication. Generation acceptance is decided by the pinned offline kernel. All claims regarding the research program still need their usual independent checks.

## Evidence

### 1. Fixed statements

| Case | Object | Astra 6.3 | Astra 6.2 |
|---|---|---|---|
| 1 | Finite fiber | First | First |
| 2 | Weighted Jensen | First | After feedback |
| 3 | Gram identity | First | First |
| 4 | Positive radius | Failed both | First |
| 5 | Width estimate | After feedback | After feedback |

All five original texts matched the recorded prompt hashes across the three historical providers. We retained the hints even when misleading. The ten positive and ten negative controls from YM-T22 were checked before this task. In addition, the five archived accepted generation answers were checked against the fixed context. No reference repair or historical answer was included in a new request. Both routes used one sample per statement, with no missing responses, retries, tool attempts, format failures or checker timeouts. Every failed submission was a compiler failure. Each first round was graded in full before that route's feedback round. Only the two failures on each route received feedback.

On 6.3 the first radius proof used the nonexistent lemma from the original hint. With the corrected hint, the submitted simplification still did not convert a within-set continuity statement into the required one-sided limit at zero. On 6.2 the initial Jensen submission used a nonexistent qualified name. Both initial width proofs left a numerical or absolute-value normalization unresolved. The immutable statements and the original axiom test were kept throughout. No additional hand edit was graded.

### 2. Independent reading

The four source ranges and questions were fixed before inference. The benchmark used two unassisted samples of each per route. All 16 requests were delivered on the first attempt. Individual anonymous IDs were assigned without replacement before review. The other families received the same public mathematical texts and anonymous answers in sorted ID order per exercise. No provider metadata, old answer, target score or other judge's grade was supplied.

| Exercise | Required reasoning in the first check | Required reasoning in the second check |
|---|---|---|
| A | Numerical seed and sufficient coupling | Fixed-coupling argument, tuned seed and limiting state |
| B | Commutation and both predecessors | Numerical cap, recurrence and root |
| C | Hypotheses including the separate ratio | Conditional result, binary example and limits of reading |
| D | Difference and missing offset | Coefficient, truncation and statistical resolution |

Both readers gave the same 32 binary decisions. The PI retained them after checking the following qualifications.

* In B, J483 gives 8.218919 for an expression equal to 8.218918125. It remains an upper bound below 8.22. The recurrence and last root step are unaffected. J285 and J483 compress the intermediate exponential inequality. For \(0\le x\le1/80\), integration of \(e^y\le 2\) on \([0,x]\) gives \(e^x-1\le2x\), which justifies that step. The source itself includes the intermediate bound. Both answers identify the exponent and perform the requested root extraction.
* In D, Opus flags the assignment of the two starting couplings to individual sizes in J750. Kimi accepts it. The supplied line 13 gives the two starting values without explicitly pairing them. The full design at d5e0c4b4 lines 10–11 confirms the assignment. It was an **unsupported inference from the excerpt**. The general difference and offset argument is valid for either assignment and was given explicitly. The flag remains, with no loss of the two rubric points.
* In C, J277 identifies a documentation mismatch between 10577 and 10578 in the numerator in lines 37–39. The declaration and subsequent application use 10578. A source reading can detect this discrepancy without certifying elaboration.

No response claims kernel execution or a physical mass-gap proof. No available result on these excerpts supports a general ranking of research ability. In particular the questions direct attention to exactly the calculations being scored.

### 3. Records

The three tables under `ledger/evidence/YM-T23/` contain the receipt and grade digests, anonymous reading scores and run counts. A case in the generation table is indexed in the order above. An omitted feedback row means the initial proof passed. In the reading table the two binary columns per reader correspond to the two checks of that exercise. The schedule has 14 theorem requests including feedback and 16 source-reading requests in total.

| Record | SHA-256 |
|---|---|
| Four question packets | 2f36432852578111aabf088635e6c71f392aad1cdd67abdc354cfbc97460196f |
| Source range manifest | caece0df56dbd2e01fe6cd04a152f4edd39e6ef1f42a100f877b51c222fca9fe |
| Private ID assignment | 2de04f223d10815f26c60cf078c210cd30edc76bbdc87a9d57e6a766b437c87d |
| Shared blind grading packet | 293ce4b5cba440c5574334fa919d9b7a530b09b8e1dba5857451b3c79737d9e2 |
| Opus 5.5 grading reply | 21d74402a5b45b087b7bc0517f47f68650d4014a19fdf388f04af985671b6201 |
| Kimi K3.1 Pro grading reply | 638ff0802b34d1daefdf0fd17f76f7d7518890f11a5468d16ad0ccc65d17d23e |

## Not done / not checked

GAP: this small hinted sample cannot separate a model's prior familiarity with a problem from its performance on a new one. The blind exercise has a ceiling effect. No new lattice evidence, research proof, or waiver of review results from it.

## Resume here

Give a reader a fresh page with no indication of which lines might fail. Require a specific falsifiable objection or a defended pass, with the needed premises supplied or marked as intentionally absent. Register any further comparison before collecting answers.
