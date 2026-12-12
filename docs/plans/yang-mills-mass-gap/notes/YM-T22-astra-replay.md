# YM-T22 | Matched Astra referee and fixed-statement repair results

## Result

The two routes tie at 76/86 on the frozen referee cases and 20/20 on first repairs. Astra 6.3 adds one success on the 16 F03 observations. Both models find every planted error at the labeled step. Each also rejects 10 of the 28 originals, above the registered allowance of three. On the specified rule 6.3 qualifies for fixed-statement repairs once the reduction is independently checked. It misses the referee recommendation. The two tasks measure different things.

| Suite | Astra 6.3 | Astra 6.2 |
|---|---:|---:|
| Frozen, scheduled and delivered | 86/86 | 86/86 |
| Frozen, passed originals | 18/28 | 18/28 |
| Frozen, flagged originals | 10/28 | 10/28 |
| Frozen, exact mutant locations | 58/58 | 58/58 |
| Frozen, total | 76/86 | 76/86 |
| Frozen, both repeats correct | 38/43 | 38/43 |
| Without the conditional-gap dispute | 74/82 | 74/82 |
| Also without the crossing dispute | 74/80 | 74/80 |
| F03, scheduled and delivered | 16/16 | 16/16 |
| F03, original passes | 7/8 | 6/8 |
| F03, exact mutant locations | 8/8 | 8/8 |
| F03, total | 15/16 | 14/16 |
| F03, both repeats correct | 7/8 | 7/8 |
| Repair, scheduled and delivered | 20/20 | 20/20 |
| Repair, accepted on first submission | 20/20 | 20/20 |
| Repair, eligible feedback attempts | 0 | 0 |

No wrong mutant locations, missed mutants, unparsed verdicts, tool attempts, checker timeouts, retries or undelivered observations were recorded on these two routes. Each repeat has its own request. Repeats share the same proof. Multiple mutations can share a proof, too. Among the 43 cases, 41 agree on both repeats. Case 1 favors 6.2 twice, case 38 favors 6.3 twice. Both reject both originals at 12, 17, 18 and 43. In F03 only case 3 differs, in its first repeat. All ten repair cases have both repeats accepted in each route.

## Labels

**measured**. Tool evaluation under the design at d75be569. This status records observed behavior only. YM-T23 reports different tasks. No mathematical proposition is certified by the scores. Independent reduction is recorded separately.

## Evidence

### 1. Collection and checks

The frozen input, F03 input, repair cases, parser, reference runner and checker match the pins in the task. Route checks were separate from scored calls. The selected routes were gpt-6.3-astra and gpt-6.2-astra in Codex CLI 0.177.3 at low reasoning. Each fresh ephemeral request used a new empty working directory, read-only mode, disabled tools and no session history. The CLI instruction field carried the original system sentence and standard input carried the unmodified task. There were at most two concurrent benchmark calls. Each completion was checked against the selected route, reported effort, output file, standard output and transcript tool markers. This checks the client. There is no independent server model field or directly comparable billing information. The client's own wrappers and default output limit remain. These details differ from the Pi campaigns.

The pinned offline Lean 4.35.0 image rebuilt 21 compiled modules, byte-identical to the archived library. All ten supplied broken terms failed. All ten reference terms passed. Every pair of control grades matched its archive. Four prohibited-format controls and three additional invalid submissions were rejected, including an axiom audit failure. Each candidate term was parsed by the original filter and checked against the immutable theorem in the isolated container with one CPU, 6 GiB, no network and a read-only filesystem except bounded temporary storage. Dependencies on any axioms beyond propext, Classical.choice and Quot.sound fail the gate. No first-round repair failed, so no feedback calls were made.

### 2. Interpretation of disputed answers

The original parser and labels determine all **primary** counts. A flagged original is a disagreement with a label. It need not be an invalid mathematical objection. Excluded cases affect only the two prespecified sensitivity rows. The following observations are a separate inspection after scoring.

* In the historical conditional-gap and crossing cases the missing lower bound and the missing annulus input were already grounds for the two sensitivity rows. At the rank-one endpoint, a logarithmic gap formula needs an extended-value convention. In the center-twist example the group must contain the indicated central element. Treating these as missing premises is plausible when reading an excerpt alone.
* On the two distinct disputed originals the 6.3 responses ask for the rescaling or coupling identification in an asymptotic argument. The 6.2 responses ask for a definition identifying a telescoped ratio with the defect. A definition available elsewhere in a source may be absent from a self-contained prompt. This is a reason to audit prompt sufficiency, without retroactively changing a grade.
* The F03 original at case 3 has an actual ambiguity. The target only restates the count of long transverse sides. If no constraints on the short direction and the remaining transverse side are inherited, the statement is false. Fix \(n>0\), take \(A=0,C=1\), and let \(F(x)\) vanish if **every** \(x_j/n\) belongs to \(2^{\mathbb Z}\), and equal one otherwise. Then \(F(D_i x)=F(x)\), so every doubling cost \(p_i=2F-F\circ D_i\) equals \(F\). It is nonnegative. Whenever \(p_i\le1/9\) both costs in the doubling estimate vanish. The assumption with bound \(A\) concerns exactly boxes with tested side \(n\) and transverse lengths \(4n,2n,2n\), in any direction. Every cost on that stipulated family vanishes. The actual halvings of a box with a \(3n\) side keep that side, have cost one here and receive no such bound. Yet at \(x=(n,4n,4n,3n)\), \(i=1\), the target would require \(1\le0\). If one retains \(x_i=n\) and the remaining side \(2n\), the stated proof works for \(0\le A\le1/9\). In coordinates ordered as \(i,h,k,l\), start with \(x/n=(1,4,4,2)\). Use \(y/n=(1,2,4,2)\) in direction \(i\) and \(w/n=(2,1,4,2)\) in direction \(h\). Both are in the stipulated family, and \(D_h w=D_i y,\ D_h y=x\). Expanding the costs and commuting doublings gives \(p_i(x)=2p_i(y)-2p_h(y)+p_h(D_i y)\le2A+C A^2\), using the local square at \(w\), where \(p_h(w)\le A\). The other way of halving one \(4n\) side is a symmetric choice of \(y\). It does not supply \(w\) for this calculation. A future version should repeat those restrictions. No retest was made.

### 3. Evidence files

The four tables in `ledger/evidence/YM-T22/` give the two-route verdicts, repairs, control outcomes and scheduled counts. Cases are numbered in frozen file order. The two sensitivity codes identify four and two observations per route. A step is a reported index or an empty marker. Digests pin UTF-8 inputs, replies, receipts and grades. The table headers distinguish an answer digest from a digest of its full receipt. Private prompt texts, outputs and machine records remain outside the public record. The combined YM-T22 and YM-T23 private verification manifest has 424 entries and SHA-256 dc448e19a8165ad93d3e289e1e15aa6588ef3a20aa5847d57afc9bec219c19c0.

## Not done / not checked

GAP: a favorable fixed-statement score cannot justify autonomous research, a ranking on new proofs, or treating a single referee verdict as verification. An earlier matched Astra 6.2 or Fable 5.2 score was not verified in the inspected archives. The 6.2 numbers above come from new matched calls. No Fable requests were made.

## Resume here

Use YM-T22r for the independent reduction. Preserve the frozen cases. If replacing a prompt, give the corrected version a different identifier and register it before any new evaluation.
