# YM-T21 | Bounded weekend source checks

## Result

A frozen set of 48 single-excerpt assignments is available to the coordinator. Half are suitable for T0 and half for T1 readers. The checker accepted all 48 canonical replies and rejected 528 prescribed mutations. The first hosted pilot matched the registered line and literal evidence. The second request timed out without a response and is unscored. The pilot is insufficient to qualify a route for unsupervised use.

## Labels

Reproduced software fixtures. One mechanically matching model reply, still unreviewed. Neither a research result nor a measurement of model accuracy.

## Evidence

The design was fixed in the T21 task before screening. The checker is the standard-library program in ledger/evidence/YM-T21. It takes one manually selected answer and checks the pinned key, the prompt, the five-field schema, exact decision, registered line, literal substring and decisive wording. It does not evaluate the reason. No model output becomes an instruction.

| Frozen object | SHA-256 |
|---|---|
| Coordinator key | 0ff8a972b9b7bb325983c32babc1910b506ded5248767b1dd22f6a2d8f61e2ce |
| Screening program | 663bd8995a170eb97259dfe8b3f06d16658fb4d663260a46d6e1d95fa263289c |
| W01 response | bc104aa15ccbc4fd4e11b566c11fdbf3d9d5714d9bfdcc4ee693e1d15d34cc89 |

The coordinator retains the deck, key and pilot outputs apart from the repository. From the plan directory, supply the frozen deck and a separate response as positional paths.
```sh
python3 -B ledger/evidence/YM-T21/screen.py "$DECK" 0ff8a972b9b7bb325983c32babc1910b506ded5248767b1dd22f6a2d8f61e2ce self-test
python3 -B ledger/evidence/YM-T21/screen.py "$DECK" 0ff8a972b9b7bb325983c32babc1910b506ded5248767b1dd22f6a2d8f61e2ce check W01 "$ANSWER"
```

The deterministic result was `PASS 48 matched, 528 rejected as designed`. Each card had one match and eleven negatives, covering an invented quote, a reversed decision, a shifted line, a changed prompt, a repeated JSON key, an extra field, a wrong identifier, a Boolean line number, an inadequate reason, an empty object and an array. The Neon pilot used W01 then W02, one attempt each. W01 cited line 5 on the coupling convention. W02 returned no data by the six-minute limit. No output was substituted for the missing decision.

## Not done / not checked

No mathematical truth claim or approval is inferred. A legitimate alternative citation can miss the frozen key. Review such discrepancies against the source and keep the original decisions. A separate reader must check every citation used in a draft. This exercise does not replace the admission test for a local model.
