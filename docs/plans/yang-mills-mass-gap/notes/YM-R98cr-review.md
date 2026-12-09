# YM-R98cr. Independent review of YM-R98c (infinite-space continuous-time SU(2) rotor at fixed spatial mesh)

Reviewed object: `notes/YM-R98c-infinite-space-rotor.md` and `ledger/evidence/YM-R98c/` at commit `fd6cbc2`. Reviewer: Claude Opus 5.5, cross-family to the author (Codex).

## Result

**Verdict: provisional (accept with changes expected).** This checkpoint records the replay and the paper rederivation done so far. The independent Rust check is written but not yet run.

1. Both committed controls replay byte for byte (reproduced).
2. The column chain of the Evidence section was rederived on paper. The steps hold as written: kernel deviation $\epsilon=S(e^{-6})$, endpoint disagreement $\delta=\tanh(\operatorname{artanh}\epsilon+4bh\ell)<3/40$, single-edit influence $a=\tanh(bh)$, row $R\le15/17$, $\zeta R=15/16$, pin constant $32=2/(1-\zeta R)$, supersolution $B_i(j)$, the random-update contraction, and the rate $\gamma=\log2/(4B)$ (conjectured: paper proof, checked by the reviewer).
3. The Labels sentence "independently rederived on paper in the cross-family review" and the sentence "The independent review recomputed ..." in the section "Physical and unprojected rates" cite a review that has no note or evidence path in the repository (finding to be numbered in the final version).

## Labels

Item 1: reproduced. Item 2: conjectured (paper proof, rederived by the reviewer; no kernel check). Item 3: a record of the repository state at the pin.

## Evidence

From `ledger/evidence/YM-R98c` at the pin:

~~~sh
python3 bulk_window.py                         # output identical to window.txt
OPENBLAS_NUM_THREADS=1 python3 bulk_rotor.py   # output identical to rotor.txt
~~~

Both were run single-threaded at low priority behind the shared lock, and `diff` against the committed outputs printed nothing.

## Not done / not checked

The Rust check under `ledger/evidence/YM-R98cr/` has not been run at this checkpoint. The OS reconstruction and the infinite-volume measure theory are still to be written up in this note.

## Questions for the PI

None yet.
