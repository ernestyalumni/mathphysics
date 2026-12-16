# YM-R528. Exact damped-window and shell controls

## Result

Explicit folded time sampling and the geometric-mode formula agree
on all 140 rows and 1,120 rational fields. Every row passes the exact
decomposition and both analytic error envelopes in R525 (3).
The Taylor-interpolation and residue shell reductions agree on
24 rows and 216 rational fields, and all nine registered numerical
predictions pass.

The finite-window error is material even when the exact transform
would give a small upper bound. At degree eight with window length
44, the gapped fixture has exact-transform bound \(1.96914\,10^{-8}\),
raw signed window evaluation about \(-0.00316975\), and conservative
independent-window bound \(2.10220\,10^{34}\). The fixture containing
a shell atom of mass \(2^{-20}\) also gives a negative raw signed
window evaluation, about \(-0.00317063\). Dropping the window error
would therefore give a false exclusion in this latter fixture.

## Labels

The finite exact arithmetic is **reproduced** by two methods from
one authoring model family. Cross-family review is pending.

## Evidence

The [registered design](../ledger/evidence/YM-R528/design.md)
specifies the five admissible folded schedules, including resonance
and endpoints of the half-window condition. Both readers compare
the omitted forward and backward terms with the lower endpoints
of directed enclosures of their analytic upper bounds. At each
shell node they check the compact anchor transform exactly.
The shell comparison divides by the verified raw-shell lower
anchor weight \(w_*\simeq0.0463884\).

In the final independent-window bound, a coefficient \(c_i>0\)
takes the upper endpoint \(H_i+E_i^+\); a negative coefficient
takes the lower endpoint \(H_i\). Both endpoints come from the
same finite exact fixtures. This comparison supplies one
conservative valid upper certificate on those scalar intervals.

| \(n\) | Fixture | Window | Exact-transform bound | Raw signed window | Independent-window upper |
|---:|:---|---:|---:|---:|---:|
| 2 | Gapped | 44 | \(0.0500970\) | \(0.0500874\) | \(4.96179\,10^6\) |
| 8 | Gapped | 12 | \(1.96914\,10^{-8}\) | \(0.00570863\) | \(4.38123\,10^{34}\) |
| 8 | Gapped | 44 | \(1.96914\,10^{-8}\) | \(-0.00316975\) | \(2.10220\,10^{34}\) |
| 8 | With shell atom | 44 | \(5.88576\,10^{-6}\) | \(-0.00317063\) | \(2.10220\,10^{34}\) |
| 16 | Gapped | 44 | \(4.72626\,10^{-17}\) | \(-0.000994911\) | \(2.96883\,10^{71}\) |

The original reader files were left intact when a JSON integer
zero stopped the first shell comparison. The
[parser recovery](../ledger/evidence/YM-R528/parser-recovery.md)
records the comparator fix and data-preserving replay.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R528
for reader in direct closed; do
    for task in folded shell; do
        python3 -E -B "$evidence/run_controls.py" "$reader" "$task" \
            > "$RUN/$reader-$task.jsonl"
    done
done
python3 -E -B "$evidence/compare.py" "$RUN/direct-folded.jsonl" \
    "$RUN/closed-folded.jsonl" "$RUN/direct-shell.jsonl" "$RUN/closed-shell.jsonl"
```

The original files agree byte for byte within each reader pair.
The folded data, shell data and final comparison respectively
have SHA-256 values

```text
88b9545e00977034cad9c1f8c85706b70ff8e104161eaf086db8d890c5e129d0
0957e5be4dc8e2d88cb76b8ad094929503021e83892eac4bc1c1e476b6e41a5d
dd1fbd96cfe5744b2308fe292f77c928a63470712638f4ba3f238bed163d90cc
```

## Scope

These are synthetic folded measures and exact rational shell nodes.
Native physical readouts need their own matched correlation and
error data. The independent-window upper can be much larger than
the actual signed window error.
