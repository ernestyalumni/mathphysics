# F8 exact cap-one total-color conjugation check

This prospective pure-algebra check tests both directions of the
already sealed rational F4 cap-one value-coordinate maps, without
any physical reduced moments or F7 apply/solver input. Use the
registered map seals c2e356a4...e380 and e863f084...863a checked by
the reader in full. Each direction has 691 nonzero entries on the
125-dimensional domain. Verify exact inverse compositions independently,
then verify raw-to-total and total-to-raw conjugation at every label
using the raw signed partner (n,n-p,n-q) and the predicted total
signed partner with unchanged labels except position A -> R-A,
sign (-1)^A (R is twice the ordinary total color here). The two
involutions must square to identity. All 45 center relations must
hold, with counts (15,21,8,1) and sign (-1)^(R/2). The deliberate
mutation to a positive identity at all center weights must fail
for exactly 22 center rows, all of ordinary odd total color.
These deterministic predictions follow from the reversal identity
of the rational Clebsch-Gordan embedding and its metric dual.

One niced CPU, 60 s wall and 512 MiB virtual memory, fresh ym-mon
and local claim/release. No primary physical data, raw apply or
numerical solver. Preserve exact private report and logs, no retry
without a prospective amendment. The F4 maps were previously
independently reproduced; the new signed-conjugation identities
will still require a cross-family paper review before reliance.

    python3 -B F8-conjugation-map-check.py --forward SEALED_FORWARD --inverse SEALED_INVERSE --report NEW_REPORT
