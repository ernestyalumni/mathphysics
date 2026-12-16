# YM-R536. Reproducing the exact bridge checks

`site_bridge.py` fixes the first temporal spin and sums over the other
five. It updates a vector through the slabs, imposing endpoint and mark
restrictions directly. For the completed period it also fixes the last
state to the initial state within the same propagation.

`parity_bridge.py` obtains each temporal entry by convolving the seven
edge-bit parity distributions. It forms path products and joins them
at the mark, with an exterior matrix for completed periods. No function
or input file is shared with the site-spin reader. The parity law uses
the fact that the two independent cycles detect the coset of the
five-dimensional coboundary space in the seven-edge bit space.

Both readers return the canonical integer and reduced rational ledger.
The comparison checks exact equality and schema first. It uses exact
rational arithmetic for every gate and decimal values for display.

```sh
R536_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R536
nice -n 10 timeout 120 python3 -B "$R536_PACKET/site_bridge.py" > "$R536_SITE"
nice -n 10 timeout 120 python3 -B "$R536_PACKET/parity_bridge.py" > "$R536_PARITY"
nice -n 10 timeout 120 python3 -B "$R536_PACKET/check_bridge.py" \
    "$R536_SITE" "$R536_PARITY"
```

The optional `--independent "$R536_OTHER"` comparison accepts only
`BRIDGE FIXTURE X Y Z NUM DEN` rows and reduces them to exact fractions
before comparing all 128 values.

The separately registered C fixture uses the same commands with
`--stretch` on both producers and on the comparator.
