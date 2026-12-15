# Quaternion reader for the R465 mixture chain

Supply one private registered chain, or use stdin. The reducer prints one
comparison row per recorded frame and one final switch-count row after
the complete stream is validated.

```sh
python3 -I -B mixture_quaternion.py chain.raw > quaternion.rows
python3 -I -B mixture_quaternion.py --r461-reader bridge_quaternion.py - \
    < chain.raw > quaternion.rows
```

By default the reducer reads the R461 quaternion module at the local Git
pin `79746054`. When that object is unavailable, pass its exact source
file with `--r461-reader`. Both routes authenticate the bytes against
the same SHA-256 before import. That module supplies the registered
four-dimensional patch, native quaternion convention, exact local link
membership and Wilson signs, and positive-series full and conditioned
weights. The R465 wrapper independently normalizes both sign
posteriors using the registered log bias.

The label stream is transcribed independently from
`Rust/lattice-gauge/src/philox.rs` at the design pin. Its source
SHA-256 is
`bbdc3926601b316a1443edb8938c7dfe7dd60c70dce88be5b399c19f6afdb717`.
The label reader reconstructs the first open-interval uniform with the
registered seed XOR, completed update count, link counter zero, and
replica. The recorded decimal must round to exactly that binary64
value. The saved probability must agree with the active posterior to
absolute tolerance \(2\times10^{-11}\). A threshold tie within that
tolerance requires inspection and fails the reader. The output includes
both reconstructed posteriors at every recorded frame.

The output has the registered schema.

```text
mixture CELL MODE REPLICA ID BEFORE AFTER Q_FULL Q_JOINT
switches CELL MODE REPLICA REFRESHES SWITCH_COUNT
```

The footer refresh count is determined by the registered stride and
frame count. The switch count is checked against the printed
transitions and the parity constraints between adjacent printed
frames. In the beta-zero cell, both posteriors and the saved
probability must equal one half exactly. The reader replays every
zero-cell barrier, including burn and the unprinted postburn
barriers, to check the printed labels, postburn switch count, and
occupancy of both labels. The nonzero-cell acceptance rates and
the variance comparison use the later matched reduction.
