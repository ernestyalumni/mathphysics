# Quaternion complete-seam reader

Use Python 3.10 or later. Supply one private registered chain or read
from stdin.

```sh
python3 -I -B sheet_quaternion.py chain.raw > quaternion.rows
python3 -I -B sheet_quaternion.py --r461-reader bridge_quaternion.py - \
    < chain.raw > quaternion.rows
```

The optional source path supplies the exact R461 quaternion module.
Without it the reader uses the local R461 Git pin `79746054`.
Either route checks the complete source SHA-256 before loading it.
That module provides the native plus-Pauli quaternion convention,
indexed face factors, positive Bessel series, and exact LINK/END
parser. The R470 wrapper supplies both checkerboard geometries and
checks that each uses exactly 152 indexed links.

The wrapper forms both seventeen-stage posterior vectors. It uses
all sixteen canonical 01 stack faces in ascending order, with a
forward direction-zero link at each face start. The joint vector
changes only the marked faces' prefix increments. The other five
staples of each marked link are stage independent and the code
checks those incidences. For each frame the stored endpoints are
compared with the active vector. The reader independently
reconstructs the label uniform from the native Philox counter rule
and the registered R470 seed XOR. It requires the first cumulative
mass strictly above that uniform to give the recorded AFTER stage.
A draw within the comparison tolerance of any nonfinal active
threshold requires inspection.

The reader checks the registered zero-based ID, complete-update
counter, and color \((\mathrm{UPDATE}/4)\bmod2\). It validates the
footer and the feasibility of the total switch count given the
visible transitions and all intervening unprinted barriers. For
the beta-zero control it checks the uniform stage vectors and
zero endpoint log ratio and replays the full label sequence
to verify the recorded stages and switch count.

A successful read emits the registered `sheet` rows followed by one
`switches` row. The assumptions needed for reuse are the pinned
native quaternion convention, the full external link union for
the selected color in both modes, and the registered initial
stage and update direction. Raw paths, fields, and output records
belong in private evidence storage.
