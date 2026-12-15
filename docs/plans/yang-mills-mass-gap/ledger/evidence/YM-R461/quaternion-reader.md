# Quaternion bridge reader

Use Python 3.10 or later. The program takes one private chain path or
reads one chain from stdin. Send the per-frame comparison rows to the
private output directory.

```sh
python3 -I -B bridge_quaternion.py chain.raw > quaternion.rows
python3 -I -B bridge_quaternion.py - < chain.raw > quaternion.rows
```

The reader checks the registered seed, cell, replica, geometry, stage,
deletions, and schedule. Frame zero follows the first full post-burn
stride. It independently constructs the six plaquettes incident to
each marked direction-zero link and checks the sorted keys against their
full link union. It checks finite decimal inputs and the registered
quaternion norm tolerance. It keeps the serialized quaternion values.
The native coordinates represent \(q_0 I+i\boldsymbol q\cdot\boldsymbol\sigma\),
so their vector product carries a minus cross product.
All output rows include the cell, replica, and frame ID and are emitted
after the footer is validated.

For a target link in the inverse orientation, cyclicity and
\(\tau(U^{-1}C)=\tau(UC^{-1})\) give the conjugated three-link
detour. The retained detours and Wilson signs give the background
staple. The marked target has zero action in that background and is
inserted with each of the two requested signs in turn.

For \(Q(x)\) the reader sums
\(\sum_{k\ge0}(x^2/4)^k/(k!(k+1)!)\) using positive terms.
It encloses the first omitted term and later ratio from above with
directed floating-point operations. Once the ratios decrease below
one, a geometric-tail bound must fall below \(2^{-55}\) times a lower
partial sum before the evaluation is accepted. This check covers
series truncation at the computed Bessel argument.
