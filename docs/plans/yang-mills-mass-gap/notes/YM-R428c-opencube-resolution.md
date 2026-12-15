# YM-R428c K5c6c. Resolving two small effects in snapshot tests

## Results

The first tested decimal grid resolving both effects of
the **deleted scalar Hamiltonian entry** at the K5c6b
endpoint was \(10^{-30}\). At \(10^{-18}\) and
\(10^{-24}\) the scalar energy endpoints agreed with
the erroneous version. This confirms the earlier
missed control at `23d2779d`. The intervals below
give mutant minus correct, keeping the full Gram
matrix and dropping both conjugate entries in H.
They use \(c=2,d=20,J=5\) and the two directly
fitted scalar columns of K5c6a `0bb5f9d2`.

| Ordered level | Difference in units of \(10^{-30}\) |
|---|---:|
| Lower | [4.2360096918, 4.2360096919] |
| Upper | [5.0975664541, 5.0975664542] |

For the **cyclic projection of the E representative**,
224 of the 285 individual tests had a nonzero change
in Rayleigh quotient. The largest absolute change was
below \(3.478\,10^{-33}\). The largest removed
squared-norm fraction was below \(2.284\,10^{-34}\).
Both maxima occurred at \(c=2,d=20,J=5\).
These are bounds on one vector at a time. The projection
also guarantees the representation content of the entire
doublet. Small individual Rayleigh changes give no
condition-number bound for a nearly dependent span.

## Checks and interpretation

For the scalar block write \(H_{01}=y\). The mutation
changes the constant coefficient of
\(\det(H-zG)\) by \(+y^2\), strictly positive
on the tested input. The coefficient linear in z
can also change because \(G_{01}\ne0\). The two
computed shifts are both positive. Neither is a
physical truncation interval for the true spectrum.

For E, write \(a=(v+I_\rho v+I_\rho^2v)/3\).
This is the orthogonal cyclic invariant projection
of the unprojected representative v, including the
link cap. Since \(H\) commutes with the cyclic action,
the Rayleigh quotient on v is the average of those
on a and \(v-a\) with their squared-norm fractions.
All participating vectors have spectral expectations
in \([-12,108]\) since \(0\le K\le96\) on their
support and \(\|cS/2\|\le12\). Thus the absolute
change is at most \(120\|a\|^2/\|v\|^2\), also when
\(a=0\). All individual bounds and both forecasts
passed in the exact readers.

The two implementations matched 292 rows, including
seven grid precisions through 60 decimal places.
The first uses integer square roots for the scalar
block and the sparse K5c1 graph. The second, written
independently by Claude Sonnet, uses the separate
inertia routine of K5c6b and accumulates E by
successive added caps. The first attempt stopped
on two missing zero-coordinate keys. See the saved
amendment. The original seven scalar rows match
the completed run. This follow-up does not change
any classification in K5c6b.

## Replay

Design `bcfb0b55`, readers `20826367` with
primary correction `332587a1`. Set SRC to the
absolute `ledger/evidence/YM-R428c/resolution`
path. Use GRAPH from K5c1, EXPANDED from K5c3
and FORMS as K5c6a's `independent.txt`.

```sh
for script in primary independent
do
  python3 -I -B "$SRC/$script.py" "$GRAPH" "$EXPANDED" "$FORMS" "$SRC/../continuation/independent.py" > "$script.txt"
done
python3 -I -B "$SRC/primary.py" compare >verify.log
sha256sum -c "$SRC/results.sha256"
```
