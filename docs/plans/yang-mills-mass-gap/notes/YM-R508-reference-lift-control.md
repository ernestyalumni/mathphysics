# YM-R508. Exact finite controls for the covariant Wilson reference

## Result

The lifted links satisfy the rooted forest and straight coarse-link
constraints on periodic \(4^4\) and \(4\times6\times4\times4\) lattices.
The respective 384 and 576 fine plaquettes crossing in both directions
copy their coarse plaquette exactly. All others are identity. The five
frames have \(0,0,0,24,44\) nonidentity reference plaquettes on each
shape. Dropping the coarse factor at the periodic seam produces 192
and 288 incorrect face values in the pure-gauge controls.

The quaternion and \(2\times2\) matrix calculations agree exactly on
20 case records whose digests cover 38,400 reference and derivative
tuples. In every case the directly differentiated Hessian equals the
trace-weighted covariant curl squared plus the curvature term.
Each implementation also checks the exact coarse gauge covariance of
the copied links and all five face quantities.

For the two nonflat seam hinge fixtures the curvature corrections
are \(58/421\) and \(8976/38425\) on both shapes. Dropping the
commutator fails precisely on those hinge tests. The dense probe
shows that the summed curvature correction can have either sign.
In all three flat gauge frames the curvature term is zero, and the
Hessians agree within each shape and probe.

## Labels

- **Reproduced.** The reference plaquette and coarse gauge identities
  from R507 §1 hold at every registered face.
- **Reproduced.** R507 §2's directional Hessian formula matches two exact
  algebraic implementations in all registered probes.
- **Reproduced.** The seam mutant and the two nonflat hinge curvature
  values match their registered decisions. Different-family review
  is pending.

## Evidence

The unit free-link hinge has unweighted squared curl \(12\) in all
cases. The table compares the weighted curl and curvature correction
with the directly evaluated Hessian on either shape.

| Coarse seed | Weighted curl squared | Curvature correction | Wilson second derivative |
| --- | ---: | ---: | ---: |
| Flat | \(12\) | \(0\) | \(12\) |
| One edited crossing link | \(5048/421\) | \(58/421\) | \(5106/421\) |
| Two edited crossing links | \(459462/38425\) | \(8976/38425\) | \(468438/38425\) |

The full source and prediction freeze is `602da0c6\). See
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508/design.md`
for the fixtures and
`docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508/source.md`
for the derivative formulas. The reader consumes only generated
rational fixtures. With Python 3.10.12, the one-core quaternion and
matrix jobs took 29.67 and 47.26 seconds, and peaked at 15,596 and
22,104 KiB, respectively. The readers and validator each exited with
status zero.

```sh
R508_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508
nice -n 10 timeout 300 python3 -E "$R508_PACKET/quaternion_lift.py" \
    > "$R508_EVIDENCE/quaternion.tsv"
nice -n 10 timeout 300 python3 -E "$R508_PACKET/matrix_lift.py" \
    > "$R508_EVIDENCE/matrix.tsv"
nice -n 10 python3 -E "$R508_PACKET/check_rows.py" \
    "$R508_EVIDENCE/quaternion.tsv" "$R508_EVIDENCE/matrix.tsv" \
    > "$R508_EVIDENCE/reduction.txt"
```

```text
029b34fade736d95f350450392e6f80b5012e00de7707a586157fc533f1b608c  design.md
6ab4d9005c416055360930ee305ad161527aa49374aca00d84bd583957c55b43  quaternion_lift.py
110a096434cd925927e3c7f25fbb48f23803feb77dc566a5d70925d4005cee17  matrix_lift.py
f36b3713cd8642f8dc6779d6230234565f63aafcff1c3cfe04c4e2adf8059b37  check_rows.py
848c6f4ef160f0c4bd3e76f8d48699ad707edea04515b4ece8d4041657e3841e  quaternion.tsv
848c6f4ef160f0c4bd3e76f8d48699ad707edea04515b4ece8d4041657e3841e  matrix.tsv
b714b65603123c61a50fdf37d72f3fe283fd9b5179672c7bf245f9d84a064277  reduction.txt
```

## Not done / not checked

The checks are finite directional evaluations. A uniform operator
lower bound and the ordinary-law estimates after the first observation
remain separate. Independent different-family review of the finite
receipts is pending.

## Resume here

For independent review, reconstruct the seam hinge without reading
the two readers. Check the signs of the two positive oriented
insertions, the inverse-link transport at an adjacent face, and the
trace difference between the true hinge Hessian and the formula
with the curvature term suppressed.
