# YM-R428c C1. Spin supports and center boundaries on the spatial two-cube

## Result

On the periodic \(2^3\) spatial slice, the fundamental-or-empty
inventory has \(131072=2^{17}\) allowed link selections, exactly
16,384 in each electric flux sector before Gauss multiplicity.
The 24-plaquette boundary map has rank 14 over the two-element field.
Every one of its 16,384 images has 1,024 preimages.
The eight electric polynomials have the following totals and selected
coefficients per sector.

| Electric flux | Total states | Size 0 | 2 | 4 | 22 | 24 |
|---|---:|---:|---:|---:|---:|---:|
| 000 | 2,034,379 | 1 | 0 | 42 | 0 | 390,625 |
| 001, 010 or 100 | 1,728,484 | 0 | 4 | 16 | 250,000 | 0 |
| 011, 101 or 110 | 1,539,576 | 0 | 0 | 32 | 0 | 0 |
| 111 | 1,412,480 | 0 | 0 | 0 | 0 | 0 |

Each row describes **one** sector of the indicated type. At temporal
coupling t and period p the electric polynomial for that sector is
\(\sum_k h_k [I_2(t)/I_1(t)]^{pk}\). This is the direct finite
contribution from spins zero and one half at spatial coupling zero.

## Labels

**Reproduced** for the integer inventory and its independent cycle
and polynomial construction. **Inconclusive** for the interacting
purity on its own. The separate R428c D estimate treats every spin.

## Evidence

The design is `cdd96844`, the blind Python reader `94cd7b7e` and
the CUDA enumerator `6a42cc15`. The verifier is at `e8a774f3`.
For each of the \(2^{24}\) edge subsets the device computes incident
degrees using separate masks for the two bonds joining any adjacent
sites. Odd incidence kills the block. The invariant dimensions at
degrees 0, 2, 4 and 6 are 1, 1, 2 and 5 by successive elementary
SU(2) coupling, as in YM-R415. The two four-bond seam counts agree
modulo two in each direction. The CPU method uses seven tree bonds
and 17 fundamental cycles. The three independent winding cycles
make the flux map onto, explaining the equal support counts.

At size four, 18 neutral selections are disjoint windings on the
same axis. The other 24 are elementary faces. For two different
axes the 16 pairs of windings have eight shared-vertex cases,
giving 24 states in their double flux. The two underlying geometric
squares on these axes give another eight in that sector through
the choice of positive bonds. This also explains why it is unsafe
to treat every four-edge support as a plaquette.

The CUDA code separately enumerates every subset of 24 elementary
faces. Each outcome is its physical 24-bit boundary and the number
of selected faces. The independent CPU calculation multiplies
polynomials in the group algebra, shifting a packed integer by 32
bits per power. Each intermediate count is at most \(2^{24}\), so
there is no carry into another coefficient. The coefficient vector
at boundary zero is the palindrome
\[
 1+6z^4+8z^6+111z^8+120z^{10}+532z^{12}
 +120z^{14}+111z^{16}+8z^{18}+6z^{20}+z^{24}.
\]
All nonempty boundaries are also center neutral. The ratio of the
number of input face masks to the number of boundaries is
\(2^{24-14}\).

The 3060 and 3070 produced identical bytes on the six comparison
files. The independent reader agreed on all 200 weighted and all 200
unweighted bins and the 16,384 by 25 magnetic array. It rejected
removal of a bond, use of both parallel links at the x seam, erasure of
the extra degree-four invariant, and a shift between face sizes four
and six preserving the total number of preimages. All registered
predictions passed. For example the single-x-flux size-two count went
from four to three upon removing a link and to zero with the wrong seam.

From `ledger/evidence/YM-R428c/su2` use the following commands.
Run the build and the first execution on each host, taking DEVICE to
be the corresponding existing output directory. Place the outputs
under OUT as `desktop` and `laptop`. The final verification needs
Python 3.10 or later on one machine. Use the absolute path of
`results.sha256` for HASHFILE.

```sh
nvcc -O3 -arch=sm_86 -std=c++17 inventory.cu -o "$DEVICE/inventory"
"$DEVICE/inventory" "$DEVICE"
(cd "$DEVICE" && sha256sum -c "$HASHFILE")
python3 -I -B verify.py "$OUT"
```

## Not done / not checked

The magnetic histogram counts mod-two boundaries. It does not
evaluate non-Abelian matrix elements. C1 omits all higher spins and
does not determine a magnetic purity, a transfer gap, or a continuum
statement. This spatial side is shorter than the one in the
period-two seed. Paths between parallel links are essential to C1
and absent at spatial side four.
