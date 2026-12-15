# R508 exact reader receipt

The quaternion reader encodes a site as a mixed-radix integer. It
differentiates the ordered product via the second-derivative product
rule. Given a factor \(B_i=e^{tY_i}B_i(0)\), it uses derivatives
\(Y_iB_i(0)\) and \(-|Y_i|^2B_i(0)\). An inverse oriented link has
\(Y_i=-\operatorname{Ad}_{U^{-1}}v\).
In a separate calculation the reader transports these generators
with the preceding reference factors and commutes the earlier
velocities with each later velocity to obtain \(\dot A\).

The matrix reader uses lattice tuple coordinates and the representation
\[
(s,x,y,z)\ \longmapsto\
\begin{pmatrix}s+ix&y+iz\\-y+iz&s-ix\end{pmatrix}.
\]
Here matrix \(i\) is the complex scalar and the coordinates come from
Hamilton quaternions. This representation preserves quaternion products
and maps unit quaternion inversion to matrix adjunction. The matrix
reader constructs \(P'\) from all single-factor insertions and \(P''\)
from the local second derivatives and all ordered factor pairs counted
twice. In its right-velocity calculation, the suffix \(S_i\) transports
\(B_i^{-1}B_i'\) by \(\operatorname{Ad}_{S_i^{-1}}\).
The derivative of that transported velocity is its commutator with
the right velocity of the suffix. Conjugation by \(P\) converts the sums
to \(A\) and \(\dot A\); the additional differentiated adjoint term is
\([A,A]=0\).

For the hinge fixture only one face contains both varied links. Its
prefix transports, in the unrotated coarse frame, are \(j\) and \(k\).
Their commutator is \(2i\), so the Hessian correction is exactly
\(-\tau(2iP)=2P_i\). The validator checks this using the two rational
half angles specified in the design. It also checks completeness
and byte identity of the 20 records, including their full per-face
digests. No third-party Python packages are required.

## Execution

The programs require ordinary Python assertion checks. The `-E` flag
ignores any inherited optimization setting. After the source seal
and the registered CPU claim, run from this worktree.

```sh
R508_PACKET=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R508
sha256sum "$R508_PACKET/design.md" "$R508_PACKET/quaternion_lift.py" \
    "$R508_PACKET/matrix_lift.py" "$R508_PACKET/check_rows.py"
nice -n 10 timeout 300 python3 -E "$R508_PACKET/quaternion_lift.py" \
    > "$R508_EVIDENCE/quaternion.tsv"
nice -n 10 timeout 300 python3 -E "$R508_PACKET/matrix_lift.py" \
    > "$R508_EVIDENCE/matrix.tsv"
nice -n 10 python3 -E "$R508_PACKET/check_rows.py" \
    "$R508_EVIDENCE/quaternion.tsv" "$R508_EVIDENCE/matrix.tsv" \
    > "$R508_EVIDENCE/reduction.txt"
sha256sum "$R508_EVIDENCE/"{quaternion.tsv,matrix.tsv,reduction.txt}
```
