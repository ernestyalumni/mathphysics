# YM-R480a. Exact parity-star Fourier pullback on two tori

Use the 4D periodic side N=4 then 8. For each N use every
momentum index k=(k0,k1,k2,k3) in [0,N)^4 in lexicographic order.
Use two finite fields with prime p=65537 and p=998244353,
in that order, with generator 3 for both. Set
\(w=3^{(p-1)/(2N)}\) and check that it has order \(2N\).
Write \(z_a=w^{k_a}\). Formal complex conjugation replaces
all \(z_a\) by \(z_a^{-1}\), leaving the coefficients and the
source labels as prescribed below. Norms in this fixture are
products with this conjugate, without an order on the field.

For each k use six link amplitudes in order: the four coordinate
unit vectors, (1,2,4,8), then the pure gradient
\((z_a-z_a^{-1})_{a=0}^3\). For the conjugate case negate that last
amplitude by replacing z with its inverse. A positive link in
direction a with base x has amplitude \(u_a z_a\prod_b z_b^{2x_b}\);
a negative link reverses the positive one at the preceding base.

The direct method explicitly sums the four oriented links of
each of the 24 central faces. For each of the original and
conjugated arrays remove the node gradient by solving the
grounded Laplacian of the 8-vertex center graph. Compute the
three sectors of the remaining array by their even/odd sign
components. The independent method uses the closed Fourier
expressions and projected axis arrays in R480. Obtain the
positive-orientation curvature norm from all six orientations
and the A, B, C coefficient norms. The graph-edge norm for
one sector is four times its coefficient norm. Compute
the weighted Hessian per fine volume using
\((\beta,\lambda_A,\lambda_B,\lambda_C)=(11,2,3,5)\)
as arithmetic coefficients and a touched fraction 1/4.
These are artificial numerical weights, not physical couplings.

    FOURIER N k0 k1 k2 k3 amplitude fA fB total0 totalA totalB totalC value

Here amplitude is 0 through 5. fA and fB are fixed fields
65537 and 998244353 written as a single token each.
For each of the last five entries write the pair of reduced
residues, in p order, separated by a comma. total0 is the
fine curvature norm, totalA/B/C are coefficient norms.
Order all rows by N, k and amplitude, exactly 26,112.
There are no other stdout records. Direct producer processes
both fields; do not create separate rows by prime.

Require byte-identical results and exact zero on every
pure-gauge row and every k=0 row. On k=(1,0,0,0), amplitude 1
predict totalC>0 in both modular representations in the
sense of a nonzero value and totalA=0. Check two implementation
routes on separate machines with independent source freeze.
This finite-field check tests phase indexing, the graph projection,
the coefficient norm, and the 1/4 prefactor. It does not validate
the SU(2) stiffness values or an interacting coarse limit.
