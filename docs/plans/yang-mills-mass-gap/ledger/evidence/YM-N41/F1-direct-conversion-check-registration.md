# N41F1 independent direct cap-one Fourier basis check

This source is frozen before either conversion reader executes. The primary registration at  `ebc65e494` specifies the same 99 Fourier functions and chart monomials. The independent source uses no primary harmonic recurrence, null-vector normalization, physical corner evaluator, six-moment values, or prior physical chart coefficients.

## Inputs, construction, and decision

The three D0d rank files were sealed before this packet. They have the following SHA-256 digests.

- points.csv 21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c
- basis.csv 3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c
- matrix.csv f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70

Read and verify the hashes, consecutive row IDs, unit quaternions, and exact chart key set at maximum degree J=2. Reconstruct every feature value directly from each quaternion triple and compare all 9801 entries to the locked matrix.

The independent spin code computes matrix entries by a direct binomial expansion of the two transformed fundamental columns. To obtain the exact E0 embedding column of weight a, put k=(n+m−r)/2. Simultaneously substitute X0+tX1 and Y0+tY1 in the E0 highest polynomial

    (X0 Y1 − X1 Y0)^k X0^(n−k) Y0^(m−k).

The determinant factor is unchanged. The coefficient of t^a in the remaining product, divided by binom(r,a), gives the normalized column. This is a closed finite binomial sum. It does not use the iterative lowering code. Construct each dual by the actual weighted column norm with the E0 inner product and apply the invariant t_j pairing. Construct the trivalent singlet by coupling the first two colors to the third and then to the spin-zero line. Normalize its actual dual by the tensor binomial metric. Evaluate all 99 Fourier functions on all 99 recorded points by these formulas.

Seal direct.csv, with row_id followed by the six Fourier key fields and reduced real and imaginary rational parts, before comparison. Recover the 99 complex coefficient columns independently by row-cleared integer fraction-free Bareiss elimination. The solve factorizes the 99 by 99 matrix with 198 scalar right-hand sides and exact integer divisions, followed by exact rational back-substitution. Re-evaluate every Fourier column against its own direct values using the recovered sparse chart coefficients. Require all 9801 complex residuals to vanish. Require every Fourier column nonzero and its individual degree bound satisfied.

Output coefficients.csv in the primary schema

    j1,j2,j3,R1,R2,R3,a1,a2,a3,p,q,r,omega,re_num,re_den,im_num,im_den

in ascending Fourier and exponent-key order, omitting exactly simultaneous-zero complex coefficients. Require exact bytewise agreement with the independently sealed primary output. Logical comparison then includes all 9801 complex entries, with omitted entries interpreted as zero. Retain every failed check and forbid normalization tuning after a difference.

Structural predictions: constant column exactly one, radial (j1,j2,j3,R1,R2,R3)=(2,0,0,0,0,0) column exactly (4 a1²−1)/3, and odd (1,1,1,2,2,2) column a nonzero multiple only of omega. The radial coefficient test detects omission of the constant correction. The oppositely oriented pure-vector triples give nonzero opposite odd values, detecting lost orientation. Using a Euclidean dual rather than the correct tensor metric for (1,1,0,2,2,0) changes at least one direct value of the locked 99 points. All these controls must pass. Sparse support count is unpredicted.

## Resource and execution limits

No GPU. One niced desktop CPU, one invocation, at most 300 s wall and 512 MiB virtual memory. Run only after both readers freeze and fresh monitoring and claim. The directory arguments are supplied by the coordinator. Invoke from the evidence directory:

    python3 -B invariant_direct_check.py LOCKED_INPUT_DIR NEW_OUTPUT_DIR

The destination must not exist. On failure or timeout, retain the exact source, all emitted partial files, stdout, stderr and status. No rerun or extension of degree without prospective amendment. This tests only the finite invariant basis transformation, with a same-family independent mathematical/implementation derivation. It makes no claim about full open-ancestor H generation, integer CRT capacities, larger degree, the joined physical corner signs, or the gap.

