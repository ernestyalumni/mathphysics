# Independent N41 D0 cap-one Cartesian reader freeze

Parent registration `1ef9173a8d6a193b3b76f4f7c02e734210e51d21`, `common-frame-moment-registration.md`. No primary implementation or result was opened in preparing this reader. The PI selected the exact reduced cap-one key table in the source before either execution. The scope is S=empty, {12}, {12,13}, three formal coefficient regimes and all six raw moments, yielding 288 ordered exact rational rows. The full three-rim fixture and cap two are outside this freeze.

## Independent contraction

At K=1, p_K(U)=1+4 alpha_1^2 U_0. For the selected subset each active nonshared frame n_i occurs in just one factor of each replica. Integration of n_i under the central law multiplies that factor's linear part by alpha_1 because E(n_i)=(alpha_1,0,0,0). The resulting exact open row is a product of factors

    L_i(g,Y_i) = 1+4 alpha_1^3 <g^(-1)x_1i,Y_i>,

where the dot product is the ordinary Cartesian quaternion inner product. This follows from cyclic invariance of the scalar part and quaternion inverses. The nonshared frames of the replicas are integrated separately even when their shared g agrees.

For M and Z take the output mean of each rim factor, using the square of this mean at the same g for Z. For U,V,U0,V0 take the same-output bilinear mean of the two degree-one factors. With h=g^(-1)x and second h' from either g or g', the second Y rotation in U0,V0 replaces its coefficient h' by r^(-1)h'r. Construct the quaternion products as sparse Cartesian polynomials, integrating each output by central moments of degrees zero, one and two. Multiply the rim factors while the shared frame(s) and single Haar rotation are still symbolic. Integrate their grouped Cartesian powers by the independent scalar fusion multiplicity and S^2 direction moment formulas of registration section 2. The maximum per-group degree is four for g in V,V0, two for each frame in U,U0, and four for the common rotation in the rotated moments. All degrees use the full central coefficient regimes; there is no frame-spin regulator.

The reader uses only Python's standard library and arbitrary-precision rational arithmetic. Its output is long-form CSV ordered by regime (haar, formal-haar, formal-formal), fixture table order and moments M,Z,U,V,U0,V0, with header `K,regime,subset,fixture,moment,numerator,denominator`. Inactive rims are fixed at identity with their factors omitted. Every row is preserved before running the registered algebraic assertions. The run must report exactly 288 unique keys, exact rational agreement with the other frozen reader on all keys, and all local analytic tests passing. The controls include the one-rim closed formulas for all five input rows, Haar normalizations, the flat two-face J=2 control, crossed/collinear difference, all selected conjugation/swap symmetries, and an explicit independent-output-rotation mutation that erases the relative-angle distinction. The omitted-J=2 alternative is checked directly against the registered flat formula.

## Execution freeze

Source `d0_cartesian_cap1.py`. Run once after the primary and independent freezes have both been communicated to the PI, with fresh `ym-mon -1` status and a recorded CPU claim. Use one niced process, wall limit 180 seconds, address-space cap 512 MiB. For example, from this directory in the independent worktree:

    (ulimit -v 524288; timeout 180s nice -n 15 python3 -B d0_cartesian_cap1.py "$OUT")

OUT names a fresh file on the mounted Expansion drive. Capture stdout, stderr, exit status, output checksum and exact comparison receipt. Preserve any failed output and do not change the implementation after seeing results without a new source freeze and documented discrepancy. No GPU or hosted model call. This same-family independent implementation will verify contraction arithmetic on these registered finite fixtures; it supplies no physical Bessel specialization, all-row enclosure or six-face sign.
