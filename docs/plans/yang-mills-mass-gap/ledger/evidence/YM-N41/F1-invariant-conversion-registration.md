# N41F1 prospective sparse exact cap-one Fourier-to-chart conversion

This registered symbolic control tests the independent chart-conversion proof in YM-N41F-open-ancestor.md (265baa791). It converts each separately labeled invariant Fourier basis function, not any of the six physical moment polynomials. The E0 averaged symmetric-power and E1 exact color-forward/dual singlet conventions are fixed at their existing source pins. The new primary source uses the radial and solid harmonic recurrences, the sparse invariant-ring Laplacian, and exact complex-null algebraic normalization from the paper. It does not read D0d ancestor samples, scalar moments, or previous physical coefficient outputs.

## Inputs and expected table

Use maximum **ancestor degree J=2**, corresponding to the raw cap-one second-moment Fourier space. There are 99 Fourier keys \((j_1,j_2,j_3,R_1,R_2,R_3)\), with \(0\le j_i\le2\), \(R_i=0,2,\ldots,2j_i\) and the color triangle, in lexicographic order. Use the E1 averaged local color functions and invariant singlet dual exactly as declared in the paper. The chart monomials use the seven D0d variables \((a_1,a_2,a_3,p,q,r,\omega)\), with separate degree at most 2, signed orientation power zero or one, and lexicographic nonnegative exponent keys.

The primary outputs the sparse exact conversion matrix, one nonzero complex coefficient per CSV row, with header:

    j1,j2,j3,R1,R2,R3,a1,a2,a3,p,q,r,omega,re_num,re_den,im_num,im_den

All numerators are signed decimal, denominators positive decimal, reduced component fractions, zeros represented as 0/1, and simultaneous-zero components omitted. Fourier key followed by chart key is strictly increasing; every allowed Fourier column has at least one nonzero entry. Every unlisted matrix entry means exact complex zero. There are 99×99 complex entries logically, without a predicted sparse count. The source tests harmonicity of every solid invariant, normalization nonzero, color orientation parity, and separate chart degree bounded by the corresponding Fourier j_i. The source may also accept J=4 and J=6 for later study; neither is authorized by this registration.

## Independent basis control and decision rule

The second source must be frozen independently of the primary output and its harmonic recurrences. Use direct E0 polynomial matrix coefficients and the same exact specified color inverse and singlet dual convention, rather than the null-point normalization or primary invariant Laplacians. Directly evaluate all 99 Fourier functions on all 99 fixed exact realizable quaternion triples of D0d, whose input and full-rank invariant basis matrix were separately sealed and cross-checked before this packet. Their hashes are

- points.csv: 21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c.
- basis.csv: 3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c.
- matrix.csv: f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70.

Use an independent exact algebraic method to recover the chart coefficients from these inexpensive single-basis-function evaluations (or directly expand and reduce the Cartesian spin polynomials). The prior full rank of this matrix implies that if two admissible degree-two invariant polynomial tables agree at every selected point, their coefficients agree. No physical H generation or six-moment data are part of this check. Seal the independent direct values or coefficient table and primary output before comparing. Require exact agreement in all 9801 logical complex coefficient entries (including zero entries) and, through the prior matrix, all 9801 direct Fourier basis values. Neither source may tune the phase or normalization after a discrepancy.

Registered structural controls include the constant key, the pure scalar degree-two/radial key with nontrivial trace subtraction, a nontrivial common singlet metric, and the odd-orientation triple of local fundamental vectors. The independent check should detect these specified unphysical mutations: omit the k=1 radial correction when j=2 and R=0; drop the signed orientation invariant in the \((j_1,j_2,j_3)=(1,1,1),\mathbf R=(2,2,2)\) column; use the Euclidean instead of the E0 metric dual for the nontrivial \(\mathbf j=(1,1,0)\), \(\mathbf R=(2,2,0)\) singlet. Each mutation must change at least one exact coefficient or one of the corresponding 99 direct values. A missing mutation detection is unresolved, not evidence of correctness.

## Resource cap

No GPU. One niced desktop CPU, 180 s wall time, 512 MiB virtual-memory cap, fresh ym-mon and recorded claim/release. Execute the primary once from this evidence directory only after both sources freeze and PI dispatch:

    python3 -B invariant_fourier_conversion.py 2 NEW_OUTPUT_CSV

The independent direct evaluation/solve and exact comparison have their own frozen resource limits. Preserve both source hashes, raw outputs, exact comparison and any failure receipts. No retries or extension to J=4/6 without a prospective amendment and independent review. A successful result establishes the exact basis transformation control for degree two; the open ancestor H generation and actual six-moment Fourier contraction, larger-degree capacity, directed physical moment signs and continuum gap remain separate.
