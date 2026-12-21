# D1 V1 independent low-rank reference freeze

Independent exact reference for two synthetic matrix-product throughput fixtures. Both are rectangular input products \(A\in {\bf Z}[i]^{m\times k}\), \(B\in{\bf Z}[i]^{k\times n}\) reduced modulo the specified prime, with zero-based indices. No complex conjugation or transpose is applied. Define
\[
 A_{il}=\sum_{a=0}^1u_a(i)v_a(l),
 \qquad B_{lj}=\sum_{b=0}^1w_b(l)z_b(j).
\]
The eight Gaussian integer pairs are
\[
\begin{array}{ll}
 u_0(i)=(-(i+1),2i+3),&u_1(i)=(-(2i+5),i+7),\\
 v_0(l)=(3l+2,l+1),&v_1(l)=(l+4,2l+1),\\
 w_0(l)=(-(4l+3),3l+5),&w_1(l)=(-(l+8),2l+7),\\
 z_0(j)=(j+6,2j+1),&z_1(j)=(3j+1,j+2).
\end{array}
\]
The independent reference computes the four exact sums
\(S_{ab}=\sum_{l=0}^{k-1}v_a(l)w_b(l)\) and then
\[
 C_{ij}=\sum_b \left(\sum_a u_a(i)S_{ab}\right)z_b(j).
\]
This factorization differs from direct matrix multiplication, and the
code retains exact signed Gaussian integer arithmetic until each
serialization. It checks primality by trial division. No floating-point
arithmetic is used.

| Cap | m=n | k | Prime | Each A,B bytes | C bytes |
|---|---:|---:|---:|---:|---:|
| 2 | 81 | 9 | 2147483629 | 5832 | 52488 |
| 5 | 1296 | 36 | 2147483647 | 373248 | 13436928 |

All serialized entries are two little-endian unsigned 32-bit integers,
real then imaginary, each reduced to its canonical nonnegative residue
modulo the stated prime. Entries are in ordinary row-major order.
A and B are hashed row by row. C is written once to a new private output
directory and hashed, along with separate byte-count checks. The JSON
manifest retains parameters, all four exact Gaussian integer S pairs
and their canonical residues, and the SHA-256 hashes and byte counts
of A, B and C. The comparison requires equality of all six binary
digests and corresponding metadata. For A and B only their exact digests
are needed, so the input binary files are not retained separately.
The test is synthetic and validates modular multiplication arithmetic
and layout under larger dimensions. It makes no claim about physical
Wilson contractions, Fourier-spin tails, or GPU throughput.

Freeze this source before any execution or access to primary output.
Use a single nice-19 CPU with a 180-second timeout and a 256 MiB
address-space cap. Preserve output binaries, stdout manifest and stderr
privately before comparison. No GPU or new physical simulation is needed.
