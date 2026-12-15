# YM-R508. Flat finite spectral enclosure

Extend the calculation in the R508 result at 74cf0bb5.
Treat only the identity fine reference and its pure-gauge conjugates
on the two fixed shapes \(4^4\) and \(4\times6\times4\times4\).
At these references the Wilson Hessian on free link logarithms is
three identical color copies of \(D_0=C_f^*C_f\), with the positive
oriented cubical curl \(C_f\). Prescribed and forest links have zero
perturbation. Use the same first-parity forest as the main design.

## Local path count and a coercivity floor

For every free positive link based at parity \(p\) in the coarse cell
rooted at zero, compare two monotone paths. The first takes the
descending sequence of the set bits of \(p\), followed by the link
direction \(\mu\). For an internal edge, the second is the descending
sequence for the terminal parity. For a crossing edge it is
\(\mu,\mu\), followed by the descending sequence for all other bits
of \(p\). The first path uses the forest and the given free link.
The second uses the forest and, in the crossing case, the prescribed
straight two-link step.

Transform the first direction list into the second by moving the
first available matching step left into each successive destination.
For each adjacent swap record the intervening elementary face,
anchored after the common prefix, with its orientation sign.
Check the complete signed path incidence identity over integer
coordinate links before dropping the fixed links. Let \(m_e\) be the
number of face occurrences for free type \(e\). For each fine face
orbit under translation by an even vector, add \(m_e\) for every
occurrence assigned to that orbit. Let \(W_{\max}\) be the maximum
of these weights. Cauchy–Schwarz for the scalar or vector link
value gives
\[
 \sum_{e\ {\rm free}} |v_e|^2 \le W_{\max}\sum_p |(C_fv)_p|^2.
\]
Each coarse translation of an occurrence slot is unique for a
fixed face in its orbit, including periodic seams. Thus the same
count is a flat unit-background floor on any even shape with all
extents at least four. The crude bound \(W_{\max}\le45\cdot6^2=1620\)
uses 45 free types per cell and at most six swaps per type.
The calculation will report the exact occurrence weights and the
sharper \(1/W_{\max}\).

## Exact finite spectral bounds

Use translation by two fine sites to reduce the scalar curl
Gram to 45-by-45 Hermitian character blocks. Assemble the 96 oriented
fine face rows whose anchoring coordinates have entries zero or one.
For a free link of type \(t\) in cell \(a\), insert its signed incidence
times the coarse character \(\chi(a)\) in column \(t\). Take the
Hermitian Gram of these rows. There are 16 characters on \(4^4\) and
24 on \(4\times6\times4\times4\). Handle the order-three character in
the ring \(\mathbb Z[\zeta]\) with \(\zeta^2=-1-\zeta\).
Every Gram has trace \(270\) and real diagonal six.

For each finite shape, bisect the minimum across the character
blocks using dyadic thresholds with denominator \(2^{16}\).
For a tested threshold \(j/2^{16}\), run exact fraction-free Hermitian
elimination on \(2^{16}D_k-jI\) and test positivity of all successive
leading principal pivots. Each such pivot is an exact integer.
A nonpositive pivot at any block supplies the inclusive upper side.
Initialize with the proven path floor rounded down by one unit
and diagonal Rayleigh upper bound \(6\). Verify the chosen
endpoints independently of the stopping rule.

For an independent upper check, reconstruct a rational complex
witness from the first failing leading principal submatrix at the
final upper endpoint. Solve the preceding positive leading block
against the final column with ordinary elimination over
\(\mathbb Q[\zeta]\), set the last coordinate to one, and pad with
zeros. Extend this witness to the full torus with its character
and use direct real-space signed fine face curls to compute its
exact Rayleigh quotient. Require that quotient to be at most the
upper endpoint and at least the lower endpoint. The imaginary
coordinate of the norm and of the Rayleigh quotient is exactly
zero. Require exact agreement with the block Rayleigh quotient.
At both final endpoints also check the limiting block with ordinary
rational Hermitian elimination. Complex test vectors also give
upper bounds for the real scalar operator because the squared norms
are the sums of their real and imaginary contributions.

## Registered decisions

- Each of the 45 local path identities holds exactly. The largest
  swap count is at most six and \(1\le W_{\max}\le1620\).
- Every character matrix has positive spectrum, trace 270 and
  diagonal six, and has the predicted exact lattice conjugacy
  between conjugate characters.
- Both minimum intervals have width exactly \(2^{-16}\), have
  strictly positive lower endpoints, and the direct real-space
  rational witness falls within the enclosure.
- Print the path counts, SHA-256 of each exact matrix in row order,
  each shape's character count, exact lower
  and upper endpoints, failing character and pivot index, and
  exact full-lattice witness Rayleigh quotient. Preserve failed
  checks distinctly from the result.

This is an enclosure for two flat finite regulators. The path
argument supplies a separate uniform flat floor. The two finite
minima do not control all sizes or the difference between the
covariant and flat Hessians for nonflat backgrounds. Determining a
global curvature threshold also needs the volume-uniform comparison
and the local curvature-velocity error estimates of R507.
Freeze the design and source before running on one niced desktop CPU.
