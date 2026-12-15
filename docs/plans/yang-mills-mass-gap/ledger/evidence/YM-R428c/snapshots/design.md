# YM-R428c K5c6a. Registered SU(2) snapshot contractions

Use the open spatial cube of K5c1 at `8745f2a9`, continuous
time, \(H(c)=K-cS/2\), with the nonorthogonal rational state
basis and diagonal metric R there. This is an exact finite
input calculation for eigenvector continuation, in the
sense of [Frame et al.](https://arxiv.org/abs/1711.07090).
The test uses already available approximate columns of the
Schur solve in K5c3 `05e2d48e`. It does not train on the
all-spin level endpoints. In particular an out-of-sample
test will be possible by omitting all columns at a target c.
The heat comparisons, training choices, decision thresholds
and predictions require a separate registration before
any such evaluation.

## Trial columns and symmetries

Take the rows of `levels/expanded.txt` with digest in
`levels/results.sha256`, reconstructed as documented in
K5c3. Use three independent cuts \(d=12,16,20\) on total
twice-spin, all 19 positive couplings \(c=a/b\) in that
order, preceded by \(c=0\). Within a coupling use tags
G,A,E,T indexed 0,1,2,3. Column index is four times the
coupling index plus the tag index, both starting at zero.
For a tag let \(w\) denote the six-face vector with
coordinates

- G and A use \((1,1,1,1,1,1)\),
- E uses \((1,1,-1,-1,0,0)\),
- T uses \((1,-1,0,0,0,0)\).

Write \(e_0\) for the vacuum word. For positive c the input
row gives \(z=t/10^{14}\) and \(Y=y/10^{18}\), supported
on the ordered Q words of degree at most d. Write \(U=10^{18}\)
and \(Z=10^{14}\). Form these scaled integer columns X,
with their positive divisors r, so X/r is the physical trial.

| Tag | X | r |
|---|---|---|
| G | \(3aZU e_0-bt(Uw-y)\) | \(3aZU\) |
| A | \(bt(Uw-y)-3aZU e_0\) | \(btU\) |
| E | \((2-I_\rho-I_\rho^2)(Uw-y)\) | \(3U\) |
| T | \(Uw-y\) | \(U\) |

Here \(I_\rho\) is the cyclic permutation of the three
coordinate axes (move labels with their edges). At c=0 use
\(X=e_0\) for G, \(X=w\) otherwise, all r one. The pole
sign comes from the scalar equation
\(-3c-z\langle e_0,V\rangle=0\) when the face component
of V is w. G has been rescaled to unit vacuum component.
This removes the singular behavior at zero.

A signed stabilizer of a face seed is insufficient by itself
to certify the E doublet. Remove the cyclic invariant part,
including any sign representation caused by rounding.
Check signed covariance on generators and \(1+I_\rho+I_\rho^2=0\)
on the resulting E vector. For T the first-axis flip negates
the vector, other flips and the exchange of axes two and
three preserve it. The three moved T vectors have different
flip characters. G,A are invariant. Require the graph
matrices and metric to commute with the three flips, a cyclic
permutation and the exchange of the first two axes. With
these checks, all columns act in copies of the intended
irreducibles and all cap projections are equivariant.

## Arithmetic task

For every d and every link twice-spin cap \(J=1,\ldots,5\),
project both columns onto words of maximum label at most J.
The local dimensions are 5, 14, 30, 55 and 91. Use upper
triangular pairs \(i\le j\) from the same block, with blocks
GA, E, T. There are \(820+210+210=1240\) triples per
cut and cap. With \(D=420^4,\ R_0=(10!(6!)^3)^8\) as in
K5c4a, the CPU integers are
\[
     R_0 X_i^* R X_j,\quad R_0 X_i^* R K X_j,\quad
                      D R_0 X_i^* R S X_j.
\]
Use zero overlap on projected-away states, including
outgoing transitions. Output each as

    d J i j Gram K S

in lexicographic order, decimal integers without header.
A separate Python reader is to reconstruct all columns
directly from the K5c3 inputs and do the exact CPU sums.
An independently written modular implementation will prepare
the integers in signed 256-bit words for the two RTX GPUs.
The GPUs compute the three forms, including metric and
diagonal K, in the prime fields. The representation of X
and any divisor r must be checked against the given definitions
before use. CPU and modular routes must be independent
of one another after the input K5c3 rows.

For the GPU rows prepend the prime, use the same scaled
integer convention as CPU and use prime as outer index.
Take the first 36 primes at or above 1000000007 in order,
verified by trial division. Start with only the first
prime on both GPUs. Require the two pilots to match each
other and the integer CPU result modulo this prime before
any expansion. Preserve any discrepancy and pin source
corrections before replays. On success use all primes on
both devices, require bytewise agreement and require a
centered Chinese remainder reconstruction to agree with
each of the 55,800 independent integers.

For an overflow check use \(B=\max|X_i(w)|\), verify
\(B<2^{255}\), and require
\[
    2\cdot96 D R_0 \cdot 30388\cdot 7^{12} B^2
       <\prod p .
\]
Indeed K is at most 96 on this graph, multiplication by
S costs at most 12, and every metric is at most \(7^{12}\).
Check individual metric and S denominators divide the
declared clearing factors. Use modular reduction before
unbounded products or accumulations.

## Predictions and negative controls

1. Both device pilots and the full reconstruction will
   match the independent CPU integers. At the seed the
   diagonal Gram values after unscaling will be 1,6,4,2,
   kinetic values 0,36,24,12, and the vacuum to A entry
   of S will equal six.
2. Every singularity-free input sign, signed symmetry,
   graph generator and cyclic E check above will pass.
   The E projection might change integer entries. No
   prediction of its effect on the last rounding digits.
3. For each cut d all three forms will saturate at
   \(J=d/4\). The final increase from J four to five
   will change at least one triple at d twenty.
4. In the full cut at \(c=2\) detect a nonzero G to A
   overlap or Hamiltonian cross term prior to generalized
   diagonalization, a nonzero change after replacing the
   metric with the identity on an interacting vector and
   a wrong sign if the A vacuum pole is reversed. For
   the last test use the inner product with the zero-node G.
   As a further control, detect that the E sign vector of
   the permutation group obeys the signed stabilizer test
   but fails the cyclic-sum test, even at the abstract
   representation level.

The numerical quality of the trial subspace is a different
question from arithmetic equality. No mass gap estimate
or optimal dimension is inferred at this stage. Register
fresh ym-mon claims before launches and release on exit.
Use an ARM64 CPU for the independent sums if available and
one helper per RTX, with existing laptop scratch only.
No job needs more than 2 GiB of device memory.
