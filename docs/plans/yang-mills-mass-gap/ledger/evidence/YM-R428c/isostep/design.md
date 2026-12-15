# R428c L1. An isotropic Wilson step on the six faces of an open spatial cube

## Model and questions

Use the same physical open graph as K5c1 at `8745f2a9`
with degree n equal to the sum of link labels (twice-spin).
Use **equal spatial and temporal Wilson beta**. Let S sum
the six spatial fundamental traces, \(A=S/12,\ \tau=6\beta\),
and D be diagonal with a multiplier \(I_{j+1}(\beta)/I_1(\beta)\)
at each link of label j. Work with
\[
   T=\sqrt D\,e^{\tau(A-I)}\sqrt D .
\]
This scalar shift makes the middle factor contractive.
Its nonzero eigenvalues are the physical symmetric Wilson
transfer eigenvalues up to a common factor. There are no
windings on this spatial graph.

**L1a** computes reusable finite powers and the amplitudes
reaching the outer two shells. **L1b** will bound the
resulting ordered gap for the uncut transfer. This is neither
the continuous-time rotor study K5c nor the periodic lattice
of C3. The larger couplings are intended to test loss of
certification, not to support continuum extrapolation.

## L1a fixed arithmetic

Use the K5c1 degree-24 graph with its original row order.
Let P denote this graph and \(A_R=PAP\). It is a real
symmetric contraction in orthonormal coordinates. The
physical signed S in the graph file is in rational
coordinates. For each directed nonzero entry compute
\[
 C_{ij}=\operatorname{sgn}S_{ij}
          \left\lfloor 2^{60}\sqrt{S_{ij}S_{ji}}/12\right\rfloor .
\]
Check rational reverses, signs, exact squares around
each floor and the input digest. Use all 48 permutations
from the geometry of K5c2 `orbit.py`. Require signed
matrix invariance under the three bit flips and two
adjacent axis transpositions, checked on every edge. If
this fails stop and register any change to the compression.
Verify each generator on the original signed rational
graph, not only on this rounding. Group the states
by orbit, ordered by least original index.

External columns have \(n\le20\), in increasing order
of the smallest original index in the orbit. Output rows
within this external set use increasing original index.
The boundary consists of the two remaining shells 22
and 24. Sort its orbits in increasing order of their
least member. Put \(Q=2^{60}\) and
\[
  r(t)=\operatorname{sgn}(t)
           \left\lfloor (|t|+Q/2)/Q\right\rfloor .
\]
For each chosen column b use the following signed integer
vectors on all 30,388 labels,
\[
 v_0=Qe_b,\qquad (v_{k+1})_i=r\left(\sum_j C_{ij}(v_k)_j\right),
                \qquad 0\le k<80 .
\]
Round once per row. Save for each \(0\le k\le80\)
the two nonnegative integers
\[
 F_k=\sum_{i\text{ on boundary}}(v_k)_i^2,\qquad
 O_k=\sum_{h\text{ boundary orbit}}\frac{48}{|h|}
                  \left(\sum_{i\in h}|(v_k)_i|\right)^2 .        \tag{1}
\]
The second is at most \(48 F_k\). An absolute column sum
inside a single orbit uses fewer than \(8Q\) by Cauchy
and the contraction bound. It fits in an unsigned word.

Construct the following ten cases in order,
\[
      \beta=0.5,1,1.5,2,2.25,2.3898,2.5,2.75,3,4 .
\]
Let \(U=\sum_{l=0}^{200}\tau^l/l!
              +(\tau^{201}/201!)/(1-\tau/202)\).
Use the integers \(w_k=\lfloor Q(\tau^k/k!)/U\rfloor\).
Require these weights to be nonnegative with sum at most Q,
and each \(w_k\le Q e^{-\tau}\tau^k/k!< w_k+2\),
using the terminating series as a lower bound for the
exponential. Save the unweighted spatial matrix columns
\[
             z_\beta=\sum_{k=0}^{80}r(w_k v_k)
\]
on every external output row. The temporal D is not yet
applied. D and its tails will be handled separately.

## Replay format and decision

All integer words below are little-endian. Input has
eight unsigned 32-bit sizes in order n (graph), m (moves),
g (external column orbits), a (external rows), h (boundary
orbits), l (boundary rows), K (80), B (10). It then has

- n+1 unsigned 32-bit offsets, m unsigned 32-bit source
  indices and m signed 64-bit entries C for incoming rows,
- g unsigned 32-bit representatives, a unsigned 32-bit
  external row indices, h+1 unsigned 32-bit offsets into
  the l unsigned 32-bit boundary indices that follow,
- B consecutive sets of K+1 signed 64-bit weights w.

Output is a concatenation in representative order. For
each column, first emit K+1 pairs of unsigned 128-bit
integers F,O. Next emit B arrays of a signed 64-bit
entries, in beta then row order. There is no header.
Allow a pilot taking the first three columns, with exact
prefix comparison to the final data. The full calculation
must cover every representative.

Predict identical output on both RTX devices using
signed products and two-limb accumulators. Require a
separate direct CPU implementation with native signed
128-bit products to match all columns, using one low
priority core per participating host. Review that reader
before use. First compare the pilot, then run the full
case after fresh coordination. Use the mounted scratch
on both Linux hosts. Keep raw tables on Expansion and
commit the input recipes and digests.

Controls include zeros when \(n_b+4k<22\), the
\(O_k\le48F_k\) bound, at least one strict nonzero
improvement in (1), and agreement under the generators
before rounding. Expect a strictly nonzero escape
amplitude for every representative somewhere in the
80 powers except possibly special symmetry zeros.
Check the low matrix under all stabilizers exactly
and record the maximum fixed-point asymmetry between
representative pairs. The latter need not vanish
because of intermediate rounding. Require it below
twice the norm error proved in L1b.

## L1b target and error split

For each beta and each degree \(d=8,10,12,14,16,18,20\),
also test independent external caps \(J=2,3,4,5\).
The retained D labels satisfy both cuts. Keep the same
intermediate graph for all of them. Use normalized trace
quantities only with their references stated. Bound each
of the following separately.

1. The positive discarded D operator after moving the
   two spatial half weights to the outside. Use the
   largest D on omitted labels in the graph and the
   balanced Bessel bound beyond the degree cutoff.
2. The error in the retained matrix from paths leaving
   the degree-24 graph and returning. Apply the double
   Duhamel identity or the equivalent power expansion.
   Upper-bound the boundary norms using the integer
   squares (1) and the nonnegative orbit comparison.
   Include the exact infinite-series tail with no
   external or intermediate spin substitution.
3. Integer coefficient and propagation rounding in the
   finite spatial matrix.
4. A variational lower bound on the vacuum and excited
   weights and an upper bound on the excited operator.
   First use the Hilbert–Schmidt square, the vacuum
   power vector and the two-dimensional vacuum and
   uniform face space. Preserve an inconclusive sign.

Detailed L1b arithmetic, readers and controls will be
registered before that reduction. No L1b conclusion may
be taken from the L1a data alone. Test for an upper ratio
below 1, then below 1/2, then below 1/4. Predict the first
two passes at least through beta 1.5 with J four or five.
The main question is a certified positive gap at 2.3898.
Predict that the estimates lose a decision at four. Do
not promote a missed bound to a physical transition.
