# N29A independent hand rank polynomial at J=1

The physical electric rank at twice-spin cutoff J=1 on the
3-by-2-by-2 open spatial vertex graph admits a direct
combinatorial count. This is an independent paper control of
the local invariant-tensor tables. No numerical run or gauge
table is used.

At a trivalent vertex the binary fundamental support has local
invariant dimension one for even degree and zero for odd degree.
At a degree-four vertex the dimension is one for degree zero
or two, and two for degree four. The middle plane has four of
these degree-four vertices; the outer planes are trivalent.
Let \(x\) denote the occupied-edge fugacity.

## Total rank

For each even support let k be the number of middle vertices
with all four incident edges occupied. Expand \(2^k\) as a
sum over subsets A of those middle vertices. Fix all edges
incident to A occupied and count the remaining even supports.
For \(a=|A|<4\), the graph of unconstrained edges has one
connected nonisolated component and a isolated middle
vertices. If \(e(A)\) is the number of middle-ring edges
internal to A, exactly \(4a-e(A)\) edges are fixed. Every
isolated middle vertex has even degree in the fixed
support, and the sum of the remaining component's prescribed
parities is even. Hence the unconstrained cycle dimension is
\(9-3a+e(A)\). The counts are

- a=0 gives \(2^9=512\).
- a=1 gives \(4\cdot2^6=256\).
- a=2 gives \(4\cdot2^4+2\cdot2^3=80\), separating adjacent
  and opposite pairs.
- a=3 gives \(4\cdot2^2=16\).
- a=4 leaves two outer rings and four isolated middle
  vertices, with feasible parity on both rings and four
  choices in total.

The rank is their sum, 868.

## Full fugacity polynomial

Let \(u,v\) be the four-bit occupied x-edge sets on the two
slabs. Each has even cardinality, enforced by the outer rings.
For each even boundary pattern w there are exactly two
complementary yz-ring solutions to its vertex parity.
Write their total fugacity as \(A_w(x)\). Classify the patterns
as empty 0, full F, adjacent pair A or opposite pair O. Then

\[
 A_0=1+x^4,\quad A_F=2x^2,\quad A_A=x+x^3,\quad A_O=2x^2 .
\]

The middle ring has boundary pattern \(u\triangle v\).
For each middle ring solution add a factor of two for every
common occupied vertex in \(u\cap v\) whose two incident
middle-ring edges are both occupied. Let the resulting
two-term weighted fugacity be \(B_{u,v}(x)\).
Then the full polynomial equals
\[
 \sum_{\substack{u,v\subseteq C_4\\|u|,|v|\ {\rm even}}}
 x^{|u|+|v|}A_u(x)A_v(x)B_{u,v}(x).
\]
This counts each ordered x-edge pattern once and both ring
solutions in each plane independently.

Set \(t=x^2\). The 64 ordered even pair patterns split into
the following cases. The contribution column includes their
multiplicity.

| Pair type | Number | Contribution |
|---|---:|---|
| 0,0 | 1 | \((1+t^2)^3\) |
| 0,F or reverse | 2 | \(8t^4(1+t^2)\) |
| 0,A or reverse | 8 | \(8t^2(1+t^2)(1+t)^2\) |
| 0,O or reverse | 4 | \(16t^3(1+t^2)\) |
| F,F | 1 | \(4t^6(1+16t^2)\) |
| F,A or reverse | 8 | \(16t^5(1+t)(1+4t)\) |
| F,O or reverse | 4 | \(64t^6\) |
| Equal A | 4 | \(4t^3(1+t)^2(1+4t^2)\) |
| Equal O | 2 | \(8t^4(1+4t^2)\) |
| Complementary A | 4 | \(8t^4(1+t)^2\) |
| Complementary O | 2 | \(16t^5\) |
| A,A sharing one vertex | 8 | \(24t^4(1+t)^2\) |
| A,O or reverse | 16 | \(32t^4(1+t)(1+2t)\) |

For example, with F and A the middle parity boundary is the
complementary adjacent pair. The short ring path between
those endpoints visits neither common occupied vertex, so
its middle coefficient is one. The complementary long path
visits both common vertices in degree two, so its
coefficient is four. This gives \(B=x+4x^3\).
With two adjacent pairs sharing a vertex, their symmetric
difference is an opposite pair. The two equal-length paths
contain the common vertex and omit it, respectively, giving
\(B=3x^2\). With an adjacent and an opposite pair sharing
a vertex, the short path between the adjacent difference
vertices omits the common vertex, and the long path visits
it, giving \(B=x+2x^3\).

Adding the table and returning to x yields
\[
 \boxed{1+11x^4+36x^6+107x^8+244x^{10}+325x^{12}
             +80x^{14}+64x^{16}} .
\]
The coefficient at degree four is the number of elementary
faces, eleven. The maximal degree sixteen also follows
from the eight trivalent outer vertices having degree at
most two and the four middle vertices having degree at
most four in an even support. All degrees are even by
bipartiteness. Substituting x=1 reproduces rank 868.

This is an electric cutoff dimension control. It includes
the genuine two-dimensional invariant spaces at the four
middle vertices; it does not determine the interacting
trace or a spectral gap.
