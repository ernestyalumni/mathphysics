# YM-SEED71qvzxov. When even exponentially many block exchanges give the two-pattern test

## Result

Use SEED71qvzxot (OT) and SEED71qvzxou (OU) with \(t=\beta,\ \log m\asymp t\) and even m. Use the original raw links, \(V=(2m)^3,\ N=3V,\ H=e^{-K_m},\ \zeta=1-H\). Partition each spatial circle into at least six intervals with lengths at least l. Give all outgoing positive links of vertices in one Cartesian block the same exchange flag. Allow **all** assignments of these block flags in the two-seam test, or any complement-closed subcollection containing the two uniform assignments.

For any fixed \(\delta>0\), if
\[
                l^2\ge(1/3+\delta)\frac{\log m}{\log t},             \tag{1}
\]
the integrated odd speed of OT differs from \(\sqrt{\zeta/2}\) by \(o(1)\). More precisely, after rescaling field by \(y=Nx\), the odd speed differs in \(L^1(-\infty,0]\) by \(o(1)\) from
\[
       \sqrt{\zeta/2}\,
       \frac{(1+H)e^y(1+e^y)}{(1+e^{2y}+2He^y)^{3/2}}.               \tag{2}
\]
There can be \(2^{\Theta(V/l^3)}\) patterns. The estimate is relative for \(\zeta\) bounded away from zero, in particular on any subsequence failing the proposed physical threshold by a fixed amount. With \(l^2\log t\gg mt\) it is relative without this restriction. The profile (2) still depends on the unknown physical purity. This is a limitation on using these blocks to get an independent estimate from small intermediate terms.

**Conjectured** paper argument under the program convention. The PI's two-pattern subtraction gives §1. **Source-claims** for OT, OU including §§3 and 7, and their conventions. The connected-wall count below uses only a finite graph argument. Condition (1) is sufficient. It is not claimed necessary.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only ff989018a "$N" | grep -E 'SEED71qvzx(o[t-u]-)'
~~~

## 1. Subtracting two patterns

Scale every \(A_J\) of OT by \(1/\|L\|_2\) in this section. For \(x\le0\), write the tested vector as \(A=B+E\), where
\[
 B=A_\varnothing+e^{Nx}\mathsf S A_\varnothing,\qquad
 E=\sum_{J\text{ intermediate}} e^{|J|x}A_J .
\]
Let U and W be the sums over intermediate patterns of \(\|A_J\|_2\) and \(\|\Pi_- A_J\|_2\), respectively. Both \(\sup\|E\|_2\) and \(\int\|E'\|_2\) are at most U. The corresponding odd bounds are W because each exponential increases from zero to one. Both norms of A and B are at least one by positive Gram entries. Also \(\int\|B'\|_2=1\) and \(\sup\|\Pi_- B\|_2,\int\|\Pi_- B'\|_2\le\sqrt{\zeta/2}\).

For \(U\le1\), the difference between derivatives of the normalized odd components has integrated norm
\[
                       O(W+\sqrt\zeta\, U).                        \tag{3}
\]
Indeed the inverse norms differ by at most U. The integrated absolute difference of their derivatives is \(O(U)\) since the gradient of \(u\mapsto\|u\|^{-1}\) has norm at most one and bounded derivative on the segments from B to A, of norms at least one by Gram positivity. Apply the product rule to the odd components and their inverse norms. Thus (3) also bounds the \(L^1\) difference of speeds in either x or y.

For B the normalized odd component is
\((1-e^y)\Pi_- A_\varnothing/\sqrt{1+e^{2y}+2He^y}\).
Its speed is (2), with integral \(\sqrt{\zeta/2}\). This already proves a relative result for any family of at most \(m^{1-\eta}\) intermediate patterns, \(\eta>0\), with at least \((2/3+\delta)\log m/\log t\) disjoint mixed witnesses each. Indeed OT (4) gives \(U=o(1)\), and OU (8) with its uniform floor gives \(W=o(\sqrt\zeta)\). The next sections address much larger families.

## 2. Coarse disagreements force fine mixed witnesses

Suppose a coarse bond in the positive i direction goes from a block of one flag to a block of the other. In the first i-plane of the latter block keep a rectangle of \(l-2\) consecutive internal positions in each transverse direction, excluding both ends. Take a spanning tree of that rectangle. For each of its transverse edges take the plaquette between it and its translate back one step in i. The three other links have tails in the predecessor block. The two transitions are exactly the endpoints of the tree edge.

Process edges from the root outwards, so each has at least one fresh transition. For distinct entering axes of the same block the transition rectangles are disjoint since the other coordinates exclude the first positions. Different receiving blocks have disjoint vertices. This works across the periodic boundary and for unequal block sizes. Thus k disagreeing bonds give \(r=k a\) ordered witnesses, where \(a=(l-2)^2-1\).

In OT (4) disjointness can be replaced by this ordered property exactly as in OU §6. Use the original price tilt on the two marked slices and the reciprocal after partial exchange. Gauge variables at nontransitions cancel in the switched face. Integrating one fresh variable per marked face in reverse order thus gives one Haar integral per witness per slice. The original faces are distinct, which suffices for their simultaneous price bound. Consequently the intermediate norm of any pattern in this class is at most \(q^{ka}\), with \(q=Ct^{-3/2}\).

## 3. Counting walls

Let M be the number of blocks. Join two coarse disagreement bonds if they lie in a common elementary coarse plaquette. Every plaquette contains an even number of disagreements. Each component of the disagreement set has at least six bonds. In fact a bond must have another disagreeing bond on each of its four incident plaquettes, giving four distinct neighbors. If the component has just five bonds, all pairs must be neighbors by the same argument at every bond. But the two bonds chosen on opposite plaquettes in one transverse direction cannot lie in a common face. Two parallel copies on opposite sides are two spacings apart, and a transverse bond on either side has a disjoint unit interval from the opposite one apart from a possible endpoint. A parallel copy on one side and a transverse bond on the other are not edges of one square either. The side bound excludes short periodic identifications.

At a given root there are at most \(C^j\) connected sets of j bonds by the bounded degree and a tree tour. The disagreement set determines the flags up to global complement by connectivity of the coarse graph. Dropping compatibility constraints and summing unordered nonempty collections gives
\[
 U\le 2\left[\exp\left(3M\sum_{j\ge6} C^j q^{ja}\right)-1\right]
   \le 2\left[\exp(C' M q^{6a})-1\right].                            \tag{4}
\]
Now \(\log M\le3\log m+O(1)\) and \(6a\log q=-(9-o(1))l^2\log t\). This proves \(U=o(1)\) under (1). Since \(W\le U\), (3) proves the asserted absolute result. If \(\zeta\ge m^{-\alpha}\) for fixed \(\alpha\ge0\), replacing \(1/3+\delta\) by \(1/3+\alpha/18+\delta\) in (1) gives relative error \(o(\sqrt\zeta)\). Under \(l^2\log t\gg mt\) the same follows from the elementary floor in OU §3.

In particular the profile is localized at \(x=O(1/N)\) in the sense that its integrated mass below \(-b/N\) is \(O(e^{-b})+o(1)\) for \(b\ge0\). The absolute response length outside the OT initial cutoff is therefore also \(\sqrt{\zeta/2}+o(1)\) under (1). No implication from small intermediate norm sum to small physical excitation follows. The information at the two uniform patterns is still required.

## 4. Unequal sides, including one-link transverse widths

Here is a stronger version prompted by the PI's anisotropic wall test. Let the coarse circles have \(L_i\ge2\) vertices each. Keep both positive bonds of a two-site circle distinct. Suppose the interval lengths on axis i are between \(l_i\ge1\) and \(C_0 l_i\) with \(C_0\) fixed. Set
\[
 A_i=l_jl_k,\qquad a_i=l_jl_k-(l_j+l_k)/2,\qquad
                      \{i,j,k\}=\{1,2,3\}.
\]
Then the same **absolute** profile result holds under
\[
              \sum_i a_i\ge (1+\delta)\log m/\log t .                \tag{5}
\]
No coarse period has to tend to infinity. This includes \(1\times1\times l\) rods when \(l-1\) obeys (5). In the other direction, for cubes of volume comparable to \(\log m\), the left side is only \(O((\log m)^{2/3})\), below this sufficient threshold asymptotically. The comparison is about the choice of exchange flags. It says nothing adverse about the thermal accuracy of OS on those cubes.

First count witnesses, writing \(b_i\) for the number of disagreeing coarse bonds in direction i. In each receiving block use the union of its first transverse planes at all disagreeing incoming coarse bonds. Use the full open planes, including edges. When nonempty the union is connected since the planes intersect. Take a spanning tree of the union of their in-plane edge graphs. Every tree edge lies in an incoming plane and supplies a mixed plaquette with exactly those two transition vertices by the construction of §2. If several planes apply, choose any one. Distinct tree edges give distinct plaquettes because the transition pairs distinguish the edges. Tree ordering provides one fresh transition each time.

For actual block sizes \(s_1,s_2,s_3\), the number of vertices in the union less one is at least the sum of \(s_js_k-(s_j+s_k)/2\) over the incoming axes. For one plane use \((s_j+s_k)/2\ge1\), for two subtract their common line of \(s_k\) vertices and use \((s_i+s_j)/2\ge1\), and for three there is equality by inclusion-exclusion. Each summand is increasing in its side lengths. This supplies at least \(\sum_i a_i b_i\) witnesses.

There is an independent crude lower bound \(c\sum_i A_i b_i\). Every fine bond crossing a disagreeing interface has different flags at its two endpoints, referring to the flags of the positive outgoing links. Use the plaquette based at the negative endpoint in the bond direction and any positive transverse direction. Its two transverse edges already differ. The number of times a face is used and the number of faces meeting one of its vertices are bounded by absolute constants. Greedy disjoint selection proves the lower bound. Taking the larger of the two constructions permits the weight
\[
                d_i=(1-\epsilon)a_i+\epsilon c A_i
\]
for fixed \(0<\epsilon<1\). Thus every pattern has norm at most \(q^{\sum_i d_i b_i}\). Choose \(\epsilon\) sufficiently small that (5) implies
\(\sum d_i\ge(1+\delta/2)\log m/\log t\).
In particular all \(d_i\ge\epsilon c>0\), even if two directions have width one.

## 5. Exact decomposition of wrapping components

Each connected disagreement component separately has an even number of bonds on every coarse plaquette because all marked bonds there belong to one component. Let I be its nonempty set of active directions. Missing direction j forces the indicator of each active i-bond to be constant under translation by one j-step, by this evenness on \((i,j)\)-plaquettes. Thus the component is the repetition of a single connected pattern on the I torus, with multiplicity \(M_{I^c}\), where \(M_B=\prod_{i\in B}L_i\). For connectivity, adjacent marked bonds project to adjacent or identical bonds. The full set is recovered from the projection by taking all copies.

If \(|I|\ge2\), each active direction occurs at least twice in the reduced pattern. Parallel lines have the same parity of marked i-bonds by summing the plaquette relation along the line. One marked bond would force at least one on every line, and there are at least two lines. When \(|I|=1\), the projection consists of a single bond since no two distinct bonds in this one-dimensional reduction are adjacent by a plaquette.

Write W for the total weight of possible individual components, with the weights \(q^{d_i}\) per bond. Since \(q\to0\), connected-set counting **on the reduced torus** gives
\[
 W\le C\sum_{|I|\ge2} M_I q^{2M_{I^c}\sum_{i\in I}d_i}
             +\sum_i L_i q^{M_{\{i\}^c}d_i}.                         \tag{6}
\]
For reduced size j the first sum pays a factor \(C^j\) for counting and gains at least
\(q^{M_{I^c}(\min d_i)(j-2|I|)}\) after the displayed power. This is a summable geometric sequence. Dropping compatibility gives \(U\le2(e^W-1)\) by the argument for (4).

For the full active set, (5) makes the first contribution \(o(1)\) since \(M_I\le V\). In every proper subset some j is missing. For any active i,
\(M_{I^c}d_i\ge L_j\epsilon c\, l_j\ge c' m\)
by comparability within axis j. All the terms for proper subsets thus decay at least exponentially in \(m\log t\), including noncontractible walls. This proves (5)'s conclusion by (3). Without within-axis comparability the explicit criterion \(W=o(1)\) from (6) still works.

One can also keep the parity constraint suggested by the PI. Let \(\gamma_i\) be the common i-line parity of a component, and \(W_\gamma\) the sum of its possible weights at fixed \(\gamma\in\mathbb F_2^3\). In (6) a direction with \(\gamma_i=1\) needs at least \(M_I/L_i\) reduced bonds. To use that improvement in connected-set counting, retain the factor \(C^j\) at the new minimum size j as well. The total parity is zero for actual flags since their differences telescope on each line. Put \(W_*=W-W_0\). Allowing arbitrary multisets of components with zero total parity gives
\[
 U\le2\left[\tfrac18\sum_\chi
          \exp\left(\sum_\gamma\chi(\gamma)W_\gamma\right)-1\right]
    \le 2\left[e^{W_0}(1+e^{W_*}W_*^2/2)-1\right],
\]
where the sum is over the eight characters. This follows by expanding in ordered tuples with factorial denominators. Each admissible set of distinct components appears with full weight. A single nonzero parity cannot occur alone.

## 6. Removing within-axis comparability

In fact (5) needs only lower bounds \(l_i\), as follows from retaining the local crude packing price in §4. Give a disagreeing i-bond with actual transverse lengths \(s_j,s_k\) weight exponent \((1-\epsilon)a_i+\epsilon c s_j s_k\). This is allowed by exactly the same maximum of the two witness counts. For the full active set keep the lower bounds \(d_i\) unchanged. For each reduced bond in a proper active subset, choose a missing j. Over its repetitions in j alone the transverse area sums to
\((\sum s_j)s_k=2m s_k\ge2m\).
Thus reduced size b costs at most \(q^{2\epsilon c m b}\) in each such subset even when the intervals within an axis have arbitrarily different lengths. Summing the connected counts as before proves the same conclusion. This improvement uses periodic repetition of the entire component, including its indicator on every translated bond.

## 7. A local area criterion for rare thin blocks

In (5) taking minima can charge every block for a few thin intervals. The following refinement of the PI's local inside-block test avoids both minimum side and minimum coarse period conditions, apart from \(L_i\ge2\). Use actual lengths \(s_i(x_i)\) and fix \(0<\epsilon<1\). At a coarse site x define
\[
 d_i(x)=(1-\epsilon)[s_j s_k-(s_j+s_k)/2]+\epsilon c s_j s_k,\qquad
 E_x=2\sum_i d_i(x).
\]
The price \(d_i(x)\) does not depend on \(x_i\), so is the same at both ends of an i-bond. The local tree and packing arguments give this full weight, with a uniform floor \(d_*=\epsilon c>0\). For an absolute constant in q and a constant \(C_\epsilon\) depending on the fixed packing choice, the component sum satisfies
\[
      W\le C\sum_x (C_\epsilon q)^{E_x}
                         + C M(C_\epsilon q)^{2\epsilon c m}.         \tag{7}
\]
Here W uses the local prices. The first sum tending to zero suffices for absolute degeneracy even in highly inhomogeneous subdivisions.

To prove (7), fix one connected component with b bonds and energy E, the sum of its local prices. If for some i every i-level contains a marked transverse bond of this component, those bonds contribute at least \(\epsilon c \sum s_i=2\epsilon c m\). Otherwise choose one plane perpendicular to each axis on which no transverse bonds of the component are marked. Its indicator is a closed binary cochain by §5. Every line parity vanishes by testing a line in one of the other clean planes. Hence this cochain is a difference of vertex bits. Indeed integrate along paths from a root, using plaquette parity for adjacent coordinate swaps, cancellation of inverse steps and zero periods for the winding steps. The three planes have constant bits and intersect. Choose their common bit zero.

At any site x with bit one, the lines in the three axial directions each reach a zero. Both exits on each line give distinct bonds even on a two-site circle. Thus \(E\ge E_x\). Furthermore some marked bond has base within distance \(b+1\) of x. Follow the positive first direction until reaching zero. At each preceding one-site along that run, the line in the second direction reaches the second clean plane, forcing a transverse marked bond on that first-coordinate level. The levels are distinct, so the run has length at most b.

In the first case there are at most \(M C_1^b\) possible components. In the second, for fixed x, there are at most \(C_1^b\), absorbing the polynomial number of possible root positions in the distance bound into the exponential. Since \(E\ge d_* b\), one has
\(C_1^b q^E\le 2^{-b}(C_\epsilon q)^E\)
for \(C_\epsilon=(2C_1)^{1/d_*}\). Sum over b and over the possible x in the second case. This proves (7) without an exponent loss on \(E_x\). For example a bounded number of unit intervals in each direction can coexist with all remaining intervals of length at least \((\log m)^2\). The bounded number of all-unit blocks has positive \(E_x\), and every other term has \(E_x\gtrsim_\epsilon(\log m)^2\), so (7) tends to zero.

## 8. A simultaneous price for unit interfaces

In fact §7 admits the parameter-free prices
\[
       \bar d_i(x)=\max\{s_j s_k-(s_j+s_k)/2,\ 1/4\},\qquad
       \bar E_x=2\sum_i\bar d_i(x).
\]
They preserve the full plane-tree estimate. They also obey \(\bar d_i\ge s_j s_k/4\), since \(1/s_j+1/s_k\le3/2\) unless both lengths are one. Thus for an absolute C the component sum with these prices satisfies
\[
             W\le C\sum_x(Cq)^{\bar E_x}+CM(Cq)^{m/2}.                \tag{8}
\]
Only the simultaneous witness count needs proof. The proof of (7) then applies with floor \(1/4\) and with \(m/2\) in its first case.

For flags defined on sites, the two outgoing links from the base of every spatial plaquette have the same flag. Thus every mixed face has exactly two transitions. Form a graph on fine sites, representing a mixed face by an edge between its two transition sites. Any forest of such edges gives ordered fresh witnesses by traversing from roots, even if the plaquettes share nontransition sites.

Contract the disjoint trees of §4, retaining a single vertex also for a one-site union. Call an incoming disagreeing i-bond a singleton if \(s_j=s_k=1\). The tree in a given receiving block already pays the whole sum of the plane prices \(s_j s_k-(s_j+s_k)/2\) there. Each singleton contributes zero to that sum.

For each singleton let v be the site of its plane and put \(u=v-e_i\). Take j to be the cyclic successor of i in the order \(1,2,3,1\). On the plaquette based at u in axes i and j, the flags at u and v differ. Its transitions are v and either \(v+e_j\) or \(u+e_j\), according to the flag at \(u+e_j\). The second vertex lies outside the receiving block. Relative to that block its coarse coordinates differ on exactly \(\{j\}\) or \(\{i,j\}\), since the j-width is one and \(L_i,L_j\ge2\). These possible supports for distinct i are disjoint as families of sets. Hence if a block has r singleton inputs, its contracted vertex has at least r distinct neighbors even on two-site circles. No contraction joined different blocks.

In the remaining graph of these singleton edges take a spanning tree in each component. In a component of k vertices distribute its \(k-1\) tree edges evenly as a count over vertices. A receiving vertex with r singleton inputs gets
\((k-1)/k\ge r/(1+r)\ge r/4\), since \(r\le3\). Thus the additional forest pays at least one quarter per singleton. Lifting it and restoring the original trees still gives a forest, so all these counts apply in one ordered exposure. This proves (8). In particular the test tolerates \(o(t^{9/4})\) all-unit blocks if the sum over the other blocks tends to zero, since each all-unit block has \(\bar E_x=3/2\). The conclusion remains the two-pattern profile in §1, with its unknown H.
