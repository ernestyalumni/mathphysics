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
