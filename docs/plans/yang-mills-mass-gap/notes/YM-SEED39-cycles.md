# YM-SEED39. Exact one-sided cycle comparisons on a Wilson cut

## Result

The counts of SEED38 can be bounded from above by the cycle prediction of **one** SU(2) path product per crossing face. Use the path on the side between the two cuts. No midpoint error is required. The paths on the other side give a lower comparison. A different placement of the cuts gives an exact expression for the full raw G of two separated skins in terms of two cycle readings. This identifies raw degrees of freedom with identically zero additional predictive power for that experiment.

Gauge averaging takes place before exposing coordinate counts. Section 4 counts the remaining degrees of freedom, which are still extensive in surface area. Section 5 includes the separate midpoint comparison supplied by the PI.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED4, SEED12 and SEED38–38b. A same-family reader independently derived the crossing graph and the reduction of its inside path products to the tangential boundary graph. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED12-infrared SEED38-marks SEED38b-thinning
do
    git show 59a18341e:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Two sufficient readings at one cut

Use the original periodic four-dimensional Wilson law of SEED38, sides \(4s,8s,8s,8s\), \(s\ge8\). For the cut at \(D_i=[-i,s-1+i]^4,\ 0\le i<s\), split links by positive anchors. Each crossing face has a cyclic interval of inside factors with product a and the remaining outside interval with inverse product b. Orient both paths from the same start to the same end. The unnormalized factor is \(\exp[\beta(a\cdot b-1)]\), and
\[
             L_i=(a_f)_f,\qquad R_i=(b_f)_f
\]
are readings of \(\partial_i,\partial_{i+1}\), respectively. We can use the plaquette convention and orientation of SEED38 throughout.

Let I and O denote all the links of the two regions. Their unnormalized joint law is
\[
   \mu_{\rm in}(dI)\ \mu_{\rm out}(dO)
                \prod_f\exp[\beta(a_f(I)\cdot b_f(O)-1)] .          \tag{1}
\]
Here both side measures keep all their noncrossing factors. The law of O given I depends only on \(L_i\), and the reverse only on \(R_i\). The integer count list \(M_i\) of SEED38 also satisfies the exact Markov ordering
\[
                     I,\ L_i,\ M_i,\ R_i,\ O .                     \tag{2}
\]
Indeed its conditional kernel on a face uses only a and b, and the joint weight including the count splits by SEED38 (2). The count kernel from \(L_i\) alone integrates the other path list under its full posterior from (1). A product of independent redraws of the unknown b variables would generally change it.

### 2. What cycle data mean

Take the graph whose vertices are the path endpoints, one edge per crossing face, retaining parallel edges. A site gauge acts on each path product by left multiplication at its start and inverse right multiplication at its end. Internal vertices cause no further action. For an edge list P transforming this way let \([P]\) be its gauge orbit. Concretely set the edges of a fixed spanning forest to identity by rooting each component, retain the remaining loop holonomies in the root frames, and quotient by common conjugation in each component. One may also keep the rooted holonomies before this last quotient. Using just the traces of separate loops can lose their relative orientations.

In a joint distribution invariant under vertex gauges, the conditional law of P given its orbit is the Haar average on that orbit. This holds after fixing any other data invariant under those same gauges. Indeed average a bounded test over independent site gauges. The resulting function is constant on orbits and has the same integral against every invariant bounded test as the original function. Equivalently, with the root gauge fixed, the tree edges are product Haar given the rooted cycle values. Generate them successively by the independent nonroot gauges. Compact group orbits on these finite products give measurable quotient readings.

For separated crossing graphs and gauge-invariant labels the gauge averages can be done independently on the two sides by disjointness of the vertex sets. This applies on the matched copy at fixed selector, and on the independent candidate copy. In using this observation with (2), restore the raw path list **before** sampling the counts. Their displayed coordinate factors generally break the frame symmetry. No assertion about independent gauges conditional on previously displayed counts is needed.

### 3. Ordered comparisons

Write \(S_j=\partial_j\) and \(G\) for the binary squared posterior sign prediction of SEED12. Replacing either reading by a conditional channel applied separately to it decreases G, since the posterior mean after the channel is the conditional expectation of the original posterior. For a channel on the second reading use two independent copies of the channel on the two candidates. Exact recovery of the joint law by such channels implies equality.

First consider \(0\le i<j\le s\) at separation \(j-i\ge s/2\). We have
\[
                 \boxed{G(S_i;S_j)=G([L_i];[R_{j-1}]).}           \tag{3}
\]
For the unquotiented lists, (1) at the two cuts says the discarded parts of the skins can be redrawn independently from their respective paths. More precisely the joint law factors in the order \(S_i,L_i,R_{j-1},S_j\), since both end conditionals depend only on their adjacent paths. For the orbits, the inner endpoint set is within \(D_{i+1}\), the outer one is on the expanded boundary described in §4 at cut \(j-1\). They are disjoint at the stated separation. Thus §2 restores the two paths independently. This proves recovery for the joint law and hence for the experiment. A gauge-invariant label on either original skin may also be kept alongside its path throughout the argument.

Next take \(X_k=S_k,\ Y_k=S_{s-k},\ 1\le k\le\lfloor s/4\rfloor\), with \(g_k=G(X_k;Y_k)\). Keep \(A=A_k(X_k), C=C_k(Y_k)\) invariant under the relevant site gauges. Examples include the rounded norms of SEED12 §5. Let \(h_k\) be the prediction using these labels and \(M_{k-1},M_{s-k}\). Then
\[
 \begin{split}
   g_{k-1}
    &\le G((A,[L_{k-1}]);(C,[R_{s-k}]))\\
    &\le h_k\\
    &\le G((A,[R_{k-1}]);(C,[L_{s-k}]))\le g_k .                 \tag{4}
 \end{split}
\]
The two bounding path pairs have opposite orientations relative to the gap between cuts. For the upper comparison, the central region contains both labels and the path pair \(R_{k-1},L_{s-k}\). Conditional on this region, the two regions beyond it and their count lists are independent. Each count kernel uses only the indicated adjacent path list by (2). Restore those central paths by §2 to generate the labeled count law. For the lower comparison, given the counts, the two far path lists belong to independent end regions and can be generated separately from the corresponding counts. Keep the labels unchanged and take orbits. Finally discarding the labels leaves \(g_{k-1}\) by (3). The last upper bound holds because the two central paths and labels are deterministic readings of their respective skins.

With constant labels the first inequality is equality. With arbitrary raw or binned frame-dependent labels, (4) holds with the path lists **before** quotienting. One may only average over gauges that preserve the conditioning data, or enlarge the data and use the appropriate joint orbit.

There is no surface error in (3)–(4). Even at a fixed k, control of the upper cycle experiment suffices for control of \(h_k\). The width average of the upper minus lower comparison is at most \(1/r\) on r consecutive k by telescoping the two g values. This does not bound either cycle value.

### 4. Actual corners and cycle counts

Translate \(D_i\) to \(D=[0,m-1]^4,\ m=s+2i\). Put \(V_0=\{x\in D:\text{some }x_a=0\}\) and \(P_a=\{x+e_a:x\in D,\ x_a=m-1\}\). Here a and b denote distinct directions. The endpoint vertices are exactly the disjoint sets \(V_0,P_1,\ldots,P_4\). Ignoring edge orientation there are three types.

1. For \(x_a=0\) in D the lower plaquette at \(x-e_a\) in directions a,b gives the edge from x to \(x+e_b\), including when \(x_b=m-1\). There are \(12m^3\) such edges with multiplicity. The only positive link in D on this plaquette is \(U_b(x)\).
2. At \(x_a=m-1,\ x_b<m-1\) the plaquette at x gives a tangent edge in \(P_a\) from \(x+e_a\) to \(x+e_a+e_b\). There are \(12(m-1)m^2\) of these. Only the tangent link in \(P_a\) is outside D.
3. For \(x_a=x_b=m-1\) the edge joins \(x+e_a,x+e_b\). There are \(6m^2\) of these for unordered directions. Both shifted anchors are outside D.

These exhaust crossings by considering the anchors \(q,q+e_a,q+e_b\). The union of the lower facets is connected. Each upper grid is connected and joined to the lower facets by edges in the first class. Thus the graph is connected, with
\[
 |V|=8m^3-6m^2+4m-1,\quad |E|=24m^3-6m^2,\quad
                  |E|-|V|+1=16m^3-4m+2 .                         \tag{5}
\]
The last integer counts the remaining group arguments after a tree choice, before simultaneous conjugation. For a fixed b edge of the first class the multiplicity is the number of zero coordinates other than b. Counting unordered pairs by the two zero coordinates gives \(4\binom32 m^2=12m^2\) parallel pairs. They are genuine distinct faces in the Wilson weight.

On the inside list \(L_i\) the geometry reduces further. Use the gauges at the separate upper vertices \(x+e_a\in P_a\) to set their unique outgoing-from-D links \(U_a(x)\) to identity. The first type now gives either a lower facet link or identity on a spoke to \(P_b\). The second type gives the corresponding link on the upper facet of D, since the two other inside links are the just-fixed outgoing links. The third gives identity. Inverses are taken if required by the chosen orientation.

More explicitly project each upper vertex \(x+e_a\) to x and keep \(V_0\) unchanged. The fibers are connected by the identity edges, using the third type between upper copies and the first type where a lower copy exists. The remaining edges give every tangential link of the ordinary boundary of D, with duplicates agreeing in consistent orientations. Gauges preserving these identities are precisely common gauges within each fiber. Consequently \([L_i]\) is equivalent to the orbit of the tangential boundary links. This establishes both directions of recovery. In particular any parallel pair on this side has trivial relative holonomy. The number of group arguments after the reduced tree choice is
\[
     4(m-1)\{m^3-(m-2)^3\}-\{m^4-(m-2)^4\}+1
                           =16m^3-48m^2+48m-15 .                  \tag{6}
\]
The first count chooses a link direction, an internal step and at least one boundary coordinate transverse to it. The raw one-anchor skin additionally has inward links from a lower facet to an interior vertex. There are \(4(m-2)^3\) of these, adding \((m-2)^4-(m-3)^4\) distinct head vertices. Outgoing leaves add no cycles. Hence the raw inner list has \(6(m-2)^2-4(m-2)+1\) further cycle arguments beyond (6). Even if they are strongly correlated with boundary data, their additional contribution to the prediction in (3) vanishes exactly by (1).

On \(R_i\) every edge can be prescribed independently as a group argument before quotienting. Each first type has a private exterior tangent \(U_b(x-e_a)\), distinguished from an exterior normal segment by the negative coordinate transverse to its direction. Each second type has its unique upper-grid tangent. Each third type has its own two outgoing upper tangents at the upper rim. The latter tangents are beyond the grid steps in the second type. Prescribe all other links first and choose one private tangent for each desired product. Thus (5) is attainable as a graph count on that side. This support statement says nothing about statistical independence. The interior sum still couples the arguments.

### 5. A separate midpoint comparison

On the two cuts in (4) give each face the equivariant midpoint \(u=(a+b)/|a+b|\) and let \(U^-,U^+\) be the two lists. Null antipodal cases may be ignored. Take the deterministic lists before observing any counts. The target selector experiment reads one inner and two outer candidate lists as usual. Let
\[
                 h_{\rm mid}=G((A,[U^-]);(C,[U^+])) .
\]
For these invariant labels,
\[
 h_k\le h_{\rm mid}+36\beta E\sum_f c_f^2
        \le h_{\rm mid}+252(n_k^-+2n_k^+)/\beta,\qquad\beta\ge1 .   \tag{7}
\]
First augment the count experiment by the labeled orbits. At that history the midpoint lists themselves can be sampled by §2, independently of the sign given the history, because the gauge orbits already include all their frame-independent information. Replace both paths on each face by the same midpoint in the count kernel. The resulting count distribution is thus a common reference at this history. By SEED38b (6) and the product affinity, the conditional squared Hellinger error for each sign is at most \(9\beta\) times its conditional mean of \(\sum_f c_f^2\) over all three lists. The weighted triangle estimate of SEED38b (7) gives the first inequality after averaging. The second uses the same original Wilson moment as that note. No prior coordinate counts are fixed. For an exact alternative, retain both paths as parallel edges and take the orbit of that multigraph. The entire count experiment is then a common channel from the augmented data by the same argument. The relative edge cycles now include the plaquette holonomies.

### 6. Scope at physical width

In the notation of (4), a sufficient direct first-mask bound at any prescribed admissible k is
\[
     G((A,[R_{k-1}]);(C,[L_{s-k}]))\le2\epsilon-\epsilon^2,
                    \qquad\epsilon=1/150000 .
\]
Indeed the original \(G(Q;D_{\rm shell})\) is at most \(g_0\) by SEED4 (3). In (3) itself one can omit all extra labels, and on the inner side keep exactly the tangential boundary orbit from (6). The prescription remains \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\), cutoff first at the fixed issued outer index, then the same outer returns.

## Not done / not checked

**GAP:** Neither cycle prediction in (4) has been shown small. The exact zero cost of the extra inward links is a conditional independence result. The remaining cycles still number order \(s^3\). There is no continuum conclusion.

## Resume here

Factor each Wilson crossing by the central probability convolution of R428c K3a. It gives a single intermediate SU(2) path variable per face, equivariant at both endpoints. Varying the fractional split inside the same cut should permit a signed comparison of its actual cycle predictions without the additive price of (7).
