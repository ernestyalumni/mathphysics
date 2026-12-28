# YM-SEED71. Contact vertices and a boundary chart for the eight actual masks

## Result

Let P be the earlier-neighbor pins and D the distance-two shell of SEED2. For one positive link in the current cell Q, either its conditional law given P,D is Haar or it has a three-edge detour in P around one elementary square. Its conditional information about D given P is bounded by an absolute constant at every coupling.

For the whole reading \(X_Q\), a boundary chart uses elementary plaquettes, paths with single-square detours in P, and just one additional long connector in exactly three masks. Writing p for the target spatial parity and \(|p|\) for its number of ones, I obtain
\[
     I(X_Q;D\mid P)\le C s^3+{\bf1}_{|p|=1}
                                          \tfrac32\log(1+\beta).   \tag{1}
\]
This costs area in lattice units. It does not provide the small absolute constant needed in SEED2.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED2 and SEED4. The PI's two-rail obstruction with arbitrary pins motivated the question. The PI and author-side readers checked the mask corners and contact paths. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED4-first-mask SEED70-raw-box SEED70c-trial
do
    git show 97f6f984f:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Contact geometry

Use the ordinary periodic SU(2) law with probability Haar, coupling \(\beta\ge0\), price \(c_f=1-\operatorname{Re}U_f\) in unit quaternions, integer \(s\ge8\) and sides \(4s,8s,8s,8s\). Translate Q to anchors \([0,m]^4,\ m=s-1\), retaining the original parity p. Each anchor owns its four outgoing positive links. Call spatial index i active when \(p_i=1\).

By SEED2 §2 the pinned cells have time offset zero. Their offsets \(u\in\{-1,0,1\}^3\setminus\{0\}\) in space are precisely those for which the first nonzero index is active. Indeed that first changed bit toggles to zero. For each active i this gives the two slabs \(u_i=\pm1\), earlier coordinates zero and later coordinates unrestricted. Each is connected by shared vertices. With one active index the two have disjoint vertex sets. With at least two, the slabs of any later active index touch both signs of the first.

The graph of Q consists of internal edges of the vertex box \([0,m]^4\) and outward positive leads, each ending in a distinct extra vertex. No vertex is incident to any D edge since possible incident anchors have cell offsets of maximum size at most one. Call vertices incident to P contacts.

* Inside the vertex box these are exactly the union of the negative faces \(x_i=0\) for active i. A negative step from the vertex must reach a P anchor.
* At the end of an outward spatial lead j they are all endpoints for active j. For inactive j the tail must lie on some negative active face i with \(i<j\), using offset \(+e_j-e_i\). This exhausts the possible incident anchors, including the endpoint itself.
* A time lead ends at no contact. The only possible incident anchor in the target layer is its own tail.

### 2. Single edge and elementary densities

For a Q edge X, if either endpoint is free of P, site rotation there preserves P,D and acts by arbitrary left or right translation on X. Thus \(X\mid P,D\) is Haar. Otherwise for its tail x and direction j choose active \(i\ne j\) with \(x_i=0\) such that both \(x-e_i\) and \(x+e_j-e_i\) are pin anchors. For an internal edge take a negative active face containing its head, which also contains its tail. For an outward active j use any negative active face of the tail, since either possible first changed bit in \(+e_j-e_i\) is active. For an outward inactive j use the earlier i from §1. Thus
\[
             x\longrightarrow x-e_i\longrightarrow x-e_i+e_j
                                         \longrightarrow x+e_j
\]
is a path in P. Its transport A satisfies \(1-\operatorname{Re}(X A^{-1})=c_f\) for the elementary square. No single Q edge can join two different pin components.

Write \(J(k)=\int e^{-k(1-\operatorname{Re}u)}du\). Haar polar density proportional to \(\sin^2 t\) on \([0,\pi]\) and \(1-\cos t\asymp t^2\) give \(J(k)\asymp(1+k)^{-3/2}\) for \(k\ge0\) by a ball lower bound and a Gaussian upper bound. Given every other link the Wilson edge density is proportional to \(e^{b\cdot u}\), \(|b|\le6\beta\), so its maximum is \(1/J(|b|)\le C(1+\beta)^{3/2}\). This survives conditioning on any subreading of those other links by mixing.

With both endpoints pinned use the P-only trial density
\(e^{-\beta(1-\operatorname{Re}(X A^{-1}))}/J(\beta)\).
The log peak bound for X, the upper bound on J and the ordinary \(\beta E c_f\le C\) from SEED4 (6) bound the mean KL against this trial by C. This bounds \(I(X;D\mid P)\). Additional arbitrary nearby raw pins are outside this argument.

### 3. An exact boundary list

Let G include the internal edges lying in the boundary of \([0,m]^4\) and all outward leads. Every omitted Q edge in direction i has all transverse coordinates in \([1,m-1]\) and tail coordinate \(x_i<m\). Every incident plaquette has all anchors in Q, by listing \(x,x+e_i,x+e_j,x-e_j,x-e_j+e_i\) for transverse j. The omitted links given G are therefore independent of P,D. This connected graph has \(O(s^3)\) links and includes all contacts.

We construct a tree and exactly one plaquette per chord. Frame the plaquettes by paths of this tree from a common root. In tree gauge each successive square has one new link or its inverse, a triangular change preserving product Haar.

* At time zero take the spatial coordinate tree and the triangular faces of SEED70 §1 in three dimensions.
* Add to the tree all temporal columns on the spatial boundary. Recover the spatial boundary links at each successive time by their time squares from the preceding plane.
* At time m attach the spatial direction-1 chains from \(x_1=0\) through \(x_1=m-1\) for each \(1\le x_2,x_3\le m-1\). They attach all remaining internal vertices. Leave the last links to \(x_1=m\) out of the tree.
* Recover the missing top links of directions \(j=2,3\) at \(1\le x_1\le m-1\) in increasing \(x_1\) from the preceding plane by the \(1,j\) squares. Both direction-1 links are known from the tree or the spatial boundary. For each \(1\le b\le m-1\), recover the last direction-1 links based at spatial \((m-1,a,b)\), \(1\le a\le m-1\) in increasing a by the \(1,2\) square based at \((m-1,a-1,b)\). The starting direction-1 edge at \(x_2=0\) is already known.
* Add every outward lead to the tree.

Re-root at any contact, or at a designated vertex if none. The tree-gauge chord recovery is unchanged.

### 4. Transports between contacts

Form an auxiliary graph on the contacts. Include the following paths in G, each bounding a single square with a companion in P.

* Include all tangent edges of negative active faces, using §2.
* At an active positive spatial side j connect adjacent lead endpoints by the first lead backward, one tangent step in that upper face and the second lead forward. The edge directly between these endpoints lies in P, including for tangent time steps with both times in \([0,m]\).
* Include the lead itself whenever both ends are contacts, by §2. In particular each extra inactive endpoint joins a negative active face.

Negative active faces intersect one another. With at least two active indices each family of positive active endpoints joins a different negative active face by a lead at their intersection. With just one active j there are two components. Add one path from zero along j through \(s e_j\), including the outward lead. It belongs to G since time is zero. Select a spanning tree on the contacts from these paths. If there are none, use a synthetic contact at the designated root and no extra paths.

Record the actual open transports along the selected paths in addition to the framed plaquettes in §3. For h contacts including the synthetic convention, the list Z has
\(r=|E(G)|-|V(G)|+h\)
quaternions. Under product Haar on G, given the framed chords the nonroot tree transports \(g_x\) are independent Haar. Each open path from x to y has transport \(g_x^{-1}L_{xy}g_y\), where \(L_{xy}\) is determined by the chords. Starting at the root, the auxiliary tree replaces the other \(h-1\) contact frames by independent Haar coordinates at fixed chords. Hence Z has product Haar law under this reference.

Conversely Z determines the chords and contact frames. Independent rotations at all remaining vertices fix Z,P,D and act transitively on the remaining frames. Thus under Wilson these frames given Z,P,D are independent Haar by group averaging. Together with §3 this proves
\[
                    I(X_Q;D\mid P)=I(X_G;D\mid P)=I(Z;D\mid P).    \tag{2}
\]
The Wilson law of Z need not factor.

### 5. Match the density and entropy costs

Choose a second spanning forest on G with one designated vertex per component, the designated vertices being the h contacts. One can attach each free vertex by decreasing distance to the nearest contact. Keep the \(|V(G)|-h\) forest links fixed together with every link outside G. The remaining r links have joint Wilson density at most
\[
                          [C(1+\beta)^{3/2}]^r                     \tag{3}
\]
against product Haar by revealing them successively using §2.

At any fixed forest assignment the Haar image of these r links in Z is still product Haar. Rotations fixing the contacts can gauge those forest links to identity. The transformations depend only on the fixed assignment, preserve Haar on the remaining links and leave Z unchanged. Thus the image is independent of the assignment and equals the one averaged over it in §4. Push forward (3) and mix conditional on P,D.

Use the product of the §2 trial densities on Z with center identity for the framed plaquettes and the known companion transport for each short contact path. Use Haar for the long connector if present. For \(l={\bf1}_{|p|=1}\) the expected log trial density is at least
\[
                    (r-l)[\tfrac32\log(1+\beta)-C]
\]
by the ordinary plaquette bound. Subtract from the log upper bound (3) and use \(r\le C's^3\) to obtain (1) by (2). The trial can be lifted via the independent remaining frames and the ordinary conditional law of the omitted interior given G.

## Not done / not checked

**GAP:** The area upper bound need not be small even if the true conditional information is small. All the plaquettes and short contact variables remain even when there is no long path. Take the cutoff first at each issued index followed by the prescribed outer returns. There is no mass-gap conclusion.

## Resume here

Compare the long connector in the three one-bit masks to an opposite path using only P and D. Keep the trial independent of D given P.
