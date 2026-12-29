# YM-SEED71qvu. An information lower bound for rotating the hidden links

## Result

In each of the three geometries of SEED71qvt use the same \(s^2\) disks at fixed y,z. On every positive edge \(e=(x,x')\) of these disks consider a pair of unit quaternions with action
\[
                      (AU)_e=A_{e,x}U_e A_{e,x'}^{-1}.
\]
The pair can differ from edge to edge, including at a shared vertex. Require the following boundary condition in each disk. At every boundary vertex x the two incident **perimeter** factors are signs times one common \(g_x\). The product of those half-edge signs over the perimeter must be \(-1\). This includes the prescribed boundary twist of SEED71qvt (5) with any specified site rotations there. Interior rotations are arbitrary.

Let U,V be full fields under any joint law and let A be an auxiliary variable with values in these arrays. Suppose with probability at least \(1-\epsilon\) that
\[
        \max_{e\ {\rm in\ the\ disks}} |V_e-(AU)_e|
                                     \le\beta^{-1/2}.              \tag{1}
\]
All discrepancies are in the fundamental SU(2) chord. There is an absolute \(c>0\) such that for sufficiently large \(\beta,s\), putting \(R=\lfloor(\beta/\log\beta)^{1/3}\rfloor\), \(s\ge10R\),
\[
\boxed{\displaystyle
 D(\mathcal L_U\Vert\mathbb P)+D(\mathcal L_V\Vert\mathbb P)
       +I(A;U)+I(A;V)
 \ \ge\ c(1-\epsilon)s^2 R\log\beta-2\log 2 .}                     \tag{2}
\]
Here \(\mathbb P\) is the original Wilson law and all information uses natural logarithms. The projective displacement between U and V can be arbitrarily large. In particular a list of M fixed rotation arrays used to realize a small-entropy opposite-sign pairing to this accuracy with success tending to one must satisfy
\(\log M\ge c' s^2\beta^{1/3}(\log\beta)^{2/3}\).
Section 5 gives a separate bound using only the information about site rotations in the input at a fixed orbit. It uses the whole prisms. The theorem concerns rotations that satisfy the boundary condition. A general opposite-sign coupling need not admit a low-information description of this kind.

## Labels

**Conjectured** pending independent review. **Source-claims** for the geometry, joint strip tails, and face softening. A proof reader checked the one-corner gauge calculation and proposed entropy tests for exact rotations. This proof uses a square mesh and also treats a tolerance in every disk link. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71qub-ambient SEED71qvh-band-saturation SEED71qvt-annular-twist
do
    git show ecfb986cc:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Deterministic separation

We construct, for each fixed array A, events \(E_A,F_A\) on a single Wilson field such that
\[
 \begin{split}
  &\text{if (1) holds then } U\in E_A\text{ or }V\in F_A,\\
  &\mathbb P(E_A)+\mathbb P(F_A)\le e^{-c s^2 R\log\beta}.           \tag{3}
 \end{split}
\]
All sets are selected by finite comparisons with deterministic tie conventions, measurably in A.

Use \(d_\pm(a,b)=\min(|a-b|,|a+b|)\). At a disk vertex x choose a reference half-edge factor \(g_x\), using a perimeter factor on the boundary and any one incident factor inside. For each incident edge choose a nearest sign \(\xi_{e,x}\) matching \(A_{e,x}\) to \(\xi_{e,x}g_x\). Write \(\zeta_e=\xi_{e,x}\xi_{e,x'}\). The perimeter product of \(\zeta_e\) is \(-1\) by assumption. Set \(\delta=10^{-3}\). Mark x if any incident disk factor is farther than \(\delta/R\) from \(g_x\) in \(d_\pm\).

Call a disk dense if at least R vertices are marked, and sparse otherwise. These are properties of the fixed array. At least half the disks have the same type. We use just that type.

### 2. Many marked vertices

At any marked vertex x some two incident factors belonging to one square corner satisfy
\[
                  d_\pm(A_{e,x},A_{e',x})>\delta/(3R).
\]
Indeed the adjacency graph of incident edges through disk squares is connected with diameter at most three. Its possible shapes come from one, two or three consecutive quadrants or the full cycle at an interior vertex. Apply the triangle inequality for the projective chord. Select such a face per marked vertex and greedily take a sublist with disjoint vertex sets. Each selection removes only a bounded number of candidates. Different disks have disjoint vertices. If the dense disks predominate, the number n of selected faces is at least \(c s^2 R\).

For fixed U apply independent Haar rotations at every site, writing \(U^h\) for the result. On any selected f, after fixing all rotations except the one at the chosen corner x, the real part of \((AU^h)_f\) has the form
\[
                  \Re(h_x^{-1} B h_x D)
\]
with fixed unit D and \(B=A_{e,x}^{-1}A_{e',x}\) for the incoming and outgoing legs in the face traversal. This follows by collecting the two site factors at x and cycling the quaternion real part. We have \(|\Im B|\ge c/R\) from the projective distance.

Let \(t=10\sqrt{\log\beta/\beta}\). If \(|1-(AU^h)_f|\le t\) is possible, then \(|\Im D|\ge|\Im B|-t\ge c'/R\) for large \(\beta\) by unit chord invariance. The dot product of the rotated imaginary part of B with \(\Im D\) is uniform on the interval with endpoints \(\pm|\Im B||\Im D|\), since conjugation is uniform on the sphere. Hence
\[
               \Pr_h(|1-(AU^h)_f|\le t)\le C t^2 R^2.
\]
Indeed the real part must lie in an interval of length \(t^2/2\). The bound holds also when the event is empty. The selected faces have disjoint rotations. By a union bound over subsets and then gauge invariance under the ordinary law,
\[
 \mathbb P\{\#\{f:|1-(AU)_f|\le t\}\ge n/2\}
              \le 2^n(C t^2 R^2)^{n/2}\le e^{-c n\log\beta}.
\]
Use this event as \(E_A\). On its complement (1) forces at least \(n/2\) of the V face chords to exceed \(t-4/\sqrt\beta\ge t/2\). Use the latter event as \(F_A\). Its total price \(1-\Re V_f\) on the selected set is at least \(n t^2/16\). By SEED41e (3) its probability under the single-field law is at most \(2^{3n/2}\exp(-\beta n t^2/32)\). This proves (3) in the dense case.

### 3. Few marked vertices

On every sparse disk choose vertical grid lines at one residue mod R and horizontal grid lines at another residue mod R, choosing the two offsets separately. Each choice avoids every marked vertex since there are fewer than R such vertices. Partition the disk squares into the resulting tiles, intersected with the disk. The disk boundary itself may contain marked vertices. Every tile boundary edge is either on that original boundary, where its two factors fit their signed references exactly, or on a grid line with two unmarked ends.

In each disk at least one tile component has negative product of \(\zeta_e\) along its boundary since internal edges cancel in the product. Use a fixed choice. In the rectangular case each component is a rectangle. In the belt case split the disk into the three vertical columns determined by the inner two vertical sides. Its intersections with a grid square in those columns are rectangles with common bottom whenever nonempty. The middle intersection can have smaller height or be absent. Each connected component is a simple polygon formed by joining at most three rectangles along shared segments, with perimeter at most \(12R\). Here connectivity uses common unit edges of squares.

Write \(U_\partial,V_\partial\) for the oriented boundary products of this component. The factor bounds along its perimeter and (1) imply at its base x that
\[
             |V_\partial+g_x U_\partial g_x^{-1}|
                    \le 12R(2\delta/R+1/\sqrt\beta)<1/2 .
\]
The sign is positive in the absolute value because the perimeter sign product is negative. Therefore at least one of the two field chords on the perimeter is at least \(3/4\). The chord on a component is bounded by the sum of the boundary chords of its constituent rectangles by cancellation along the shared segments, using conjugation invariance. The same cancellation splits each rectangle into at most R strips of width one and length \(l\le R\), with time as the length coordinate. For the field with large perimeter chord the resulting intervals in that disk obey
\[
              \sum_{\rm strips} |1-U_{\partial{\rm strip}}|^2/l
                                       \ \ge\ 3/(16 R^2),          \tag{4}
\]
or the corresponding inequality with V. This is Cauchy using total strip length at most \(3R^2\).

Let \(n_0\ge s^2/2\) be the number of sparse disks when this case applies. Take \(E_A,F_A\) to be the same event on the respective fields, that the strip sum over all selected polygons is at least \(3 n_0/(32R^2)\). By (4) at least one event occurs under (1).

For the probability bound, all these fixed strips have disjoint face sets even when they meet along an edge. Their normalized time-interval rows have disjoint crossing supports and unit norm. They lie on a common lift with the time seam outside, including the rectangle of depth \(2s\) on the time circle of length \(4s\). In the temporal frame each squared chord divided by l is the squared norm of its normalized sum of ambient increments. By SEED71qub (1) at a fixed small multiple of \(\beta\), the probability of the event is bounded by
\[
        \exp(C n_0 R-c\beta n_0/R^2)\le\exp(-c' n_0 R\log\beta),
\]
since there are at most \(3n_0 R\) strips and \(\beta/R^3\ge\log\beta\). This finishes (3). No choice of grid offsets or intervals depends on a Wilson sample in that estimate.

### 4. Information charged to the rotation array

Condition on A and apply binary data processing to both conditional marginals against the unconditional Wilson reference. For any event E with \(\mathbb P(E)\le e^{-L}\) one has
\(D(\nu\Vert\mathbb P)\ge L\nu(E)-\log 2\).
Use \(E_A,F_A\) with \(L=c s^2 R\log\beta\). The sum of the two conditional event probabilities dominates the conditional probability of (1). Averaging and using
\[
 \mathbb E_{A} D(\mathcal L_{U\mid A}\Vert\mathbb P)
                =D(\mathcal L_U\Vert\mathbb P)+I(A;U)
\]
and the same identity for V proves (2). For a list of M arrays both mutual informations are bounded by \(\log M\).

Thus even a description of the rotations at finite accuracy can have a substantial cost. The statement does not apply a deterministic interval bound to data-selected intervals without payment. It compares each conditional law with the fixed Wilson law and charges the resulting dependence. For a fixed list of M candidates the union of the M exceptional sets on each side of (3) gives the further bound
\[
 D(\mathcal L_U\Vert\mathbb P)+D(\mathcal L_V\Vert\mathbb P)
                \ge(1-\epsilon)(L-\log M)_+-2\log 2.
\]
A separate random seed independent of both individual fields can be conditioned on throughout, charging conditional mutual information given the seed.

### 5. When the choice knows the orbit but misses the frame

For this part extend the array to every edge of the prisms in SEED71qvt §3, including z edges. On their side walls require the half-edge rotations to be one common rotation per vertex times signs, with edge sign products exactly those of the prescribed T there. Use the error in (1) on the full prisms, allowing a further arbitrary site rotation of the **output** AU before comparison. Let \(\mathcal O_U\) be the full orbit of U under all site rotations with no pin restriction. Then
\[
\boxed{\displaystyle
 D(\mathcal L_U\Vert\mathbb P)+D(\mathcal L_V\Vert\mathbb P)
        + I(A;U\mid\mathcal O_U)
           \ \ge\ c(1-\epsilon)s^2\log\beta-C .}                  \tag{5}
\]
In particular, sampling this type of transformation using only \(\mathcal O_U\) and independent randomness cannot give low marginal entropy at a fixed positive success probability. When (1) applies to the full prisms without a further output gauge, the inverse array argument also bounds the expression with \(I(A;V\mid\mathcal O_V)\) in place of the displayed information.

At a wall vertex choose the reference from one incident wall edge, and elsewhere use any incident edge of the prism. Form the nearest signs on all edges as in §1. The wall signs agree with T up to multiplying each edge sign by the two vertex signs comparing the chosen references with the prescribed ones. These extra signs cancel on all wall face boundaries and around each perimeter. Thus for each y the faces with negative sign product contain a path between z ends, by SEED71qvt §4. Choose one such simple path per y deterministically from A. Write n for their total length, \(n\ge s^2\).

We first describe one exceptional event \(\mathcal B\) independent of the array. Take all path families of the indicated type and include with each family all prism squares sharing a vertex with one of its faces, including the faces themselves. Let \(\mathcal B\) hold if some such enlarged set has total face price at least \(b n(\log\beta)/\beta\) with \(b>0\) a sufficiently small fixed constant. There are at most \(C n\) faces in each enlargement by bounded incidence. By SEED41e (3) and the count in SEED71qvt §4,
\[
     \mathbb P(\mathcal B)\le
       \sum_{n\ge s^2}(Cs^2)^s C^n
                \exp(Cn-b n(\log\beta)/2)
                         \le e^{-c_b s^2\log\beta}.                \tag{6}
\]

At a path face, if every incident factor in its four edge transformations is within projective chord \(1/16\) of the chosen reference at its vertex, the transformed holonomy is within \(8/16\) of a negative conjugate of the original. Thus on success U or V pays a fixed positive price there, by the triangle inequality including the extra \(4/\sqrt\beta\). This uses only traces and is unaffected by the extra output gauge. Off \(\mathcal B\) in both fields, fewer than \(n/2\) path faces can have this property for large \(\beta\).

For every remaining path face choose a vertex with a factor exceeding this threshold. In its star there is an adjacent pair of factors on a common square corner with projective distance at least a fixed \(\delta_1>0\). The star has at most six edge directions and is connected through corners. Indeed the planar star is connected as in §2, and every available z edge forms a square with each planar direction there. Use the triangle inequality along a shortest path. The chosen corner square belongs to the enlarged set. Bounded incidence permits choosing \(n'\ge c_1 n\) of these witness squares disjoint in vertices whenever at least half the path faces require this construction. The selection, including whether enough such path faces exist, depends only on A.

Off \(\mathcal B\) in V and on success, at least half the selected squares must satisfy
\[
                    |1-(AU)_f|\le t .
\]
Otherwise \(n'/2\) face chords in V are at least \(t/2\), contradicting the definition of \(\mathcal B\) for b small compared with \(c_1\). Call this many-small-chords event \(\mathcal J(A,U)\), taking it empty for an array without enough witnesses. At every fixed A and original field U, independent Haar rotation h at the sites gives
\[
               \Pr_h(\mathcal J(A,U^h))
                \le 2^{n'}(C t^2)^{n'/2}
                \le e^{-c s^2\log\beta}
\]
by §2 with the fixed projective threshold \(\delta_1\). We have proved that success requires \(\mathcal B\) in at least one field or \(\mathcal J(A,U)\).

Use as reference on \((A,U)\) the actual \((A,\mathcal O_U)\) marginal followed by orbit Haar. The KL divergence from the actual law to this reference is
\[
 I(A;U\mid\mathcal O_U)
 +E_{\mathcal O_U}D(\mathcal L_{U\mid\mathcal O_U}\Vert
                                     \text{orbit Haar})
      \le I(A;U\mid\mathcal O_U)+D(\mathcal L_U\Vert\mathbb P),
\]
since the Wilson lift on each orbit is Haar almost surely. Use binary data processing on \(\mathcal J\) against this reference. Apply it also to each field on \(\mathcal B\) against Wilson, using (6). The sum of the three event probabilities is at least \(1-\epsilon\). Absorbing the repeated U divergence in a constant proves (5). This proof allows arbitrary dependence on orbit data when drawing A. The estimate does not remove the need to pay for a transformation chosen in the actual site frames.

### 6. Testing total variation directly

Take \(U\sim\mathbb P\), \(\eta=\|\mathcal L_V-\mathbb P\|_{\rm TV}\). Success in (1) for an array on a fixed M-element list has probability at most \(\eta+M e^{-L}\) by (3) and union. Likewise §5 gives for its full prism condition
\[
 1-\epsilon\le\eta+2e^{-c s^2\log\beta}
              +\frac{I(A;U\mid\mathcal O_U)+\log 2}{c s^2\log\beta}.
\]
Indeed use (6) for the input and for the output with its TV error, and binary data processing for \(\mathcal J\). When the conditional information vanishes, the last fraction can be replaced by \(e^{-c s^2\log\beta}\) since the comparison on orbit Haar is then exact.

This bears directly on the opposite-sign criterion. For any move starting at Wilson that fails the exact opposite-sign, same-reading requirement with probability \(\epsilon_0\), keep the successful pairs and thin on the output by the density of \(\mathbb P\wedge\mathcal L_V\) relative to \(\mathcal L_V\). The retained mass is at least \(1-\epsilon_0-\eta\). Both unnormalized marginals are dominated by Wilson. Normalizing gives \(C_*\le-\log(1-\epsilon_0-\eta)\) in SEED71qvt whenever the argument is positive, as proposed by the PI. The two bounds above exclude this route for high-probability realizations of the indicated restricted rotations.

## Not done / not checked

**GAP:** The two information terms in (2) need not be small for a true conditional coupling. The estimate does not lower bound the free infimum of SEED71qvt (1). The actual terminal signed decay and continuum gap remain open.

## Resume here

For a positive entropy construction one must allow either a substantially field-dependent change or a different class of operations. The final observable loss is the cost of the two field marginals. The description complexity of the change is a separate quantity.
