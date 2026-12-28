# YM-SEED71e. Recovering the sign with finite projective data on a prism

## Result

Keep the actual one-bit Wilson masks of SEED71c–d. Write \(B=(P,W,[K])\) for the pins and the chart without its last sign S. There are absolute \(c_0,c,C>0\) with the following property. Let
\[
       1\le m\le\min(s,c_0\beta^{1/3}),\qquad 1\le l\le s
\]
be integers. There is a finite reading A computed just from **projective** transports in the free region F of SEED71d, with
\[
 \begin{split}
  \log|\operatorname{range}(A)| &\le C(1+s/m)^2 l,\\
  I(S;A\mid B)&=0,\\
  \Pr\{\widehat S(B,D,A)\ne S\}
     &\le C(1+s/m)^2\exp(-c\beta l/m^2)=:\eta .                    \tag{1}
 \end{split}
\]
Here D is the actual distance-two shell. The decoder uses signs of real quaternion parts and a minimum Hamming distance problem. The same error bound holds for an optimal decoder using only \(B,D_\partial,A\). In particular
\[
 I(S;D_\partial\mid B,A)=I(S;D\mid B,A)
            \ge\log 2-h_{\rm bin}(\min\{\eta,1/2\}).               \tag{2}
\]
Thus a conditional upper test that gives away these data can saturate at large physical widths. It leaves \(I(S;D\mid B)\) open.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED60 and the SEED71 chart. The PI checked the exact-adjoint version by two replicas and pointed out the first-section root count. Two author-side readers checked the temporal frame and boundary geometry. Compare the connected-surface count of R125. The probability estimate here uses the ordinary continuous SU(2) law. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R125-flat-flux SEED60-rotation SEED71-actual-pins SEED71b-connector SEED71c-sign SEED71d-blanket
do
    git show 6894e660c:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A common rectangular grid

In coordinates \(t,x=x_j,z\), with j the active spatial index and z any other spatial coordinate, take
\[
        [0,2s]\times[-s-1,2s]\times[0,l-1].
\]
The fourth coordinate is zero. Use the time and spatial periods \(4s,8s\) of SEED71 with \(s\ge8\). This is an embedded prism. For \(l=1\) use just one section. Take Cartesian intervals in t with breaks at \(0,s,2s\) and in x at \(-s-1,-s,0,s,2s\). Subdivide each interval into the minimum number of integer pieces of lengths at most m, fixing a common subdivision for the prism. Use unit steps in z. Each grid edge is a straight segment owned entirely by one of F, P or D, as is seen from the cell cuts and ownership by positive anchors. Every section has at most \(C(1+s/m)^2\) grid faces. All reference to a grid face means one geometric face, counted once at a shared side.

The perimeter at fixed z consists of the translation of the SEED71b detour and the straight bottom path \(K_z\) from \(x=0\) to \(x=s\) at \(t=0\). The detour still uses only P and D since \(0\le z<s\). The same is true of the z edges along the two sides \(x=-s-1,2s\) and the top \(t=2s\). Those edges lie in D.

### 2. A frame that fixes the side data

Recall the graph G of SEED71. In the chart fix the root at the negative contact at zero. The framed squares determine every tree-gauge chord. The short transport tree in each pin component gives the contact frames there once one of its frames is known. The only long edge of the contact tree has value \(K=S\kappa([K])\). Changing its sign changes exactly the frames on the positive component by the central sign. This has two consequences.

* Every G path between negative contacts is known at B, as is a path between positive contacts.
* Every G path between the components has transport S times a known unit quaternion. In particular \(K_z=S k_z(B)\), using that the bottom j path and its last lead lie in G at every chosen z.

Make a site rotation at every strict interior vertex of each of these bottom paths by the prefix transport there from \(x=0\), with action \(U_{ab}\mapsto g_a U_{ab} g_b^{-1}\). Use identity elsewhere. These vertices miss P and D. This convention is for evaluating transports, leaving every face chord unchanged. It does not assert a new independent law on the rotated links.

Now the bottom j edges from 0 through \(s-1\) in vertex coordinates have identity transport up to the last elementary step ending at s. Thus among the grid segments of \([0,s]\) only the last carries \(S k_z(B)\). For \(0\le x<s\) the bottom z edge in these coordinates is the G path along the prefix, across the edge and back along the next prefix, between two negative contacts. At \(x=s\) it is in P. Elsewhere on the bottom the z edges are in P or D. This includes the transition at \(x=-1\), whose adjacent z edge at zero is a negative-contact path.

For every grid segment in F disclose a fixed-radius bin of its **rotated** projective class, except that the bottom segments and bottom z edges just reconstructed can be skipped. In the quotient metric \(\min(|u-v|,|u+v|)\) use a fixed finite net of radius \(1/8\) with deterministic tie breaking and chosen quaternion lifts. This gives A and the size bound in (1). The prefixes used by the rotations are in F, and even their projected values suffice. Indeed the center sign drops from each endpoint in the projective class. The entire reading is a function of adjoint links of F alone. The center flip of SEED71c §1 fixes A and B and reverses S. This proves \(I(S;A\mid B)=0\) and \(H(S\mid B,A)=\log2\).

### 3. An explicit sign estimate

For each positively oriented grid segment e assign a trial lift \(R_e\). Take the actual transport on P,D, the boundary values of §2 with S set to \(+1\), and the fixed net lifts at all remaining segments. Write \(U_e^g\) for the true rotated transport. For analysis there are bits \(z_e\) with
\[
                  |U_e^g-(-1)^{z_e}R_e|\le1/8.
\]
Here the subscript distinguishes a bit from the spatial axis z. Use the same bit and the inverse lift on a reverse step. On the four lateral strips traced by translating the perimeter in z all these edge signs are positive except possibly on the last bottom j segment of \([0,s]\) in **each** section, where the sign is S.

Work modulo two. The unknown face bits \(b_f=\sum_{e\in\partial f}z_e\) therefore satisfy three facts.

1. Their sum on each cube is zero, since each edge occurs twice.
2. Each face on the lateral strips has bit zero. The exceptional bottom segment occurs in pairs on the corresponding strip.
3. The sum on each entire section is \({\bf1}_{S=-1}\), by cancellation of internal edges.

From the data form \(a_f={\bf1}_{\operatorname{Re}R_{\partial f}<0}\), using the ordered face holonomy. If \(a_f\ne b_f\) then \((-1)^{b_f}\operatorname{Re} R_{\partial f}\le0\). The product error is at most \(4/8\) by telescoping in unit quaternions. The actual face has
\[
             \operatorname{Re}U_{\partial f}\le1/2,\qquad
                       |U_{\partial f}-1|\ge1.                   \tag{3}
\]
These are the unrotated large-rectangle observables too, by conjugation.

Minimize the number of disagreements with a among all face assignments satisfying the first **two** constraints, breaking ties in a fixed order. Call the result \(\widehat b\). Return the sign from the parity of \(\widehat b\) on the first section. Join faces in the support of \(b+\widehat b\) if they belong to a common cube. Each connected component C separately satisfies the first two homogeneous constraints, since every occupied face at a given cube belongs to the same component. Its section parity is constant by summing over all cubes between two sections. Internal faces cancel and the lateral faces are absent.

A wrong sign thus needs some C odd on the first section, hence odd on each section. It has \(n=|C|\ge l\) and a root on the first section. For \(l=1\) singleton components suffice. On C at least half the faces must satisfy (3). Otherwise toggling C in \(\widehat b\) would give a feasible competitor agreeing with b throughout C and strictly reducing the number of mismatches. This comparison does not need each feasible assignment to come from link signs.

### 4. Simultaneous cost on the true Wilson torus

Fix a deterministic candidate of n faces. If at least half obey (3), some one of the three orientations contains at least \(n/6\) such faces. Fix that orientation and use one axis of it as time in SEED60 (8), taking the **full** period N and choosing the seam outside the prism. Use a common frame across all these faces. No conditioning on the auxiliary data is made.

For every candidate face of this orientation split its width into unit transverse edges e. At such an edge and time interval \([a,b]\) take the quaternion difference
\[
                  Y_{a,e}-Y_{b,e}
                     =\sum_{i=a}^{b-1}(Y_{i,e}-Y_{i+1,e}).
\]
The norm of the difference of the two ordered products of transverse links is the rectangle chord. This follows by the common temporal frame, with the vertical sides canceled. Telescoping the products and applying Cauchy shows that a face satisfying (3) costs at least \(1/m\) in the sum of squares of its differences.

Put all difference rows into a deterministic real matrix L applied to the full crossing vector V of SEED60. The strips of these same-orientation faces use disjoint sets of (time step, transverse edge) pairs. Adjacent intervals use disjoint half-open times, even if they have a common endpoint. Thus \(\|L\|^2\le m\), with at most \(4mn\) scalar rows and at most \(2mn\) marked transverse sites. SEED60 (8) with \(\lambda=\beta/(4\mathrm e m)\), \(\mathrm e=\exp(1)\), gives
\[
    E\exp(\lambda|LV|^2)
       \le H_{1/8}^{2mn} 2^{2mn}.
\]
Here \(H_{1/8}\) is the one-site heat density maximum, and each eigenvalue of \(2\mathrm e\lambda LL^*/\beta\) is at most \(1/2\). The closing projection is retained. The ordinary probability that at least half the candidate faces satisfy (3) is therefore at most
\[
         3\exp\!\left[2mn\log(2H_{1/8})
                        -\frac{\beta n}{24\mathrm e m^2}\right].   \tag{4}
\]
All selected rows of one orientation were charged together. This avoids choosing a random subfamily using the Wilson field.

At most ten other faces can share a cube with one face. A depth-first traversal of a spanning tree gives at most \(10^{2(n-1)}\) connected supports per root. Sum (4) over these supports, the \(C(1+s/m)^2\) first-section roots and \(n\ge l\). Since \(\beta/m^2\ge m/c_0^3\), choose \(c_0\) small enough to absorb both the determinant cost and the count and to sum the geometric series. This proves (1).

### 5. What the observation buys

The decoder above uses D for the geometry. The raw edges of its detours need not all belong to \(D_\partial\). But A uses only F, including the rotations. By SEED71d §1, the posterior of S given \(B,A,D\) equals that given \(B,A,D_\partial\). Their optimal error probabilities agree. Concavity of binary entropy at the mean optimal error proves (2).

For instance take
\[
 l=\left\lceil C_1(m^2/\beta)\log(2+s)\right\rceil\vee1
\]
when this fits. For sufficiently large fixed \(C_1\), (1) is \(O(s^{-2})\). At \(m=1\) the auxiliary labels can be obtained from exact adjoints of the free prism links. At \(m\asymp\beta^{1/3}\le s\) with the small constant above, they use \(O((1+s/m)^2[1+(m^2/\beta)\log(2+s)])\) fixed-alphabet entries. This is \(O(s^2)\) if \(\log(2+s)=O(\beta)\). These are parameter implications, with no assumed running law.

An orbit consequence of SEED71d is consistent with this finer disclosure test. Any randomized choice of an odd subset of its s flips preserves the orbit \(\mathcal O\) and reverses S. Projecting the before and after laws to \((\mathcal O,S)\) gives TV exactly \(E|m_{\mathcal O}|\to1\) by SEED71d (6), even if the subset choice depends on the field. Formula (2) gives a related problem for an upper bound that retains far fewer data than that full orbit.

## Not done / not checked

**GAP:** The chain rule and sign blindness give the exact subtraction
\[
 I(S;D_\partial\mid B)=I(S;D_\partial\mid B,A)
                              -I(S;A\mid B,D_\partial).            \tag{5}
\]
The extra observation can be informative once the shell is known. No small bound on the left or positive lower bound there follows from (2). Keep the original cutoff at fixed issued index followed by the same outer returns. The complete Wilson seed and mass-gap question remain open.

## Resume here

Keep the terminal D data fixed and integrate over the unresolved projective labels in (5). A bound on the conditional sign given each label separately loses the cancellation in this average.
