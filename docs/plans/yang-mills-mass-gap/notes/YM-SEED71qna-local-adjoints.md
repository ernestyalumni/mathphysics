# YM-SEED71qna. A dense array of invariant adjoint readings can unlock the sign

## Result

Use the same true Wilson field, \(S,\mathcal C,h,k,d\) as in SEED71qn, with \(1\le d\le\beta^{1/4}\), and choose an integer \(1\le l\le s-2\). There are finite lists H and Y computed entirely from **adjoint** links with these properties.

* H reads bins of frames from the erased top tangents at \(x=d,2d,\ldots,h-d\). It uses \(O(l h/d)\) bits.
* Every Y coordinate is gauge invariant, including under gauge changes at support boundary vertices. Its inputs are one edge and two elementary transverse squares at each endpoint. The list uses \(O(s^2 l\log(2s))\) bits. It includes readings in the hidden field all the way to Q.
* With \(U\) as in SEED71qm, the actual sign obeys
\[
 \begin{split}
 |E[S\mid\mathcal C,H]|,\ |E[S\mid\mathcal C,Y]|&\le U(h)
                                           =O(s^{-3})\quad\text{a.s.},\\
 P\{\widehat S(\mathcal C,H,Y)\ne S\}
    &\le C(1+s/d)^2 e^{-c\beta l/d^2}
                      +Ckl e^{-c\beta/d}=:\eta .                 \tag{1}
 \end{split}
\]
Both lists together are sign blind at B alone, \(I(S;H,Y\mid B)=0\).

At the fixed physical scaling with \(\beta\) asymptotic to a positive multiple of \(\log(1/a_{\rm lat})\), \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), set
\[
                l=\max(1,\lceil C_1(d^2/\beta)\log(2+s)\rceil).
\]
Then \(l=O(1+d^2)\) fits and \(\eta=o(1)\) for large enough \(C_1\). Both bit counts are \(o(N)\) for the SEED71ql list size \(N=(108s^2+27s-1)(k-1)\). This includes \(d=1\) with constant l, and also growing spacings such as \(\lfloor\beta^{1/40}\rfloor\). The conditional square gain from reattaching H after Y tends to one.

Unlike the closed-path bit of SEED71qn, no Y coordinate here reads a long path or a fundamental sign. The dense supports can connect into a large prism. The SEED71qm forecast sites have a different support condition, with separated windows restricted to the boundary of the free region. This control leaves their conditional gain open.

## Labels

**Conjectured** pending independent review. **Source-claims** for the chart, sufficient cut and prism decoder, especially the simultaneous Wilson estimate on its rough faces. The PI checked the distinction between the original bottom prefixes and their images in the rotated coordinates, and the two private half cuts. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71-actual-pins SEED71d-blanket SEED71e-prism SEED71f-restoration SEED71qm-blind-windows SEED71qn-reattachment
do
    git show 1c265f09a:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Local readings

Use the polygon of SEED71f §2 in \((t,x=x_j)\), extruded in z through sections \(0,\ldots,l-1\). The remaining spatial coordinate w is zero. Use its Cartesian cuts including \(s-1,s,2s-1\) in t and \(-s,0,h,k,s,2s-1\) in x, with the two outside x endpoints \(-s-1,2s\). Subdivide the intervals with lengths at most \(m=d\), using the minimum number of pieces and unit z steps. In \([0,h]\) use the multiples of d. Retain the cells of the notched polygon. This gives at most \(C(1+s/d)^2\) faces per section. All grid edges will be called segments even when a segment consists of a single elementary link.

At every lattice vertex v used for the readings choose a local frame \(E_v\in SO(3)\) as in SEED71qn §1. Normally use the two squares with initial direction pairs \((+z,+w),(-z,-w)\). At the two P bases
\[
                   (t,x,z,w)=(0,-1,z,0),(0,s,z,0)
\]
in each section use \((+z,+w),(+t,+w)\). These latter squares are wholly in P, since \(l\le s-2\) and the other spatial coordinates stay in \([0,s-1]\). The two squares at each base have private Haar edges even though they can share an edge. The two axial vectors are almost surely nonzero and nonparallel by conditioning on the other edges under Haar, followed by absolute continuity. Every frame uses transverse edges only. On degeneracy at a vertex give the affected local readings a fixed sentinel. This preserves locality and gauge invariance of Y. The union of all degeneracies has zero probability.

For every elementary positive edge \(e=(v,u)\) to be labeled, the Y entry is a net bin of the matrix
\[
                        C_e=E_v^{\mathsf T}{\rm Ad}(U_e)E_u .      \tag{2}
\]
Use operator radius \(\epsilon=1/(10^6 s)\) with representatives in \(SO(3)\). This needs \(O(\log(2s))\) bits, for example by a grid in nine ambient entries. Each entry depends on the indicated local adjoints, with no transport to a remote root. Covariance of the frames makes (2) invariant. Use transposes for reverse steps. Along any length-a path of labeled links, the product of representatives differs from the true product by at most \(a\epsilon\) in operator norm. The true product has just the endpoint frames by cancellation.

The following redundant choice of support simplifies the count. Include (2) for every elementary edge of the three-dimensional box
\[
       0\le t\le2s,\quad -s-1\le x\le2s,\quad 0\le z<l,\quad w=0
\]
with both endpoints in the box, **except** the j edges at \(t=2s,\ 0\le x<h\). This contains all needed paths below. The transverse squares used for the frames can extend a bounded distance beyond the box. No longitudinal input of any kind lies on a sufficient-shell rail at \(0\le x<h\). Indeed there the only such longitudinal edges in this box have time \(2s\). The transverse axes z,w are interior and \(0\le t<2s\) is in the transverse box of SEED71d. There are \(O(s^2 l)\) Y entries.

H gives \(1/256\)-accuracy operator net labels of \(E_v\) at all the top grid vertices \(t=2s,\ 0<x<h\) in all l sections. These frames use exactly the top transverse planes available at the indicated x by SEED71qn, with both z neighbors still in the transverse box. They cost a constant number of bits per vertex. H is gauge dependent, and is a function of those raw supplied levels.

### 2. Each reading on its own

With B alone the center flip of SEED71c fixes all adjoints, hence also H and Y together, while reversing S. At the raw cut \(\mathcal C\), add just H. These readings remain a subreading of the sufficient cut with only the open half \((h,2h)\) erased, since all the frame squares of H are at \(0<x<h\). Thus SEED71qm (2) on that half gives the first bound for H.

For Y use all length-\(2h\) rails with their first h steps as private edges. The omitted steps occur in neither (2) nor its frame inputs. In particular reading (2) on a time link touching a rail vertex preserves its full internal site rotation, even with all neighboring entries observed. Apply the three hypotheses of SEED71qm §1 jointly. This gives the second separate bound in (1).

### 3. Which frames the decoder needs

Use the SEED71e §2 bottom rotations g at strict interior vertices of the bottom j paths \(0<x<s,\ t=0\), identity elsewhere. The effective frame in these coordinates is
\(E'_v={\rm Ad}(g_v)E_v\). The values in (2) are exactly the same in the rotated coordinates. For a path \(\pi\) from v to u with rotated transport \(U^g_\pi\), the identity
\[
                  E'_u={\rm Ad}(U^g_\pi)^{\mathsf T} E'_v C_\pi
                                                                    \tag{3}
\]
therefore propagates an estimate at v to u with additional error at most \(|\pi|\epsilon\) whenever the rotated adjoint transport is known. We use (3) over the following deterministic paths.

* At both P bases the frames are known exactly from P. In a fixed z section each vertex incident to a P segment of the grid can be reached from its slab base by P edges of total length at most \(4s+2\). Use the time-zero x run inside \([-s,-1]\) or \([s,2s-1]\), then the time column up to the desired time, including the last step to t=s if needed. For a head on \(x=0\) or \(2s\) of a P lead, append the last positive j step from the slab at its anchor time. Such a lead has anchor time below s. P paths miss the strict bottom rotations.
* For each strict bottom vertex use the straight prefix starting at its negative contact \((0,0,z,0)\). This contact is reached by the single P step from the negative base. The **rotated** transport of the prefix is identity. Thus (3) recovers the transformed frame to the stated path accuracy without requiring that B reveal the unrotated prefix. The positive contact at x=s is already a P vertex.
* At each z, the remaining perimeter vertices off the interior of the top interval \((0,h)\) are reached from the negative or positive bottom contacts along their own side of the SEED71f §2 path. This includes both exterior columns and the two short horizontal transitions. Stop the top left run at x zero, and the reverse top right run at h. These paths use the exact P and \(D_{\partial,k}\) readings from the notched perimeter check, with no missing z rung, and never use an omitted j edge in (2). They have length at most \(12s+8\). At the top grid vertices strictly between 0 and h the effective frame equals the original one and H supplies its approximation directly.

Choose one such estimate consistently at each listed vertex, using the path from a base throughout rather than repeating rounded propagations. All these anchors have error at most \(1/256\), since each complete path from a base has length below \(40s\). The z endpoints of the four exceptional corner detours and the endpoints of missing rungs are included. These are exactly the places where a reconstructed or directly observed segment needs an absolute frame. In detail, every grid edge in P has anchored ends, the D pieces are on the perimeter including its translated z edges, and the reconstructed bottom edges between \(x=0\) and s have both ends anchored. Outside that bottom interval the bottom data are in P or on the perimeter. The remaining segments are F segments to be estimated by (2). Thus every unanchored grid vertex is incident only to segments estimated this way.

### 4. Recovering the prism to the tolerance of SEED71f

For analysis make a further site rotation whose adjoint is \((E'_v)^{\mathsf T}\) at each unanchored grid vertex and the identity at every anchor. Choose any lift there. In these final coordinates the true frames are identity at the unanchored vertices. This is a single consistent site gauge, so all face chords are unchanged. It fixes every segment with anchored endpoints, regardless of its intermediate vertices. No distributional assertion about the rotated field is needed.

At the endpoints of each F segment requiring an estimate use the recovered frame estimates at anchors and identity elsewhere. Multiply the net matrices (2) on the segment and undo the two estimated frames. All needed j links are labeled, since the omissions are D edges. The resulting adjoint has error at most
\[
                       2/256+d\epsilon<1/64 .                     \tag{4}
\]
Indeed the segment product telescopes in the final coordinates, and the two endpoint errors each cost at most their operator distance. Any quaternion lift is within this same chord distance up to sign, by the rotation-angle inequality of SEED71qn. This argument applies also to the three-edge repair of a missing top rung, one elementary edge at a time.

Use these F lifts in the notched decoder of SEED71f §2. Bottom signs follow from B in the original bottom gauge, and the additional site rotation has not altered those edges. The three F estimates and a square chord at most \(1/16\) give a rung candidate within \(7/64\) up to sign. The known raw j rails and the preceding rung resolve each new sign when its width-one strip chord is at most \(1/2\), since \(14/64<7/8\). The four exceptional corners use the same signed detours as in SEED71f. The ordinary probability of a failure in these repairs is at most \(Ckl e^{-c\beta/d}\) by SEED60 (1). Off that event the nonbottom lateral signs are fixed, every edge error is at most \(1/8\) up to sign, and the same cube constraints and section parity apply. The connected-face bound of SEED71e §§3–4 costs \(C(1+s/d)^2 e^{-c\beta l/d^2}\) since the subdivision has maximum length d and the same disjointness of strips within each face orientation. The estimate uses ordinary face events before conditioning on any bins or successful repairs. This proves (1).

By conditional projection, (1) implies
\[
   E\big(E[S\mid\mathcal C,H,Y]-E[S\mid\mathcal C,Y]\big)^2
                           \ge 1-4\eta-U(h)^2 .                    \tag{5}
\]
For the indicated l the first error term tends to zero by choosing \(C_1\) large, and the second tends to zero since \(d\le\beta^{1/4}\) and k,l grow at most polynomially in \(\beta\). The ratio of the Y bit count to N is \(O(l/\beta)=o(1)\). The H ratio is \(O(l/(ds^2))\).

## Not done / not checked

**GAP:** The construction uses adjoint readings in a connected region through the hidden field, including Q. Its conclusion concerns augmented data. It supplies no recovery from \(B,D\) alone. Neither a bound on the sign gain of the separated forecast windows after the real initial levels nor a continuum mass gap follows. The local supports in (2) are bounded but their union is dense in the box. The net precision depends on s.

## Resume here

Exploit the separation of forecast windows and their distance from the target. A count of bits, invariance, small individual support and the two separate posterior bounds cannot by themselves pay the reattachment term.
