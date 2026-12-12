# YM-R260 | A lower-price Wilson trial for the two-well block

## Result

On the untwisted periodic boxes of YM-R250 with all periods even and at least eight, the six targets \(\pm e_1,\pm e_2,\pm e_3\) of YM-R253 and the unshared tangent of YM-R259 have a joint trial with total Wilson price less than \(923/10\). Its exact price is the finite expression in Section 4. A simpler upper bound is
\[
 S_2=S_1-4s^2\left(\frac4{11}+\frac{16}{17}+\frac8{23}\right)<923/10 ,
 \quad S_1=138-7\sqrt2+8c-2N_v-2N_w ,
\]
where
\[
 d=1/\sqrt2,\quad c=(1+d)/4,\quad s=\sqrt{1-c^2},\qquad
 N_v=\sqrt{(3+2c+5d)^2+(2s+5d)^2},\quad
 N_w=\sqrt{(3+2c)^2+(2s+5)^2}.
\]
With \(d_*=6(\sqrt2-\sqrt{1+\sqrt{2/3}})\), the same local-event argument yields \(p d_*-S_2\) in place of \(p d_*-(126-12\sqrt2)\) in the lower moment rates of YM-R253 and YM-R259. In particular \(p>923/(10d_*)\) suffices for strictly positive rate under their hypotheses. The location and width of the two wells at the trial are unchanged.

## Labels

**conjectured**. Paper construction using the route incidence in YM-R250, the local probability argument of YM-R253 and the invariant test of YM-R259. The modification chooses four additional \(\mu\)-links and minimizes the exterior price over 52 further, mutually uncoupled links. No measurements or formal replay.

## Evidence

### 1. Link orientation and six exact targets

Use the axes \(\mu,\nu,\rho,\lambda\) of YM-R250. The center is \(0\to\mu\). Each \(A_\sigma\) selected link goes from \(0\) to \(\sigma\nu\), each \(B_\sigma\) from \(\mu\) to \(\mu+\sigma\rho\), and each \(C_\tau\) from \(\tau\lambda\) to \(\mu+\tau\lambda\), with signs \(\sigma,\tau=\pm1\). In each \(A,B\) row orient each of the five opposite marks parallel to its selected link, respecting the sign. Denote its value by \(M\). Write a hat for \(M\) in an \(A\) row and for \(\bar M\) in a \(B\) row. The bar is quaternion conjugation. All links start at identity except those assigned below. For every \(A_\sigma\) and \(B_\sigma\), add one link directed forward in the \(\mu\)-direction, named \(q_{A\sigma}\) at \(\sigma\nu\) and \(q_{B\sigma}\) at \(\sigma\rho\).

Let \(v,w\) be orthogonal imaginary unit quaternions. Set \(e_1=-d+dv,\ e_2=-d-dv,\ e_3=w\) and choose \(e_4\) to complete a positively oriented frame. Write \(a\cdot b=\operatorname{Re}(a\bar b)\). The following table specifies the center route maps \(O_i\), the targets \(b_i\) and the new links. The two constant numerators have lengths \(N_v,N_w\) as above.

| Row | \(O_i x\) | Target \(b_i\) | New link |
|---|---|---|---|
| \(A_\sigma\) | \(x\bar q_{A\sigma}\) | \(d+\sigma d v\) | \(q_{A\sigma}=[3+2c+5d+\sigma(2s+5d)v]/N_v\) |
| \(B_\sigma\) | \(\bar x q_{B\sigma}\) | \(\sigma w\) | \(q_{B\sigma}=[3+2c+\sigma(2s+5)w]/N_w\) |
| \(C_\tau\) | \(x\) | \(-d+\tau dv\) | none |

For instance the \(A\) center route traverses the center forward and its new link backward. The \(B\) route traverses the center backward and its new link forward. The intermediate opposite edges \(\mu\to\mu+\sigma\nu\) and \(0\to\sigma\rho\) are identity. They also serve as first sides of noncenter routes in the other family. No new link lies in a noncenter route. The \(C_\tau\) far transport is identity. Its four other noncenter transports consist of the two \(A\) hats on the \(\tau\lambda\) layer and the two \(B\) hats there. The \(A\) mark is the first side of the corresponding \(C\) route, and the \(B\) mark is its last side traversed backward. All other edges on these routes are identity.

Write \(i\) for any \(A,B\) row, and set \(F_i=b_i\bar q_i\) in \(A\) and \(F_i=\bar q_i b_i\) in \(B\). In particular \(\operatorname{Re} F_i=q_i\cdot b_i\). The mark table specifies hats, including in the \(B\) rows.

| Row | Outward displacement and hat | Two mixed displacements and hats | Two shared displacements and hats |
|---|---|---|---|
| \(A_\sigma\) | \(-\mu,\ F_i\) | \(\xi\rho,\ c+\xi s w\) | \(\tau\lambda,\ H_{i,\tau}\) |
| \(B_\sigma\) | \(\mu,\ F_i\) | \(\xi\nu,\ c+\xi s v\) | \(\tau\lambda,\ H_{i,\tau}\) |

Take two signs \(\epsilon_i=+1\) and two \(-1\) among the four rows, in any fixed order. Put
\[
 H_{i,+}=-c+\tfrac d4 v+\epsilon_i\sqrt{1-c^2-d^2/16}\,w,\qquad
 H_{i,-}=\bar H_{i,+}.
\]
Every entry is unit. In each \(A,B\) row the two shared hats sum to \(-2c\), canceling the two mixed hats, so all five sum to \(F_i\). This realizes exactly the required \(O_i b_i\) in the unhatted coordinates. For \(C_\tau\), the five-transports sum is \(1+\sum_i H_{i,\tau}=-d+\tau d v\). All four extra \(q\)'s remain fixed when an opposite mark varies.

For the determinant in YM-R259 use \(C_+,C_-,B_+\), the rows carrying \(e_1,e_2,e_3\). Row \(A_-\) carries \(-e_1\). Vary its unshared outward mark \(M=F_i=b_i\bar q_i\) with velocity \(e_4\bar q_i\). This is a unit tangent because \(e_4\cdot b_i=0\). Its contribution to the derivative of \(b_i\) is \(e_4\), and all five other rows and all six center maps are fixed. The other links of the trial remain fixed during this derivative.

### 2. Price of the four added links

The 36 faces assigned to the target block have minimum price \(36-6\sqrt2\) by optimizing the seven internal links at this exterior. Their optimization affects no further face. Count all remaining costs before varying the outer links of Section 3.

With the four \(q\)'s temporarily disregarded in the exterior face prices, the 20 marks have six incidences each and no face contains two marks by YM-R253 Section 1. Of these 120 faces, 28 belong to the optimized block. They are the 20 noncenter \(A,B\) routes and the eight shared \(C\) routes. Thus 92 exterior faces initially contribute \(1-\operatorname{Re}M\) apiece. Their total is
\[
  92-6\sum_{A,B}\operatorname{Re}F_i+
       \sum_{A,B}\operatorname{Re}F_i+
             \operatorname{Re}(b_{C+}+b_{C-}-2)
       =90-\sqrt2-5\sum_{A,B}q_i\cdot b_i .
\]
This is an accounting identity for the 92 exterior faces. The formula uses no identity substitution in the 36 optimized faces.

Each \(q_i\) has one face belonging to the 36, three previously flat exterior faces, and two of the 92 exterior faces. The incidence and traces can be verified in the following table.

| New link | Face in the 36 | Three previously flat faces | Two mixed exterior faces and their new traces |
|---|---|---|---|
| \(q_{A\sigma}\) at \(\sigma\nu\) | \(\mu\nu\) toward zero | \(\mu\nu\) outward and both \(\mu\lambda\) | the two \(\mu\rho\) faces, with \(\operatorname{Re}(q_{A\sigma} M_{B\xi}(\sigma\nu))=q_{A\sigma}\cdot\widehat M_{B\xi}(\sigma\nu)\) |
| \(q_{B\sigma}\) at \(\sigma\rho\) | \(\mu\rho\) toward zero | \(\mu\rho\) outward and both \(\mu\lambda\) | the two \(\mu\nu\) faces, with \(\operatorname{Re}(q_{B\sigma}\bar M_{A\xi}(\sigma\rho))=q_{B\sigma}\cdot\widehat M_{A\xi}(\sigma\rho)\) |

Here \(\xi=\pm1\). For the first mixed face start by traversing \(q_A\), then the upper \(B\) mark. For the second the lower \(A\) mark is the return edge. All other edges of these exterior faces are identity. The four transverse bases \(\pm\nu,\pm\rho\) have pairwise lattice distance two, so the new \(\mu\)-links never share a square. The eight mixed faces are distinct. The remaining exterior correction per \(q_i\) is \(3(1-\operatorname{Re}q_i)\) plus the sum of \(\operatorname{Re}\widehat M-q_i\cdot\widehat M\) over its two mixed faces. All eight mixed hats have real part \(c\). Including the 36 optimized faces, the resulting price is
\[
 138-7\sqrt2+8c-
 \sum_{A,B} q_i\cdot \left(3+5b_i+
                  \sum_{\text{two opposite-family mixed hats}}\widehat M\right).
\]
The four choices \(q_i\) in Section 1 align with the four vectors in parentheses. This gives \(S_1\).

### 3. Fifty-two compatible outer links

In each \(A,B\) row let the five first-shell transverse displacements in the mark table be \(u,\pm j,\pm k\), where \(u\) is the outward \(\mu\) displacement, \(j=\rho\) in \(A\) and \(j=\nu\) in \(B\), and \(k=\lambda\). Add links parallel to the mark of that row, with exactly the same directed orientation, at the 13 locations
\[
 2u,\quad \pm2j,\quad\pm2k,\quad
 u\pm j,\quad u\pm k,\quad \pm j\pm k .
\]
These links lie outside every prescribed transport. The side edges of a prescribed route touch one of the endpoints listed in YM-R250. None of the new links touches such an endpoint. Indeed the \(A\) outer links have transverse coordinates \((\mu,\rho,\lambda)\) of absolute-coordinate sum two and \(\mu\le0\), while \(B\) outer links have coordinates \((\mu-1,\nu,\lambda)\) of absolute-coordinate sum two and \(\mu\ge1\), with the coordinate \(\mu\) measured from the center base. The listed selected endpoints in the corresponding half have transverse sum at most one. An opposite edge of an \(A,B\) route has transverse sum at most one and a \(C\) opposite edge has direction \(\mu\). Thus neither center nor noncenter transport changes.

For a link at a doubled displacement there is exactly one nearest first-shell neighbor. At a sum of two different coordinate displacements there are exactly two. Every outer link has six neighboring parallel positions, one for each of its incident squares. All its other parallel neighbors have value identity. In its own row this follows by listing the five first-shell sites, the zero site and the distances above. The opposite signed row on the same axis occupies a different unit segment along that axis, so its links cannot be opposite edges of an outer square. The 13 locations have even transverse parity and no two are nearest neighbors, including across the periodic seam on even periods. Hence distinct outer links in one row cannot occur on the same face. The two row families cannot share a square because their perpendicular \(\nu,\rho\) edges are on different \(\mu\) layers.

All perpendicular sides of each of these outer squares have value identity. In family \(A\), a perpendicular \(\rho\) link in family \(B\) has \(\mu\ge1\), whereas the \(A\) edge has \(\mu\le0\). A perpendicular modified \(\mu\) edge can only be the center, a \(C\) internal edge or one of the four \(q\)'s. All run from level zero to one. Intersection with an \(A\) outer square in \(\mu\nu\) would therefore require an outer position at level zero. Its transverse pair \((\rho,\lambda)\) has absolute sum two, whereas the bases of all such \(\mu\) edges have \((\rho,\lambda)\) of sum at most one. For a \(B\) outer square the same verification uses level one and the pair \((\nu,\lambda)\). The claim about the transverse sum uses only modified edges. Any other perpendicular \(\mu\) edge there, including an unmodified opposite edge on a \(C\) route, is identity and outside the adjustable set. There are no modified \(\lambda\) edges. These checks include the inner seven links at their minimizing values. They also show why none of the eight mixed \(q\)-mark faces counted in Section 2 is disturbed.

Thus each outer variation only replaces six prices on squares with identity perpendicular sides, with no repeated square among the 52 variations. If the \(k=1\) or \(2\) first-shell hats adjacent to one location are \(M_1',\ldots,M_k'\), put \(V=6-k+\sum M_\alpha'\). The previous trace sum on its six faces was \(\operatorname{Re}V\). Its maximum is \(|V|\), attained by the hat \(V/|V|\) on that outer link. Conjugating both directions in a \(B\) row leaves their scalar product unchanged. The real part is positive, so division is legitimate.

### 4. Summing the saving

The exact new trial price equals \(S_1-\sum_{\text{52 sites}}(|V|-\operatorname{Re}V)\) with the tables above. Write the five hat imaginary parts of a row as \(f,v',-v',w',-w'\), with \(|v'|=|w'|=s\). Then
\[
 |V|-\operatorname{Re}V
       =\frac{|\operatorname{Im}V|^2}{|V|+\operatorname{Re}V}.
\]
For four doubled mixed or shared sites the sum of squared numerators is \(4s^2\), and their denominators are at most \(5+c+\sqrt{26+10c}<11\). For the four mixed-plus-shared sites the real part is four, the imaginary norm is at most \(2s\), and the sum of squared numerators is \(8s^2\). The denominators are at most \(4+\sqrt{16+4s^2}<17/2\). For the four outward-plus-mixed-or-shared sites the sum of squared numerators is \(4|f|^2+4s^2\), and the denominators are bounded by \(6+4+1+c<23/2\). The doubled outward site contributes a further nonnegative amount. Summing these bounds over the four rows proves the stated upper price \(S_2\), without any orthogonality assumption between the two canceling pairs in one row.

For elementary numerical bounds, \(707/1000<d<708/1000,\ 426/1000<c<427/1000,\ s>903/1000\). Squaring gives \(N_w>782/100\) and \(N_v>911/100\). Thus \(S_1<97.66\), whereas \(4s^2(4/11+16/17+8/23)>5.39\) since \(s^2=1-c^2>1-(427/1000)^2>817/1000\). This gives the stated strict bound \(S_2<92.3\).

### 5. Seam, shrinking event and tangent

The seven internal links, 20 marks, four \(q\)'s and 52 outer links give 83 adjustable links. Every face touching them fits in the coordinate rectangle with \(\mu\in[-3,4]\) and the other three coordinates in \([-3,3]\). The extreme \(B\) site is at level three, with its last neighbor at level four. Each coordinate list injects modulo every period at least eight. At period eight in \(\mu\), the extra periodic edge between the two ends of the list belongs to none of the counted faces. Indeed a face meeting an \(A\) or \(B\) outer link uses a \(\mu\) step only between successive levels in the displayed interval. For nearest transverse parallel neighbors in \(A\) their coordinate differences are at most four, as they are after subtracting the \(B\) base in \(B\). No such difference can become an additional unit step modulo a period at least eight. The sets of occupied \(\mu\)-levels of the \(A\) and \(B\) edges are respectively \([-2,0]\) and \([1,3]\), disjoint also modulo eight. Translation on the torus gives the same chart across any choice of seam.

In both the frozen and exterior events take only the links between consecutive coordinates of the lifted rectangle. In particular exclude the extra wrapping edge from level four to level minus three at period eight. All coordinate-order paths and elementary faces compared along them lie in this open rectangle. Use the shrinking local event of YM-R259 with this rectangle and the present trial. At \(h_t=t^{-1/3}\), freeze every link except the 83 adjustable ones. The frozen edges can all be brought within \(h_t\) of identity with probability \(1-o(1)\) on the running tori in YM-R174. In the coordinate-order construction, each elementary step needs at most \(7+6+6=19\) plaquettes for the ordered-path comparison. The event that all the rectangle's elementary plaquettes have chord distance at most \(h_t/19\) implies the frozen event. Apply the one-plaquette moment of YM-R174 and a union bound over the fixed rectangle. Given such frozen links, product Haar balls on the 83 variables in an aligning gauge have probability at least a constant times \(h_t^{249}\) under product Haar and cost at most \(S_2+O(h_t)\) on all touched Wilson faces. Their conditional Gibbs denominator is at most one in the nonnegative price convention. The logarithmic probability rate of this neighborhood is therefore at least \(-S_2\). On any fixed admissible torus one can use a shrinking product neighborhood of the entire trial. For the exterior event require just the exterior links of the rectangle to be within the stated distance in some gauge. This event contains the trial restriction, even if some of the 83 varied links belong to other integrated blocks. Passing to the marginal therefore preserves the lower probability bound.

In the aligned neighborhood the six vectors differ from their exact targets by \(O(h_t)\). Extending the specified free-mark velocity by normalized tangent projection gives \(e_4+O(h_t)\) in the single differentiated target, while the determinant's three input rows remain fixed exactly. The conditional estimates in YM-R259 Sections 3–5 now apply with this event and the smaller probability cost. This changes the lower moment rates in the Result without a modification of the invariant test or its energy argument.

For the diagonal estimate, YM-R253 Section 3, (4), requires only an exterior link incident to the target block. Its multiplicity is at least one and its contribution to the inverse diagonal is at least \(432t^2 n_{ba} C_b^{\rm opt}\) when the optimal coefficient is large. It needs no motion of any mark. The six targets and their saturated neighborhood are unchanged, so the optimal coefficient lower bound of YM-R250 (2) still applies for each fixed small tolerance on the shrinking event. Use the new probability price and then decrease the tolerance. This yields the claimed diagonal rate even with the four prescribed \(q\) links and unchanged \(C\) edges.

## Not done / not checked

GAP: The trial gives an upper bound on the minimum achievable Wilson action at this frustrated exterior. Its local probability estimate leaves the sharp large-deviation rate and the sharp inverse-moment threshold open. A large pointwise inverse cost does not determine the interacting entropy inequality, the actual optimizing fields or the physical mass gap. The incidence and numerical bounds await independent review.

## Resume here

The exact 52-site sum keeps the imaginary part of the outward marks and the angles between the shared and mixed pairs. Further minimization over the first-shell field or an extension to more distant links would require accounting again for every face whose cost changes.
