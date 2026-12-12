# YM-R256 | Two families of Wilson chains and a bounded gauge forest

## Result

Take the periodic fundamental \(SU(2)\) law at \(t>0\) with face price \(t(1-\operatorname{ReTr}(U_p)/2)\) on periods \((m,2m,2m,2m)\), even \(m\ge8\). Write \(V=8m^4\). After the \(V\) selected links of YM-R240 there is a simultaneous choice of \(P\) more links, called centers, with the following counts.
\[
 \begin{array}{c|c|c|c}
 &P&\text{number of chains}&\text{centers per chain}\\ \hline
 \text{cycles}&3V/16&3m^3/2&m\\
 \text{open paths}&(3V/16)(1-1/m)&3m^3/2&m-1
 \end{array}
\]
Conditional on the other residual links the groups are independent. There is **one** shared selected spin per consecutive pair. The open paths admit YM-R252 directly. The cycles admit its variance and logarithmic Sobolev bounds within a constant factor under the sufficient condition
\[
         \delta_m=(e^{2t}-1)(1-e^{-2t})^{m/2-1}\le1/100.             \tag{1}
\]
At \(m=LM\), fixed \(L\), \(t\sim a\log M\), the conditional entropy allowance of YM-R252 fits both constructions eventually for
\[
  0<a<\frac{2}{4+\beta},\qquad \beta=\frac{18}{7}(1-2/\pi).
\]
This includes the program's fundamental \(SU(2)\) leading slope \(11/(3\pi^2)\). No estimate at a given finite coupling is inferred from the leading slope.

A forest of 16-site trees leaves \(2V-P+V/16\) group coordinates. This ties \(15V/8\) on cycles and exceeds it on open paths. With trees of 32 sites it leaves
\[
           2V-P+V/32=
 \begin{cases}
              59V/32 &\text{for cycles},\\
              (59/32+3/(16m))V &\text{for open paths}.
 \end{cases}                                                        \tag{2}
\]
Both numbers are strictly less than \(15V/8\) even at \(m=8\). The packing in YM-R245 leaves at least \(15V/8\) coordinates even before adding its root count. The 32-site construction has depth at most six. Gauge reduction preserves the weighted entropy test on invariant functions at the same parameter. The energy coefficient on each retained coordinate dominates the pre-forest diagonal lower estimate. The chain integration has its own derivative cost. Section 8 gives a family of partial cuts with center density tending to \(3/16\) and a uniform inverse diagonal bound of order \(o(\theta)\) at the shortest entropy time. It also gives a fixed three-center construction improving the count with a bounded forest on every indicated box. The coordinate count alone gives no ordering of the entropy costs for different packings.

## Labels

**conjectured**. Paper construction using the binary matching in YM-R190 and YM-R240, the chain estimates in YM-R252 and the gauge-coordinate argument in YM-R245. We give the incidence and seam checks, the extra comparison for cycles and the forest explicitly. The leading coupling convention is that of the program's lattice notes. No measurements or formal replay.

## Evidence

### 1. The selected neighbors

Use coordinates \((s,u,v,h)\) in directions \(1,2,3,4\), respectively. All link counts use the positive representative even when we describe an edge from its other end. The first matching has the following undirected edges on the binary cube, with all translates by even coordinates and both incident links along the indicated axis at each matched site.
\[
\begin{array}{c|cc}
 \text{axis}&\text{type 0}&\text{type 1}\\ \hline
 1\ (A)&0000-1000&0111-1111\\
 2\ (B)&0010-0110&1001-1101\\
 3\ (C)&0001-0011&1100-1110\\
 4\ (D)&0100-0101&1010-1011
\end{array}                                                         \tag{3}
\]
Denote these eight binary types by \(A_0,A_1,\ldots,D_1\). Each physical face has exactly one selected link. By YM-R240 Section 1 the six selected neighbors of any residual link consist of the two selected links incident to each endpoint, together with the two parallel translates in the unique missing direction. The three pairs have three distinct axes. These facts also follow by flipping a single transverse parity bit to reach one of the two complementary selected triples.

**Centers along axis 1.** Fix \(s,u,v\) all even. At every odd \(h\) take the positive 1-link from \((s,u,v,h)\). Its two parallel neighbors are \(A_0\) links at \(h-1,h+1\). Its first endpoint has the \(C_0\) pair in direction 3 and its second endpoint has the \(B_1\) pair in direction 2. An \(A_0\) link with even starting \(s\) is shared by consecutive centers in this chain, through the two different faces on opposite sides in direction 4. Those with odd starting \(s\) are unused. Each \(C_0\) link meets just one first endpoint, at its even \(v\) end. Each \(B_1\) link meets just one second endpoint, at its even \(u\) end. Hence these four neighbors per center belong to that center alone. There are \(m^3/2\) cycles of length \(m\), labeled by the fixed even triple.

**Centers along axis 4.** For every \(s\), odd \(u,v\) and even \(h\), take the edge from \((s,u,v,h)\) to \((s,u,v,h+\sigma_s)\) where
\[
          \sigma_s=(-1)^{s+\lfloor u/2\rfloor+\lfloor v/2\rfloor}.   \tag{4}
\]
Use coordinate representatives starting at zero. Adding \(m\) to \(s\) or \(2m\) to either \(u\) or \(v\) preserves the sign. A step of one in \(s\) reverses it, as does a step of two in \(u\) or \(v\), including steps across a seam. This uses even \(m\).

Fix odd \(u,v,w\). Equivalently these centers form the edges \(T_s I_s\) for all \(s\), with
\[
                I_s=(s,u,v,w),\qquad T_s=(s,u,v,w-\sigma_s).
\]
For fixed \(s,u,v\), translation by \(\sigma_s\) bijects even and odd fourth coordinates. Thus the new description enumerates the same centers exactly once. Define \(E_s=2,\ F_s=3\) for even \(s\), and \(E_s=3,\ F_s=2\) for odd \(s\). The neighbors in (3) are as follows.

* At \(I_s\) the two \(A_1\) links run to \(I_{s-1},I_{s+1}\). The shared link \(I_s I_{s+1}\) occurs with the two centers in **different faces**. The two centers leave the odd layer \(w\) on opposite sides because \(\sigma_{s+1}=-\sigma_s\). This includes \(s=m-1\).
* At \(T_s\) both incident links of axis \(E_s\) are selected, of type \(B_0\) or \(C_1\), respectively. Their endpoint with both \(u,v\) odd determines the unique center.
* The two parallel selected links have endpoints \(T_s\pm e_{F_s}, I_s\pm e_{F_s}\) with the same sign, of type \(D_0\) or \(D_1\), respectively. Conversely fix such a selected 4-link. Its two potential centers are at transverse offsets \(\pm e_{F_s}\) from the even fourth-coordinate endpoint. These candidates differ by two in the \(F_s\) coordinate, so their signs in (4) are opposite. Exactly one points along the prescribed fourth-coordinate edge from its even endpoint. This also works when that edge joins \(2m-1\) to zero.

There are \(m^3\) cycles of length \(m\) labeled by \((u,v,w)\). The used types \(A_1,B_0,C_1,D_0,D_1\) are disjoint from \(A_0,B_1,C_0\) used by the first family. The only repeated neighbors in either family are the indicated axis-1 links. Each repeated neighbor is shared by precisely two consecutive centers and has just one route per center. Since a face has only one selected link, the different-face check proves that no face contains two centers.

### 2. Counts and conditional law

Write \(T=3m^3/2\). In the cycle construction each chain has \(m\) shared selected links and \(4m\) unshared selected links. It uses \(6m\) links in total and \(30m\) faces. There are \(V/16\) unused selected links, all of type \(A_0\). This agrees with \(P=mT=3V/16\).

For open paths delete the center at \(h=1\) from each first-family cycle and the center at \(s=0\) from each second-family cycle. Deletion here means returning that link to the exterior. No action term is dropped. A chain now has \(N=m-1\) centers and \(5N+1=5m-4\) selected links. Its two former shared neighbors of the deleted site each remain assigned to one endpoint. The four former unshared selected neighbors become singletons. This gives \(6N+1\) links and \(30N+6\) faces per open group, \(V/16+4T\) singletons and \(P=(m-1)T\). Thus \(P>V/8\) for a single deletion on each cycle at every size considered. This comparison need not hold for the more frequent cuts of Section 8.

Assign every face to the group of its selected link, including a singleton when appropriate. Every face through a center is assigned to that center's group. No face couples two groups. Hence the conditional density and Haar reference both factor by groups at a fixed exterior. In the exponent for a selected spin \(y\), the vector paired with \(ty\) is either \(b\), \(b+Ox\) or \(b+Ox+O'x'\), according to whether that link has zero, one or two assigned centers. The vector \(b\) sums the six, five or four routes through the exterior only. Only the last case is a bond with \(|b|\le4\). The other fields have \(|b|\le6\) or \(|b|\le5\) and contribute a constant or a one-site factor. The maps \(O,O'\) are real orthogonal, from multiplication by fixed unit quaternions and possible inversion. In the last case \(x,x'\) are consecutive centers. Integrating \(y\) gives precisely the function \(j\) of YM-R252 (1) at \(t\) times this vector length. In particular each center conditional on the others has six factors of the kind in YM-R244. This verifies the analytic hypotheses for the open groups.

Within the class of single-factor open paths and cycles in which all shared selected links correspond to consecutive pairs and each occurs on two distinct routes, the total number of shared links is at most \(P\). The number of selected links used is therefore at least \(6P-P=5P\). The cycle density \(3/16\) lies \(1/80\) below the resulting upper bound \(1/5\). We do not assert optimality over that class.

### 3. Closing the chains at sufficiently large periods

Use \(C,\Lambda_X,L_1\) of YM-R252, the open center variance and entropy coefficients and the one-site entropy bound. Its convention is \({\rm Ent}\,f^2\le\Lambda\mathbb E|df|^2\). In a cycle choose two opposite centers \(L,R\). The integrated center law has one-site factors and one bond \(V(x,y)=j(t|b+Ox+O'y|)\) per consecutive pair. The ratio of the largest to smallest value in either argument separately is at most \(e^{2t}\) by YM-R252 Section 1.

Consider one arc of \(d=m/2\) bonds between the chosen sites. Integrate its \(d-1\) interior sites, with any positive one-site weights. The resulting function of the endpoint values is \(K(x,y)\), with endpoint weights omitted. First leave out the last bond. Starting from \(x\), the normalized law on the interior variables is a forward Markov chain. Each of the \(d-1\) transitions is proportional to
\[
                         V_i(z,z')\,Q_i(dz'),
\]
where \(Q_i\) is a probability formed by the next site's weight and the integral over its successors, independent of \(z\). Thus every row dominates \(e^{-2t}Q_i\). Subtracting this common part at each step bounds the total variation distance between the last interior laws \(\nu_x,\nu_{x'}\) by \((1-e^{-2t})^{d-1}\) for any two starts.

Now \(K(x,y)=Z(x)\int V_d(z,y)\,d\nu_x(z)\), where \(Z(x)\) is independent of \(y\). The integral at one start is at most \(1+\delta_m\) times the integral at any other start. Indeed their difference is bounded by the oscillation of the last bond times the total variation distance, and the smaller integral is at least the infimum of the bond. Consequently
\[
              \frac{K(x,y)K(x',y')}{K(x',y)K(x,y')}
                         \le(1+\delta_m)^2 .                         \tag{5}
\]
The two arcs share only their endpoints. Multiplying their cross ratios gives at most \((1+\delta_m)^4\) for the effective bond between \(L,R\). The joint density \(z\) relative to the product of the two actual marginal laws lies between \((1+\delta_m)^{-4}\) and \((1+\delta_m)^4\) by integrating the two cross-ratio inequalities as in YM-R252 Section 2. Under (1), \(|z-1|\le1/16\).

The maximal correlation between the two anchors is then at most \(1/16\), by integrating centered unit functions against \(z-1\). Fixing either one leaves an open chain with modified endpoint weights. Each conditional on a single remaining center still has its full six factors. Thus the two conditional variances are bounded using \(C\), and their sum controls \((1-1/16){\rm Var}\,f\) by the projection calculation of YM-R252 Section 5. A center variance coefficient of \(3C\) suffices on the cycle. By YM-R252 (11)–(12) the entropy is at most the sum of the two conditional entropies plus \((8/16){\rm Var}\,f\). Hence \(2\Lambda_X+3C/2\le3\Lambda_X\) suffices for the cycle since \(\Lambda_X=2(L_0+C)\ge2C\) by YM-R252 Section 7.

For either construction use the following common coefficients, with (1) imposed only for the cycles.
\[
       C_b=\tfrac13+3(1+t^2)C,\qquad
       \Lambda_b=L_1(1/3)+3(1+16t^2)\Lambda_X .                      \tag{6}
\]
In fact the restoration of selected spins in YM-R252 Sections 6 and 8 uses only the incidence counts of at most two centers per selected spin and six selected spins per center. They are unchanged. For singletons use \(1/3,L_1(1/3)\). The constants in (6) are bounded independently of \(m\) by a polynomial in \(1+t\) times \(e^{(4+\beta)t}\).

### 4. Incidences and the exterior score

For an exterior link \(e\) let \(n_{be}\) count the faces through it assigned to block \(b\). A rule giving every incidence is to take the two parallel neighbors and the four endpoint neighbors of \(e\) using (3), then apply the unique assignment in Sections 1–2 to each of the six selected links. The links are distinct. Count repetitions of a block name with multiplicity. In particular
\[
       \sum_b n_{be}=6,\qquad
       n_{be}\le
         \begin{cases}
            1&\text{for a singleton},\\
            3&\text{for a chain}.
         \end{cases}                                               \tag{7}
\]
To verify the bound on repetitions, first take the cycle packing and any exterior \(e\).

For a first-family chain fix the even triple \((s,u,v)\) of Section 1. In any even layer of the fourth coordinate, its only selected edge is the 1-link joining the two sites over \((s,u,v)\) and \((s+1,u,v)\). In an odd layer there are two links along axis 3 incident to the first site and two along axis 2 incident to the second. These are all its links of the first matching.

* For \(e\) in direction 4 there is no parallel contribution, and the even and odd endpoints give at most one and two.
* For \(e\) in direction 1 in an even layer, at most one parallel translate can be that layer's selected edge. Both endpoint contributions together are at most two. In an odd layer, if both parallel translates belong to the chain then \(e\) itself is a center, excluded here. An endpoint contributing two must be one of the two sites just specified. Its neighbor along direction 1 either makes the center with it or lies outside the two columns, contributing zero. Otherwise the two endpoints give at most one each.
* In directions 2 or 3 in an even layer, at most one endpoint can meet the unique selected 1-link of this chain, and at most two parallel translates contribute. In an odd layer, at most one parallel translate contributes, since the pair in the indicated direction is collinear and translates in the missing direction are transverse. An endpoint contributing two lies at the center of one of the indicated pairs. The residual edge must use the other transverse direction, so its other endpoint contributes zero. If neither endpoint contributes two, their total is at most two.

For a second-family chain use \(I_s,T_s,E_s,F_s\) from Section 1. A site contributes two incident selected links of this chain precisely at \(I_s\) or \(T_s\). The other contributing sites at index \(s\) are \(T_s\pm e_{E_s}\) and \(I_s\pm e_{F_s},T_s\pm e_{F_s}\), with one each.

* A residual 1-link cannot meet \(I_s\), since both incident 1-links there are selected. If it meets \(T_s\), its other endpoint is in the opposite even layer from \(T_{s\pm1}\) at the adjacent index, hence outside the chain's incident sites. So there are at most two endpoint contributions. At most one parallel translate can lie on the fixed 1-line of the \(I_s\).
* A residual 4-link cannot meet \(I_s\pm e_{F_s}\) or \(T_s\pm e_{F_s}\), where direction 4 is selected. Meeting both \(I_s,T_s\) would make it the center. Meeting just one contributes two with zero from its other endpoint. In that case both transverse coordinates are \(u,v\), so parallel translates in index \(s\) cannot meet the chain's 4-links, and translates at fixed \(s\) would need the center's fourth-coordinate interval, excluded here. If neither endpoint is \(I_s,T_s\), at most one endpoint contribution is possible, at \(T_s\pm e_{E_s}\). Now both parallel translates may contribute, including a pair in the adjacent indices \(s-1,s+1\), still giving at most three altogether.
* In direction \(E_s\), a residual link cannot meet \(T_s\). Meeting \(I_s\) contributes two and the other endpoint contributes zero. Otherwise the two endpoints contribute at most two altogether. At index \(s\) the selected pair in this direction is collinear. Neither adjacent index has an \(E_s\)-directed selected edge of this chain, so there is at most one parallel contribution.
* In direction \(F_s\), only translates to adjacent indices \(s\pm1\) can contribute parallel edges. Those are in the even layer \(w+\sigma_s\), distinct from both incident layers \(w,w-\sigma_s\) at \(s\). A link with such a parallel contribution therefore has no endpoint contributions. Otherwise the endpoints together give at most three, since the only two sites contributing two differ in coordinate 4.

The periods prevent separation two from identifying sites in any of these checks. Opening the cycles cannot increase a chain's contribution on a previous exterior link. Each newly exterior link sees its two formerly shared neighbors on the remaining path and four distinct singletons. This proves (7). The value three occurs, for example, on the residual link from \(I_s\) to \(I_s+e_{F_s}\) of a second-family chain, with \(s=2\). There are two \(A_1\) neighbors and one \(D\) neighbor parallel to the center belonging to that chain. This example also survives opening.

For an exterior tangent \(\xi\) put \(L_b(\xi)=\sum_e n_{be}|\xi_e|^2\). The derivative \(s_{b,\xi}\) of the unnormalized block log weight and its internal gradient obey
\[
 |s_{b,\xi}|^2\le3 f_b t^2 L_b(\xi),\qquad
 |d_b s_{b,\xi}|^2\le36t^2 L_b(\xi),                                \tag{8}
\]
where \(f_b=30m,30m-24,6\) for a cycle, open group or singleton. Indeed differentiate the original quaternion products, before any changes of variables depending on the exterior. Each face has at most three exterior links, at most two internal links and derivative in a single link of norm at most \(t\). A mixed derivative in two different links has the corresponding product bound. Cauchy on each face and then on the \(f_b\) faces gives the first bound. For the second, at most six faces enter each internal derivative, and a face is counted at most twice in summing over the internal links. This gives \(6\cdot3\cdot2\) even when the same exterior link occurs through several routes.

By the entropy comparison of YM-R252 Section 9, with \(g=\mathbb E[h\mid\text{exterior}]\), we may use the diagonal exterior coefficient
\[
 B_e^{-1}=1+4t^2\sum_b n_{be}\Lambda_b\min(3 f_b,36\Lambda_b).
                                                                    \tag{9}
\]
This uses the logarithmic Sobolev score bounds and (8). In particular, with \(\Lambda\) the common larger bound in (6),
\[
       B_e^{-1}\le1+24t^2\Lambda\,\min(90m,36\Lambda).
\]
The second branch gives a bound uniform in \(m\) at fixed coupling where the indicated construction applies. At running \(t\sim a\log M\) put \(r=a(4+\beta)\). The displayed upper bound is at most \(M^{r+\min(1,r)+o(1)}\) at fixed multiplier. It need not be bounded by a constant on that trajectory. The estimate gives no joint inverse moments at the smaller costs of YM-R241.

### 5. The slope and the entropy time

The lattice notes in `documents/mono-notes/topics/yang-mills-lattice.tex` use \(1-\operatorname{ReTr}/2\) in the fundamental \(SU(2)\) case, with weight \(e^{-\beta_{\rm lat} E}\). See `ym:wilson-energy`, `ym:wilson-measure`, `ym:slope` and `ym:scaling-law`. Thus \(t=\beta_{\rm lat}\) here. The program's leading logarithmic coefficient \(a=11/(3\pi^2)\) is below \(77/190<2/(4+\beta)\), using \(31/10<\pi<22/7\), whose upper bound gives \(\beta<72/77\). For **two** bonds per cut, multiplying the comparison of YM-R252 (4) for the two factors would give a cost of order \(e^{8t}\) up to powers of \(1+t\), so that sufficient slope test would require \(a<2/(8+\beta)\), which this coefficient exceeds. Our construction has one bond per cut.

For fixed \(L\), \(m=LM,\ t\sim a\log M\), the bound
\[
 \delta_m\le e^{2t}\exp(-(m/2-1)e^{-2t})
\]
tends to zero whenever \(a<1/2\). Thus (1) holds eventually in the slope range of the Result. The condition \(\theta\ge2\max_b\Lambda_b\) of YM-R252 holds at every distance in YM-R238 Section 5 eventually, since the shortest-step \(\theta\) is at least a constant times \(M^2/(\log M)^3\) and \(r<2\). This version of the derivative estimate does not charge the full oscillation across the group. At a finite box the cycle comparison uses (1) and the entropy test still requires the stated lower bound on \(\theta\). The open-path comparison removes the need for (1).

The use of the leading coefficient is a check of the specified trajectory's normalization. It does not construct that trajectory or supply the absolute exterior cost. The exterior entropy supremum uses mean-one invariant likelihoods and their exact pointwise mean with the diagonal form (9) at the original \(\theta\).

### 6. A compatible bounded forest

Partition into the 16-site cubes of YM-R245, using consecutive pairs \(\{2j,2j+1\}\) in each coordinate. At fixed first-coordinate bit the three-bit internal graph after the first matching consists of the three paths from \(000\) to \(111\) with these interior pairs, as seen directly from (3).
\[
\begin{array}{c|ccc}
 s\text{ even}&100,110&010,011&001,101\\
 s\text{ odd}&100,101&010,110&001,011
\end{array}
\]
The additional direction-4 centers can delete only \(110\!-\!111\) inside either layer. Even deleting it in both leaves each layer connected. The additional direction-1 centers lie over \(001\), whereas the first matching takes direction 1 over \(000,111\). Use \(100\) as the bridge between the layers. In the lower layer every vertex lies within four steps of \(100\), since \(111\) can be reached through \(000,010,011\), and \(110\) is adjacent to \(100\). In the upper layer every vertex lies within three steps of \(100\), including \(110\) via \(000,010\). In both statements the path table gives the other vertices directly.

Choose a shortest-path tree to \(100\) in each layer using the graph with \(110\!-\!111\) deleted. Root the lower layer there and attach the upper one by the bridge. Each tree has depth at most four, with at most eight sites downstream from any edge. This removes \(15V/16\) group coordinates on every box.

For the 32-site construction pair consecutive cubes in the second direction. There are \(m\) elementary cubes along that axis and \(m\) is even. Join the lower-layer \(100\) of the first cube to the lower-layer \(000\) of the second by a positive 2-link. This interface link is exterior by (3) and the two center directions. The latter \(000\) is adjacent in its tree to \(100\) by the shortest-path construction. Root at the first cube's lower-layer \(100\). The depth is at most six and every downstream subtree has size at most 16. Counts (2) follow because the exterior had \(3V-P\) link variables and this forest has \(V-V/32\) edges. The counts differ from \(15V/8\) by a saving of \(V/32\) for cycles and \((1/32-3/(16m))V>0\) for paths.

More generally group the elementary cubes into rectangular arrays of at most \(k\) per direction by consecutive segments as in YM-R245, for fixed \(k\ge1\). This gives exactly
\[
                N_k=\prod_{j=1}^4\left\lceil n_j/(2k)\right\rceil
\]
components, where \(n_1=m,\ n_2=n_3=n_4=2m\). There are \(n_j/2\) elementary cubes in direction \(j\). Each interface has eight links, of which two are first-selected. Across direction 1 there is no center at an odd starting \(s\). In directions 2 and 3 no center of that orientation occurs. Across direction 4 at most two candidate edges have odd \(u,v\) on an elementary interface, so an exterior bridge always exists. Within a cube the tree diameter is at most eight. Crossing at most \(4(k-1)\) interfaces with the intervening paths gives a shortest-path tree of depth at most
\[
                     H_k=8+36(k-1).
\]
This leaves \(2V-P+N_k\) link variables. Taking \(k=m\) gives one tree and the same formula with \(N_k=1\), at a depth cost growing with \(m\). Even for an array spanning a full period, the tree may use the consecutive interfaces in that coordinate without the wrap. The general depth estimate can be loose at \(k=1\), where the explicit construction gives four. These constructions also prove connectivity of the exterior graph.

### 7. Gauge variables and quantitative derivative bounds

The new link variables are the coordinates of YM-R245. With \(A\) the forest, \(g_v\) the ordered product from the root to site \(v\), keep
\[
                        X_e=g_v U_e g_w^{-1}
\]
on each exterior link \(e=(v,w)\) outside \(A\). Put \(g=1\) at each root. In tree order changing the forest coordinates to the other \(g_v\)'s preserves product Haar. At fixed \(g\), translating the remaining links preserves Haar as well. The exterior law is gauge invariant by integration of the original Wilson law. Its density in the new coordinates is therefore the section value with all forest links set to identity, independent of the nonroot \(g_v\)'s.

Write \(J=dX/dU\) at that section. With \(W=\operatorname{diag}(B_e)\) from (9), the reduced form is \(\bar W=J W J^*\). On root-invariant likelihoods the energy of the pullback equals the energy with \(\bar W\), since the endpoint action is isometric, the coefficients are invariant and based transformations preserve \(X\). The entropy and the individual and pointwise ensemble normalizations are unchanged. In particular the exterior entropy supremum at \(\theta\) equals the one with \(\bar W\) at that same \(\theta\). Dropping the forest columns gives
\[
           JJ^*\succeq\bar W\succeq\operatorname{diag}_{e\notin A}(B_e).
\]
The first order follows from \(B_e\le1\) in (9). The direct columns each enter just one coordinate by an isometry. Thus the incidence estimate (9) gives an inverse bound on each retained diagonal block of \(\bar W^{-1}\), even when paths share tree edges.

For the upper bound, if the downstream subtree of a forest edge has \(q\) sites, it contains at most \(4q+1\) endpoints of retained exterior links, counted with multiplicity. The exterior degree is at most six and the subtree uses \(2(q-1)+1\) tree incidences including its parent edge. Differentiating the path products, the covector in any tree edge is a sum of at most \(4q+1\) rotated or reflected endpoint covectors. Cauchy and the two path lengths for each retained link give
\[
                JJ^*\preceq [1+2H(4q_{\max}+1)]I
\]
for depth \(H\) and maximum downstream size \(q_{\max}\). These bounds are \(265I\) for the 16-site trees and \(781I\) for 32 sites. For the general construction one may take \(H=H_k,\ q_{\max}\le(2k)^4-1\). For fixed \(k\) this upper bound is independent of \(m,t\). For the one-tree choice \(k=m\) it grows at most as \(O(m^5)\). The diagonal lower estimate is unchanged in all cases.

Finally the link counts include residual root gauges. If the forest has \(R\) components there are \(2V-P+R\) retained group coordinates, on which \(R\) root groups act. On a connected graph the generic stabilizer is the common center. To see this, first choose a spanning tree and gauge it to identity. The only remaining gauges act by common conjugation. On the contracted graph this last tree uses \(R-1\) links. Thus \(2V-P+1\ge2\) independent chord coordinates remain in the product Haar reference. Almost surely their imaginary quaternion parts are nonzero and nonparallel, so their common centralizer is \(\{1,-1\}\). The positive exterior density preserves this full-measure assertion. Thus the generic orbit quotient has real dimension \(3(2V-P)\). For the cycles this is \(87V/16\), compared with \(45V/8\) for the center count in YM-R245. This dimension count uses no differentiable coordinate chart on the exceptional gauge orbits.

### 8. Opening at controlled intervals

Let \(J\ge1\) be an integer upper bound on the number of centers in an open path, and put \(d=\lceil m/(J+1)\rceil\). On every \(m\)-cycle return exactly \(d\) centers to the exterior with cyclic distances as equal as possible, for example at indices \(\lfloor jm/d\rfloor\), \(0\le j<d\), starting at index zero. Use \(s\) as the cyclic index for the second family and \((h-1)/2\) for the first. These distances lie between two and \(J+1\), since \(m\) is even, \(d\le m/2\), and \(m/d\le J+1\). Hence the retained runs have lengths from one to \(J\) and there are \(d\) per cycle. Their counts are
\[
 P=\frac{3V}{16}\left(1-\frac d m\right),\qquad
 \text{singletons}=\frac{V}{16}+4Td,\qquad f_b\le30J+6 .
\]
No face is dropped. The old assignments only split or lose selected links. The newly exterior links each see four singletons and two previously shared neighbors, so (7) still holds. The forests of Section 6 remain in the exterior.

The inverse bound (9) now gives
\[
           B_e^{-1}\le1+24t^2\Lambda\,\min(90J+18,36\Lambda).
                                                                    \tag{10}
\]
This estimate is uniform in all links and exteriors for the constructed form. Put \(J=\lceil M^\gamma\rceil\), with
\[
                          0<\gamma<\min(1,2-r),
                 \qquad r=a(4+\beta)<2 .
\]
At fixed multiplier the loss in density is \(O(M^{-\gamma})\) and the inverse coefficient in (10) is at most \(M^{r+\gamma+o(1)}\). Consequently \(\theta\inf_e B_e\) tends to infinity even at the shortest entropy time. The same lower estimate survives the forest reduction on retained coordinates by Section 7.

For these cuts there is also the original variance argument of YM-R252 Section 6. The bound \(\gamma<1\) gives \(400(6J+1)t=o(M/\log M)\), so the needed likelihood oscillation follows at the full-field optimizers for every distance in YM-R238. The condition \(\theta\ge16\max_b C_b\) holds eventually by \(r<2\). Thus one can keep the tensor
\[
             W^{-1}=I+4\sum_b C_b{\rm Var}_b(s_{b,\cdot}).
\]
Its diagonal allowance uses (9) with \(C_b\) in place of \(\Lambda_b\), by (8). This proves the same inverse power estimate. The extra requirement \(\gamma<2-r\) is used for divergence of the scaled diagonal, separate from the oscillation and conditional variance requirements. Neither version bounds an entropy supremum summed over labels, links or distances by this divergence alone.

There are also fixed-length choices. For \(J=11\) one has \(d/m<1/6\) for every even \(m\ge8\), since \(d=1\) through 12 and \(d/m\le1/12+1/m\) above 12. Therefore the 32-site forest leaves fewer than \(15V/8\) coordinates. Even \(J=3\) suffices if one uses the bounded arrays with \(k=2\) in Section 6. Then \(d=\lceil m/4\rceil\), \(N_2/V=d/(64m)\), and
\[
            \frac{2V-P+N_2}{V}=\frac{29}{16}+\frac{13d}{64m}
                               <\frac{15}{8}.
\]
Indeed \(d/m=1/4\) when \(4\mid m\), and otherwise \(d/m=1/4+1/(2m)\le3/10<4/13\). For fixed \(J\) the power bound in (10) improves to \(M^{r+o(1)}\) and the forest constants stay bounded in \(m\).

## Not done / not checked

GAP: the exterior entropy cost with (9) or with the gauge-reduced form has no established bound of the required physical size. Smaller coordinate counts do not control this cost. Neither the cycle nor the open construction proves a physical seed, continuum existence or a mass gap. The bound \(P\le V/5\) is for the indicated single-factor incidence class only. An optimal packing in that class is open here.

## Resume here

Compare the derivative form on the two families using their explicit incidence lists and the actual conditional laws. In particular, can one improve the factor depending on the number of assigned faces in (9) without sacrificing the entropy time? A separate packing question is whether the remaining unassigned \(A_0\) links can be used to approach the single-factor counting limit.
