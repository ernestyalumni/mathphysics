# YM-R174 | Joint plaquette estimates and deleting a growing spatial region

## Result

A cell comparison bounds the joint exponential moment of **any chosen set** of Wilson plaquette prices. An elementary volume estimate suffices on the physical logarithmic trajectories. Applied to the moving-cut problem of YM-R173, it shows what a persistent cost would require. On most full physical cuts at macroscopic distances, deleting every link touching a deterministic spatial cube of side \(c_0(\log M)^{1/6}\) would lose only a vanishing fraction of the information about time zero. The estimate holds for any fixed positive logarithmic slope. The bound is simultaneous for all choices of a deterministic cube, in the sense of inequalities of mutual informations.

## Labels

**conjectured**. Paper argument with a parallel Codex investigation. The price comparison uses the positive slab argument of YM-R171. The deletion proof uses the two-transition lift and conditional contraction of YM-R173. We give the geometric and entropy details. No measurements, plateaux or physical phases assumed.

## Evidence

### 1. Softening an arbitrary collection of cells

On a periodic four-dimensional box with periods at least three and \(W\) sites, use the fundamental \(SU(2)\) Wilson integral with normalized Haar and parameter \(t\ge1\). For any set \(L\) of positive faces and \(0<\gamma<1\), with \(c_p=1-\operatorname{Re}U_p\),
\[
       \mathbb E_t \exp\!\left(\gamma t\sum_{p\in L}c_p\right)
       \le\left(\frac{Z((1-\gamma)t)}{Z(t)}\right)^{d(L)/W},
       \quad d(L)=\#\{\text{four-cells incident to }L\}\le4|L| .       \tag{1}
\]
The bound holds also with the unnormalized signed integral on the left divided by the **untwisted** \(Z(t)\), for a common transverse center twist on one time seam as in YM-R171. In this case the marked and original prices on the left are both signed, \(c_p=1-(-1)^{b_p}\operatorname{Re}U_p\). There is no twisted normalization claim.

Give each cell one quarter of each of its 24 two-face prices. Each face is in four cells. In the integral give every cell touching \(L\) the reduced coupling \((1-\gamma)t\), leaving other cells at \(t\). Every marked face is fully softened, and additional softening of unmarked faces can only increase the integrand. For arbitrary nonnegative cell couplings \(t_Q\), the cell integral is at most
\[
                           \prod_Q Z(t_Q)^{1/W}.                   \tag{2}
\]
To see this, slice first in the twist direction. In each single slab the lower and upper internal face weights are identical functions of their respective spatial fields. The crossing weights with temporal links set to identity give a product of positive semidefinite kernels \(e^{a_e x_e\cdot y_e}\) times constants, with \(a_e\ge0\). The spatial pattern need not be uniform. Averaging over the temporal links projects to the site-invariant space and commutes with the kernel, by simultaneous gauge invariance. Conjugate by the common internal weights. The slab operators \(A_s\) are positive and Hilbert–Schmidt. A seam twist is one final unitary center move, since the spatial center seam field is closed. For period \(m\), Schatten Hölder bounds the integral by \(\prod_s(\operatorname{Tr}A_s^m)^{1/m}\). Each trace repeats the corresponding slab pattern without twist. Slice each repetition along another axis. To make the iteration explicit, let \(\mathcal Z_b(a)\) denote the cell integral with pattern \(a=(t_Q)_Q\). Define \((R_{j,s}a)(x_1,\ldots,x_4)\) by replacing \(x_j\) in the cell index by \(s\). In a slab the internal weight on one end is the exponential of minus the sum of the plane prices there, each weighted by the sum of \(t_Q/4\) over incident cells **in this slab**. The other end has exactly the same pattern. Each crossing price is internal to this slab in the time direction and receives the sum over its incident cells. Thus multiplying slab kernels restores all cell terms, including the two incident slabs at every spatial boundary face. In particular
\[
 \operatorname{Tr}A_s^{N_j}=\mathcal Z_0(R_{j,s}a),\qquad
 \mathcal Z_b(a)\le\prod_{s=0}^{N_j-1}\mathcal Z_0(R_{j,s}a)^{1/N_j}.
\]
For the first axis use the chosen seam. The closed transverse signs preserve each inner price separately, giving the final unitary \(H_b\) in \(\operatorname{Tr}(A_0\cdots A_{N_j-1}H_b)\). Hölder uses \(\|H_b\|_\infty=1\) and needs no commutation. All later steps have \(b=0\). For different axes the pattern replacements commute. After four steps a choice \((s_1,\ldots,s_4)\) gives the constant pattern \(a(s_1,\ldots,s_4)\) with exponent \(1/W\). For instance one exceptional cell therefore gives one factor at its exceptional coupling and \(W-1\) at the other coupling, all to the same power. The links in a repeated pattern remain coupled through the full integral. No independence between cells was used. Explicitly the first Hölder bound is
\[
 |\operatorname{Tr}(A_0\cdots A_{N_j-1}H_b)|
 \le \|H_b\|_\infty \prod_s\|A_s\|_{N_j}
 = \prod_s(\operatorname{Tr}A_s^{N_j})^{1/N_j}.
\]
The center multiplication commutes with spatial site gauges. This proves (2) for the untwisted law and the specified closed seam, without a parity condition. Dividing by \(Z(t)\) proves (1).

Here is a self-contained uniform estimate when \((\log t)/m\) is bounded and \(m\) is a box side. Let \(V=W/m\) and \(j(s)=\int e^{-s(1-\operatorname{Re}u)}\,du\). The sphere radial integral gives \(j(s)\le C(1+s)^{-3/2}\), by \(1-\cos\theta\ge2\theta^2/\pi^2\) and \(\sin\theta\le\theta\). Drop all the spatial prices and one layer of temporal prices. For fixed temporal links, integrate spatial links successively starting at an open end of the remaining chain. Each integration across an edge produces \(j(s)\), giving \(Z(s)\le j(s)^{3V(m-1)}\). For a lower bound, set a spanning tree to identity by Haar changes of variables. There are \(3W+1\) independent chord coordinates in the reference measure. Requiring them within chord distance \(t^{-1/2}\) of the identity has probability at least \((c t^{-3/2})^{3W+1}\). Each plaquette has \(t c_p\le8\) there by the triangle inequality. Hence
\[
  \frac1W\log\frac{Z((1-\gamma)t)}{Z(t)}
    \le C_\gamma+\frac{3(3V+1)}{2W}\log t.                       \tag{3}
\]
When \((\log t)/m\le A\), (1) therefore gives
\[
            \mathbb E_t e^{\gamma t\sum_{p\in L}c_p}
                         \le e^{C_{\gamma,A}|L|}                 \tag{4}
\]
with \(C_{\gamma,A}=4(C_\gamma+6A)\) sufficient. The same is true for the signed comparison specified above. Alternatively the **total** neutral moment of YM-R83d, uniform plaquette curvature, would remove the bound on \((\log t)/m\) in (4). The physical argument here needs only (3).

### 2. A conditional erasure inequality

Use the even physical \(m\)-ring and the notation of YM-R173, with \(t\ge1\). On the full cut \(X\) at times \(\pm n\), \(1\le n\le m/2-2\), write
\[
   F_n=I(U;X),\qquad \Delta_n=F_n-F_{n+1}\ge0 ,
\]
where \(U\) is time zero. To study a block \(B\) of \(k\) links of the old cut, reveal the remaining old links \(R\). In the separate lift of YM-R173 retain the old and next cuts \(X,Y\). We allow the following optional change of variables. At sites whose incident spatial edges all belong to \(B\), fix old spatial tree edges by interior site gauges rooted outside, and use the **same** transformations at the corresponding new sites. Call the transformed cuts \(X',Y'\), with \(X'_{\neg B}=R\). Without the change of variables use primes for the original fields.

The lift has density proportional to
\[
 T^n(U,X_+) T^n(U,X_-) D(X_+,Y_+)D(X_-,Y_-)
                          T^{m-2n-2}(Y_+,Y_-).
\]
Both outer powers are independently gauge invariant at each end. The \(D\) factors are invariant under simultaneous gauges. The old Haar tree variables factor as independent Haar site coordinates and the change on the new variables is Haar preserving at fixed old fields. The removed gauge variables are therefore independent of \(U,X',Y'\). Thus \(I(U;X)=I(U;X')\) and \(I(U;Y)\le I(U;Y')\), since the original \(Y\) is recovered from \(Y'\) by independent random rotations. For fixed \(R\), crossing variables outside the block have fixed old ends. The only remaining cross interactions are \(e^{t X'_e\cdot Y'_e}\), \(e\in B\). It follows that \(U\to X'_B\to Y'_B\) given \(R\), and \((R,Y'_B)\) separates \(U\) from the rest of \(Y'\). In particular
\[
       \Delta_n\ge I(U;X'_B\mid R,Y'_B).                           \tag{5}
\]
Indeed \(I(U;Y')\le I(U;R,Y'_B)\) by that separation. Subtract from \(I(U;X')\) and use the conditional chain.

Choose deterministic unit anchors \(z_e(R)\) and \(b>0\). Let \(G\) be the event that each of the two sums
\[
      t\sum_{e\in B}|X'_e-z_e|^2,\qquad
      t\sum_{e\in B}|Y'_e-z_e|^2
\]
is at most \(b\), and put \(p=\Pr(G^c)\). At fixed \(R\), \(G\) restricts the two sides separately. Inside it the log cross ratio is at most \(4b\), by the Cauchy inequality for the two vectors of differences. The conditional chain survives this restriction. Since the indicator of \(G\) is a function of \(X'_B,R,Y'_B\), expansion of (5) by the chain rule and (3) of YM-R173 give
\[
   \Delta_n\ \ge (1-p)\operatorname{sech}^2 b\
                        I(U;X'_B\mid R,G=1).
\]

For the bad part we use a pointwise bound. Varying \(k\) old links with the rest of the old cut fixed changes at most \(6k\) plaquette prices in the full Wilson law, each by at most two. Integrate over the unobserved variables and normalize. At fixed \(R\) the ratio of the conditional densities of \(U\) for any two such old configurations is at most \(e^{24tk}\), hence so is the ratio to the mixture given \(R\). More explicitly, the conditional density for a given fixed tree representative is the same as for every old field obtained by changing its removed site gauges. The physical \((U,X)\) density is invariant under the changes on \(X\) alone and the Haar tree factors have total mass one. The joint law of \(U,R,X'_B\) thus has the same Wilson marginal density evaluated on the representative, against Haar on the free links only. The ratio bound can also be integrated over each fiber because it holds for every original value of the old links at fixed \(R\). For fixed \(X'_B,R\), learning \(G\) makes no further change in the conditional distribution of \(U\). Thus the bad-event conditional mutual information is bounded by \(24tk\), by using the law of \(U\) given \(R\) as the reference instead of the optimal bad-event mixture. With \(h_2\) the binary entropy in nats, the chain rule now gives
\[
       I(U;X\mid R)\le\cosh^2(b)\,\Delta_n+h_2(p)+24tkp.          \tag{6}
\]
Terms at an event of probability zero are taken with zero weight.

### 3. Two choices of regions

For any crossing in (5), \(1-X'_e\cdot Y'_e\) is the temporal plaquette price in the gauge with that layer's temporal links set to identity. In (1) of YM-R173 all prices on the old slices and both crossing layers have the correct **joint** Wilson law. To see this, start from the projected ring before integrating the temporal links on the two chosen steps. For fixed values of these temporal links rotate the corresponding new slices by those values. The next projected kernels are unchanged, and all old magnetic and crossing prices are carried to their counterparts under the change of variables. Explicitly let \(g_+,g_-\) be the two temporal layers, inverted and reoriented if the arm is traversed backwards. Use local endpoint coordinates in which each crossing kernel is \(D(X_\pm,g_\pm Y_\pm)\). With any bounded test function of the old prices and the two lists \((1-X_{\pm,e}\cdot(g_\pm Y_\pm)_e)_e\), substitute \(\widetilde Y_\pm=g_\pm Y_\pm\) for fixed \(g_\pm\). The outer factor satisfies
\[
 T^{m-2n-2}(g_+^{-1}\widetilde Y_+,g_-^{-1}\widetilde Y_-)
             = T^{m-2n-2}(\widetilde Y_+,\widetilde Y_-).
\]
All other factors and the test now have exactly their lifted forms with \(\widetilde Y\). The temporal Haar factors integrate to one. This proves equality against every such test, including the exponential of a sum over any prescribed subcollection on the finite lattice. Simultaneous old and new interior rotations in section 2 preserve these same prices.

First suppose each erased edge has a three-edge detour around one old plaquette lying in \(R\) apart from the erased edge. Use no gauge fixing and take the detours as anchors, with orientation adjusted. Then \(|X_e-z_e|^2=2c_{p(e)}\) and \(|Y_e-X_e|^2\) is twice the corresponding temporal price. With distinct faces in the sum, the old detours use at most \(k\) faces, each with multiplicity at most four. In fact no face can serve two erased edges if all three other links must be retained. Thus each of the two sums defining \(G\) is bounded by \(16t\sum_{p\in L}c_p\), \(|L|\le2k\), and (4) gives
\[
                   p\le\exp(C k-c b).                           \tag{7}
\]
Take for example \(\gamma=1/2\) in (4). Constants here and below can depend on \(A\) in (4) but are independent of locations and sizes.

Second let \(B\) consist of every spatial edge incident to a translate of \([1,r]^3\) in one arm, \(r\ge1\), with room for the shell \([0,r+1]^3\) to embed. Then \(k=3r^2(r+1)\). Use coordinates \(x,y,z\). Fix the \(r^3\) edges directed from the \(x\)-predecessor to each interior vertex to identity on the old field by a tree in each row rooted at \(x=0\). For these edges use identity anchors. This is a forest with fixed exterior roots. The other anchors are products of \(R\)-links and identities along the following paths.

* For each tangential edge in direction \(y\) or \(z\), run to \(x=0\), traverse its parallel copy and return on the other row. The parallel copy is exterior. The two \(x\)-paths are fixed tree or exterior edges. The intervening strip uses at most \(r\) faces.
* For each remaining \(x\)-edge, from \(x=r\) to \(r+1\), complete its row back to \(x=0\) and use the bounding rectangle between that row and \(y=0\), at the same \(z\). The other sides lie in \(x=0\), \(x=r+1\) or \(y=0\), hence use only exterior edges. The comparison area is at most \((r+1)^2\).

For a loop bounding such a rectangle the chord distance from identity is at most the sum of the face chord distances. One can remove a boundary face at a time, using invariance under multiplication and conjugation and the triangle inequality. More precisely a tiled loop word is a product of conjugates of its \(a\) elementary face words or their inverses, each used once, by canceling successive shared edges. Left and right multiplication by unit quaternions are isometries. Thus
\[
 \left|1-\prod_{j=1}^a h_j U_{p_j}^{\pm1} h_j^{-1}\right|^2
 \le \left(\sum_{j=1}^a |1-U_{p_j}|\right)^2
 \le 2a\sum_{j=1}^a c_{p_j}.
\] Only \(xy,xz\) faces at fixed interior transverse coordinate are used, at most \(2r(r+1)^2\) in total. In a tangential strip each face fixes the transverse coordinate and the tangential edge interval, leaving at most \(r\) choices of terminal \(x\)-level. In the last-edge rectangles the \(xy\) face fixes \(z\), leaving at most \(r\) choices of the terminal \(y\)-level, and no \(xz\) faces occur there. Thus multiplicity is at most \(2r\) across the two lists, and \(2(r+1)^2(2r)\le4(r+1)^3\). One may even use \(2(r^2+r(r+1)r)=2r^2(r+2)\) by counting area times multiplicity separately in the two lists. Thus
\[
       \sum_{e\in B}|X'_e-z_e|^2
                  \le 4(r+1)^3\sum_{\rm spatial}c_p .
\]
Use \(|Y'_e-z_e|^2\le2|Y'_e-X'_e|^2+2|X'_e-z_e|^2\). For the larger face set \(L\) including the \(k\) temporal plaquettes, both defining sums of \(G\) are bounded by \(8(r+1)^3t\sum_{p\in L}c_p\), with \(|L|\le5(r+1)^3\). The same random upper bound controls the maximum of the two defining sums, so a single tail event suffices, as it did in (7). Hence
\[
            p\le\exp\!\left(C(r+1)^3-\frac{c b}{(r+1)^3}\right). \tag{8}
\]

### 4. The information left on typical cuts

Suppose \(m=LM\to\infty\) through even integers at fixed positive integer \(L\), \(t\sim a\log M\) with \(a>0\), and \(K_m\ge\kappa>0\) along the indices considered. By (2) and (5) of YM-R173,
\[
   \sum_{n=1}^{m/2-2}\frac{\Delta_n}{F_n}
        \le\log\frac{F_1}{F_{m/2-1}}\le\log(48tV/\kappa).
\]
Use \(1-y\le-\log y\). Thus except on \(O(M/(\log M)^2)\) indices one has \(\Delta_n/F_n\le(\log M)^3/M\). The exceptional set is independent of the regions below.

Take \(b=\delta\log M\) with \(0<\delta<1/2\). For every remaining cut, using \(F_n\ge\kappa/2\) and (6), there are positive constants \(c_0,c_1\) small enough that

* for **every fixed** detour set of \(k\le c_0\log M\) links, \(I(U;X\mid R)/F_n\le O(M^{-c_1})\),
* for **every fixed** complete hole of side \(r\le c_0(\log M)^{1/6}\), \(I(U;X\mid R)/F_n\le O(e^{-c_1\sqrt{\log M}})\).

Indeed the first term of (6) divided by \(F_n\) is \(O(M^{-1+2\delta}(\log M)^3)\). Choose \(c_0\) so that the exponents in (7) and (8) are at most \(-c'\log M\) and \(-c'\sqrt{\log M}\), respectively. In (8) take \(M\) large enough that \(1\le c_0(\log M)^{1/6}\). Then \((r+1)^3\le8c_0^3\sqrt{\log M}\). The exponent is at most
\[
       \left(8C c_0^3-\frac{c\delta}{8c_0^3}\right)\sqrt{\log M}.
\]
For \(128C c_0^6\le c\delta\) this coefficient is strictly negative. All constants here use the fixed bound \(A\) in (4), which exists on the stated trajectory. In the complete hole case \(tk=O((\log M)^{3/2})\). The binary entropy and polynomial factors in \(\log M\) are absorbed by reducing \(c_1\). The error is the loss \(F_n-I(U;R)\) as a fraction of \(F_n\). There is no union bound over field samples, and choosing the hole as a function of the observed field is not covered.

## Not done / not checked

GAP: stable recovery after one erasure does not imply recovery after many erasures. The complement \(R\) in (6) is the full remaining old cut. Its law changes under additional conditioning. Small fractional loss need not be small in absolute terms. Neither the existence of a low-cost physical strip nor a continuum mass gap follows.

## Resume here

Test whether much larger simultaneous erasures can be justified by conditioning on histories through a temporal collar. Compare both spatial thickness and the total number of retained observables. Avoid replacing an averaged error by a worst-case pointwise reconstruction claim.
