# YM-SEED71qvzxpx. A bound on quantum operators carrying center charge through a narrow passage

## Result

Take the homogeneous four-dimensional SU(2) Wilson law on a spatial torus of side \(2m\), with m even time steps and \(c_0t\le\log m\le C_0t\). Write \(\rho=T^m/\operatorname{Tr}T^m\). Across a segment of length n in direction 1, restrict the accessible links to a straight tube of square cross section of side w, allowing all links again beyond that segment. For every operator B of norm at most one on those accessible links carrying odd spatial center charge we obtain
\[
 \boxed{\displaystyle
   \|\sqrt\rho\,B\sqrt\rho\|_1
        \le C\exp\{-c\lfloor n/(L+4)\rfloor \exp(-C\sqrt t\,w^{13/2})\},
 \qquad L=\lceil\sqrt t/w^{3/2}\rceil .}                         \tag{1}
\]
Here \(1\le w\le t^{1/13-\epsilon}\). If \(n\ge m^\eta\) for fixed \(\eta>0\), the bound tends to zero faster than every inverse power of m. The geometry can be relaxed to leave almost the entire slice accessible including remote links parallel to the tube, with the local charge condition in §1. For measurement by multiplication alone, §6 gives a larger width range.

**Labels.** Conjectured paper argument pending independent review. Source-claims are the ordinary positive Wilson transfer and the simultaneous face estimate of PU §1. The twist uses the continuous group between \(+1\) and \(-1\). The finite-group examples of PW lack this path.

**Evidence.** Paper derivation below. To locate the inputs and compare scopes, from the repository root run

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git merge-base --is-ancestor b86f7c3f7 HEAD
git merge-base --is-ancestor 76013c945 HEAD
nl -ba "$N"/YM-SEED71qvzxpu-weak-seam-window.md | sed -n '44,63p;1032,1049p'
head -40 "$N"/YM-SEED71qvzxpw-finite-gauge-thermal-multiplicity.md
~~~

Both ancestry checks passed. The inputs at b86f7c3f7 are (4) and the outgoing insertion formula. The comparison is with 76013c945. There is no simulation in this note.

**Not done / not checked.** This is an upper bound on matrix elements of a specified algebra. It gives no lower bound on its coupling to any physical excitation. In particular the total charged thermal probability, the neutral excited count and the continuum mass gap remain undetermined.

## 1. Geometry and charge

Use raw spatial Haar space. For a set of links, an operator on it acts as identity on the remaining factors. Orient spatial edges positively. Write \(i=x_1\), \(v=(x_2,x_3)\), \(D=[1,w]^2\) and \(D^+=[0,w+1]^2\) in integer coordinates. Work within an interval of n layers, \(n\le 2m\), cutting the coordinate circle at an endpoint if needed. A block has layers \(i=0,\ldots,L\) in its own coordinates. Space blocks at stride \(L+4\). Take \(N=\lfloor n/(L+4)\rfloor\) of them. Use all edges induced by \([0,L]\times D\) as block edges. The cut \(Z_j\) is multiplication of the longitudinal link variables from \(L-1\) to L inside block j by \(-1\), acting on functions by pullback. It is a unitary involution.

For the most general version of (1) we need three properties after site gauge averaging B.

* B does not act on the external frame links. These are the longitudinal line through \((0,0)\) in the transverse coordinates of a block, the four sides of the square \(\partial D^+\) at each layer, and bonds from this square to D.
* B commutes with gauge rotations on the block edges at every vertex of layers \(1,\ldots,L-1\). These rotations act only on block edges and the specified vertices lie in D.
* \(Z_j B Z_j=-B\) for every j.

Here is one sufficient support restriction for the first two conditions. At every internal layer of every block omit all transverse bonds from D to its exterior and all frame links, including those at the end layers. Then the action of a full site rotation at any required vertex on the omitted factors commutes with B. Site gauge averaging replaces B by a contraction on the same links and preserves \(\sqrt\rho B\sqrt\rho\), since every physical state is invariant. All center flips commute with this averaging. To deduce the last condition from global odd charge, at each designated cut also omit every longitudinal bond there outside D. Global odd charge means conjugation by a complete transverse plane flip negates the averaged B. Such flips agree up to a site gauge between planes. The simpler segment restriction in the result allows only induced tube links within the segment, which suffices. Alternatively one may keep all distant edges and assume the displayed local charge directly. When the only missing lateral edges between two cuts are all those leaving D, the two local charge tests agree after gauge averaging, by multiplying the sites of D between the cuts by \(-1\).

We prove the result for the averaged B. All traces below are on raw space, using the site projection in T. The main step is to produce mutually commuting self-adjoint contractions \(A_j\) with \(A_j B=-B A_j\) such that for \(H=\sum_j A_j\)
\[
       \operatorname{Tr}\rho\,1_{\{H\le0\}}
             \le C\exp[-c N\exp(-C\sqrt t\,w^{13/2})].              \tag{2}
\]
Indeed \(P=1_{\{H>0\}}\) satisfies \(PBP=0\) by spectral calculus. Split \(B=(I-P)B+PB(I-P)\) and apply Hilbert–Schmidt Cauchy to each sandwich. This gives (1) with changed constants.

## 2. Rotation in a frame fixed by the omitted links

Identify SU(2) with unit quaternions. Denote a raw spatial array by x. Make paths \(P_{iv}\) from the common root through the longitudinal external line to \((i,0,0)\), then in layer i to v. In transverse coordinates \((r,s)\), use the following paths.

* When \(r=1\), or v is strictly interior, follow the axis \(r=0\) to height s, then go straight in r to v.
* For \(r=w>1\) follow the side \(s=0\) to \(w+1\), then \(r=w+1\) to height s, then go left once.
* In the remaining cases \(1<r<w\), \(s=1\) or w, go to the adjacent exterior point along the sides of the square, then take the last edge inward.

Every boundary path uses only frame edges. The only internal edges used by any path form straight trees from \(r=1\) into strict interiors. We also write P for the ordered product of the links on a path. For a fixed imaginary unit h set
\[
       a_i=\exp(\pi i h/L)\quad(0\le i<L),\qquad a_L=1,
       \qquad g_{iv}=P_{iv}^{-1}a_iP_{iv}.
\]
Here i is the layer number. On block edges \(e=uv\), use the map
\[
                 x_e\longmapsto z_e g_u x_e g_v^{-1},             \tag{3}
\]
where \(z_e=-1\) on the designated cut and \(+1\) elsewhere. Leave all other links unchanged. The following distinction is needed for arbitrary operators.

1. Define \(W_j\) as pullback by (3) with g replaced by 1 at strictly interior transverse sites. The remaining g's depend only on frame links. Thus \(W_j\) is unitary and anticommutes with B by the three conditions above. Set \(A_j=(W_j+W_j^*)/2\). Distinct blocks have disjoint supports.
2. Inside a trace against \(\rho\) we can use (3) with all g's, as well as its version with all g's inverted for \(W_j^*\). Indeed the two arrays for each sign differ by a full gauge rotation at strict interiors of internal layers. All links incident to these vertices belong to the block. The physical function being evaluated is invariant. This reasoning works for each product with at most one sign per block. We do not commute the field-dependent interior rotations through B.

Call the second maps \(F_{j,\pm}\). On every internal tree edge (3) acts as identity by parallel transport. Conditional on all tree and frame edges, every remaining map is a fixed orthogonal map \(O_e\) on each quaternion, separately. Thus the maps preserve Haar and are mutual inverses. This also gives a convenient way to extrapolate them.

### 2.1. Displacement

Write \(c_f=|1-U_f|^2/2\) and let \(E_j\) be the sum of \(t c_f\) on all spatial faces inside \([0,L]\times D^+\). Then for either sign
\[
        t\sum_e|F_{j,\pm}(x)_e-x_e|^2
                 \le C\{t w^2/L+w^3 E_j\}.                       \tag{4}
\]
To see this, transport each edge into the path frames. The frame chord of a transverse edge is bounded by the sum of plaquette chords filling its loop in that layer. In the common frame the shift is conjugation, and its displacement is at most twice this bound. A longitudinal edge acquires in addition a displacement at most \(\pi/L\), including the last step because of \(z_e\). Its frame loop fills with the one-step curtain on the transverse path of length \(O(w)\), since the two successive layers use the same paths.

For clarity, the sum of the squared filling bounds costs at most \(Cw^3\) times the sum of squared plaquette chords. For longitudinal edges each curtain has \(O(w)\) faces and each face is charged by \(O(w^2)\) curtains. For transverse edges whose endpoints both follow the first rule, the paths cancel or give a strip of width one and length \(O(w)\). The crude multiplicity \(O(w^2)\) suffices. All other transverse edges have a boundary endpoint, hence there are \(O(w)\) per layer. Each loop has a filling by \(O(w^2)\) faces with bounded repetitions. For instance sort its bounded number of axis runs by interchanging perpendicular runs and canceling opposite runs, using one rectangle per interchange. These interchanges stay inside the transverse square if one first replaces each root path by the path that goes in r then s to the same endpoint, by filling rectangles between the two paths within the square, and finally compares the two ordered paths. Each replacement needs only boundedly many rectangles, equivalently one can sweep the bounded number of horizontal runs to the side \(s=0\) separately. The product triangle inequality is invariant under conjugation. Cauchy on each filling and summation give (4).

## 3. Outgoing insertions and the two tails

Use the full ordinary Wilson probability on the m-ring and the chosen spatial slice x. For critical estimates we use only the source bound
\[
         \mathbb E\exp\big(\tfrac12\sum_{f\in F}t c_f\big)
                         \le 2^{3|F|/2}                           \tag{5}
\]
for distinct faces. Write \(S_j(x)\) for the action of the outgoing half spatial faces and full forward temporal faces meeting the transformed block edges, with all other variables implicit. Put
\[
        r_{j,\pm}=\exp[S_j(x)-S_j(F_{j,\pm}x)],\qquad
        r_j=(r_{j,+}+r_{j,-})/2.
\]
All are positive. Face sets meeting different blocks are disjoint, so the outgoing insertion formula gives, for \(0<\delta<1\),
\[
       \operatorname{Tr}\rho\prod_j(I-\delta A_j)
                       =\mathbb E\prod_j(1-\delta r_j).           \tag{6}
\]
This uses one factor from each block. It does not represent higher moments of a single \(A_j\) by higher moments of \(r_j\).

Here and below, if a simultaneous transformation F is a product of these maps and \(D(x)\) is an indicator, the outgoing integral with D and the corresponding ratios is \(\operatorname{Tr}(\rho M_D U_F)\), where \(M_D\) multiplies by D and \(U_F\psi(x)=\psi(Fx)\). For unitary \(U_F\) it is at most \(\mathbb P_x(D)^{1/2}\) by Cauchy. More generally it is at most \(\|U_F\|\). Indeed these are the cyclic integrals with just the outgoing endpoint changed, including the spatial half action at that endpoint. For a bounded pullback the identity also follows by pairing two Hilbert–Schmidt half-ring kernels. We use \(\mathbb P_x\) for the ordinary marginal and not for a shifted law.

### 3.1. Many factors are at least moderately large

Use the scales
\[
       k=L w^2,\qquad a=t w^2/L+w^3 k,\qquad b=w^3 a.
\]
Then \(a\asymp\sqrt t\,w^{7/2}\), \(b\asymp\sqrt t\,w^{13/2}\), and \(k\le a\). These estimates hold on the larger range \(w\le t^{1/7}\) as well. Let \(G_j\) be the event that the sum of full prices on all faces defining \(E_j\) or \(S_j\), counted once, is at most \(C_0' k\). There are \(O(k)\) such faces per block. From (5), choosing \(C_0'\) large,
\[
      \mathbb P\{\#\{j:G_j\}<N/2\}\le \exp(-c k N) .             \tag{7}
\]
Indeed union over at most \(2^N\) choices of at least half the bad blocks and use their disjoint faces in (5). On \(G_j\), (4), bounded incidence and the triangle inequality for face chords imply \(S_j(F_{j,\pm}x)\le C_1 a\). Thus \(r_j\ge e^{-C_1 a}\). No independence of the good events is required.

### 3.2. The large ratios have small weighted tails

For any fixed \(K>0\) we can choose \(D_0\) independent of t, w and the number of blocks so that, with \(B_0=D_0 b\), every subset I satisfies
\[
       \mathbb E\prod_{j\in I}r_j\,1_{\{r_j>e^{B_0}\}}
                                         \le e^{-K a|I|}.         \tag{8}
\]
The indicator here is inside the product. First fix one sign in each block and prove the bound with these ratios and their own indicators. This suffices with a factor \(2^{|I|}\), by taking the larger sign in each block.

Split I into blocks H with \(E_j>\xi B_0/w^3\) and the remaining blocks U, where \(\xi>0\) is small and fixed below. If H contains at least half of I, discard the ratio indicators and retain just the condition on H. Its probability by (5) is at most
\[
                \exp[(C k-\xi D_0 a/2)|H|].
\]
The unitary pullback bound after (6) pays its square root even with every ratio still present. This is the reason to use a slice test in (4).

Otherwise use \(r_{j,\pm}1_{\{r_{j,\pm}>e^{B_0}\}}\le e^{-B_0}r_{j,\pm}^2\) in U and keep the upper conditions on their \(E_j\). For a transformed edge write y for its original unit quaternion, \(Oy\) for its image. Change this map in U to
\[
                     y\longmapsto
           \widehat y=\frac{(2O-I)y}{|(2O-I)y|}.
\]
Leave the tree and frame links fixed. The singular values of \(2O-I\) lie in \([1,3]\) by the triangle inequalities. For a real invertible four by four matrix M the normalized sphere map has absolute Jacobian \(|\det M|/|My|^4\), by radial coordinates. Thus both Jacobians are bounded by numerical constants, and the simultaneous extrapolated pullback has norm at most \(e^{C k|U|}\), also when the original maps are used in H.

Furthermore \(|\widehat y-(2Oy-y)|\le C|Oy-y|^2\), since \(|2Oy-y|^2=1+2|Oy-y|^2\). Extend each Wilson face to a multilinear expression in quaternion entries using conjugation for reversed edges. First differences cancel between the two shifted actions, giving on U
\[
   2[S_j(x)-S_j(F_{j,\pm}x)]
      \le S_j(x)-S_j(\widehat F_{j,\pm}x)
                             +C t\sum_e|F_{j,\pm}(x)_e-x_e|^2 .
\]
This follows by Taylor expansion on a fixed bounded set for each of at most four factors per face, then summing by bounded incidence. By (4) the last term is at most \(C(a+\xi B_0)\). Choose \(\xi\) small first, then \(D_0\) large, so that this term plus the per-block log norm \(Ck\) is at most \(B_0/2\). Discard the indicators after the extrapolation and use the bounded pullback estimate. The result is at most \(e^{-B_0|U|/2}\). The choices of the split and signs cost at most \(4^{|I|}\) in total, absorbed by increasing \(D_0\). This proves (8).

## 4. A one-sided test for the commuting sum

Take \(K>C_1+10\) in (8), \(\delta=e^{-2B_0}\) and \(d=\delta e^{-C_1a}\). The commuting spectral values \(v_j\in[-1,1]\) of the \(A_j\) satisfy
\[
       1_{\{\sum_j v_j\le0\}}
              \le e^{2N\delta^2}\prod_j(1-\delta v_j).
\]
Indeed \(\log(1-\delta v)\ge-\delta v-2\delta^2\) for \(\delta\le1/2\). For the classical variables in (6) use
\[
   |1-\delta r_j|
       \le \exp(-d\,1_{G_j})+\delta r_j1_{\{r_j>e^{B_0}\}} .
\]
For ratios below the cutoff this follows from §3.1 and \(0\le\delta r_j<1\), and above it the extra term suffices when the difference is negative. Expand by subsets I of extra terms. When at least half of the blocks are good, (8) gives the following bound on the expectation restricted to that event,
\[
         e^{-dN/2}(1+\delta e^d e^{-K a})^N\le e^{-dN/3}.         \tag{9}
\]

For the complementary event split the expansion by the size of I. All ratios are at most \(e^{C t k}\) pointwise, by the range of the original action. Hence for \(|I|\le c_2N/t\) with \(c_2>0\) small enough, (7) bounds the sum on this event by
\[
                   e^{-c kN/2}(1+\delta)^N .
\]
For \(|I|>c_2N/t\) simply use (8) and
\[
     \sum_{|I|>c_2N/t}\delta^{|I|}
                 \le e^{-B_0 c_2 N/t}(1+e^{-B_0})^N .
\]
Both bounds decay at least as fast as \(e^{-dN/3}\) for large t. In particular we have not used an event depending on forward rungs as a slice multiplier. Combining (6), (9) and the spectral bound proves (2), since \(2\delta^2\le d/12\). The argument also covers \(N=0\) by a trivial bound.

## 5. What the compression controls

For either the globally charged geometry or the local conditions in §1, write the right hand side of (1) as \(\varepsilon_N\). With \(p_i=\lambda_i^m/\operatorname{Tr}T^m\),
\[
       \sum_{i,j}\sqrt{p_i p_j}\,|B_{ij}|^2
          =\operatorname{Tr}(\sqrt\rho B\sqrt\rho\,B^*)
          \le\varepsilon_N .
\]
More generally, in the canonical purification with amplitude \(\sqrt\rho\), any contraction on the second copy has correlation at most \(\varepsilon_N\) with B on the first. This follows by trace duality and includes joint, nonlocal tests on the second copy. On the spectral subspace with \(p_i\ge d_*>0\) the trace norm of the compression of B is at most \(\varepsilon_N/d_*\), by inverting \(\sqrt\rho\) on that subspace.

For a concrete geometric application, choose a narrow segment with \(n=\lceil\exp(t^\alpha)\rceil\), \(w=1\), and \(1/2<\alpha<1\). All spatial operators carrying center charge are covered if confined, within this segment, to a single longitudinal line. The relative number of lost links is \(O(n/m)\). Alternatively a full winding tube can be kept together with all distant links provided the external frame and the connecting bonds are omitted and the local charge is odd on the tube. This local test continues to apply even if distant links carry compensating charge.

## 6. Direct cancellation for diagonal measurements

The diagonal version needs no control of rare large ratios. Let f be a multiplier of modulus at most one satisfying the conditions of §1 on the tube. It may depend arbitrarily on other spatial links consistent with those conditions. It can also be tested against a bounded reading on the opposite cut. In fact we can include arbitrary extra data fixed by every block change in the following classical argument.

Condition on all links except the block edges. Given the exterior, the Wilson laws \(\mu_j\) on those edges are independent because no face meets two blocks. Use the positive sign of (3), including the field-dependent interior rotations. The average of f against each pushed law changes sign with other blocks fixed. For a measurable gauge-invariant multiplier take the compact-group averaged version, so the invariance holds for field-dependent rotations as well. Consequently the integral is unchanged on replacing all the factors by \((\mu_j-(F_{j,+})_*\mu_j)/2\).

Include now both temporal directions in the good events and all spatial faces meeting the block, with the same \(O(k)\) count. On \(G_j\) the increase in the entire action is at most \(C a\), by (4). Since the transformation is Haar preserving, the overlap of the two laws, the integral of their pointwise minimum, is at least \(e^{-C a}\mu_j(G_j)\). This follows by pulling the overlap back through \(F_{j,+}\). The total variation norm of the signed half-difference is at most one minus this overlap. Multiplication over blocks, conditional independence and the enlarged version of (7) give
\[
    \mathbb E\,|\mathbb E(f\mid\text{exterior})|
       \le \mathbb E\prod_j(1-e^{-C a}1_{G_j})
       \le C\exp[-cN\exp(-C\sqrt t\,w^{7/2})].                  \tag{10}
\]
Thus for the classical conditional test one may take \(w\le t^{1/7-\epsilon}\) and \(n\ge m^\eta\). For raw f without pointwise tube gauge invariance one should first average it if the intended test is against gauge-invariant data. No assertion about conditioning on its frame after replacing raw f by that average is needed for (1).

## 7. Limits of the inference

The charge of a state is not a lower bound on the overlap with charged operators in a prescribed subalgebra. For example, a state can have a very small matrix element with every charge-creating operator that passes through a thin segment. The estimate on these elements leaves open the possibility that charge is encoded across a large transverse area. The same argument does not act on even operators by a minus sign. Even exclusion of every charged excitation would leave an excited count in the invariant sector.

**Resume here.** The sign test proves (1) by constructing an observable with a positive spectral sign on most of the thermal state. Its sign anticommutes with the designated operators. Investigate whether products with spatially translated tests can control a full plane twist, retaining the cost of the exterior frames shared by neighbors. A lower bound on the actual thermal expectation of a complete twist would have a direct sector interpretation.


## 8. A measurement of the entire center charge on a sparse set of links

There is a direct way to remove the narrow-passage restriction in exchange for omitting a grid of transverse links. The proof constructs a single charge estimate in the original thermal state. It includes all eigenvalues with their full multiplicities.

Let \(\mathcal Z\) flip the entire longitudinal plane from layer \(-1\) to 0. Choose the n layers starting at 0, \(n\le 2m-2\), and partition the transverse plane into disjoint rectangular tiles D with both side lengths in \([w,2w]\). Such a partition follows by splitting each axis into intervals of length w and adding a remainder to one interval. Use §2 for each tile with the same L and block positions. In (4) the constants change by numerical factors only. In the path rules replace the right and top limits by their respective side lengths. All that enters the counts is the upper length \(2w\).

Retain the following set E of links.

* In every layer of the segment retain the bonds from each tile to its exterior. Call them connectors. Also retain the four outer sides used for the boundary paths in each block.
* Retain one longitudinal root line per tile within each block, as in §1.

This uses \(O(nm^2/w)\) transverse and \(O(nm^2/w^2)\) longitudinal links. No link of the plane being flipped is needed. Different tiles may use each other's links in their frames. We construct a self-adjoint contraction D on E satisfying
\[
 \boxed{\displaystyle
    \|(D-\mathcal Z)\sqrt\rho\|_2
      \le C (m/w)^2\exp[-cN\exp(-C\sqrt t\,w^{13/2})]=:\Delta .}   \tag{11}
\]
In this display and below D as an operator is distinguished from the tile D by context. The norm is Hilbert–Schmidt. The only links whose values the constituent transformations change are connectors. All longitudinal data used as controls enter through conjugation and hence only through their images in \({\rm SO}(3)\). D commutes with every individual link center translation. In particular
\[
 \left|\operatorname{Tr}\rho D-\operatorname{Tr}\rho\mathcal Z\right|
                   \le\Delta.
\]
For \(w\le t^{1/13-\epsilon}\) and \(n\ge m^\eta\) the prefactor in (11) is absorbed with room to spare. One may even take \(n=\lceil\exp(t^\alpha)\rceil\) when \(w=O(t^\kappa)\) and \((1+13\kappa)/2<\alpha<1\).

### 8.1. Moving a block rotation to the connectors

Fix one tile. Write Z for its partial flip on the baseline plane and \(Z_j\) for its flip at the j-th cut. Use the first, exterior-controlled \(W_j\) in §2. In evaluating a physical function at the transformed configuration, undo the gauge rotations by a full site gauge transformation. On the tube this leaves \(Z_j\). The other changed links are exactly the connectors at the rotated boundary sites. Orient such a connector y inward, taking its inverse if necessary. The residual action on it is
\[
                     y\longmapsto y g_v .
\]
Here v denotes its endpoint in the tile, including the layer. For the chosen last edge of the path to v we have
\(g_v=y^{-1}a'_v y\), where \(a'_v\) only uses the root line, exterior sides and prescribed rotation. This connector thus transforms to \(a'_v y\), leaving \(g_v\) unchanged. The other connectors to v are right translated by the same \(g_v\). This triangular map preserves Haar. Call its pullback \(V_j\). Its powers use the corresponding powers of \(g_v\). Inversion of a single link sign leaves every \(g_v\) unchanged, so \(V_j\) commutes with all individual center flips.

Let \(J_j\) flip the connectors of this tile throughout the layers from 0 through the lower layer of the j-th cut, inclusive. Multiplying all tile sites in those layers by \(-1\) shows that \(Z_j\) is equivalent to \(ZJ_j\) on gauge-invariant functions. More precisely, for every physical function f and arbitrary integers \(q_j\),
\[
                  \prod_j W_j^{q_j} f
                       =\prod_j (ZJ_jV_j)^{q_j} f.                \tag{12}
\]
Indeed carry out all block rotations first, then undo them all by full site transformations, then apply the required center site transformations. Each rotation on the left uses unchanged frame links, since the blocks for this tile are disjoint. On the right the \(V_j\)'s act in disjoint blocks, the center translations commute with them, and the power description just proved applies. The identity can first be read for continuous invariant functions and then by density. A separate equality for each j on physical functions alone would not suffice for (12).

### 8.2. A sign for one tile

Set
\[
       S_D=\sum_j \operatorname{Re}(J_jV_j),\qquad
       R_D=\operatorname{sgn}_+(S_D),
       \qquad \operatorname{sgn}_+(x)=
          \begin{cases}1&x\ge0,\\-1&x<0.\end{cases}
\]
Here \(\operatorname{Re}U=(U+U^*)/2\). These operators act only on E. Identity (12) implies that H of §1 and \(Z S_D\) have the same spectral law under \(\rho\). First take moments, then use uniqueness of a probability measure on the bounded interval \([-N,N]\) from its moments. Since Z commutes with \(S_D\), disagreement of Z and \(R_D\) implies \(Z S_D\le0\) in their joint spectral resolution. By (2)
\[
             \|(R_D-Z)\sqrt\rho\|_2^2
                     \le 4\operatorname{Tr}\rho\,1_{\{H\le0\}}
                     \le C\exp[-cN\exp(-C\sqrt t\,w^{13/2})].
\]
The proof of (2) used no input operator B.

### 8.3. All tiles

Order the tiles arbitrarily. Form \(R=\prod_D R_D\) in that order, and use \(D=\operatorname{Re}R\) in (11). The baseline partial flips \(Z_D\) multiply to \(\mathcal Z\) and commute with every \(R_{D'}\). In the telescoping identity for \(R-\prod_D Z_D\), each difference has earlier R factors on its left and later Z factors on its right. Commute just the later Z factors to the left. The factors on the left are unitary, so the sum of the preceding Hilbert–Schmidt bounds applies. Reverse the order for \(R^*\). This proves (11) without requiring any commutation between different tiles' measurements.

The conclusion is also an exclusion test on operators. If a contraction B commutes with the estimate D and \(\mathcal Z B\mathcal Z=-B\), then
\[
                  \|\sqrt\rho B\sqrt\rho\|_1\le\Delta .             \tag{13}
\]
In fact the commutator with \(\mathcal Z\) equals \(2\mathcal Z B\), while the sandwich of the commutator with \(\mathcal Z-D\) has trace norm at most \(2\Delta\). We used that \(\mathcal Z\) commutes with the homogeneous transfer, by invariance of spatial faces and simultaneous center translations of both ends of a crossing. This covers arbitrary quantum operators on the complement of E. It also covers arbitrary multipliers on all longitudinal links and all transverse links other than connectors, when odd. The controls are diagonal in these links. The same commutator argument holds with an auxiliary system, replacing D by its tensor product with identity and using any purification of the thermal state for the Hilbert–Schmidt estimate.

## 9. A remaining question on the whole sector, including invisible weights

Write \(P_\pm=(I\pm\mathcal Z)/2\), \(w_\pm=\operatorname{Tr}\rho P_\pm\), and let \(\sigma_\pm\) be the reductions to E of the normalized \(P_\pm\rho\) when both probabilities are nonzero. The twisted trace \(\operatorname{Tr}\rho\mathcal Z\) is nonnegative by the positive spatial kernel at the flipped endpoint, so \(w_+\ge1/2\). For root fidelity \(F=\|\sqrt{\sigma_+}\sqrt{\sigma_-}\|_1\) one has
\[
                       w_+ w_- F^2\le \Delta^2 .                 \tag{14}
\]
To see this, measure the sign of D. For each sector let \(e_\pm\) be its probability of the wrong sign. Equation (11) gives \(w_+e_++w_-e_-\le\Delta^2\) since the squared distance to the desired value is at least one on a wrong sign. Splitting the product in F with the two measurement projections and applying Hilbert–Schmidt Cauchy gives
\[
 F\le\sqrt{(1-e_+)e_-}+\sqrt{e_+(1-e_-)}
    \le\sqrt{e_+}+\sqrt{e_-}.
\]
After multiplication by \(\sqrt{w_+w_-}\) use Cauchy again. This proves (14). Even the classical outcome fidelity of this binary measurement obeys the bound. The PI also suggested comparing purifications across a removed set using the projection of §1 with an arbitrary reference.

There is a concrete sufficient follow-up at fixed power separation. If, for some E as above with \(n\ge m^\eta\), its sector fidelity is at least \(\exp(-m^{\eta-\delta})\) for fixed \(0<\delta<\eta\), then \(w_-\) tends to zero faster than every inverse power. No per-state visibility cutoff occurs. Repeating in three axes would bound the entire probability outside the center-invariant sector by the union bound for commuting flips.

**Resume here.** The error in (11) is absolute. These arguments give neither a lower bound on the fidelity in (14) nor a lower bound near one for \(\operatorname{Tr}\rho D\). Resolve one of those comparisons on the transverse grid. The invariant sector will still require a separate estimate.
