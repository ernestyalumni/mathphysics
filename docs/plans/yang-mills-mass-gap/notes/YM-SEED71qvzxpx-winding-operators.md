# YM-SEED71qvzxpx. A bound on quantum operators carrying center charge through a narrow passage

**Reading guide.** Sections 1–7 treat charged operators in a narrow passage. Section 10 reconstructs the entering signs from transverse singlet and sign measurements, and §12 bounds the length of record that one column requires. Sections 11 and 13 estimate the joint law of all electric signs, including a reference system, under (21). The distribution of the three global charges stays an input. Section 14 gives an every-step parity compression with a spectral error bound. The companion note YM-SEED71qvzxpy, §§8–10, treats the remaining spin and invariant tensor labels by a separate construction.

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


## 10. A charge test using only transverse links

We now discard all longitudinal controls. Take direction 1 as before and use the two transverse directions on the spatial slice. At each vertex v let \(U_v(g)\) rotate just the incident transverse links by the site gauge g. Define the two measurements
\[
        Q_v=\int_{{\rm SU}(2)}U_v(g)\,dg,\qquad
        C_v=U_v(-1).
\]
The first projects onto the singlet of the transverse star. The second records its center sign. Operators at adjacent vertices act by opposite-side multiplications on the shared link, so all these projections and involutions commute, including those at the same vertex. They commute with full site gauge transformations since the singlet projection and center sign are invariant under conjugation. Their joint spectral law is a classical probability on outcomes \(q_v\in\{0,1\}\) and \(c_v\in\{-1,1\}\), with \(q_v=1\) implying \(c_v=1\). No choice of a color frame enters the measurements.

Use a window of n layers as in §8 with
\[
    L=\lceil\sqrt{t/\log t}\rceil,\qquad
    N=\lfloor n/(L+4)\rfloor,\qquad
    a=\sqrt{t\log t}.
\]
For each longitudinal column z let \(X_z\) flip just its edge entering layer 0. In block j write \(a_j\) for the first layer and \(b_j=a_j+L-1\) for the lower layer of the last longitudinal edge. Compute from the transverse outcomes
\[
  T_z=\sum_{j=1}^N
          \left(\prod_{i=0}^{b_j}c_{(i,z)}\right)
          \left(\prod_{i=a_j+1}^{b_j}q_{(i,z)}\right),
   \qquad R_z=\operatorname{sgn}_+(T_z),\qquad R=\prod_z R_z .     \tag{15}
\]
All these variables commute with all longitudinal link flips. Under the joint law including those flips we have
\[
 \boxed{\displaystyle
     \mathbb P_\rho\{\exists z:\ R_z\ne X_z\}
         \le C m^2\exp\{-cN\exp(-C\sqrt{t\log t})\}=:\delta_n .}    \tag{16}
\]
In probability expressions \(X_z\) denotes the observed sign of that involution. These are electric observables. A sign is not a function of the classical Wilson link at the cut.

This recovers an entire plane of individual parities and in particular \(\mathcal Z\). Equation (16) is useful even for \(n=\lceil\exp(t^\alpha)\rceil\), \(1/2<\alpha<1\). It also holds for \(n\ge\exp(K\sqrt{t\log t})\) with a sufficiently large constant K, since \(\log m=O(t)\). The cost is that this measurement may use every transverse star throughout the window. Section 8 used a sparse transverse grid and a few longitudinal lines.

### 10.1. A different block average

Fix one column z. On its L longitudinal edges of a block choose independent Haar gauges at the \(L-1\) internal vertices. Set both endpoint gauges to 1. Use just the longitudinal part of these site transformations and flip the last longitudinal edge. For every choice of gauges this defines a unitary pullback W by a product of fixed orthogonal maps on individual quaternions. The average \(A_j=\int W\,dg\) is the last-edge flip times the product of the internal longitudinal pair singlet projections. The operators \(A_j\) on this column are commuting self-adjoint contractions.

All these averages commute with full gauge rotations. On the physical space the longitudinal pair singlet equals the transverse star singlet at the same vertex. Indeed one partial site action equals the inverse of the complementary partial action on invariant vectors, and averaging gives two gauge-preserving projections. Likewise the product of the incoming and outgoing longitudinal signs at any vertex equals the transverse sign there. Multiplying along the column,
\[
       \left.\sum_j A_j\right|_{\rm phys}
                           =\left.X_z T_z\right|_{\rm phys}.
\]
This time all the factors separately preserve physical space. Thus it suffices to bound the probability of \(\sum A_j\le0\) for one column, then take a union bound. No independence between columns is used.

### 10.2. Moderate ratios after averaging

For fixed gauges g in block j write \(F_g\) for the transformation, and let \(r_j(g)\) be the outgoing ratio of §3. Now put \(\overline r_j=\int r_j(g)\,dg\). Formula (6) holds with the new \(A_j,\overline r_j\) by integrating over independent choices between blocks. Let \(G_j\) require the sum of prices on the outgoing faces in this block to be at most \(C_0' L\). Equation (7) holds with \(k=L\).

At every x there is a set of g's of measure at least \(\exp(-C L\log t)\) on which
\[
             t\sum_e|F_g(x)_e-x_e|^2\le C(t/L+L).
\]
For the centers of the Haar balls use \(g_i=P_i^{-1}\exp(\pi i h/L)P_i\) at the internal vertices, where \(P_i\) runs along the column from the first vertex. The endpoint correction is the last flip. In this frame each edge moves at most \(\pi/L\). At each internal vertex allow a ball of radius \(t^{-1/2}\), of probability at least \(c t^{-3/2}\) by the volume of a three-sphere cap, adding at most \(2t^{-1/2}\) to the edge displacement. These balls may depend on x because the average is taken over the whole group. It follows by the same face comparison as in §3.1 that
\[
                         \overline r_j\ge e^{-C_1 a}
                               \quad\hbox{on }G_j.                 \tag{17}
\]

### 10.3. Large ratios for arbitrary gauges

For each longitudinal edge in the column choose its incident spatial face extending in positive direction 2. These faces are distinct and each contains just one changed edge. Let E be the sum of their \(t c_f\) in a block. At fixed gauges
\[
    t\sum_e|F_g(x)_e-x_e|^2
                              \le 4[E(x)+E(F_g x)].              \tag{18}
\]
Indeed the difference of the two face quaternions has exactly the size of the edge difference. This is the reason that the proof no longer requires an external axis.

Take \(B_0=D_0 a\). For any fixed gauges in each block and subset I we claim
\[
     \mathbb E\prod_{j\in I}
            [r_j(g_j)1_{\{r_j(g_j)>e^{B_0}\}}]\le e^{-K a|I|}     \tag{19}
\]
for any specified K when \(D_0\) is sufficiently large. Split the blocks in I according to \(E(x)>\xi B_0\), \(E(F_{g_j}x)>\xi B_0\) when the first fails, or neither. If at least one third fall in the first class use the slice Cauchy estimate of §3.2. If at least one third fall in the second class, use Cauchy at the other endpoint. Explicitly for the simultaneous map F and a slice indicator D on those blocks the integral is
\[
         \operatorname{Tr}(\rho U_F M_D)
                          \le\mathbb P_x(D)^{1/2}.
\]
The indicator in the path integral is \(D(Fx)\) and the probability on the right uses the ordinary slice law. Both tests cost at most \(\exp[(C L-c\xi B_0)|I|]\) after adjusting constants, by (5). Otherwise at least one third satisfy the two small-price tests. Apply the normalized \(2O-I\) extrapolation of §3.2 on precisely those blocks. By (18) the Taylor loss is at most \(C\xi B_0\) per such block and the log norm is at most \(CL\). The other blocks still have unitary pullbacks. Choose \(\xi\) small before \(D_0\) large, absorbing \(3^{|I|}\) possible splits. This proves (19).

For any positive function r on a probability space,
\[
       \bar r\,1_{\{\bar r>2e^{B_0}\}}
               \le 2\int r\,1_{\{r>e^{B_0}\}} .
\]
Use this separately in the factors and integrate (19). This proves (8) with cutoff \(2e^{B_0}\) and any fixed K after adjusting constants. The proof in §4 now applies verbatim with the log cutoff increased by \(\log 2\), \(k=L\) and the scales in §10. Equations (17) and (19) supply its two moment inputs. It gives \(\operatorname{Tr}\rho\,1_{\{\sum A_j\le0\}}\le C\exp[-cN\exp(-Ca)]\), completing (16).

### 10.4. A scalar quantity involving only the two transverse measurements

Let \(q_\pm(y)\) denote the joint probabilities of the transverse record y in the two normalized center sectors, including all multiplicities. With only the ordinary thermal law on the slice we now have
\[
 \boxed{\displaystyle
       |w_- - \mathbb P_\rho\{R=-1\}|\le\delta_n,\qquad
       w_+ w_-\left(\sum_y\sqrt{q_+(y)q_-(y)}\right)^2\le\delta_n .} \tag{20}
\]
The first statement follows by coupling the commuting measurements. For the second, split the sum according to R and apply Cauchy as in (14), using the total error probability in (16). In particular a lower bound on this classical overlap suffices. The test still uses the true law of the transverse electric measurements. Replacing that law by independent stars has no justification here.

There is also a constraint on arbitrary operators that preserve the transverse record, including all operators acting on all longitudinal links alone. If \(\|B\|\le1\) and B commutes with R but anticommutes with \(\mathcal Z\), (13) gives
\(\|\sqrt\rho B\sqrt\rho\|_1\le2\sqrt{\delta_n}\)
since \(\|(R-\mathcal Z)\sqrt\rho\|_2\le2\sqrt{\delta_n}\).

**Resume here.** In each column the entire sequence of parities follows from one reference sign and the measured transverse signs. The singlet observations in (15) fix the reference sign with small thermal error. The product of those signs over columns requires the joint law, including correlations between columns. Determine whether that product can be bounded directly from the Wilson weight. There is no conclusion about neutral multiplicity from this charge test.


## 11. The distribution of every spatial electric sign at once

In this section assume
\[
                    \limsup_{t\to\infty}\frac{\log m}{t}
                                        <\frac{152}{51}.           \tag{21}
\]
This includes the scale \(\log m=(3\pi^2/11+o(1))t\), by \(\pi^2<10\). We only state a condition on the sequence of couplings and sizes.

Measure the individual link flips \(Z_e\) on **all** spatial links in one cut in \(\rho\). Let X be the resulting binary array, with sign \((-1)^{X_e}\). Let \(\mathcal C\) be the cycle space of the spatial graph over \(\mathbb F_2\), meaning even degree at every vertex. Let \(h(X)\) be the three bits of parity across the three complete transverse planes. Write P for the law of X, and \(P_0\) for the distribution obtained by first drawing the three bits from their actual joint law, then sampling uniformly from the cycles with those bits. We obtain
\[
                  \|P-P_0\|_{\rm TV}\le e^{-c t}.                \tag{22}
\]
The estimate is joint, or equivalently averaged over the true sector probabilities. It gives no estimate of those eight probabilities. Its proof uses neither (1) nor (16).

### 11.1. A stronger exponent from two adjacent time layers

For a subset A of spatial edges let \(Z_A=\prod_{e\in A}Z_e\). Let \(F=dA\) denote the set of spatial squares with an odd number of marked edges. We show
\[
    0\le\mathbb E_P(-1)^{A\cdot X}
         =\operatorname{Tr}\rho Z_A
         \le \exp[-(19t/17-C\log(2+t))|F|].                     \tag{23}
\]

In the path integral of the shifted trace the two copies of the spatial array at the cut are x and \(Z_A x\), where in this formula \(Z_A\) acts on configurations. For every \(f\in F\) their plaquette quaternions are opposite. Their two magnetic half prices sum to exactly t. All the other spatial faces of the cut carry unchanged full price. The entire shifted integrand is positive.

In each of the two adjacent time layers take the elementary prism on f. Its other five faces consist of one opposite spatial face and four temporal faces. Parallel transport, or just replacing each bottom edge in the loop by its detour on the other side, gives
\[
      \sqrt{c_{\rm base}}\le
               \sqrt{c_{\rm opp}}+\sum_{\ell=1}^4\sqrt{c_\ell}.
\]
The endpoint rung factors cancel around the detoured loop up to conjugation. This argument works separately on each side, with its own base data. By weighted Cauchy,
\[
          c_{\rm base}\le17\left(c_{\rm opp}
                                      +\tfrac14\sum_\ell c_\ell\right).
\]
Add both sides and all f in F. The left is \(2|F|\). Each opposite spatial face is used once, and each temporal face is used at most four times since each spatial edge belongs to four spatial squares. Let G be the union of all the nonbase faces used in these prisms. Consequently the sum of prices on G is at least \(2t|F|/17\). The opposite spatial faces here carry full weight, including both of their halves. The two adjacent spatial slices are distinct for the periods in use.

Delete the cut prices on F and all the prices on G, retaining the factor \(\exp(-19t|F|/17)\) outside the integral. The remaining shifted integral is bounded by the ordinary integral with exactly these deletions. To see it, split the ring at the cut and its opposite time. Reflection identifies the two half kernels since the deletion list is symmetric about the cut. The two cut arrays may differ, but the unremoved magnetic factors there are invariant under the shift. The shifted integral is \(\int K(x,y)K(Z_A x,y)\,dx\,dy\), bounded by \(\int K(x,y)^2\,dx\,dy\) by Haar invariance and Cauchy. This step needs no monotonicity of a twisted partition function. For the ordinary integral apply PU §1 (3) at zero replacement couplings, with at most \(11|F|\) removed faces. Since \(J(t)\ge c(1+t)^{-3/2}\) by a ball at identity, the cost is \(\exp(C|F|\log(2+t))\). This proves (23).

### 11.2. Counting the nonconstant coefficients

The center site transformations enforce \(X\in\mathcal C\) exactly. The Fourier characters on \(\mathcal C\) are indexed by A modulo vertex gradients. The kernel of \(dA\) in that quotient has eight elements, generated by the three complete plane flips. Indeed when all square sums vanish the three coordinate line sums are independent of their transverse locations. Subtracting the corresponding planes removes those sums. Integrating the remaining field on paths from a base site gives a vertex potential, since square moves, backtracks and the three fundamental cycles now have zero integral. Independence of the plane flips follows by testing the three coordinate cycles.

In particular \(P_0\) has the same Fourier coefficients as P on the eight characters and zero elsewhere. For any prescribed F there are at most eight characters. A nonempty \(dA\) is an even subgraph of the dual cubic lattice, since each cube has an even number of its boundary squares in F. Every nonempty component has at least four edges. For \(V=(2m)^3\) the number of connected sets of l dual edges is at most \(V C^l\), by walking the doubled edges starting at a root. Summing over unordered components and dropping the disjointness restriction gives
\[
          \sum_{\text{nonempty even }F} u^{|F|}
            \le \exp\left(V\sum_{l\ge4}(Cu)^l\right)-1 .
\]
Use the normalized uniform law on \(\mathcal C\) for Parseval applied to the difference of the two densities, then Cauchy for total variation. With \(u=\exp[-38t/17+C\log(2+t)]\), (23) gives
\[
        4\|P-P_0\|_{\rm TV}^2
           \le 8\left[\exp\left(V\sum_{l\ge4}(Cu)^l\right)-1\right].
\]
The exponent is \(O(\exp[3\log m-152t/17+O(\log(2+t))])\), proving (22). Paying only the magnetic half prices would have required \(\limsup(\log m)/t<8/3\), excluding \(3\pi^2/11\). The prism prices supply a strict margin.

### 11.3. Sign data alone and the additional singlet information

All transverse **star** signs \(C_v\), even on the entire torus, are jointly independent of the three global bits in the model \(P_0\). In fact adding a straight coordinate cycle in direction 1 changes just the first global bit and leaves those star signs fixed. A straight cycle in either transverse direction also leaves each transverse star sign fixed because it uses two transverse edges at each visited vertex. These additions biject the eight fibers. This concerns the star signs. Individual transverse bond signs still give the transverse global bits.

Thus for any function of the star signs alone guessing the first global sign, its success probability under the true law is at most \(w_++e^{-ct}\). The constant positive guess has success \(w_+\). With the additional singlet results, (16) gives success at least \(1-\delta_n\). In particular, if \(w_-\) stays above a fixed positive number along a sequence, the gain from the singlets stays above a positive number. The estimates do not assume that this premise holds.

There is also a uniform estimate on the number of individual bits conveyed. Use any \(1\le n<2m\) with the preceding decoder and put \(s=(2m)^2\). Under \(P_0\), conditional on all the global bits, the s entering signs of layer 0 are uniform subject to their one product constraint and independent of the transverse star signs. To prove it, add any even number of full longitudinal columns. Such additions preserve all the bits conditioned on and act transitively on the s signs with the fixed product. Therefore any list estimator based on the star signs alone and the three global bits, returning at most D candidate planes, succeeds with probability at most
\[
                         D\,2^{1-s}+e^{-ct}.                      \tag{24}
\]
The error term is absolute. With the singlet data, one candidate suffices with probability at least \(1-\delta_n\) by (16). This gives a distinction in the actual thermal law even when the true masses of seven sectors are arbitrarily small.

**Resume here.** The full spatial parity law is reduced in total variation to an unknown distribution on eight bits. The transverse singlet data distinguish sectors through (20), but neither (22) nor the additional information in (24) fixes the eight weights. A viable comparison must keep the dependence of those singlet results on the signs. In particular, an independent replacement of the singlet results given the transverse star signs would lose the inference in (24) if that replacement also destroys their dependence on the hidden entering signs.


## 12. How long a record one column needs

The length scale in §10 has a converse for the specified observations. Take an open longitudinal path of n edges on a single column, \(1\le n<2m\). At its \(n-1\) internal vertices observe the transverse star singlet and center sign. Let \(\widehat X\) be any prediction in \(\{-1,1\}\) of the electric sign of the first edge. Uniformly over all decision rules,
\[
        \left|\mathbb P_\rho(\widehat X=X_1)-\tfrac12\right|
                  \le Cn\exp(-c\sqrt{t\log t}).                    \tag{25}
\]
The first edge sign is the baseline sign if the path starts at the edge entering layer 0. For the upper bound on the required length by §10, take the measured window inside the path, dropping a bounded number of layers at the ends. Thus at the level of the logarithm of the required length, the order \(\sqrt{t\log t}\) is sharp up to constants. This comparison is for the single column record. An observation of another complete cross-sectional plane would give different information.

### 12.1. An interval estimate

Write \(X_i\) for the longitudinal edge flips along the path. For this proof replace each transverse projector \(Q_i\) between edges i and \(i+1\) by its longitudinal pair singlet version. The transverse sign there equals \(X_iX_{i+1}\) on the physical space. All these operators commute, and all preserve that space. Thus this replacement is valid for the joint law. Now the entire test is on the row itself.

For an interval I of l consecutive edges let \(Q(I)\) be the product of the \(l-1\) internal pair singlet projections. For any contraction B acting only on the other row edges,
\[
       |\operatorname{Tr}\rho X_{\min I}Q(I) B|
              \le C^l t^{-3(l-1)/2} e^{-ct/l}.                    \tag{26}
\]
To prove this, integrate over independent Haar gauge rotations \(g_1,\ldots,g_{l-1}\), with \(g_0=g_l=1\). The product inside the integral is a unitary pullback \(U_F\) on I followed by B. Its edge maps are
\(x_i\mapsto z_i g_{i-1}x_i g_i^{-1}\)
in the numbering local to I, where \(z_1=-1\) and the other \(z_i=1\). The trace for fixed rotations is unchanged under independent conjugation of each \(g_j\), by applying full site gauges at the internal vertices. These sites have no incident other row edges, so B commutes with those full gauges.

A useful care here is that relative angles of consecutive g's in a fixed coordinate system do not lower-bound the displacement of an arbitrary x. For a uniform bound at fixed g use their conjugacy angles \(\theta_i\in[0,\pi]\), with endpoint angles zero. The bi-invariant spherical distance moved by \(x_i\) is at least \(|\theta_{i-1}-\theta_i|\) for \(i>1\) and at least \(\pi-\theta_1\) for the first edge. This yields the factor \(e^{-ct/l}\) but alone would charge only one real dimension per internal vertex. We retain all three dimensions by doing part of the integration before Cauchy, as follows.

For each edge in I use its private positive-direction-2 face as in (18). Write \(E(x)\) for the sum of its l prices, and let
\[
                 D_g(x)=t\sum_{i=1}^l |(Fx)_i-x_i|^2.
\]
All these multiplication operators commute with B. Also (18) gives \(D_g(x)\le4(E(x)+E(Fx))\). For fixed x, integrate over g. Set \(P_i=x_1\cdots x_i\), \(h_i=P_i g_i P_i^{-1}\). The internal h's are still independent Haar, with endpoints 1. Then
\[
               D_g(x)=t\sum_{i=1}^l |z_i h_{i-1}-h_i|^2.
\]
The sum is at least \(4t/l\) by the path from \(-1\) to \(+1\) and Cauchy. For every fixed \(u>0\)
\[
       \int e^{-u D_g(x)}\,dg
             \le e^{-2ut/l}\big(C_u t^{-3/2}\big)^{l-1}.          \tag{27}
\]
Indeed use half the exponent for the distance and drop the last edge in the remaining half before integrating. Each step has the normalized three-sphere Gaussian integral bounded by \(C_u t^{-3/2}\), also seen from the density of \(1-\operatorname{Re}x\) in PU §1. The inverse map at fixed g satisfies the same bound with \(g_i^{-1}\).

For details of the order of integration, write \(\Omega=\sqrt\rho\) as a unit purification, with an untouched reference factor. View it as a vector-valued function of the private face links, so B acts on its other factors. Let \(\Omega(x)\) denote that function, where x here contains just the links in those faces. The absolute trace after integrating g is bounded by
\[
             \int dx\,dg\,\|\Omega(x)\|\,\|\Omega(Fx)\|.
\]
The map on those links is Haar preserving at each fixed g. Insert the factor
\(\exp[vE(x)+vE(Fx)-vD_g(x)/4]\ge1\)
with \(v=1/4\). Cauchy in the joint measure gives two squared integrals. The first is
\[
            \int dx\,\|\Omega(x)\|^2 e^{2vE(x)}
                  \int dg\, e^{-vD_g(x)/4}.
\]
The second is of the same form after changing variables to \(Fx\), with the inverse map. Use (5) for the outer weighted norm and (27) for the inner integral in both cases. This proves (26), including \(l=1\).

### 12.2. A telescoping sum over intervals

Let \(f(q,x)\) be a bounded function of the n longitudinal signs x and the internal singlet bits q, with \(|f|\le1\) and \(f(q,-x)=-f(q,x)\). For a prediction in (25) use \(f(q,x)=x_1\widehat X(q,(x_ix_{i+1})_i)\). A randomized prediction can be averaged over its auxiliary randomness. Expand exactly
\[
              f(q,x)=\sum_{S\subseteq\{1,\ldots,n-1\}}
                                  q_S f_S(x),
       \qquad q_S=\prod_{i\in S}q_i ,
\]
by binary finite differences at zero. Regard S as the adjacencies retained between consecutive edges. Its components are intervals, including singleton edges.

For each S write \(2 f_S(x)=f_S(x)-f_S(-x)\) as a telescoping sum by reversing all the signs from left to right, an entire component at a time. For a component \(I=[r,s]\) its contribution, before multiplying by \(q_S\), is the value at the prefix reversal through \(r-1\) minus the value at the prefix reversal through s. This difference is odd under reversal of just I. Crucially, the two prefix lengths are fixed by I alone.

Group by I, summing over all S having this component. The internal adjacencies of I belong to S, the existing adjacencies immediately to its left and right do not, and every other adjacency is unrestricted. Hence the sum over those other adjacencies is precisely evaluation of f at their true q's. Take the finite difference in all \(l-1\) internal adjacencies, set the bordering adjacencies to zero, and subtract the two prefix evaluations. What remains multiplying \(q(I)\) is bounded by \(2^l\), is odd under reversal of I, and uses no q whose longitudinal pair straddles the boundary. This is a polynomial identity on the whole binary cube. It does not condition on the actual bordering projectors being zero.

On the range of \(Q(I)\) all longitudinal signs in I agree, because each internal singlet forces their pair product to be positive. The odd difference therefore equals \(X_r\) times an operator of norm at most \(2^l\) on the other row edges, obtained by evaluating at all positive signs in I. Use (26). There are at most n intervals of each length, so
\[
          |\mathbb E_\rho f|\le C n\sum_{l=1}^n
                          C^l t^{-3(l-1)/2}e^{-ct/l}
                 \le C'n\exp[-c'\sqrt{t\log t}] .
\]
For the last step separate \(l=1\), retain a summable geometric factor for the rest, then use \(l\log t+t/l\ge2\sqrt{t\log t}\) with changed constants. This proves (25).

**Resume here.** The optimal scale of a one-column test is an estimate on the information in that record. The parity across the whole plane is the unknown quantity in the charged sector. Its prediction from a long enough record is accurate even if the sector has substantial weight. The distinct question is the probability that this prediction is negative. The total excited weight also includes the invariant sector.


## 13. What a reference system learns from measuring all the signs

Assume (21). Use \(\mathcal C\) and h from §11. Write \(P_x\) for the projection onto the electric sign array \(x\in\mathcal C\), \(P_h\) for the projection onto its global sector and \(N_h=|\mathcal C|/8\). The following trace-norm estimate includes the eigenvalues below any fixed visibility cutoff,
\[
    \boxed{\displaystyle
       \sum_{x\in\mathcal C}
        \left\|\sqrt\rho\left(P_x-\frac{P_{h(x)}}{N_h}\right)
                              \sqrt\rho\right\|_1\le e^{-ct}.}      \tag{28}
\]
In the canonical purification these are the differences of the unnormalized reference states, up to transposition. Thus an observer with the whole reference can be given the exact global bits and then a uniformly sampled electric cycle with those bits, at this aggregate error. The observer can choose a different reference measurement at every reported x.

Indeed insert \(Z_A\) at both of the opposite cuts of the ring. The first cut and second cut are each fixed by the time reflection exchanging the halves. The two prism lists in §11 are disjoint for \(m\ge6\). Their losses multiply. After deletion the two kernels in the Cauchy estimate are now \(K(x,y)\) and \(K(Z_A x,Z_A y)\). Hence by the same proof
\[
     \|\rho^{1/4}Z_A\rho^{1/4}\|_2^2
       =\operatorname{Tr}(\sqrt\rho Z_A\sqrt\rho Z_A)
        \le\exp[-(38t/17-C\log(2+t))|dA|].
\]
Summing over gradient classes with \(dA\ne0\) gives \(e^{-ct}\) by §11.2. The Hilbert-space Parseval identity for
\(D_x=\rho^{1/4}(P_x-P_{h(x)}/N_h)\rho^{1/4}\)
reads
\[
       |\mathcal C|\sum_x\|D_x\|_2^2
           =\sum_{[A]:dA\ne0}\|\rho^{1/4}Z_A\rho^{1/4}\|_2^2 .
\]
Use \(\|\rho^{1/4}D_x\rho^{1/4}\|_1\le\|D_x\|_2\) and then scalar Cauchy, changing c. This proves (28). The same Fourier bound gives, for every \(|f|\le1\), with \(\bar f\) its average on each uniform fiber,
\[
        \|\rho^{1/4}(f(X)-\bar f(h(X)))\rho^{1/4}\|_2\le e^{-ct}
\]
by Cauchy on the Fourier coefficients. This holds simultaneously for the entire electric sign algebra. It excludes no multiplicity inside a fiber.

## 14. A smaller transfer for the actual thermal count

This application keeps the *unconditional* spectrum. It uses only the magnetic part of the shift estimate at one time step and works even without (21). The remaining number of bits is small relative to the transverse area for \(\limsup(\log m)/t<4\).

Work on the physical space. Set \(V=(2m)^3\), \(d=\dim\mathcal C=2V+1\) by the edge count and connectedness. Let \(\mathcal A\) be the vector space of shifts modulo gradients, dual to \(\mathcal C\). Let \(H=\ker(d:\mathcal A\to\text{face sets})\) be the three-dimensional plane subgroup from §11.2. The letter d in \(dA\) denotes the coboundary. For any \(0<\epsilon<1/2\) and all sufficiently large t, one can choose a linear subspace \(\mathcal R\subset\mathcal A\), of codimension
\[
      \boxed{\displaystyle
          r\le C\big(1+\log(1/\epsilon)+V(1+t)^6e^{-4t}\big),
            \qquad \mathcal R\cap H=0 .}                         \tag{29}
\]
For **every** character y of \(\mathcal R\), set
\[
     P_y=\frac1{|\mathcal R|}\sum_{A\in\mathcal R} y(A)Z_A,
          \qquad T_y=|\mathcal R|P_y T P_y .
\]
This is a compression at every time step. It retains \(2^r\) possible cycle labels in place of \(2^{2V+1}\). Each of the eight global sectors retains \(2^{r-3}\) possible labels. For the trivial character, \(P_y\) is averaging over link sign translations with nonnegative coefficients. All the choices satisfy the same spectral bounds below.

Let \(\lambda_i,\lambda_{i,y}\) be the decreasing positive eigenvalue lists, including multiplicities and padded by zeros if needed. Write \(Z_m=\sum_i\lambda_i^m\) and \(Z_{m,y}=\sum_i\lambda_{i,y}^m\). Then
\[
 \begin{split}
        |\lambda_{1,y}/\lambda_1-1|&\le\epsilon,\\
        \sum_i|\lambda_{i,y}^m-\lambda_i^m|
                     &\le [(1+\epsilon)^m-1] Z_m,\\
 \frac{1-\delta}{(1+\epsilon)^m}
        \le\frac{1+S_{m,y}}{1+S_m}
                     &\le\frac{1+\delta}{(1-\epsilon)^m},
                   \qquad \delta=(1+\epsilon)^m-1 .              \tag{30}
 \end{split}
\]
In the middle inequality one can also sort separately within each of the eight sectors and sum the eight errors with the same right hand side. Here \(1+S_{m,y}=Z_{m,y}/\lambda_{1,y}^m\). Thus at \(m\epsilon=o(1)\) the log of the count including the leading eigenvalue changes by \(O(m\epsilon)\). For example, for any fixed \(a>0\), taking \(\epsilon=m^{-a-1}\) at the leading scale \(\log m/t\to3\pi^2/11\) costs
\[
              r\le m^{\,3-44/(3\pi^2)+o(1)}=o(m^2)
\]
and gives \(O(m^{-a})\) error in that logarithm. This statement is conditional only on the specified scaling of the two numbers. It makes no assumption that the original \(S_m\) is bounded.

### 14.1. A character subspace with a small sum

Put \(u=e^{-t}/J(t)\le C(1+t)^{3/2}e^{-t}\), and use the weight \(u^{|dA|}\). The dual graph count in §11.2 gives
\[
       \sum_{[A]\in\mathcal A} u^{|dA|}
                         \le 8\exp(C V u^4).
\]
Choose r independent uniform binary linear tests on \(\mathcal A\) and let \(\mathcal R\) be their common kernel. Each nonzero A enters with probability \(2^{-r}\). Thus one can choose the kernel with
\[
             \sum_{0\ne A\in\mathcal R}u^{|dA|}\le\epsilon.        \tag{31}
\]
Indeed round r up so that the expected sum is at most \(\epsilon/2\). This gives probability at least \(1/2\) of success, with failure probability at most \(2^{-b-1}\) if b extra tests are used. If the requested number reaches d, one may simply take the zero subspace. The actual codimension is at most the number of tests, and in (29)–(30) r denotes the actual codimension. Every nonzero member of H would contribute one, so (31) excludes it. The dimension assertions about labels follow by duality, since the characters of the direct sum \(\mathcal R\oplus H\) extend to \(\mathcal A\). All cycles occur in raw physical space, for example by decomposing them into edge-disjoint circuits and taking the product of their fundamental characters. The argument is an existence result with a randomized choice. No efficient procedure for verifying (31) at a given large size is used.

### 14.2. Schatten estimate at a single step

Write \(T=M D M\), where M multiplies by the magnetic half weight and D is the positive electric convolution on the gauge-invariant space, with any fixed common normalization. Set
\[
       T_0=D^{1/2}M^2D^{1/2},\qquad
       B_y=D^{1/2}M\,|\mathcal R|P_y\,M D^{1/2}.
\]
These have the same nonzero spectra as T and \(T_y\), respectively, by reversing a product with its adjoint. These identifications preserve the global sectors since all factors commute with the full plane flips.

For A let \(M_A\) omit just the magnetic faces in \(dA\). Then
\[
                M Z_A M=e^{-t|dA|} M_A Z_A M_A .
\]
This follows from the two opposite half prices as in §11.1. For any even integer \(p\ge6\), apply Schatten Hölder with factors \(D^{1/2}M_A\), \(Z_A\) and \(M_A D^{1/2}\) at indices \(2p,\infty,2p\). This gives
\[
 \begin{split}
       \|D^{1/2}M Z_A M D^{1/2}\|_p
        &\le e^{-t|dA|}\{\operatorname{Tr}(M_A D M_A)^p\}^{1/p}\\
        &\le u^{|dA|}\|T_0\|_p .                                 \tag{32}
 \end{split}
\]
The second inequality uses PU (3) on the ordinary p-ring with \(|dA|\) deleted spatial faces at each slice. No twisted comparison is assumed. The same u works for arbitrarily large p on this fixed spatial box. By the triangle inequality and (31)
\[
                 \|B_y-T_0\|_p\le\epsilon\|T_0\|_p .
\]
Taking \(p\to\infty\) proves the first line of (30). For \(p=m\), telescope the m-th powers and apply Schatten Hölder to each product of m factors. One obtains
\[
            \|B_y^m-T_0^m\|_1
               \le \epsilon\sum_{j=0}^{m-1}(1+\epsilon)^j Z_m
               =\delta Z_m .                                     \tag{33}
\]
The sum of absolute differences of the sorted eigenvalues of two positive trace-class operators is at most the trace norm of their difference. For a short proof in finite dimension, add the positive part of their difference to the second operator. This upper operator dominates both. Compare the two lists to its list by min–max and sum the two trace increases. Their sum is exactly the trace norm. The same proof works for positive trace-class operators by compact min–max and the trace formula. Applying it on each global sector and adding proves the middle line of (30), since (33) is block diagonal. The last line follows by dividing the trace bounds by the appropriate top powers.

### 14.3. Scope

The \(T_y\) with trivial character is a positive integral transfer with an additional sign average at each step. The retained labels describe only the signs. Integer and half-integer representation sizes consistent with those signs, their multiplicities, and the continuous link integrations remain. A count of \(2^r\) sign labels is not a bound on operator rank. The ratio in (30) gives room to transfer a strict physical threshold proved for \(T_y\). Nothing in (29)–(33) establishes such a threshold.

**Resume here.** Determine whether the repeated compression of §14 can be combined with a bound on the remaining representation sizes or a sector comparison. It would suffice for the count target to give, for some choice satisfying (31), an upper bound for \(\log(1+S_{m,y})\) strictly below \(\log(1.030)\) by more than the explicit loss in (30).
