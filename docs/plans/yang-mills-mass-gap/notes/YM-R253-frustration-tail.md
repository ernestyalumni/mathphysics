# YM-R253 | Exponential probability bounds for a frustrated exterior

## Result

Fix one seven-link block from YM-R250 on even periods of at least eight. Let \(b^0\) be the six vectors \(\pm e_1,\pm e_2,\pm e_3\), in a fixed order in a quaternion orthonormal frame. For any fixed open neighborhood, the probability of the raw ordered target, conditional on all links except 22 specified exterior links, is at least \(c e^{-168t}\). For its saturation under site gauges the conditional lower bound improves to \(c e^{-132t}\). The constants are independent of the other links, box size and \(t\).

A lower bound on the unconditioned Wilson probability has a smaller exponent. For the gauge-saturated neighborhood it is at least \(\exp[-(S+o(1))t]\) in the lower exponential-rate sense, where
\[
 S=126-6\sqrt2-6|b^0_{C+}+b^0_{C-}|.
\]
Here \(C+,C-\) label the two parallel selected neighbors in YM-R250. In particular one may place targets on different axes in these two positions to get \(S=126-12\sqrt2\). For saturated radius-\(r\) neighborhoods the upper estimate is \(\lim_{r\downarrow0}\limsup_{t\to\infty}t^{-1}\log\rho_t(\mathcal U_r)\le-(36-6\sqrt2)\). The unconditioned bounds apply along \(t\to\infty\) on the tori in YM-R174 with a fixed bound on \((\log t)/m\), and separately on any one fixed admissible box.

For the diagonal formula of YM-R238 with true optimal block Poincaré coefficients, the inverse moment \(\mathbb E_{\rho_t} B_a^{-p}\) at an exterior link \(a\) incident to the block grows exponentially for every
\[
 p>\frac{126-12\sqrt2}{6(\sqrt2-\sqrt{1+\sqrt{2/3}})} .
\]
The ratio is approximately \(273.51\). This uses only scalar monotonicity of the inverse diagonal formula. It complements the upper moment bounds for \(p<14013/1600\) in YM-R241. The interval between the two comparisons remains open. The obstruction concerns a particular diagonal comparison, with no inference of a failure of the true exterior energy or the full-field entropy estimate.

## Labels

**conjectured**. Paper estimate on neighborhoods and the conditional variance coefficient. The lower variance estimate and the triangular route labeling are from YM-R250. The upper probability bound and the uniform local-flatness input use the Wilson plaquette moment of YM-R174 as in YM-R241. These are analytic estimates at a fixed target, without sampling.

## Evidence

### 1. Twenty-two adjustable links

Use the coordinates of YM-R250 Section 1. The \(A\) rows are the selected links from \(0\) to \(\pm\nu\), the \(B\) rows those from \(\mu\) to \(\mu\pm\rho\), and the \(C\) rows those from \(\pm\lambda\) to \(\mu\pm\lambda\). Initially mark the 20 opposite links of the five noncenter routes in each of the four \(A,B\) rows. Among the ten \(C\) opposite links keep just its two far marks, with transverse coordinate \(+2\lambda\) or \(-2\lambda\). Freeze the other eight \(C\) opposite links and every other link in the original, unfixed Wilson field. In particular this conditioning may include the seven internal block variables. All the 22 marks are exterior links of the stated packing. Bounds uniform under this finer conditioning also hold given just the other exterior links by conditional averaging. All \(O_i\) in \(b_i=O_i^*v_i\) are fixed under these 22 variations.

Each \(A,B\) route has its own mark. In each \(C\) row, the routes at \(\pm\nu\) use the two distinct \(A\) marks on that \(\lambda\) layer as side links. The routes at \(\pm\rho\) use two distinct \(B\) marks there. Each of these four routes contains only its own side mark among the 22. The fifth \(C\) route has its own far mark. Thus each noncenter route contains exactly one of the 22 marks, and no center route contains any. At each occurrence the map from its mark to the route transport with frozen neighbors is real orthogonal on the unit quaternions, allowing inversions.

Every plaquette touching the 22 marks has exactly one mark. In family \(A\), the transverse triples at the five opposite-link locations all have the same parity of coordinate sum. No two can be one step apart transversely. The two signs of the selected edge produce consecutive collinear links when the displacement is the same, which cannot form opposite edges of a square. The same argument applies to \(B\), and the two far \(C\) links are separated by four in the \(\lambda\) direction. Perpendicular \(A,B\) marks have disjoint endpoint sets since their \(\mu\) levels are respectively \(0,-1\) and \(1,2\). All \(A,B\) marks have \(|\lambda|\le1\), so none meets either far \(C\) mark. All listed signed endpoint coordinates lie between \(-2\) and \(2\). Equality modulo a period of at least eight within these ranges is ordinary equality. For possible transverse separations of one, a coordinate difference of absolute value at most four cannot be congruent to a unit step unless it already equals that step. Thus moving the target across any periodic seam leaves the count unchanged. Therefore exactly \(6\cdot22=132\) distinct faces depend on the marks.

To prescribe a unit target \(b_i^0\) in each row, first prescribe two canceling pairs of unit transports on the four side-marked \(C\) routes of each row. Its far transport is \(O_i b_i^0\). This fixes the eight shared side marks and the two far marks. Each \(A,B\) row has now spent two of its five transports. The target minus their sum has length at most three and is the sum of three unit quaternions. For length \(r\in[0,3]\) in direction \(u\), use \(u\) and a pair with component \((r-1)/2\) along \(u\) and opposite perpendicular components. At zero choose any direction. Set the remaining twelve marks by their respective routes. This realizes the target for every set of frozen links.

Fix a product of equal small Haar balls about the constructed marks. A mark variation of chord distance at most \(h\) moves each of its route transports by at most \(h\), and each \(b_i\) by at most \(5h\). Write \(v_h\) for the one-ball probability. Changing the sign of all 22 marks flips every noncenter route and every \(b_i\). The two signed tuples belong to the same gauge saturation since the center endpoints implement all orientation-preserving quaternion rotations and \(-I_4\) is among them. At each paired cap point every touched face has opposite trace on the two signed configurations. Its mean price is exactly one. The conditional denominator of the local Gibbs density with the 132 face prices is at most one relative to product probability Haar, since each price is nonnegative. Jensen on the two signed caps gives
\[
        \Pr(\text{saturated target}\mid\text{frozen links})
                            \ \ge\ v_h^{22}e^{-132t}.                 \tag{1}
\]
Equivalently one may average the two integrals with weight one half. Possible overlap of the caps has no adverse effect on that bound.

For a single ordered target choose each canceling pair on the \(C\) sides as \(U,-U\) with \(U\) Haar. Its two transports each have mean zero. The eight shared marks and their corresponding \(A,B\) transports therefore have zero means by their fixed orthogonal maps. The two far marks have mean of norm one. In each \(A,B\) row assign the three remaining unit transports in a uniformly random permutation of their prescribed triple. Each has unconditional mean \(O_i b_i^0/3\) since the other two transports have zero mean. Thus the twelve corresponding marks have mean norm \(1/3\). Each touched face depends on a single mark through a norm-one real linear functional in its normalized trace. Its expected price is at most one plus the norm of that mark's mean. The total expected price is at most \(132+6(2+12/3)=168\). Randomizing in each Haar ball about the resulting marks multiplies each mean by the same scalar of magnitude at most one, by spherical symmetry. Jensen yields the conditional lower bound \(v_h^{22}e^{-168t}\) for the raw ordered neighborhood. Indeed the averaged normalized cap measure is dominated by \(v_h^{-22}\) times Haar on that neighborhood. Exact tuples are distinct from neighborhoods. Already fixing one \(A\)-row sum to an exact vector has probability zero, by conditioning on one of its continuously distributed marks.

### 2. A cheaper local trial field at typical unconditioned exteriors

In this construction change only the 20 \(A,B\) marks and the seven internal block links. Start with all links identity. All \(C\) opposite marks, including both far ones, are now fixed. In each \(C\) row the target minus the fixed far transport has length at most two. Four unit vectors can give this sum, for instance by taking two pairs with a common component in its direction and canceling perpendicular components. Use the four independent \(A,B\) side marks for them. Fill the three remaining transports in each \(A,B\) row as before. At identity unmarked links the maps on the routes and center preserve the real part, since only identity multiplication and possible inversion occur.

Temporarily leave the seven internal spins at identity. All faces affected by the 20 marks contain precisely one, so the sum of their prices is
\[
       6\left(20-\sum_{\text{four } A,B\text{ rows}}\operatorname{Re} b_i^0\right).
\]
This uses each of the 20 marks exactly once as an opposite edge in the \(A,B\) noncenter routes. The sum of all six \(b_i^0\) is zero. By a common \(SO(4)\) rotation of the target inside its saturation, the sum of real parts above can equal \(|b^0_{C+}+b^0_{C-}|\), including the case where it is zero.

There are 120 faces touching an \(A,B\) mark. Of the 36 target-block faces, 20 have such a mark as opposite edge and eight more have one as a side edge. The six center routes and two far \(C\) routes have none. At identity on the unmarked links these last eight faces have zero price. Thus the union has \(92+28+8=128\) faces, of which 92 remain fixed upon varying the block.

The 36 target-block faces contribute 30 to this total trial action at identity internal variables, since their total trace is \(6+\sum_i\operatorname{Re} b_i^0=6\). Varying the seven internal links changes just these 36 faces and leaves the exterior tuple fixed. The exact minimum of their price is \(36-\max_x\sum_i|x+b_i^0|=36-6\sqrt2\). At a maximizing center, take each selected spin in the direction of its tilt. Replacing 30 by this minimum gives the trial cost \(S\) in the Result. This counts the union of the touched faces once, including those touched both by a mark and an internal spin.

To use this trial uniformly in the volume, freeze everything except its 27 variables. In the coordinate box \([-3,3]^4\) all faces touching them and all routes of the six \(b_i\) are present. This is an embedded local box on periods at least eight. For any tolerance \(\delta>0\), the event that its frozen links can all be brought within \(\delta\) of identity by a common local site gauge is measurable in the frozen links. One may take the minimum over a compact product of site groups. This event has probability tending to one uniformly along the stated running boxes. To check this, first ask that every plaquette of the entire local box has chord distance at most \(\tau\) from identity. On a coordinate tree in the box one can make all links uniformly close to identity. Compare the path in fixed coordinate order to a site followed by one positive step with the ordered path to the next site. Deforming the path to put the final step in coordinate order uses a product of conjugated plaquette holonomies from at most 18 plaquettes, since each other coordinate spans at most six steps. Unitary multiplications and conjugations preserve chord distance, so each link in this gauge has distance at most \(18\tau\) from identity. Restriction to the frozen links now proves the required event. For fixed \(\tau>0\), the YM-R174 one-plaquette exponential moment and a union bound over the fixed box make the probability of failure tend to zero, since chord distance squared is twice face price. On a single fixed finite torus one may instead use \(t^{-1}\log Z_t\to0\), by integrating in arbitrarily small full-field neighborhoods of the flat identity field, and then bound the probability of any fixed positive price.

For each frozen configuration in this event use a gauge aligning its local frozen links. Extend this site transformation outside the local box, and use Haar balls on the 27 free links about the trial values in this gauge. Haar and the action are invariant. Continuity of the finitely many products ensures that the saturated target holds and the price of all touched faces is at most \(S+\xi\), for any fixed \(\xi>0\) after choosing both tolerances small enough. The conditional denominator again is at most one. Only frozen links in the coordinate box are required to be close to identity in a local gauge. The lower bound on the conditional probability holds pointwise for every such frozen configuration and uses no measurable choice of gauge. The coordinate-tree argument on the full field estimated the probability of the frozen-link event only. It follows for every fixed open saturated target neighborhood \(\mathcal U\) that
\[
           \liminf_{t\to\infty} t^{-1}\log\rho_t(\mathcal U)
                                       \ \ge -S .                    \tag{2}
\]
First choose tolerances for \(\xi\) and the given neighborhood, then take large \(t\), then decrease \(\xi\). A finite net of rotations and the invariance of the full exterior law also give this lower exponential rate for a raw ordered neighborhood. Indeed a sufficiently smaller saturated neighborhood is covered by finitely many translates of the raw one. For a saturated neighborhood \(\mathcal U\) covered by \(N\) translates of the raw neighborhood \(\mathcal V\), this gives \(\rho_t(\mathcal U)\le N\rho_t(\mathcal V)\). The number of translates does not depend on \(t\) or the box.

### 3. Upper probability and inverse moments

For a saturated radius-\(r\) neighborhood measured in the maximum Euclidean distance of the six vectors in \(\mathbb R^4\), the function \(\max_x \sum_i|x+b_i|\) is \(6\)-Lipschitz in this distance. Hence the 36 actual face prices of the block sum to at least \(36-6\sqrt2-6r\) throughout the event. For every fixed \(0<\gamma<1\), writing \(D_0\) for the bound on \((\log t)/m\) denoted by \(A\) in YM-R174, that note gives
\[
       \rho_t(\mathcal U_r)
          \le \exp\!\big[36C_{\gamma,D_0}
                         -\gamma t(36-6\sqrt2-6r)\big] .             \tag{3}
\]
The same fixed-box upper exponential comparison follows using \(t^{-1}\log Z_t\to0\). One can let \(r\) decrease and \(\gamma\) increase to one after taking the exponential upper rate. The lower trial price and this upper probability estimate leave a substantial gap, so neither identifies an exact rate.

Let \(b\) now denote the target block and \(a\) any one of its incident exterior links. Use \(C_b^{\rm opt}(z,t)\), the least Poincaré coefficient of the true conditional block law. Define the diagonal surrogate exactly as in YM-R238 (5) with these optimal coefficients on the blocks. For \(0<\eta<d_*/6\) with
\[
                    d_*=6(\sqrt2-\sqrt{1+\sqrt{2/3}}),
\]
YM-R250 (2) gives \(C_b^{\rm opt}\ge c_\eta e^{(d_*-6\eta)t}\) on a fixed sufficiently small saturated neighborhood, uniformly in the period. Thus at large \(t\), \(\min(108,36C_b^{\rm opt})=108\). The term of block \(b\) alone in this diagonal formula gives \(B_a^{-1}\ge432t^2 n_{ba} C_b^{\rm opt}\) on the event, with \(n_{ba}\ge1\). Combining with (2) and decreasing \(\eta\) yields
\[
        \liminf_{t\to\infty}\frac1t\log\mathbb E_{\rho_t} B_a^{-p}
                               \ \ge\ p d_*-S,\qquad p>0 .           \tag{4}
\]
Any larger valid choices of the block Poincaré coefficients only increase this inverse surrogate. For antipodal \(C\) rows use \(S=126-6\sqrt2\). One may arrange the signs and order of the two-well targets so that the \(C\) rows come from two orthogonal axes. Then \(S=126-12\sqrt2\) without changing \(d_*\), giving the strict threshold in the Result. Equation (1) alone would give the weaker sufficient threshold \(p>132/d_*\) on all the admissible boxes without a typical-flatness input. At equality (4) supplies no divergence conclusion. Along \(t\sim a_0\log M\), \(a_0>0\), a strictly positive rate also gives polynomial divergence in the mesh denominator in the lower logarithmic-rate sense.

## Not done / not checked

GAP: The minimal action realizing the frustrated exterior, the optimal exponent for a uniformly conditioned probability, the sharp conditional spectral barrier and the exact inverse-moment threshold have not been determined. In YM-R238 the actual inverse matrix uses conditional covariances of exterior scores. A lower bound on its diagonal **upper comparison** gives no lower bound on that matrix. The likelihoods detecting the conditional bottleneck have no identification with the full-field optimizer. These results neither exclude a full-field entropy estimate nor imply a physical mass gap.

## Resume here

To improve the moment threshold, one could reduce the exterior trial action while keeping an invariant conditional barrier, or prove a larger barrier at a different attainable tuple. A lower bound for a genuine matrix direction would also require a quantitative lower bound on its actual conditional score variance.
