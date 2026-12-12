# YM-R250 | Realizable frustrated stars and the cost of conditional entropy

## Result

On even periods of at least eight, for every seven-link block of the parity construction in YM-R238, the set of attainable ordered six-tuples of exterior vectors \(b_i=O_i^*v_i\) is **the entire product of six closed balls of radius five in** \(\mathbb R^4\). This holds for one target block in any fixed admissible packing. The other blocks need not realize prescribed vectors at the same time. The assertion respects all shared links of the 36 plaquettes and allows each exterior to be a genuine periodic \(SU(2)\) field.

In particular the two-well example of YM-R244 Section 6 occurs on the support of the Wilson exterior. For the optimal conditional Poincaré coefficient \(C_{\rm opt}(z,t)\) of one seven-link block,
\[
 \liminf_{t\to\infty}\frac1t\log
       \operatorname*{ess\,sup}_{z\sim\rho_t} C_{\rm opt}(z,t)
          \ \ge\ d_*=6\big(\sqrt2-\sqrt{1+\sqrt{2/3}}\big)>0.         \tag{1}
\]
The same rate is necessary for a bound of the averaged **within-block** entropy by the energy in that block alone, even for two invariant likelihoods of exact pointwise mean one with arbitrarily small positive bounds on their log slopes. A full-field energy also pays for the dependence on the exterior. The example gives no obstruction of this kind for that energy or for the particular optimizing families of YM-R227.

## Labels

**conjectured**. Paper construction using the matching of YM-R190 and the block notation of YM-R238–YM-R240. The two-well potential was suggested in an independent reading of YM-R238. A parallel investigation of YM-R244 identified free source links for unit vectors. The argument here uses a triangular order on the routes to realize all tilt lengths. No sampling or formal replay.

## Evidence

### 1. Thirty routes with shared exterior links

Use the untwisted Wilson probability on even periods of at least eight in each direction. Coordinates of sites in this section are measured from the base of the target center link. Denote the positive axis steps by \(\mu,\nu,\rho,\lambda\), with the center from \(0\) to \(\mu\). The letter \(\rho\) here denotes a step. The exterior probability will be written \(\rho_t\). The two endpoint directions of selected links are \(\nu,\rho\), respectively, and the parallel selected neighbors lie in the two layers at displacements \(\pm\lambda\). These four axes are different by YM-R240 Section 1. To see it directly, the residual transverse parity triple is one bit from one of the two complementary selected triples. This fixes \(\lambda\). Neither endpoint can be selected along \(\mu\) or \(\lambda\), since the two \(\mu,\lambda\) faces already have their unique selected edge. Equal remaining directions at the two endpoints would give two selected edges on a face.

We can orient the two selected links at an endpoint outwards, taking inverses when necessary. For a selected edge from \(a\) to \(a+d\), the six plaquettes correspond to the six signed unit steps \(s\) perpendicular to \(d\). Each complementary three-edge route goes from \(a\) to \(a+s\), then to \(a+d+s\), then to \(a+d\). Its middle edge is called the opposite edge. Exactly one such route contains the center. The remaining five displacements are in the table. The two signs \(\sigma=\pm1\) give two separate rows of links in each family.

| Family | Selected edge | Displacement using center | Five other displacements \(s\) |
|---|---|---|---|
| A | \(0\to\sigma\nu\) | \(\mu\) | \(-\mu,\ \pm\rho,\ \pm\lambda\) |
| B | \(\mu\to\mu+\sigma\rho\) | \(-\mu\) | \(\mu,\ \pm\nu,\ \pm\lambda\) |
| C | \(\sigma\lambda\to\mu+\sigma\lambda\) | \(-\sigma\lambda\) | \(\sigma\lambda,\ \pm\nu,\ \pm\rho\) |

In each of the 30 other routes mark its opposite edge. All marked edges are residual by uniqueness of the selected link on each plaquette. None is a center, since every selected neighbor of the target has only that target in its list of residual centers. The same reasoning makes every residual side link other than the target exterior. Thus all marked variables really are exterior variables, including when the other selected links are also integrated. We use the following incidence facts.

1. Marked edges of different families have different axes. In A the two possible signs extend from the same level zero of the \(\nu\) coordinate to opposite adjacent levels. The five choices of the other coordinates distinguish the five displacements. The same argument applies to B with \(\rho\). In C the signed \(\lambda\) coordinate of an opposite edge is \(\sigma\) or \(2\sigma\), and the remaining coordinates distinguish the four cases at \(\sigma\). Thus all 30 are different as unoriented edges.
2. A marked edge used as a side edge in another route must touch an endpoint of the associated selected link. The endpoints to check are \(0,\pm\nu,\mu,\mu\pm\rho,\pm\lambda,\mu\pm\lambda\). In A, the displacements \(-\mu,\pm\rho\) give no such contact. The displacements \(\pm\lambda\) touch only the endpoint \(\pm\lambda\) in C. In B, the displacements \(\mu,\pm\nu\) give no contact, and the displacements \(\pm\lambda\) touch only the endpoint \(\mu\pm\lambda\) in C. No marked C edge touches any listed endpoint. These facts follow by looking at the two endpoints of each marked edge \(a+s\to a+d+s\). All offsets fit in \([-2,2]^4\), where the periods preclude extra coincidences.
3. More explicitly the C route based at \(\sigma'\lambda\) with displacement \(\sigma\nu\) has an A mark on its first side. For displacement \(\sigma\rho\) it has a B mark on its last side. These are the only shared marks, one in each of eight C routes. The two outward C routes have no shared marks. In particular no mark is used in any of the six center routes. The possible side occurrences in C from point 2 have direction \(\nu\) or \(\rho\), while the C center route uses only \(\mu,\lambda\).

Fix all unmarked exterior links, for example at the identity. This fixes the orthogonal maps \(O_i\) in the center routes. They are products of left and right unit multiplications and possibly inversion of the center. A complementary route with its two side links fixed can give any unit quaternion as its transport by setting the middle variable, since multiplication on either side and inversion are bijections.

Prescribe the 20 other transports in A and B first. Each uses just its own mark from this set and no C mark. Once these are set, prescribe the ten remaining transports in C by their own distinct middle edges. In this last step some side values can already have been fixed by the first step. None has to be changed. Hence 30 arbitrary unit quaternions can be realized simultaneously as the noncenter transports, with the six \(O_i\) unchanged.

For a target \(b_i\) of norm at most five, let \(r n=O_i b_i\), \(r=|b_i|\), taking \(n\) any unit vector if \(r=0\). Use the vector \(n\) once. For the other four use two pairs of unit vectors with component \((r-1)/4\) in direction \(n\) and opposite perpendicular components in each pair. The required component belongs to \([-1/4,1]\). Their sum with \(n\) is \(O_i b_i\). This constructs every ordered six-tuple. Reversing a selected link conjugates each transport and multiplies its tilt coordinates by the same orthogonal map, leaving \(O_i^*v_i\) unchanged. The target statement is therefore independent of those orientation choices. The restriction on periods avoids, in particular, the coincidence of the outward C marks at a transverse period of four.

### 2. A uniform open neighborhood of the two wells

Take any orthonormal positively oriented basis \(e_1,e_2,e_3,e_4\) of quaternion space. Use the three positive vectors \(e_j\) and their negatives for \(j=1,2,3\), assigned in any fixed order. By Section 1 there is an exterior realizing them. Denote its tuple by \(b^0\). Write \(x\) now for the quaternion center. The central conditional probability at a given exterior is proportional to \(e^{F_t(x)}d\sigma(x)\), where
\[
     F_t(x)=\sum_{i=1}^6\log j(t|x+b_i|),\quad
     j(s)=\int_{S^3} e^{s y_1}d\sigma(y),\qquad
     G_b(x)=\sum_i|x+b_i|.
\]
The logarithmic error is uniform over all six balls and all centers. Indeed
\[
        c e^s(1+s)^{-3/2}\le j(s)\le e^s\qquad(s\ge0)
\]
by integrating on the angular cap of radius \((1+s)^{-1/2}\), whose volume is at least a constant times its cubed radius. Thus \(F_t/t\to G_b\) uniformly, since all six lengths are at most six. At \(b^0\),
\[
 G_{b^0}(x)=2\sum_{j=1}^3\sqrt{1+\sqrt{1-x_j^2}} .
\]
The maxima at \(\pm e_4\) have height \(H=6\sqrt2\). The maximum on \(x_4=0\) is \(H-d_*\), by concavity in the three squared coordinates whose sum is one there. Equal squared coordinates attain it.

We use an invariant test that does not require any global choice of frame. In the tuple at an arbitrary exterior \(z\), let \(b_{i_1},b_{i_2},b_{i_3}\) be the three entries corresponding at the target to \(e_1,e_2,e_3\). Define
\[
             D_z(x)=\det[b_{i_1},b_{i_2},b_{i_3},x].
\]
Under a site gauge let \(R\) be the orthogonal action on the center, and \(R_i\) on the associated selected spin. Parallel transport gives \(v_i\mapsto R_i v_i\) and \(O_i\mapsto R_i O_i R^{-1}\) by equality of the new and old center routes for every center value. Thus all \(b_i\) transform by \(R\). Left and right unit quaternion multiplications preserve orientation by connectedness, so the determinant is invariant. At the chosen target it equals \(x_4\).

Fix \(0<\eta<d_*/6\). Choose two small open caps about the two poles where \(G_{b^0}>H-\eta/3\), and a band about the equator where \(G_{b^0}<H-d_*+\eta/3\). Choose \(\delta>0\) small. Take a smooth odd scalar function \(\psi_\delta\) equal to the sign for arguments of magnitude at least \(\delta\), bounded by one, with derivative bounded by a constant times \(1/\delta\). Write \(f_z(x)=\psi_\delta(D_z(x))\). By taking \(\delta\) sufficiently small, restricting the tuple to a fixed neighborhood of \(b^0\), and taking \(t\) sufficiently large, we have simultaneously
\[
 \begin{array}{ll}
    F_t/t\ge H-\eta,\ \ f_z=\pm1 &\text{on the respective caps},\\
    F_t/t\le H-d_*+\eta &\text{on the support of }d_x f_z,\\
    F_t/t\le H+\eta &\text{on the whole sphere}.
 \end{array}
\]
Indeed the determinant converges uniformly to \(x_4\) and \(G_b\) to \(G_{b^0}\) as the tuple approaches its target. The derivative of the determinant in \(x\) is uniformly bounded by \(5^3\).

Let \(\nu_z\) be the normalized conditional law on the entire target block. All the following bounds on this test use only its central marginal. The two cap probabilities are each at least \(c_\eta e^{-2\eta t}\). The gradient support has probability at most \(C_\eta e^{-(d_*-2\eta)t}\), using a single cap to lower bound the denominator. The two-copy variance formula on opposing caps therefore gives
\[
   {\rm Var}_{\nu_z} f_z\ \ge\
       c'_\eta e^{(d_*-6\eta)t}
                       \int|d_{\rm block} f_z|^2d\nu_z .             \tag{2}
\]
The in-block derivative uses the center only. Both sides before comparison are unchanged under gauge transformations of the exterior. Thus (2) holds also on the gauge saturation of the indicated neighborhood.

This event has positive probability on the physical field for every fixed \(t\). More explicitly, restrict the at most 102 distinct exterior links of these 36 faces to fixed small balls about their constructed values. There are at most \(6\cdot2+30\cdot3=102\) exterior occurrences. Continuity gives a common radius \(r_\eta>0\) such that the restrictions imply the required tuple tolerance. One may take the radius independent of the periods since the routes have fixed length and only products, sums and isometries enter. Conditional on all other links each restricted link has normalized density at least \(e^{-12t}\) against Haar, since it meets six prices between zero and two before multiplication by \(t\). Iterated conditioning gives the lower bound
\[
                 \left(\sigma(B_{r_\eta})e^{-12t}\right)^{102}
\]
for this exterior event, also for its gauge saturation. For fixed \(t\) the conditional coefficient is measurable. For every smooth nonconstant test its variance-to-energy ratio is continuous in \(z\), since the conditional integrals have positive smooth weights. Their supremum is lower semicontinuous. This proves (1) by (2) and arbitrary \(\eta\). The lower bound on probability can be very small. It gives no useful typicality assertion.

### 3. A consequence for exact-mean likelihoods

For a single target block \(b\) consider any claimed estimate
\[
       \sum_i\pi_i\int {\rm Ent}_{\nu_z}(h_i)\,d\rho_t(z)
             \le C(t)\sum_i\pi_i\int|d_b\sqrt{h_i}|^2 d\mu_t ,      \tag{3}
\]
where \(\mu_t\) is the full law. It suffices to test likelihoods depending on this block and the exterior alone. Other block variables never enter the tests, and the target block law given all other links is \(\nu_z\). We take positive smooth invariant \(h_i\), each of integral one, with pointwise weighted mean one. We can even require the conditional means given the exterior to be one. Allow any prescribed strictly positive upper bounds on the individual log gradients and on the oscillation of the log likelihoods on whole blocks, for each fixed finite geometry and \(t\).

Choose a nonzero nonnegative smooth exterior cutoff supported inside the good neighborhood for (2), and average it over the compact group of site gauges to obtain \(\chi\). It is smooth, invariant, nonzero and supported in the saturation since the initial support is compact. Let
\[
 H_z(x)=\chi(z)\left(f_z(x)-\int f_z\,d\nu_z\right),\qquad
     \pi_\pm=\tfrac12,\qquad h_\pm=1\pm aH_z(x).
\]
The centering term is smooth for each \(t\) by differentiation of the positive normalized integral on a compact domain. All likelihood requirements hold for sufficiently small \(a>0\), including the prescribed bounds by smoothness and compactness. As \(a\) decreases to zero at fixed \(t\), the two sides of (3) before multiplication by \(C(t)\), divided by \(a^2\), converge respectively to
\[
       \tfrac12\int \chi^2{\rm Var}_{\nu_z} f_z\,d\rho_t,\qquad
       \tfrac14\int\chi^2\int|d_b f_z|^2d\nu_z\,d\rho_t.
\]
These follow by Taylor expansion at one and the conditional mean identity. The second integral is positive because the conditional functions are nonconstant on the support where the cutoff is positive. Equation (2) forces \(C(t)\ge 2 c'_\eta e^{(d_*-6\eta)t}\). Thus \(\liminf t^{-1}\log C(t)\ge d_*\). The same examples apply to a sum of all purely internal energies because the other internal derivatives vanish. The conditional marginals on the exterior are exactly constant, so adding their entropy on the right does not change the example.

## Not done / not checked

GAP: (3) charges only the internal gradient. The exterior gradients of the cutoff, the three vectors in the determinant, and the conditional mean can be costly. For example, differentiating the conditional mean contributes both a mean derivative and a covariance with a score of size at most \(6t\) in one exterior link. The small-amplitude limit does not eliminate their relative contribution. We have no identification of these likelihoods with optimizers of a physical observation problem. An exceptional set causing exponential growth of a uniform conditional constant is consistent with inverse moment bounds for the unconditioned exterior. No physical seed, obstruction to a full-field gap, or continuum statement follows.

## Resume here

When using a second integration, retain the dependence of the coefficient on the minimum face price and the derivatives of the exterior. A further uniform improvement of the upper exponent in YM-R244 must also work for the abstract six-vector ball product, since its vectors are all realizable at a fixed center.
