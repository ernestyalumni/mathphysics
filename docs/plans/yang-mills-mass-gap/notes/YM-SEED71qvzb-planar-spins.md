# YM-SEED71qvzb. A four-dimensional test against planar spin replacement

## Result

Fix \(C_0<\infty\). Take the SU(2) Wilson law of SEED2 at cell size s, and **any** of its eight masks. A planar square of parallel spatial links in the interface of SEED71qvz has one-coordinate space \(S^3\). Replacing that square, conditional on its complement, by a two-dimensional nearest-neighbor O(4) site model with scalar bonds bounded by \(C_0\beta\) in absolute value incurs the following errors for all sufficiently large s and \(\beta\):
\[
 \operatorname{TV}\ge 1-C e^{-c s^2},\qquad
                 \operatorname{Aff}\le C e^{-c s^2}.                 \tag{1}
\]
The comparison permits arbitrary mixtures at fixed complement, site-dependent frames fixed before the spin draw, a common orthogonal alignment chosen **after** seeing the spins, and arbitrary changes of their individual signs. The link square and the test are specified below. The law of the complement can be arbitrary. No relation between s and \(\beta\) is needed.

The key estimate predicts one link on a spatial wall of the four-dimensional field, skipping all other links of its sheet except one at distance R. Its squared error scale is \((1+\log\log R)/\beta\), in the probability sense of (4). A two-dimensional twist spreads over many more angles at large fixed R. The proof also allows the actual two transverse bond rotations in good local frames and gives a multiple-sheet version with exponent of order \(s^3\).

Both laws in the conditional-product comparison share the wall marginal. The test therefore **cannot** distinguish them from each other. Equation (1) restricts direct probability-law replacements. It leaves open other uses of the spin estimates in entry 215 of the local mathematics archive.

## Labels

**Conjectured** pending independent review. **Source-claims** for the conditional variation and simultaneous face estimates below. Author-side readers suggested the spatial-wall predictor and the finite-rank argument for a common alignment. Three author-side readers checked the projection, error transfer, spin rotation and multiple-sheet estimates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED2-slab SEED8b-growing SEED41e-odds SEED71qvf-charged-obstruction SEED71qvw-reciprocal-tensors SEED71qvz-interface-transport SEED71qvza-trace-annuli
do
    git show dc3b7f3fb:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Geometry and the class of trial laws

Translate the target X to the cell \([0,s-1]^4\) with time first. Every spatial link on its lower time wall belongs to \(V=\mathcal I\cap X\) of SEED71qvz. Indeed the temporal plaquette immediately below meets a hidden link in the cut at \(PX\), since P consists of earlier cells at the same time layer. Only this wall is needed.

Choose one spatial direction j and call the other two directions 1 and 2. At \(x_j=\lfloor s/2\rfloor\), use the square of all j links indexed by the two transverse coordinates in \([0,s-1]^2\). Call this square the sheet. The trial is a law on the same interface. Given all other variables it can take a mixture of the following constructions. For each component draw \(\sigma_x\in S^3\) with density proportional to
\[
                 \exp\Big(\sum_{xy} b_{xy}\sigma_x\cdot\sigma_y\Big)
\]
against product probability area. The sum is over adjacent lattice sites, \(|b_{xy}|\le C_0\beta\). Missing bonds are allowed. Conditions and interactions confined to the rim are unrestricted. Output \(U_x=\epsilon_x A_x O B_x\sigma_x\), where \(A_x,B_x\) are fixed orthogonal four-by-four matrices in that component. The signs and the single orthogonal matrix O may be chosen from the whole draw with additional randomness. There is no rejection or further reweighting of the draw. Varying a separate free four-dimensional rotation at each site after the draw would make this comparison empty.

We will use a gauge-invariant event depending on the wall alone. Thus (1) also applies if the assembly undergoes a final site gauge transformation, even a sample-dependent one. This means a gauge transformation of the links, with one rotation shared by all incidences at each endpoint.

### 2. A spatial linear prediction problem

Work on the infinite lattice with the Fourier and cochain conventions of SEED8b §2. Translate the j level to zero. For integer \(R\ge4\), take a real, finite spatial face cochain h at time zero. Require the j component of \(J=d_1^*h\) at longitudinal level zero to be \(\delta_0-\delta_{R e_1}\) as a function of transverse position. The other spatial rows are unrestricted. Let \(\Pi\) be the orthogonal projection onto the closure of four-dimensional curls. With normalized torus differentials put
\[
 \lambda(a)=2-2\cos a,\qquad \kappa=\lambda(k_1)+\lambda(k_2),\qquad
 d=1-e^{-iRk_1},\qquad
 B(\kappa)=\int_{\mathbb T}\sqrt{\frac{\kappa+\lambda(u)+4}
                                         {\kappa+\lambda(u)}}\,du .
\]
Then
\[
 \inf_h\langle h,\Pi h\rangle
     =\int_{\mathbb T^2}\frac{|d|^2}{\kappa B(\kappa)}\,dk
     =\tfrac12\log\log R+O(1).                                      \tag{2}
\]

For the lower bound set \(z=\kappa+\lambda(u)\), where u is the j frequency. The current is divergence free, so \(|\widehat J|^2\ge z|\widehat J_j|^2/\kappa\) almost everywhere by Cauchy on the other two components. The projection has quadratic form \(|\widehat J|^2/(z+\lambda(v))\) at time frequency v. Integrating v gives \(|\widehat J|^2/\sqrt{z(z+4)}\), by the tangent half-angle substitution. Use \(\int \widehat J_j\,du=d\) and weighted Cauchy in u.

For equality in the square-summable class let \(q_a=e^{ik_a}-1\) and \(F_a=q_a d/\kappa\) for \(a=1,2\). Use oriented \(a j\) faces with coefficients
\[
                 \widehat h_{aj}(k,u)=
                      F_a(k)\frac{\sqrt{(z+4)/z}}{B(\kappa)}.
\]
All other face types vanish. The conjugation symmetry gives real coefficients. The transverse current is proportional to the transverse gradient symbol, and the j component is \(d\sqrt{(z+4)/z}/B(\kappa)\). Both inequalities are equalities. For fixed R this h is square summable. Near zero \(|F|\le C R\) and the squared norm in u of the additional factor is at most \(C(1+\kappa^{-1/2})\), integrable in k.

Here is a finite realization to arbitrary precision that will also guarantee measurability of the predictor.

* At level zero the coefficients are the transverse flow F with divergence d. Subtract the straight path flow with the same endpoints and orientation. The square-summable remainder is divergence free, hence approximable by finite sums of planar plaquette boundaries. Indeed away from frequency zero the kernel of the divergence symbol is spanned by the boundary of one plaquette. Cut away a small disk, solve for its scalar coefficient and approximate that coefficient in \(L^2\) by trigonometric polynomials. Real parts suffice. Truncate the field on the other longitudinal levels in all three spatial coordinates in square norm.
* For each planar boundary in the zero-level flow, replace its vertical side faces by the two oriented transverse end faces of the corresponding cube. The difference is a cube boundary killed by \(d_1^*\), and hence by \(\Pi\). Only the straight strip now uses j links of the sheet.
* Arrange zero coefficient sum in each face orientation by a further arbitrarily small square-norm correction. For each orientation spread the required total evenly on sufficiently many distinct faces on the same wall wholly on the positive longitudinal side. They avoid the sheet. This achieves zero sums **after** the cube replacements.

Projection is a contraction, which proves the infimum statement and gives a fixed finite h within one of it. Write this cochain as
\[
                    h=h_{\rm strip}+h_-+h_+                         \tag{3}
\]
where minus faces use vertices of j coordinate at most zero and plus faces use vertices of j coordinate at least one. The strip has current equal to the oriented boundary starting with the center j link and crossing back on the distant one. Equivalently, the straight strip uses coefficient \(-1\) on the oriented \(1j\) faces from x to \(y-e_1\), where \(y=x+R e_1\).

To evaluate (2), \(B(\kappa)=\pi^{-1}\log(1/\kappa)+O(1)\) as \(\kappa\downarrow0\), by replacing the numerator under the root by 4 and \(\lambda(u)\) by \(u^2\) near zero. The integrated errors are bounded by Taylor's formula. Thus on a small fixed disk, with \(t=|k|\), replace \(1/(\kappa B)\) by \(\pi/[2t^2\log(1/t)]\) at a total bounded error, since \(1/[t\log^2(1/t)]\) is integrable. The disk \(t<1/R\) contributes \(O(1)\) using \(|d|\le Rt\). Above it the angular mean of \(|d|^2\) is \(2+O((Rt)^{-1/2})\). For the cosine term remove arcs of length \(O((Rt)^{-1/2})\) about the two stationary points of cosine and integrate by parts on the remaining monotonicity pieces of its derivative. The error integrates to \(O(1)\). With the normalized angular factor \(1/(2\pi)\), the leading radial integral is \(\frac12\int_{1/R}^{t_0} dt/[t\log(1/t)]\), as asserted.

### 3. A predictor using only the wall

Fix \(0<p_0<1\). There is \(M\) depending only on \(p_0\) such that for every sufficiently large **fixed** R there are a finite support radius, a spacing, and thresholds on \(\beta,s\) with the following property. For each tested center x write \(y=x+R e_1\). From wall links off the sheet construct unit quaternions \(D_x,E_x\). For any deterministic subset H of the sufficiently spaced centers away from the edges,
\[
 \Pr_{\rm Wilson}\left(
    |U_x-D_x U_y E_x|> \eta\text{ for all }x\in H\right)
       \le p_0^{|H|},\qquad
       \eta=M\sqrt{\frac{1+\log\log R}{\beta}}.                       \tag{4}
\]
The event uses the true fields, with no previously chosen conditional distribution of pins. The same statement permits different longitudinal levels for the centers when all required four-dimensional boxes are separated.

Use h in (3). Base signed coordinate paths at the lower endpoint of \(U_y\), first along j, then the two transverse directions and finally time. Denote by A and B the lower and upper straight paths from y to x on those levels. In this frame the center link becomes
\(q=A U_x B^{-1} U_y^{-1}\).
All other links of the rectangular boundary have identity framed value.

Let \(a_-\) be the sum of imaginary plaquette quaternions weighted by \(h_-\), transported to the lower root. Let \(a_+\) use \(h_+\) and the upper root, again with j first. These sums use no j links of the sheet. Define
\[
     D_x=A^{-1}\exp(-a_-),\qquad E_x=\exp(-a_+)B .
\]
The predictor transports between the correct endpoints, so its chord error is gauge invariant. The vector Z obtained by summing **all** of h against \(\sqrt\beta\) times the imaginary plaquettes in the lower frame has plus contribution \(\sqrt\beta\,\operatorname{Ad}_{U_y} a_+\). This conjugation is needed in analysis only once \(U_y\) has entered the displayed predictor.

With \(c_f=1-\operatorname{ReTr}(U_f)/2\), some finite fixed set of local faces \(\mathcal A_x\) gives
\[
 \sqrt\beta\, |U_x-D_x U_y E_x|
     \le |Z| + C_h\beta^{-1/2}\sum_{f\in\mathcal A_x}\beta c_f .     \tag{5}
\]
Indeed, in the common frame each link minus the identity is bounded by a fixed sum of face chords, by sorting the coordinate paths. Linearizing the strip plaquettes, all interior incidences cancel and the boundary contributes \(q-1\). Replacing a quaternion difference by its imaginary part costs half its squared chord. Each product remainder is bounded by sums of products of two deviations, with the remaining unit factors bounded. The Taylor errors for the two exponentials and their product are at most a constant times \(|a_-|^2+|a_+|^2\). Thus \(\sqrt\beta\) times
\(q-e^{-a_-} U_y e^{-a_+}U_y^{-1}\)
differs from Z by at most the last term in (5). All constants can depend on the fixed finite realization.

### 4. Simultaneous transfer in the Wilson law

Here are details ensuring that arbitrary fixed cochains of (3) qualify for the argument of SEED71qvf §2. For the lazy walk P and \(S_L\) of SEED8b §2 put
\(v=d_1^* S_Lh,\ w=d_2 S_Lh,\ e=P^Lh\).
Thus \(h=d_1v+d_2^*w+e\).
Since h has zero sums by orientation, it is a finite sum of differences of point masses of the same orientation. Telescope along finite paths. SEED8b (4) gives \(\|e\|_1\le C_h/\sqrt L\). Choose L after h and before the regulators.

Use four-dimensional boxes containing these finite supports, all their coordinate paths, (5) and incident faces with a margin. Space them so no face meets two free boxes. Conditional on their common exterior \(\mathcal H\), the interiors are independent. For the Z of one box and \(c_h'=\langle h,\Pi h\rangle\), one has
\[
 \left|E[e^{i\xi\cdot Z}\mid\mathcal H]-
                  e^{-c_h'|\xi|^2/2}\right|
 \le (|\xi|+|\xi|^2)
      \left(C_h/\sqrt L+C_{h,L}/\sqrt\beta\right)(1+T_x),             \tag{6}
\]
where \(T_x\) is a deterministic weighted average of
\(E[\beta c_f\mid\mathcal H]\) at local offsets with weights summing to one. The choice can be enlarged to include the faces of (5), increasing fixed constants.

To see this, vary v in each unit color in the common frame. The signed path to a tail avoids the varied link or ends with its inverse, so the corresponding summand is Haar divergence free. The variation never moves a pin. The difference between Z in that color and \(\sqrt\beta\) times the action derivative has three costs.

* The e term is bounded by \(\sqrt2\sum_f |e_f|\sqrt{\beta c_f}\).
* Applying \(d_2\) to framed curvature cancels every linear edge term by \(d_2d_1=0\). Pairing the remaining terms with w costs at most \(C_{h,L}\beta^{-1/2}\) times a sum of local \(\beta c_f\) by the same chord expansion as (5).
* For the derivative of the action, the error in replacing the insertion in a framed face by its signed identity-frame incidence costs a nearby link deviation times a scaled face chord, again bounded by the preceding type of sum. This follows by differentiating \(c_f=|U_f-1|^2/2\) with the frame commutator removed by invariance.

The variation of Z divided by \(\sqrt\beta\) gives the corresponding column of \(\langle d_1v,h\rangle I_3\) up to \(C_{h,L}\beta^{-1/2}\) times one plus local scaled face prices. The direct incidence uses the same finite path bounds. Each path derivative conjugating a face leaves a commutator bounded by a constant times its chord. The covariance replacement costs at most \(\|h\|_2\|e\|_2\) since \(\Pi d_2^*=0\). These pointwise error sums give the weights above by \(\sqrt u\le1+u\). Haar integration by parts on \(e^{it\xi\cdot Z}\) now gives the characteristic function derivative in t equal to \(-t c_h'|\xi|^2\) times the function plus the indicated error on \([0,1]\). Integration yields (6).

By (2), \(c_h'\le C(1+\log\log R)\) with an absolute C. First choose M so a radial smooth test supported in \(|Z|\le\sqrt\beta\eta/2\), between zero and one, has Gaussian mean at least \(1-p_0/4\). This is possible uniformly in R by rescaling a fixed bump. Integrate (6) against its absolutely integrable Fourier transform with the two polynomial weights. Conditional Markov on the remaining error in (5) shows that the conditional probability of failure is at most
\[
         p_0/4+(C_{h,M}/\sqrt L+C_{h,M,L}/\sqrt\beta)(1+T_x).
\]
For \(n=|H|\ge1\) let \(\overline T\) be the average of \(T_x\) on H. Conditional Jensen and SEED41e (3) give
\(E\exp(n\overline T/2)\le2^{3n/2}\).
Indeed choose one offset independently per box according to its deterministic weights. Every such choice gives distinct faces. Thus \(\|\overline T\|_n\le(2/\mathrm e)2^{3/2}\). Apply conditional independence and the arithmetic-geometric mean inequality to the n failure probabilities and use this moment bound. Enlarging first L and then \(\beta,s\) proves (4).

### 5. Conditional anti-concentration on the trial sheet

Set \(r=\lfloor R/3\rfloor\), with R large. In a square disk of max radius r write
\(\psi(z)=\max(0,1-\log(1+|z|_\infty)/\log(1+r))\)
about the center. It equals one at the center and vanishes at and outside the rim. Its nearest-neighbor Dirichlet sum is at most \(C/\log R\). Indeed \(O(l+1)\) bonds cross from radius l to \(l+1\), with jump at most \(1/((l+1)\log(1+r))\).

Condition on everything off the open disk within a fixed spin component. Rotate each spin by left quaternion multiplication by \(\exp(\psi(z) X)\) for an imaginary quaternion X. Product Haar is preserved. For each scalar dot interaction the arithmetic mean of its log contributions for X and \(-X\) multiplies the original contribution by the cosine of the angle difference. Thus the geometric mean of the two shifted density ratios is at least
\(\exp[-C(C_0+1)\beta |X|^2/\log R]\).
Choose \(h_0=c(C_0)\sqrt{\log R/\beta}\le1\) so this bound is at least \(e^{-1}\) throughout \(|X|\le h_0\). Average the two shifted probabilities of a center cap of chord radius b over this ball, with the law induced by Haar on the corresponding quaternion ball. For every starting center the probability of landing in the cap is at most \(C(b/h_0)^3\), by the three-dimensional sphere area bounds in geodesic coordinates. For example the ball of angle h has area proportional to \(\int_0^h\sin^2 v\,dv\), comparable to \(h^3\) up to angle one. The average is at least \(e^{-1}\) times the original cap probability by the geometric mean bound. Hence, uniformly in the fixed exterior and unit target w,
\[
              \Pr(|\sigma_x-w|\le b\mid\text{exterior})
                                  \le C (b/h_0)^3 .                 \tag{7}
\]
A nonempty cap about an arbitrary vector fits a unit-centered cap of twice its radius.

### 6. Eliminating even a common alignment selected after the draw

Choose \(p_0=1/64\), then M from (4), then R sufficiently large as specified below. Use N centers spaced as in §4 and far enough apart that the open disks of §5 have no mutual bond and all distant sites y are outside these disks. The necessary margins and spacing are fixed, so \(N\ge c_R s^2\) for s large. Call E the event that at least half the centers have error at most \(\eta\) in (4). In the Wilson law,
\[
                         \Pr(E^c)\le 2^N p_0^{N/2}.
\]
This uses a union over subsets of failed tests.

For the trial, condition on the complement, the chosen component, and all spins off the open disks. Each \(D_x,E_x\) is fixed, as are the spins at the distant sites. The center spins are conditionally independent and satisfy (7). Set \(T_x\) in this paragraph to the orthogonal map \(q\mapsto D_x q E_x\). For a successful center the output convention implies, for some sign \(\delta_x\),
\[
     \left|\sigma_x-\delta_x B_x^{-1}O^{\mathsf T} A_x^{-1}
                              T_x A_y O B_y\sigma_y\right|\le\eta .
                                                                    \tag{8}
\]
For chosen signs the target is a fixed linear function of the 256 formal monomials consisting of ordered products of two matrix entries of O. This description holds for every choice of O. It uses that only the one distant link y from the sheet occurs in the predictor.

On E choose a set of \(\lceil N/2\rceil\) successes and guess all its signs. Stack the scalar rows of the targets in (8), as vectors in \(\mathbb R^{256}\). Among these rows choose a basis of their span of maximum parallelepiped volume. Break ties deterministically. If the rank is d then \(d\le256\) and every row is a combination of the basis rows with coefficients bounded by one in absolute value, by replacement in that volume. The basis choice is fixed under the conditioning and the guesses. Expose also the spins of at most d centers supplying the basis. For any remaining success, projecting the **observed basis coordinates** by those combinations predicts its four spin coordinates to errors at most \((d+1)\eta\) each. Indeed each basis coordinate and each required coordinate has error at most \(\eta\) in (8). Thus the remaining spins must hit fixed caps of radius at most \(2(d+1)\eta\).

By (7) their individual probabilities are at most
\[
  C(C_0)\left(257 M\sqrt{\frac{1+\log\log R}{\log R}}\right)^3 .
\]
Choose R so this is at most \(1/256\), then choose the corresponding thresholds for (4) and (7). Conditioning on the basis has preserved independence of all remaining disks. Union over the success sets and sign guesses gives trial probability
\[
                  \Pr_{\rm trial}(E)\le4^N\,256^{-(N/2-256)}
                                    \le C e^{-cN}.
\]
The test requires no guessed alignment. This bound integrates over the complement and components. Testing E gives (1) for TV. For affinity use Cauchy on E and its complement. The trial estimate is uniform and the Wilson error is averaged. By Markov the Wilson conditional error is also exponentially small except on a set of exponentially small true complement probability, with a reduced exponent.

### 7. Pinned rotations and many sheets

A useful extension permits bonds \(\sigma_x\cdot R_{xy}\sigma_y\) with fixed orthogonal matrices in a spin component. On each tested disk suppose a fixed site change of spin frames puts every affected \(R_{xy}\) within operator distance \(1/(R^2\log R)\) of identity. Absorb the frame change into the output matrices. In the opposite-twist estimate the scalar part is as before. For the remainder \(R_{xy}-I\), the average of the two twisted values differs from the original by at most \(C|X|^2\|R_{xy}-I\|\), by bounding the second derivative along the twist. There are \(O(R^2)\) bonds, so the same argument applies with a changed absolute constant. No external linear fields inside these disks have been allowed.

In particular a natural pair action coming from the two transverse families of Wilson plaquettes has this property on many disks. Its matrix transports a j spin by multiplication on the left and right by the two pinned transverse links, one on each end plane. At each end use the local coordinate tree on that plane. Every framed transverse link on the disk is within a sum of \(O(R)\) elementary end-plane face chords of identity, by interchanging steps. The induced spin frames at the two ends give the required orthogonal conjugations of the bond matrices. Declare a disk usable if every elementary end-plane face needed for this test has chord at most \(c/(R^3\log R)\), with a sufficiently small absolute c. This is a gauge-invariant observable off the sheet, common to all trial components using these transports. Include the disk rim in the check.

For fixed R the true probability of all disks in a fixed subset being unusable is at most \(p_0^{|H|}\) for sufficiently large \(\beta\). Indeed choose one bad face in each, with at most \(C R^2\) choices per disk. SEED41e (3) and Markov give a bound to power \(|H|\) with base \(C R^2 2^{3/2}\exp[-c'\beta/(R^6\log^2 R)]\). Distinctness follows from spacing. Count a success only on a usable disk. Under Wilson, if at least half the tests now fail, either at least one quarter were unusable or at least one quarter failed the original prediction. This costs at most \(2\cdot 2^N p_0^{N/4}\). The trial proof conditions only on disks known usable for the guessed successes and imposes no constraint on behavior in the other disks. Thus (1) holds also with these in-plane interactions and arbitrary exterior, provided no further interior fields are inserted. In particular the omitted plaquettes coupling to links in the fourth direction cannot be discarded in this approximation to the wall law.

Finally use \(m\ge c_R s\) longitudinal levels within the middle half of the cell, spaced so all required boxes for different levels are separated. Use the same transverse grid at each level. The tests and usability checks at one level involve no other tested sheet. If a trial admits the stated conditional representation for **each** tested sheet given the rest, the event that any prescribed half of the levels pass their individual majority tests has probability at most \((C e^{-cN})^{m/2}\). Condition successively on the other variables to remove each event. The other events are measurable there. A union over level subsets costs at most \(2^m\). Under Wilson, failure of a majority of levels requires failure at a quarter or more of all centers. With usability included one eighth or more must then fail one of the two separate tests. Use (4) and the bad-face estimate across all levels with \(p_0\) decreased at the outset to \(2^{-16}\), increasing M and R accordingly. This gives error \(C e^{-c mN}\) on both sides and the exponent of order \(s^3\). A mixture of full trial laws obeying the hypotheses still obeys the event bound.

## Not done / not checked

**GAP:** Both the actual joint law and its conditional product in SEED71qvz have the same marginal on V. They therefore have the same success probability here. This excludes the indicated replacement of either marginal in raw TV or affinity. It places no lower bound on their mutual divergence, and it does not exclude cancellations in a ratio of replicated partition functions. No physical thermal or mass-gap estimate follows.

## Resume here

Keep the fourth-direction response if deriving an effective model on the wall. A candidate must account for the conditional prediction variance in (2)–(4) or justify a comparison that never needs agreement of these probability laws. The missing positive estimate is for the conditional comparison across a full cell.
