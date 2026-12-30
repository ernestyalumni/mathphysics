# YM-SEED71qvzxom. Comparing finite Wilson pressure coefficients on different frequency grids

## Result and scope

Use the four-dimensional periodic fundamental SU(2) Wilson convention of SEED71qvzxof (OF), the full product chart of SEED71qvzxog (OG), and the negative action convention of SEED71qvzxnv (NV). Let
\[
 L=\log A,\qquad d=1/A,\qquad A/L^M\le N_i\le A,\qquad
 W=\prod N_i,\qquad
 \rho^2(p)=\sum_i|1-e^{\mathrm i p_i}|^2,\quad
 \delta_p=d\vee\rho(p).
\]
Here A tends to infinity, M and all orders are fixed. We take integer A for the comparison cube. Throughout \(\lesssim_L\) allows fixed powers of L. Keep \(g_0=1\), the ordinary co-closed mean-zero slice, twelve real angle slots and the whole Jacobian. For the angle a take
\[
      \max_i N_i|a_i|\le .55\pi,\qquad
                {\rm dist}(a,\mathcal C)\le d A^{-\nu}             \tag{1}
\]
with fixed \(\nu>0\), where \(\mathcal C\) is the cone of collinear imaginary-quaternion tuples. The proof also allows \(d\,O_L(A^{-\nu})\) by reducing the exponent.

Put \(F_j(N,a)\) for the extensive coefficient of \(\varepsilon^j\) in the full formal centered action at zero transverse field, \(\varepsilon=\lambda^2\). Suppress the Gaussian scalar independent of field and angle, keeping the field Hessian and Jacobian determinants at order one. Precisely, the expansion of the negative log integral with \(v=\lambda X\), Lebesgue measure in X, is
\[
 \lambda^{-2}S_a(0)-\tfrac12 \dim(\mathscr V)\log(2\pi)
      +\sum_{j\ge1}\lambda^{2j-2}F_j(N,a),\qquad
 F_1=\tfrac12\log\det Q_a-j_a(0).
\]
Here \(Q_a=S_a''(0)|_{\mathscr V}\) in ordinary slice coordinates, and \(j_a\) is the log Jacobian with one fixed volume convention. The zero-field high mean vanishes by translation, including away from flat tuples. Thus the full ordinary integral has these same formal coefficients. Write \(c_j(A)=F_j((A,A,A,A),0)/A^4\) for \(j\ge2\).

The claims are
\[
 \begin{aligned}
  |F_j(N,0)/W-c_j(A)| &\lesssim_L d^4  &&(j\ge2),\\
  |F_j(N,a)-F_j(N,0)| &\lesssim_L 1    &&(j\ge1),\\
  |\partial_a F_j(N,a)| &\lesssim_L d^{-1} &&(j\ge1).
 \end{aligned}                                                      \tag{2}
\]
We also need the field estimates at the **actual fixed angle**. For \(d\le s\le8\) integrate \(\rho_\infty=\max_i|1-e^{\mathrm i p_i}|\ge s\) formally and let \(F_{j,s}\) be the ordinary coefficient as a function of the remaining unscaled field. At \(j=0\) use the stationary action. For \(m\ge2\) take h arbitrary slots and the others, indexed by I, transverse in specified dyadic shells of floored radii \(\omega_i\), all below the indicated cutoff. Then
\[
 \left\|F_{j,s}^{(m)}(0)\right\|_{\rm root}
       \lesssim_L\sup_{d\le u\le s} u^{4-h}
                                  \prod_{i\in I}(u\vee\omega_i)^{-1}.
                                                                    \tag{3}
\]
For \(j=0\) use \(u=s\) only. The norm is the sum of absolute entries over all locations except one fixed location, with a fixed sum over components. The dyadic localizers, transverse projectors and final sharp restrictions are included on the designated slots. First derivatives vanish on mean-zero fields. Angular derivatives and general slot versions used internally are specified below.

**Conjectured.** The paper **Source-claims** are OF §§1–9, OG §1, and the fixed-box formal identities NV (2)–(6). The new comparisons use smooth replacement of one free grid at a time at zero angle. The argument treats the scalar angular terms separately from field induction. No growing-order uniformity or estimate of an actual integral is asserted here.

**Evidence.**

~~~sh
git ls-tree -r --name-only f19b5105d docs/plans/yang-mills-mass-gap/notes | grep -E 'YM-SEED71qvzx(nv|of|og|ol)-'
~~~

## 1. Local setup and support

Write \(z_i=1-e^{\mathrm i p_i}\) and \(B_i=I-e^{\mathrm i p_i}\operatorname{Ad}(e^{a_i})\). The product-coordinate mean-zero bulk projection is ordinary. Equivalently one may rotate the second path of OF §1 at its endpoint as in OF §9. The ordinary slice at fixed angle has no rotation of its indicator or of its field slots. Always make the mean-zero extension of the determinant in OF §2 before varying a field off the plane.

We detail the input that permits the estimates at logarithmic aspect ratios. At each nonzero grid label, componentwise for \(z_i\ne0\),
\(\|B_i-z_iI\|\le2|a_i|\le (1.1\pi/4)|z_i|\).
This gives the site inverse bound \(C\rho^{-2}\) by projecting against z. For collinear a the Maxwell lower bound of OL §1 and OK §1 holds with a fixed lower constant. For a general tuple in (1) compare with the nearest collinear one by projection onto a line. The difference of Hessian symbols is at most
\[
 C |a-a^0|(\rho+|a|+|a^0|).
\]
This follows from smooth local symbols and vanishing of the third derivative of the action at zero field and zero momenta on constant arrays, where the price starts at degree four. The difference is \(o(\rho^2)\) on the nonzero grid. Thus
\[
              cD\preceq Q_a\preceq C_L D,\qquad D(p)=\rho^2(p).
\]
The same bounds hold on the segment from zero to a. After any fixed number of angle derivatives each derivative costs at most \(C_L/\rho\) relative to the size estimates on the bare Hessian and the projected inverse, by ordinary differentiation. The scalar field normalization uses the actual \(Q_a\) also in the opening regulator.

At dyadic radius u, any translated ball of this size has normalized grid count at most \(C_L u^4\) for \(u\ge d\), by multiplying \(C(1+uN_i)\). In particular this holds at the floor even in the short directions. The localized smooth multipliers of OF use ordinary trigonometric expressions at radii \(\rho\gg L^M d\). At radii comparable to or below \(C L^M d\) one can extend inverse and projection symbols on the actual grid by disjoint smooth bumps of radius \(c d\) around nonzero labels, with c a sufficiently small absolute constant. Join these choices by a smooth partition on an overlapping annulus. There are at most \(O_L(1)\) low centers. The extension vanishes near the missing zero label and obeys the derivative estimates of OF §1 with logarithmic losses. At these radii a projector end can always be treated as arbitrary since its radius divided by d is at most polylogarithmic. For a larger transverse label retain the actual projector and the singleton site gain of OF (5). Indeed replacing the angle error d there by \(C_L d\) does not alter the bound with logarithmic losses. Any free normalized grid counts in an exceptional term also cost only \(C_Ld^4\) per fixed label.

A detail matters when comparing two lattices. Use **common extensions at zero angle**, also for the finite list of angle jets needed at zero. At zero, inverse jets are rational trigonometric expressions with denominators controlled by \(\rho\). Choose even radial floor and dyadic cutoffs and the uncentered periodic phases in OF §9. Simultaneous reflection of the routed free momentum and the external momenta preserves these cutoffs and the designated minimum, so the zero-angle reflection calculation in OF §6 needs no off-grid rerouting. Multiply the appropriate inverse or free projected segment jets by smooth floor cutoffs which vanish for \(\rho\le d\) and agree with their ordinary values for \(\rho\ge2d\). In the low extension for nonzero a, add the Taylor polynomial of the differences between these prescribed jets and the chosen extension's jets at zero. The differences vanish on all labels of its own grid and are supported below \(C L^M d\). Since \(|a|\lesssim_L d\), this preserves the estimates, also near the missing label. The prescription can be made at the level of the primitive free lines before composing any chains. There is no comparison of two differently sampled angle-dependent interpolants at arbitrary angle.

## 2. Bulk comparison at zero angle

Use the bulk recursion of OF (7) at every smooth opening scale s with the common d. The normalized symbol uses unit-amplitude waves and divides by W. Its unprojected external arguments have chord radii at most \(Cs\). Let \(m\ge2\) be their number, h the number receiving arbitrary rather than transverse tests, and I the remaining slots, with \(\tau_i=\delta_{p_i}\). We also allow \(m=0\) at full opening for the pressure.

At loop order j the difference from the cube for the bulk symbol, including q conserved external-momentum and angle derivatives at zero angle, obeys
\[
     |\text{difference}|
           \lesssim_L d^{4-h-q}\prod_{i\in I}\tau_i^{-1}.           \tag{4}
\]
Use the same routed smooth extension on both sides with their respective free grid sums as in OF §§3,9. On both grids and in all inductions route the free variable on a designated smallest slot of each one-loop dyadic assignment, or on the designated dotted slot at higher orders, before extending in the external labels. We exclude \(j=1,m=q=0\). At \(m=0\) only angle derivatives are meant. Take derivatives before testing amplitudes. In the proof, orders at smaller j are allowed to increase by a fixed amount, with the initial jet prescription chosen accordingly.

Here and below the physical centered symbols are represented by the symmetric link family at the end of the second path of OF §1, followed by the ordinary product substitution of OF §9. Equivalently at fixed a this is the chart \(e^v e^a\) with ordinary gradient in the site complement and ordinary projection on the transverse variables. Its off-plane extension can use the rotated ambient version in OF. We use the same family on the cube, including its angular jets. Thus the cubic-reference bulk estimates invoked below are exactly OF (8)–(10), including the first-jet argument of OF §6.

For a smooth function f of one four-momentum, the error of replacing its normalized integral by a normalized grid sum is at most
\[
           C_L d^5 \sum_{\mu=0}^3\|\partial_\mu^5 f\|_{L^1}.          \tag{5}
\]
Indeed integrate by parts on the largest coordinate of each nonzero Fourier alias, then sum \(\sum_{k\ne0}|k|^{-5}\) in dimension four. All variables on which f depends as parameters remain fixed. This estimate is used on ordinary continuous periodic expressions in the free variable, without applying it to any sharp indicator.

**One loop.** The field log with at least one mark is a sum of inverse chains, with minimal active radius s and smooth masks. The site log is a sum of ghost cycles. For the field log let u be the largest line radius. All radii are comparable to u since the marks are \(O(s)\) and the lines have radius at least s. For the ghost log let u be the smallest floored site radius. The integration volume of the assigned labels is \(\lesssim_L u^4\) in either case. In the second case use a union over which translated momentum attains the minimum. Localize smoothly in the constituent dyadic labels, with the finite number of logarithmic sums absorbed. By OF §§2–4 the differentiated contribution to the right of (5), including the factor \(d^5\), is at most
\[
       C_L d^5 u^{4-h-q-5}\prod_{i\in I}(u\vee\tau_i)^{-1}.
\]
Indeed a transverse singleton between ghost momenta gains the smaller radius, a multiple vertex gives both endpoint gains, and a derivative that loses one gain costs \(O_L(1/u)\). The field chains have the unweakened \(u^{-1}\) per argument. With no external field but a positive number of angle derivatives the differentiated logs also satisfy this estimate. In that case all free labels use the full-opening determinants, extended after differentiation at the floor. Local density terms agree on the two grids. The bound just obtained proves (4) since \(u\ge d\).

**Higher loops.** Assume OF (8) at all lower orders on both boxes. Use each term of OF (7) for j, differentiating before the final contractions, and integrate over the dotted scale w. All lines along its top cycle have radius comparable to w. First change only the top free grid, leaving the same child functions. After five derivatives in that free variable, multiplied by the integration volume \(O(w^4)\), the result before \(d^5\) costs at most
\[
         C_L\sup_{d\le u\le w}
           u^{4-h-q-5}\prod_{i\in I}(u\vee\tau_i)^{-1}.
\]
This is the product estimate of OF (9). In detail, a child with two joining legs, inherited h' arbitrary and \(I'\) transverse marks, and \(q'\) of the derivatives receives
\[
        C_L w^{-2}u_j^{4-h'-q'}
                          \prod_{i\in I'}(u_j\vee\tau_i)^{-1},
                 \qquad d\le u_j\le w .
\]
A derivative striking an end projector can demote that leg from \(1/w\) to \(1/u_j\), and costs \(1/w\) itself. Together they use one derivative at \(1/u_j\). Every derivative in the free variable is routed to either a bare line or a conserved shift inside a child. No single derivative can demote two ends. The inverse chains cost \(w^{-2}\) per child and \(O_L(w^{-1})\) per remaining mark or derivative. Use \(\prod u_j^4\le u^4 w^{4(k-1)}\) at \(u=\min u_j\) for k children. This proves the estimate and pays the quadrature error in (4).

On the changed grid replace the child functions one at a time. In a difference term some child has (4) at smaller order, with its two joining slots at w. The others have the preceding estimates. The same product proof now has a forced \(u_j=d\) on the changed child. Use the normalized count \(O_L(w^4)\), without the five extra derivatives, and integrate in logarithmic scale. This proves (4) at j. In this comparison an unchanged child can be evaluated at off-grid points. That is the purpose of the common floor and routing in §1. Symmetrizations, when used, are applied to the same formulas on both lattices.

## 3. Closing the induction on the elongated lattice

Here are the remaining steps in order at each j.

1. Use the lower-order estimates to prove (4). This step did not use an order-j bound on low field degrees.
2. At zero angle compare the bulk **field** symbols with \(m\ge2\) to those on the cube. The latter have OF (8), for h arbitrary slots, transverse slots I and q angle or conserved momentum derivatives. In particular with \(m+q<4\) the all-arbitrary upper is \(O_L(s^{4-m-q})\). Difference (4) is allowed by OF (8) at \(u=d\). This supplies the same estimates on the elongated lattice.
3. Still using only lower orders at nonzero a, for \(m+q\ge4\) prove OF (8) directly there, with q derivatives applied before testing. For a field symbol the bound is
\[
       C_L\sup_{d\le u\le s}u^{4-h-q}
                               \prod_{i\in I}(u\vee\tau_i)^{-1}.    \tag{6}
\]
For a full vacuum use \(m=0,q\ge4\) and \(s=d\). The one-loop proof is the scale bound in §2 without \(d^5\) and without the extra five derivatives. The site singleton gains use the actual angle as in §1. For \(j\ge2\) use exactly the cycle estimate in §2 without that quadrature loss. At scales \(u\ge s\) the marks are \(O(s)\), so \(u^{4-m-q}\le s^{4-m-q}\) and the endpoint s of (6) pays it. This proves the claim for the high derivatives without invoking lower-degree cancellation at order j.

4. For the remaining field bounds integrate the higher angular derivatives along the segment to a. Use step 2 for the initial Taylor data, step 3 at total degree four and \(|a|\lesssim_L d\). Each angular integration pays a factor \(C_Ld\) against \(1/u\). This proves (6) for all \(m\ge2\) at the actual a. There is no differentiation in a transverse frame chosen by a measurable rule. The endpoint ordinary variables are fixed.
5. For the finite-column terms use (6) of OF and its propagation (10). Each finite insertion either contains a spatial mean with its \(1/W\lesssim_L d^4\) or a bounded number of exceptional labels at the floor. The former has the open-chain costs of OF §2, while \(|a|\lesssim_L d\) leaves these bounds unchanged up to logarithms. Propagation at the next positive order uses the product bound with one forced minimum d, as for a changed child in §2. This argument for finite terms never requires momentum derivatives of extra mean constraints. The pure angle derivatives are taken before the spatial averages.
6. For full-opening vacuum differences at order \(j\ge2\), combine (4) with step 5 at \(m=q=0\). At any \(j\ge1\) the normalized angular derivatives of orders \(1,2,3\) at zero have bound \(C_L d^{4-q}\) on the cube. For the second use OF (1). The gradient vanishes by color symmetry. At the cubic order the only scalar color trilinear form is a multiple of the alternating volume. Indeed half-turns about coordinate axes allow only terms with three different color coordinates, and signed permutation rotations force their alternating signs. The scalar cubic polynomial therefore vanishes by permutation symmetry of the four lattice axes on the cube. This symmetry preserves the product chart, pinned origin, slice and price.

   Use (4) and step 5 also for those three pure angular jets. Step 3 and the finite terms bound the normalized fourth derivatives on the full segment by \(C_L\). Taylor's theorem gives the normalized derivative bound \(C_Ld^3\) and the normalized displacement bound \(C_Ld^4\). Since \(W\le d^{-4}\), this completes (2).

No finite-size derivative estimate of a sharply cut grid sum is used in these six steps. In the smooth-symbol proof \(m=1\) is unnecessary. Every differentiated child of a trace has at least two incident legs.

## 4. Rooted norms and returning to the ordinary integral

We spell out the transfer from smooth size bounds to absolute kernel bounds. The proof of OF §9 uses the Fourier coefficient sum in \(m-1\) independent momenta, which equals the absolute kernel sum at one fixed location after restriction to the grid. For smooth restrictions the discrete norm is no larger than the continuous one by periodizing coefficients. We may insert enlarged smooth localizations equal to one on the needed supports. For the angular induction one uses local lifts of the momentum torus as in OF.

The estimates at total degree at least four in step 3 also hold in that norm with the stated slots. The scale estimates of OF §9 apply unchanged except for logarithmic factors from §1 here. To be precise, a smooth annular inverse costs \(C_L u^{-2}\), with each external differentiation costing \(C_L/u\). A free projected end acts by its full matrix projection, with any demotion paid as in §2. On the low union of bumps one can expand into the \(O_L(1)\) individual supports first, use d as the bump radius, and pay interchange of u and d there by a power of L. A projection that needs idempotence is handled before low extension on the grid, or its ends can be demoted within this low union. High projectors retain the transverse singleton estimate. Affine integer routings of momenta do not increase the absolute Fourier sum.

For a ghost trace localize the smallest scale by putting a minimal site segment first in the route. With that origin fixed, summing its free grid costs \(C_L u^4\). This rerouting in a grid sum is legitimate at grid external labels. For smooth extensions in the Taylor step use the rooted version of OF §9 with its specified smooth routing. The top cycles of (7) there already route from the dotted segment. Thus counts precede the remaining Fourier norm estimate, and one does not pay a count over all translates of every possible minimum. Finite terms are estimated in their discrete norm with the mean restrictions kept. These arguments run by induction in loop order, applying the rooted estimates on the smaller-order children.

For \(m+q<4\) the input needed at the joint origin is only the pointwise bound from steps 1–2 on the Taylor coefficients of degree below \(4-m-q\). Use all slots arbitrary there. Multiply by the local momentum monomials and angle monomials on the support. A power of a momentum costs \(C s\) on that support and \(|a|\lesssim_L s\). The remainder uses the rooted total-degree-four bound on the enlarged support, with the noninteger dilation estimate in OF §9. Thus arbitrary slots cost \(O_L(s^{4-m-q})\). The refined bound (6) permits this at \(u=s\), with support constants. At large fixed scales one can also use the direct product bound with all radii from d through 8, since the desired all-arbitrary estimate for \(m+q<4\) is then of constant order up to logarithms.

For a final sharp opening at s start from \(\min(4s,8)\), interpolating to the required indicator. If starting at 8 every mode is closed. Every dotted line has radius between s and \(8s\), with support independent of external labels. Use OF §§7,9 and the lower-order norm estimates at these comparable scales. The rectangular sharp factors after affine grid substitution cost only \(O_L(1)\) by the coordinate Dirichlet kernel estimate. One never differentiates a sharp boundary, and the choice of \(Q_a\) as metric does not affect those cutoffs.

Finally the ordinary integral is obtained from the centered one by the stationary substitution NV (6) at fixed angle. A stationary high edge with only low external leaves has its label between s and \(Cs\) by conservation and the sharp restriction, hence has absolute kernel cost \(C_L s^{-2}\) for \(Q_a^{-1}\) on its support. Translation precludes a degree-one term, and the bare quadratic is included exactly in that inverse. On a tree of v vertices the \(v-1\) edges and their two incident projected slots each charge \(C_L s^{-4}\) per edge. Writing \(u_i\) for the vertex scales,
\(\prod u_i^4\le(\min u_i)^4s^{4(v-1)}\).
This proves (3) by the minimum argument of OG §1. For the bare tree all vertices use \(u_i=s\), by the local derivative bounds and \(|a|\lesssim_L d\le O_L(s)\). The zero-field bare Hessian has no cross-band entry, so the ordinary low Hessian at order zero is \(Q_a\) without a Schur correction.

**Not done.** A normalized coefficient discrepancy is not an error estimate on the corresponding thermal pressure. Actual integration has an extensive scalar term at each stage. The remaining tasks are to bound those scalar remainders, justify the chart coverage at the needed aspect and compare to the actual Perron normalization. No physical threshold follows from the coefficient estimates alone.
