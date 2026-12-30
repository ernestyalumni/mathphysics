# YM-SEED71qvzxpu. A weakened Wilson seam and local measurements at full coupling

## Result

Use probability Haar, unit quaternions, the ordinary SU(2) transfer \(T=M D_t M\) at \(t\ge1\) and magnetic half weight M of PS. Take even \(m\ge6\), spatial cube of side \(2m\), \(V=(2m)^3\), with \(c_0 t\le\log m\le C_0t\). Vary all \(k=3V\) electric couplings on **one** temporal seam from 0 to t, leaving every other coupling at t. Write
\[
   E_s=M D_s M,\quad Q_s=T^{(m-1)/2} E_s T^{(m-1)/2},\quad
   Z_j(s)=\operatorname{Tr}Q_s^j,\quad
   z(s)=\log(1+S(s))=\log(Z_1(s)/\|Q_s\|).
\]
Thus \(Z_j(s)\) is the ordinary periodic integral on j repeated length-m segments, each with one changed seam. At s zero the transfer has rank one. At \(s=t\) it is \(T^m\), the physical target.

For every fixed \(0<\gamma<4/3\) and all sufficiently large t we obtain
\[
 \boxed{\displaystyle
   0\le z(s)\le C_\gamma V s^4/t^{2+\gamma}
                                 \qquad(0\le s\le c_\gamma).}       \tag{1}
\]
In particular
\[
 \boxed{\displaystyle
        S(s)\le .030 \quad\text{throughout}\quad
        0\le s\le c'_\gamma\, t^{1/2+\gamma/4} V^{-1/4}.}           \tag{2}
\]
The same reasoning works for any fixed positive threshold with the corresponding constant. These bounds use the true Wilson return on the other \(m-1\) steps. The interval in (2) still shrinks exponentially with t, so (2) falls short of the physical seam.

**Reading guide.** Sections 1–6 first prove (1)–(2) for \(\gamma<1/5\). Sections 7–8 and 11–13 improve the range in stages, with the final estimate in (40). The power of t in (2) can thus approach \(5/6\) from below. Sections 9–10 give a separate finite test on the remaining interval. They do not evaluate it at the physical parameters.

**At full coupling.** Sections 14–20 concern the ordinary homogeneous return directly. Write \(\rho=T^m/\operatorname{Tr}T^m\). At fixed \(d>0\), consider every unit superposition of states whose individual eigenvalues of \(\rho\) are at least d. On a patch contained in a spatial cube of side \(\ell\) with \(\ell^6\le c\log t\), the reduced density matrix of such a superposition differs from the thermal reduction in trace norm by at most
\[
                 C d^{-1/2}\exp(-c'\log t/\ell^3).
\]
See (83) and §20.3. The proof uses the exterior information estimate (60), its connected version in §16, and the operator test (68). A short route from (68) to (83) uses §18 and the coarse block estimate in §19.4. Neither local indistinguishability nor the weakened-seam estimate bounds the total excited weight at \(s=t\).

**Conjectured** paper argument. **Source-claims** are the finite transfer, scalar convolution comparison of PS, the argument of R552ch §1 and the conditional box method of PC §§1–2. We include the adaptation to the inhomogeneous seam and the free face of a half box. No all-order pressure expansion, simulation or spectral gap is used. The PI proposed the rank-one anchor, the girth-four estimate \(O(Vs^4)\) and the response along this seam. Parallel readers suggested taking arbitrarily many cyclic rejoins, a joint spatial comparison and a stronger comparison on the core of the half box.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only d5907be25 "$N" | grep -E 'YM-(R552ch-|SEED71qvzx(pc-|ps-))'
~~~

## 1. Spatial control in the actual seam law

Let \(c(U)=1-\operatorname{Re}U=|1-U|^2/2\) and \(J(v)=\int e^{-vc(U)}dU\). Call the ordinary \(Z_1(s)\) probability \(\mu_s\). If face coefficients \(\beta_f\) depend on the orientation and temporal position alone, reducing any of them to \(0\le\beta'_f\le\beta_f\) gives
\[
       Z(\beta')/Z(\beta)\le\prod_f J(\beta'_f)/J(\beta_f).         \tag{3}
\]
Indeed divide each weight by its own Haar integral and use the R552ch proof along **only the three spatial axes**. Along one such axis of period L the reference crossing convolution D is the same at every step. Couplings within a step may be different. The normalized single-link multipliers \(I_n/I_1\) are nondecreasing in the coefficient, by comparison of the Riccati equations of PS for indices n and 1. They commute with the site projection. Thus each changed crossing step is \(D^{1/2}C_jD^{1/2}\) with a positive contraction \(C_j\), also at zero coupling by restricting to the support. For the transverse multipliers \(M_j\) at the changed couplings, trace Hölder bounds the cyclic integral by
\[
              \prod_j\{\operatorname{Tr}[(D^{1/2}M_jD^{1/2})^L]\}^{1/L}.
\]
Each factor restores the crossings of this axis and repeats one transverse layer. Repeat on each remaining spatial axis. All previously restored face orientations remain at their reference values since the reference is invariant under each spatial translation. Every face has at least one spatial axis, so the normalized comparison follows.

Consequently for any set of distinct faces F with coupling t, including arbitrary spatial faces on both seam ends,
\[
            E_{\mu_s}\exp\{(t/2)\sum_{f\in F}c_f\}
                           \le 2^{3|F|/2}.                         \tag{4}
\]
Here \(J(t/2)/J(t)\le2^{3/2}\) as in OS (1), also seen by scaling the radial integral with density proportional to \(\sqrt{u(2-u)}\) on \(0\le u\le2\). In particular \(\|c_f\|_p\le C_p/t\) for every fixed finite p.

## 2. Cyclic rejoining

Let X,Y be the spatial end arrays of the changed seam, and let \(X',Y'\) be an independent copy. Their density before normalization is
\[
           (M T^{m-1}M)(X,Y)D_s(X,Y).
\]
Here \(D_s\) includes the site-Haar integral and is strictly positive pointwise. Set
\[
  \Delta=\log D_s(X,Y)+\log D_s(X',Y')
                    -\log D_s(X,Y')-\log D_s(X',Y).
\]
In j independent copies, reconnect the Y arguments in the electric kernels by a j-cycle. The expectation of the product of new over old factors is exactly \(Z_j(s)/Z_1(s)^j\). Jensen, for every \(j\ge2\), gives
\[
        \log Z_1(s)-j^{-1}\log Z_j(s)\le E\Delta/2 .
\]
The top eigenvalue is recovered by taking j-th roots as j tends to infinity. Therefore
\[
                            0\le z(s)\le E\Delta/2 .                \tag{5}
\]
Any term depending on X alone or Y alone cancels pointwise.

## 3. A local expansion of the seam logarithm

For a spatial edge e from u to v use a separate complex coefficient \(z_e\). In the temporal-link integral for \(D_s/J(s)^k\) the factors are
\[
 h_e=\frac{\exp[z_e\,\operatorname{Tr}(X_e g_vY_e^{-1}g_u^{-1})/2]}
              {\int\exp(z_e\operatorname{Re}U)dU},\qquad z_e=s .
\]
The \(g_u\) are independent probability Haar before weighting. For an induced subgraph on sites A let \(Z(A)=E_g\prod_{e\subset A} h_e\). In this section the argument A distinguishes this integral from the repeated ring. Uniformly for real group variables and also for determinant-one complexifications with matrices and inverses of norm at most \(e^2\), one has \(|h_e-1|\le\epsilon\) on a fixed sufficiently small coefficient polydisk.

Separate the connected component at site u of the selected edge set in the expansion in \(h_e-1\). Thus
\[
 Z(A)=Z(A\setminus\{u\})+
   \sum_{F\ni u}E_g\prod_{e\in F}(h_e-1)\ Z(A\setminus V(F)),
\]
where F runs over nonempty connected edge sets touching u. There are at most \(6^{2l}\) with l edges, by walking each doubled graph. By induction, division by \(Z(A\setminus\{u\})\) gives a ratio within \(1/2\) of one. Indeed deleting the other vertices of F costs at most \(2^l\) by the preceding steps and \(\sum_{l\ge1}6^{2l}(2\epsilon)^l\le1/2\). Hence the branch of the logarithm from zero is analytic and bounded by \(C|A|\) by adding these site logarithms.

For each Taylor multi-index of total degree n, restrict to its edge support by setting the other coefficients to zero. The log coefficient F vanishes for disconnected support by factorization, and for any support with a leaf by integration at the leaf. Here the latter identity first holds for unit group arguments, which suffices. A nonempty surviving support therefore has \(n\ge4\). There are at most \(V C^n\) such multi-indices including their placements, by the walk count and the number of compositions. Restriction to at most \(n+1\) vertices and Cauchy's estimate give \(|F|\le C^n\). These bounds justify absolute summation for small s. All coefficients are invariant under independent site rotations of X and Y, by Haar invariance.

On a connected support choose a spanning tree and gauge both arguments to identity on the tree. The chords are based loop holonomies of length at most \(2n+1\). Use logarithms \(b_i,d_i\) of these holonomies of length at most \(\pi\), with \(b=\max|b_i|,\ d=\max|d_i|\). As a function of these logarithms, F has bounded derivatives through order five, each at most \(C^n\). This follows from the same complex estimate and Cauchy in fixed coordinate neighborhoods of the real logarithms. Factors polynomial in n are absorbed into \(C^n\). Conjugation acts independently and simultaneously on the chords of each argument. In particular all first derivatives in one argument at its zero vanish for every value of the other argument.

Subtract from F its two restrictions at zero and add back \(F(0,0)\), obtaining \(F_{\rm mix}\). Integrating the second derivatives in each argument and then taking one further Taylor remainder gives
\[
 \begin{split}
       |F_{\rm mix}|&\le C^n b^2d^2,\\
       F_{\rm mix}&=\sum_{i,j,l,h} c_{ijlh}
                    (b_i\cdot b_j)(d_l\cdot d_h)
                         +O(C^n b^2d^2(b+d)),\\
                  &\hspace{15mm}\sum|c_{ijlh}|\le C^n .             \tag{6}
 \end{split}
\]
The only invariant bilinear scalar on two color vectors is a multiple of the dot product, independently on each side. One can assign zero to the imaginary logarithm at the central element \(-1\) in these dot products on its null set. No branch issue affects an expectation.

For \(n\le L=\lceil\log t\rceil\) the support lifts inside a small spatial box. A loop of length \(O(n)\) is reduced to the empty word using \(O(n^2)\) adjacent perpendicular swaps and immediate cancellations. Each swap changes its product by at most the chord of a spatial face. By (4) and the triangle inequality in \(L^p\), for each fixed p the norms of b and d are at most \(C_p n^3/\sqrt t\). This estimate holds for the actual coupled endpoints and for independent endpoints. It proves the preliminary bound \(z(s)\le C V s^4/t^2\) using just the first line of (6) and (5). Indeed the total tail \(n>L\) is bounded by \(V\sum_{n>L}(Cs)^n\le C V s^4 t^{-5}\) after fixing the upper limit on s sufficiently small. The remainder in the second line of (6) costs \(C^n t^{-5/2}\) per multi-index in mean.

To prove (1), it now suffices to show for these local loops
\[
 \left|\operatorname{Cov}_{\mu_s}
        \big(t\,b_i\cdot b_j,\ t\,d_l\cdot d_h\big)\right|
                  \le C_\gamma (1+n)^C t^{-\gamma}.                \tag{7}
\]
Indeed replacing the second endpoint by an independent copy subtracts the product of the means. No independence in the true seam law has been assumed.

## 4. Conditional half boxes on the two sides of the seam

Choose fixed exponents
\[
       0<\alpha<1/40,\qquad 0<\rho<1,\qquad
          \gamma<8\alpha\rho,\qquad R=\lfloor t^\alpha\rfloor,
                    \quad r=\lfloor R^\rho\rfloor .
\]
Constants and fixed logarithmic powers may depend on them. Use two boxes with coordinates
\([-R,R]^3\times[0,R]\) centered spatially at the support root. In each box time increases away from the seam into the long cylinder. Its bottom is the seam end. Integrate all temporal links of the seam into \(D_s\) first. Pin the exterior and all links lying in the sides or top of each box. The spatial links at the bottom away from the sides are **free**. Every face touching a free edge except for the seam lies in that box. In particular the spatial bottom faces have their full coupling t because both magnetic halves are present. The boxes are disjoint in the remaining cylinder.

Call pins good if each box has a completion with energy \(E=t\sum c_f\le K R^4\) on its own faces, excluding the seam. Take K sufficiently large and fixed. By (4) and Markov the failure probability is at most \(C e^{-cR^4}\). This is for the prescribed location. No union over V locations is needed.

### 4.1. Reference without the seam

With \(D_s\) temporarily omitted, the two conditional laws factor. Apply the argument of PC §1 in each. Choose a tree on the connected sides and top of diameter \(O(R)\), then connect each remaining vertex in the positive time direction to the top. Gauge the first tree by the pins and the other edges of the tree by integrating one frame at each free site. All non-tree free links then have product Haar before weighting. The site changes preserve every closed-loop reading used below. The deterministic changes of frame on the boundary, if applied outside too, depend only on the pins.

Write \(A_e=\sqrt t\log U_e\) in these coordinates, zero on the tree. The linear reference is the Gaussian in the free chord coordinates with the pinned A fixed and energy \(E_0=\tfrac12\sum|dA|^2\). Each tree loop has length \(O(R)\) and can be sorted within the rectangular box, giving
\[
             \max |A_e|\le C R^2\sqrt E\quad\text{or}\quad
             \max |A_e|\le C R^2\sqrt{E_0}
\]
in the corresponding models. On \(\max|A|\le B=C_K R^4\sqrt{\log t}\) the log Haar Jacobian after constant factors is \(O(R^4 B^2/t)\) and
\[
                 |E-E_0|\le C R^4 B^3/\sqrt t .
\]
Both models give the complement probability at most \(e^{-c R^4\log t}\) on good pins for large enough \(C_K\). Indeed the unit coordinate cube around a good completion in scaled chords gives an integral at least \(e^{-C R^4}\) by bounded incidence. The squared chord norm is at most \(C R^8\) times the respective energy, so the half-energy integral is at most \((C R^4)^{C R^4}\). Use the other half-energy outside the cutoff to pay these bounds. This argument also pays any fixed polynomial weight in t and the Gaussian coordinates there. As in PC the Jacobian is at most one after removing its constant.

Thus on this common core the conditional density relative to the Gaussian is
\[
          \exp(O(\eta)),\qquad
        \eta=R^{16}(\log t)^{3/2}/\sqrt t=o(R^{-4}).                \tag{8}
\]
In particular a rare Gaussian event on the core remains rare with a bounded multiplicative loss.

### 4.2. Restoring the seam

The coupling between the two halves must be controlled more accurately than (8). The site-Haar integral \(D_s\) is invariant under independent site changes of frame on the two boundaries. Extend the box gauges by identity outside and the same fixed boundary frames for all completions. The free sites on the bottom have no incident exterior spatial links. Consequently any two core completions in these frames differ on only \(O(R^3)\) bottom links, each by \(O(B/\sqrt t)\). Comparing inside the positive site-Haar integral gives log oscillation
\[
                   O(sR^3 B/\sqrt t)=o(R^{-8})                     \tag{9}
\]
for every bounded s, since \(R^{15}\sqrt{\log t}/\sqrt t=o(1)\). Off the core the crude log oscillation \(O(sR^3)\) is paid by the two tail estimates. Thus conditional expectations of products of the readings in (7) may use the product of the two **nonlinear** free-bottom laws with error \(o(R^{-8})\) times their conditional absolute first moments plus a superpolynomially small error. This compares the normalized laws, since their core masses are both one up to the tail. The larger error in (8) will be used only for individual conditional means.

## 5. The bottom harmonic mean

Let \(H=E_0^{\rm law}(dA)\) in either box. As in PC §2 the centered Gaussian curvature has covariance the orthogonal projection onto the linear space of curls with the side and top edges fixed at zero, separately in each color. A gradient with zero side and top potential can eliminate all interior tree variations, including the bottom sites. Thus the tree constraint adds no restriction to these curls. We have
\[
     \|H\|_2\le C_K R^2,\qquad dH=0,\qquad d^*H=0
                   \text{ on all free edges}.
\]
The norm estimate uses the good completion. In the interior the equations give the componentwise lattice Laplace equation. At the free bottom extend the spatial components evenly by \(H_{ij}(-u-1)=H_{ij}(u)\), and the components with time oddly by \(H_{0i}(-u-2)=-H_{0i}(u)\), setting \(H_{0i}(-1)=0\), with time coordinate u. These are the reflected equations since the missing incoming time term in bottom co-closure is zero and the curl across the new layer compares equal spatial values. In particular the tangential components are harmonic across the bottom.

For any fixed order j of coordinate differences on the central quarter of the reflected box,
\[
                         |D^j H|\le C_{K,j} R^{-j}.                \tag{10}
\]
Indeed PC (5)'s cutoff argument gives \(\sum |D^j H|^2\le C_{K,j}R^{4-2j}\) on successively smaller interior cubes. Apply the one-dimensional evaluation inequality in its proof in each of the four coordinates, using the estimates up to order \(j+4\). Reflection adds at most a fixed factor in the starting squared norm.

### 5.1. Two independent readings in a common raw frame

The deterministic constant in (10) can be reduced in probability for the bottom values. For each spatial \(ij\) face in the central eighth of the bottom, at spatial base x, we show
\[
          |H_{ij}(x,0)|\le C_F r^{-2}\log t                         \tag{11}
\]
outside an event of probability \(O_F(t^{-F})\) for every fixed F, including bad pins. H here is the mean in the reference Gaussian computed from the pins. We allow a union over the polynomially many positions in this box.

Reflect the entire ordinary periodic system through the spatial site plane \(x_i\) and its antipodal plane. Conditional on their tangential links the two halves are independent and identically distributed in reflected coordinates. Indeed every face belongs to one half or is fixed and the coupling pattern is reflection invariant. For this argument retain the actual temporal seam links before integration. We will compare two measurements that use only non-seam links. We do not also condition on good pins when invoking independence.

For the positive side take lattice sites with coordinate offsets from \((x,0)\) in the four-dimensional box \([r,2r]^4\), in the local coordinates with time directed inward. Use the \(+i,+j\) oriented plaquette at each site. Transport its imaginary quaternion to \((x,0)\) by a fixed coordinate path of length \(O(r)\) staying in this half and in the box. Multiply by \(\sqrt t\), and take a real signed weighted sum of the vectors, called U. Use the reflected rule in the other half to define \(U'\) in the **same** raw frame. Both are conditionally iid. The word of the reflected plaquette starts in direction \(-i\), so its linear curl is minus the positive \(ij\) curl at reflected base shifted one step back in i.

Choose weights exact on all polynomials of total degree at most J, representing the half sum of evaluations at offsets 0 and \(-e_i\). Require
\[
        (r/R)^{J+1}\le C R^{-2},
                 \qquad \|w\|_1\le C_J,\quad\|w\|_2\le C_J r^{-2}.
\]
Here it suffices to take \((1-\rho)(J+1)>2\). For existence use the monomial vector in offsets divided by r. Its Gram matrix under uniform mass on the sampling grid tends to a positive definite fixed matrix by integration on \([1,2]^4\). Apply its inverse to the bounded target moment vector and multiply the resulting polynomial by the grid masses. This gives the two norm bounds. Reflection including the offset shift \(-e_i\) preserves the target half sum.

On good pins in the common tree gauge, each reading is within \(O(r B^2/\sqrt t)\) of its weighted linear curl, after the same rotation at the base, on the core. This uses the four-link Taylor error and the \(O(rB/\sqrt t)\) accumulated transport error on a vector of size \(O(B)\). The resulting error is \(o(R^{-2})\). The linear means are within \(O((r/R)^{J+1})\) of
\[
        H_*=\tfrac12(H_{ij}(x,0)+H_{ij}(x-e_i,0))
               \quad\text{and}\quad -H_* ,
\]
respectively, by (10). For the discrete Taylor estimate one may expand successively in each integer variable using forward differences and binomial polynomials through order J, with the remainder a sum bounded by \(C_J r^{J+1}\sup|D^{J+1}H|\). Negative steps have the same bound by backward summation of the forward differences. Terms of total order higher than J can be put into the remainder by decreasing the remaining order at each expansion.

The projected Gaussian covariance bounds each linear variance by \(C_J r^{-4}\). Gaussian tails, (8), (9) and the bound on bad pins therefore give the following simultaneous unconditional conclusion. Outside an event of probability \(O_F(t^{-F})\), U and \(U'\) are within \(a=C_F r^{-2}\log t\) of one vector of norm \(|H_*|\) and its negative. The common rotation can depend on the field.

Use six classes for the signed largest Cartesian coordinate, breaking ties deterministically. If both readings have norm above \(4a\) and agree in class then their sum has norm above \(8a/\sqrt3\), impossible on the preceding event. If \(p_j\) are the conditional class probabilities restricted to \(|U|>4a\), then
\[
       \Pr\{|U|>4a\}^2/6\le E\sum_j p_j^2\le O_F(t^{-F}).
\]
Thus \(|H_*|\le5a\) up to arbitrarily high polynomial confidence, by starting at twice the required exponent. Repeat using the neighboring site plane through \(x+e_i\), keeping the original box and its H for the comparison. This gives the same bound for the average of \(H_{ij}(x,0)\) and \(H_{ij}(x+e_i,0)\). The mean of the two averages differs from \(H_{ij}(x,0)\) by \(O(R^{-2})\) by the second difference in (10). This proves (11), including the shift of the plaquette anchor under reflection.

## 6. From conditional means to the covariance

In each half the loop logarithm multiplied by \(\sqrt t\) differs on the core from the corresponding linear circulation by \(O((1+n)^2 B^2/\sqrt t)\), up to a common rotation on all loops based at the same root. Hence its dot product with another such vector differs from the linear dot product by
\(O((1+n)^3 B^3/\sqrt t)=o(R^{-4})\)
uniformly for \(n\le L\). Linear circulations use at most \(C n^2\) oriented curls with repeats by the sorting argument, all at the bottom near x. Their Gaussian second moments are polynomial in n by (10) and the projection covariance. Their means are bounded by \(C_F(1+n)^2 r^{-2}\log t\) on the stronger event (11).

It follows by (8) that in the nonlinear conditional law without the seam the mean of each reading in (7) differs from a deterministic constant by at most
\[
       C_F (1+n)^C\big(r^{-4}\log^2 t+\eta+R^{-4}\big).           \tag{12}
\]
That constant is the expectation of the centered linear dot product, determined by the fixed box geometry, tree and loop words. The affine pin values affect only the means of the circulations. The bound on the Gaussian moments and the density ratio, rather than the maximum possible core reading, pay for the term \(\eta\). The conditional absolute first moments on good pins are also polynomial in n.

Subtract these two deterministic constants. Conditional on the exterior of both boxes, the product of centered readings has expectation bounded by the product of (12) plus the error in (9) times a polynomial in n, since the seam-free reference factors. The same argument controls the two individual centered means. Exceptional events cost an arbitrarily small inverse power in expectation by taking F large, as each logarithm is bounded by \(\pi\) and the scaled dot products by \(\pi^2 t\). The events about H used here depend on the pins. Their probability was bounded through the readings, without conditioning the box law on the readings. Thus the covariance in (7) is bounded by
\[
             C(1+n)^C \left(r^{-8}\log^4 t+R^{-8}\right),
\]
which proves (7) by the strict exponent choice. Summing (6) in (5) proves (1), and choosing the constant in (2) to make its log bound at most \(\log(1.030)\) proves (2).

## 7. Strengthening the exponent by a conditional variance estimate

In fact (1)–(2) hold for every fixed
\[
                      0<\gamma<2/5 .                              \tag{13}
\]
Thus the power of t in the passing interval can be any fixed exponent below \(3/5\). This improvement changes the local half-box estimates only. Take \(\alpha<1/20,\ \rho<1,\ 8\alpha\rho>\gamma\). The PI's refinement of the PC tree paths and root-energy comparison supplies a larger cutoff range. We give the needed half-box version, then pay for fluctuations inside that cutoff.

### 7.1. A common core with a bounded density ratio

Use the top spatial tree leading to one corner by monotone coordinate runs. On the sides connect each spatial boundary vertex vertically to its top copy, and do the same for all remaining free vertices. Thus every vertical edge is in the tree. Any chord loop consists of a bounded number of straight runs, each of length \(O(R)\). Sorting whole perpendicular runs costs a bounded number of rectangles, each inside the box, and parallel cancellations. Each rectangle uses its faces just once. By Cauchy this improves the two bounds in §4.1 to
\[
                   \max |A_e|\le C R\sqrt E
          \qquad\text{or}\qquad \max|A_e|\le C R\sqrt{E_0}.
\]
Use the core \(\max|A|\le B=C_K R^3\sqrt{\log t},\ E_0\le C'_K R^4\log t\). On its coordinate cutoff, the Euclidean norm of the difference of the stacked scaled face chords and the linear curls embedded as imaginary quaternions is at most \(C R^2 B^2/\sqrt t\). In particular this bounds \(|\sqrt{2E}-\sqrt{2E_0}|\). On the core,
\[
       |E-E_0|\le C R^{10}(\log t)^{3/2}/\sqrt t=o(1),\qquad
           |\log\mathrm{Jac}_{\rm Haar}|\le C R^{10}\log t/t
                                                =o(R^{-8}) .       \tag{14}
\]
The Haar expression excludes constant factors. A good completion still has \(E_0=O(R^4)\), by the root estimate, and its unit-coordinate neighborhood still provides the normalization floor. Outside the core the coordinate violation is paid as in §4.1. Within the coordinate cutoff an energy violation forces \(E\ge E_0/4\) for large t. This gives the same exponentially small tails under both laws. The log oscillation for restoring \(D_s\) on the core is now \(O(sR^3B/\sqrt t)=o(1)\), and the \(O(sR^3)\) cost outside is harmless. Thus for good pins the joint true conditional law and the product Gaussian have densities within fixed factors on the core. This suffices for the exceptional probabilities in §5.1. Indeed \(rB^2/\sqrt t=o(R^{-2})\). In particular (11) still holds, without yet using a sharp estimate on conditional means.

### 7.2. Two different variance costs

Use as Gaussian coordinates the centered curvature \(dA-H\) in its linear subspace with the ordinary Euclidean norm, so the coordinates in an orthonormal basis are independent standard Gaussians. A unit variation \(\dot F=d\dot A\) has
\[
             \|\dot A\|_2\le C R,\qquad
             \|\dot A_{\rm bottom}\|_2\le C\sqrt R .               \tag{15}
\]
In this display the norms are Euclidean sums over the indicated edges. Indeed every varying spatial edge is determined by summing the temporal curls in its column from the fixed top, since vertical variations are zero. Apply one-dimensional Cauchy and then sum over columns.

Apply the Gaussian Poincaré inequality first to \(\log D_s\) on the two boxes, viewed as a function of unrestricted Gaussian coordinates by exponentiating each scaled A. Differentiating the positive site integral bounds each bottom edge derivative in these coordinates before pulling back by (15) by \(Cs/\sqrt t\). The group exponential on imaginary quaternions has differential norm at most one. There are \(O(R^3)\) such edges. Therefore
\[
              \operatorname{sd}_{0}(\log D_s)
                   \le C s R^2/\sqrt t=o(R^{-8}) .                 \tag{16}
\]
This is uniform in the fixed exterior. In the factor \(D_s\) the exterior spatial boundary links are in the fixed frames of §4.2. The same site invariance justifies this formula.

For the single-box energy difference use a more accurate typical bound on the tree-fixed field. Outside a set of pins of arbitrarily small inverse polynomial probability, the actual conditional law has
\[
   \max_{f\ {\rm in\ boxes}}\sqrt{t}\,|1-U_f|
                  \le C_F\sqrt{\log t}                             \tag{17}
\]
except with conditional probability \(O_F(t^{-F})\). Indeed apply (4), a union bound on the two boxes and conditional Markov with the desired doubled exponent. The density comparison of §7.1 gives the same statement for the Gaussian coordinates using their exponentiated links. On this event the sorted rectangles give \(\max |A|\le C_F R^2\sqrt{\log t}\) on the core, by shortest logarithms there. The expansion of each scaled face chord then gives \(\max |dA|\le C_F\sqrt{\log t}\). This concerns the conditional calculation on typical pins at each prescribed location.

Write \(F_0=dA,\ F_1=\sqrt t(U_f-1)_f\) as vectors of quaternions. Use the smooth extension \(E=\|F_1\|_2^2/2\) on all Gaussian coordinates. On the last event
\[
 \|F_1-F_0\|_2\le C_F R^6\log t/\sqrt t,\qquad
 \|\dot F_1-\dot F_0\|_2
       \le C_F R^2\sqrt{\log t}\|\dot A\|_2/\sqrt t .
\]
These follow from the quadratic Taylor remainder and its first derivative on each four-edge face, with bounded edge incidence. Since \(\|F_1\|_2\le C_F R^2\sqrt{\log t}\), the gradient of \(E-E_0\) in the Gaussian coordinates has norm at most \(C_F R^6\log t/\sqrt t\), using (15). The second moments of this gradient on the exceptional set are negligible by choosing F large enough. Indeed globally \(\|F_1\|_2\le C\sqrt t R^2,\ \|\dot F_1\|_2\le CR\), while \(\|F_0\|_2\) has polynomial fourth moment by §5. Thus a second Gaussian Poincaré estimate gives
\[
                 \operatorname{sd}_{0}(E-E_0)
                      \le C R^6\log t/\sqrt t=o(R^{-4}).           \tag{18}
\]
All Gaussian variance estimates used here follow, for example, by expansion in normalized Hermite polynomials, since the squared gradient integral weights each squared coefficient by its degree.

### 7.3. Applying the estimates

For clarity, if a real log tilt has oscillation at most one on the core, restrict the reference probability there and subtract the core mean of the log tilt. Exponentiation on \([-1,1]\) is Lipschitz with lower bound \(e^{-1}\). By Cauchy the change of an expectation is at most a constant times the core standard deviation of the log tilt times the core second norm of the test. The standard deviation on the core is bounded by a constant times the full Gaussian standard deviation whenever the reference on the core is dominated by a constant times that Gaussian, by testing the Gaussian mean as center. The negligible outside contributions are priced separately as in (14). This argument only uses a bounded ratio on the core, not a small uniform error at the accuracy of the final estimate.

For the product of the two nonlinear references use (16) in this comparison to restore the seam. The dot-product readings and their products have polynomial in n second norms there. Indeed on the high-confidence event (17) their difference from their linear versions is \(O((1+n)^3 R^6(\log t)^{3/2}/\sqrt t)=o(R^{-4})\) for \(n\le L\). Use (14), Gaussian circulation moments and polynomial bounds on the exceptional set. This proves the product comparison needed in §6 up to \(o(R^{-8})\) times a polynomial in n.

For each individual nonlinear conditional mean use (18) and the Haar term of (14) in the same comparison with the Gaussian. The same linearization estimate and the reflected mean bound (11) now give (12) with the old \(\eta\) replaced by \(o(R^{-4})\). The exceptional pins for (17) are included in the same negligible set as in §6. The two centered conditional means are multiplied only after these comparisons. This recovers (7) on the new range and proves (13).

## 8. A direct conditional integration by parts

One can reach every fixed
\[
                          0<\gamma<1/2 .                           \tag{19}
\]
The power of t in (2) can thus approach \(5/8\) from below. This version dispenses with comparing the full box density to a Gaussian. We only need a few conditional moments. Use §§1–3, the free-bottom geometry and the harmonic and reflection arguments of §5 with the changes below. Choose
\(0<\alpha<1/16,\ 0<\rho<1,\ \sigma>0\)
so that \(\alpha(8\rho-4\sigma)>\gamma\), and retain \(R=\lfloor t^\alpha\rfloor,\ r=\lfloor R^\rho\rfloor\). Here L is still \(\lceil\log t\rceil\). The axial tree and the spatial collar comparison below were suggested by the PI.

### 8.1. A typical localized domain in the actual law

Use all vertical edges and the following tree at the top. Take all first-axis links, all second-axis links at the minimal first coordinate, and all third-axis links at the minimal first and second coordinates. This restricts to a connected tree on the pinned sites with the pinned tree edges. Each chord loop fills by \(O(R)\) plaquettes. Indeed a spatial edge moves to the top through a unit-width vertical strip. There a non-tree edge moves first to the minimal first coordinate through a unit-width strip, and for direction three then to the minimal second coordinate by another such strip. The sides of these strips are along tree paths. Thus on the event that all box faces have scaled chord at most \(C_F\sqrt L\),
\[
             \max |A|\le C'_F R\sqrt L,\qquad
             \max |dA|\le C''_F\sqrt L .                          \tag{20}
\]
For the second bound the face Taylor error is \(O_F(R^2 L/\sqrt t)\). The same reasoning controls pinned chords without using any unpinned completion outside the boxes.

By (4) and conditional Markov, outside a set of pins of arbitrarily small inverse-power probability (20) holds with arbitrarily high conditional polynomial confidence, using larger fixed constants if necessary. We may simultaneously require good pins in the energy sense of §4 and that all **pinned** spatial faces in a collar of width \(10L+10\) around either bottom have scaled chord at most \(C_F\sqrt L\). Only polynomially many faces are tested. A bottom face outside the spatial cube uses no free bottom links because a face that meets a free edge lies inside. We need not union over the whole lattice.

Use a smooth cutoff \(\chi\in[0,1]\) for the two boxes together, a product equal to one on the coordinate and curl bounds in (20), supported on their doubles. For example use a smooth function of each squared norm divided by its bound squared. Use interior, smaller constants in the high-probability event so every derivative of the cutoff is supported outside that event. The derivative of the cutoff in each unit curl direction is polynomially bounded by (15) and the product rule. All uses of negligible errors below involve fixed powers and polynomial sizes, so the initial confidence exponent can be taken sufficiently large after those powers are fixed. There is no contribution from the log-coordinate cuts at \(\pi\sqrt t\).

### 8.2. Conditional identities in curvature coordinates

Use the affine space from §5 and write \(F_0=dA=H+Z\) with Z in the linear curl subspace for the two boxes. Its Lebesgue element differs from Lebesgue measure in the free chords by a constant determinant. The reference mean H is still the minimizer of the linear energy. Its norm and harmonic bounds follow from a good completion as before, now using (20) on an existing typical completion to get \(E_0=O(R^4)\) from \(E\le K R^4\). To ensure such a simultaneous completion we may include the requirement \(E\le K R^4\) in the high conditional probability event by (4) and conditional Markov.

On the support of \(\chi\) the true density in Z is proportional to \(e^{-|Z|^2/2-\mathcal R}\), where \(\mathcal R\) is the sum of the two energy differences, minus the log Haar Jacobians and minus \(\log D_s\), up to constants. Uniformly there,
\[
                  \|\nabla_Z\mathcal R\|
                     \le C_F R^4 L/\sqrt t=o(R^{-4}).               \tag{21}
\]
Indeed (15) still holds. For one box use \(F_1=\sqrt t(U_f-1)_f\) as in §7. Then
\[
     \|F_1-F_0\|_2\le C_F R^4L/\sqrt t,\quad
     \|\dot F_1-\dot F_0\|_2\le C_F R^2\sqrt L/\sqrt t,\quad
     \|F_1\|_2\le C_F R^2\sqrt L
\]
for a unit curl direction. The log Haar term costs \(C_F R^4\sqrt L/t\) by the small-angle derivative and (15). The last term costs \(CsR^2/\sqrt t\) by the first-derivative estimate in §7.2. None of these estimates requires \(\mathcal R\) itself to be small.

For a unit direction u of the subspace write \(Y=\langle u,Z\rangle\). Conditional expectation in the true law satisfies
\[
 E[\chi Y^p]=(p-1)E[\chi Y^{p-2}]
       +E[Y^{p-1}\partial_u\chi]-E[\chi Y^{p-1}\partial_u\mathcal R]
                    \qquad (p\ge1),                               \tag{22}
\]
with the first term omitted at one. This follows by integration by parts with compact support. The middle term is negligible by the cutoff probability and the polynomial coordinate bounds. The last term is bounded by (21) times \(E[\chi |Y|^{p-1}]\). For each even p this gives a bounded moment by Hölder and induction, absorbing the sublinear power of the p-th moment. Removing the cutoff costs arbitrarily small inverse powers since the principal A and H are polynomially bounded. In particular every unit projection has mean \(o(R^{-4})\) and second moment \(1+o(R^{-4})\), with the same errors for mixed second moments by polarization. These estimates are uniform in the directions, including directions fixed by the pins.

### 8.3. Reflected means and conditional factorization

Use (22) for the linear readings of §5.1. The coefficient vector projects to length \(O_J(r^{-2})\). A sufficiently high even moment makes the error at most \(C_F r^{-2}R^\sigma\) with arbitrarily high polynomial confidence. Only one fixed large moment is needed for each chosen confidence, and we choose the cutoff probability after that moment. The nonlinear reading error on (20) is \(O_F(r R^2 L/\sqrt t)=o(R^{-2})\). The signed-class argument and neighboring-plane correction in §5.1 therefore give
\[
                      |H_{ij}(x,0)|\le C_F r^{-2}R^\sigma
\]
at the required positions, outside a set of pins with arbitrarily small inverse polynomial probability. A conditional mean of a scaled loop dot product as in (7) now differs from its deterministic centered Gaussian value by at most
\[
                C_F(1+n)^C (r^{-4}R^{2\sigma}+R^{-4}).             \tag{23}
\]
This follows by (22) for linear circulations, the reflected estimate and the loop linearization error \(O_F((1+n)^3 R^3 L^{3/2}/\sqrt t)\). The same moment estimates bound conditional absolute first moments by a polynomial in n.

For the product we need a separate small dependence estimate. Restrict both boxes to the doubled bounds in (20), a product event at fixed pins, of high conditional probability. On this set the log oscillation of \(D_s\) is
\[
                    O_F(R^3 L/t)+O(R^3 t^{-5})=o(R^{-8}).         \tag{24}
\]
Indeed in §3 only supports touching a changed edge need be summed, at most \(C^n O(R^3)\) at degree n by rooting at such an edge. For \(n\le L\) each local support loop fills in the bottom and its collar. In-box face chords are \(O_F(\sqrt L/\sqrt t)\) by (20) and the face Taylor bound. All other filling faces are pinned and have the same bound. Thus the log coefficient changes by at most \(C_F C^n L/t\) when varying one argument. This uses the vanishing of its first derivatives at the identity in tree coordinates with the other argument fixed, and the \(O(n^2)\) filling bound on each chord. Apply it to the two arguments in turn. Take the upper limit on s small enough for the remaining sum at \(n>L\). This proves (24).

On the restricted product domain, the actual conditional density relative to the product law obtained by omitting the seam and normalizing each box is within \(\exp(\pm o(R^{-8}))\). Hence the conditional covariance of the two readings is \(o(R^{-8})\) times a polynomial in n. For this assertion, transfer each absolute first moment to the product law with the bounded density ratio, use factorization for the absolute product, and then compare both the product mean and the two individual means. Removing the restriction in the actual law is negligible by the cutoff probabilities. Finally the covariance of the two conditional means is bounded by the square of (23) up to the same negligible errors, since the subtracted Gaussian values are deterministic. This proves (7) by the exponent choices, hence (1)–(2) on the range (19).

## 9. An ordinary-ring quantity across the remaining interval

The following finite comparisons do not assume the local half-box estimates. They use the same actual geometry. The PI identified the signed score on the seam in the vacuum and excited states. We use ordinary repeated rings instead, including to control the error in the **positive variation** of that score's integral.

Fix \(0<b<B<1\), for example \(.015,.030\). Define
\[
 u=\log(1+b),\quad v=\log(1+B),\quad
 Y_j=\log Z_1-j^{-1}\log Z_j,\quad
 d_j=j^{-1}\log(1+B^j),\quad j\ge2 .
\]
Then
\[
 \begin{split}
      Y_j'(s)&=\sum_{e=1}^{k}
             \big(E_{j,s} c_e-E_{1,s}c_e\big),\\
          0\le z-Y_j&\le d_j\quad (S\le B).
 \end{split}                                                        \tag{25}
\]
Here \(c_e\) is the actual electric face price on one marked seam and \(E_{j,s}\) is ordinary expectation on the ring with j repeats. Cyclic symmetry cancels the j in the derivative. With \(x_i=\lambda_i(Q_s)/\|Q_s\|\), \(z-Y_j=j^{-1}\log(1+\sum_{i>1} x_i^j)\). This proves the error by \(\sum_{i>1}x_i=S\).

Starting from \(S=0\), a first traversal from b to B requires a signed integral of \(Y_j'\) at least \(v-u-d_j\). In fact \(Y_j\) itself must cross the observed interval \([u,v-d_j]\) if that has positive length. Thus a sufficient test using only ordinary seams is
\[
             \int_0^t 1_{\{u\le Y_j\le v-d_j\}}(Y_j')_+\,ds
                                     < v-u-d_j .                  \tag{26}
\]
For the displayed example already \(j=2\) has positive width, since \((1.030)^2>(1.015)^2(1+.030^2)\). In (26) **sum the signed differences first**. Even at a fixed coupling, the positive part of the sum can be much smaller than a sum of absolute values. In the homogeneous spatial geometry the sum uses only the three directional means repeated V times. No monotonicity in s has been assumed.

### 9.1. Error in the derivative on the true guard

The following integration estimate controls repeated excursions into the guard:
\[
 \boxed{\displaystyle
 \int_{\{0\le s\le t:\ S(s)\le B\}} |z'-Y_j'|\,ds
                \le d_j+\frac{2 B^j}{1+B^j}\ k\log(1/J(t)).}       \tag{27}
\]
To see this set \(\kappa=-k(\log J)'\). Since the normalized electric eigenvalues increase, \(Q_s'+\kappa Q_s\succeq0\). Let \(\Lambda_s=\|Q_s\|\). It is nonincreasing because all positive ring integrals \(Z_j\) decrease, and their j-th roots converge to it. Its nonzero top is simple. Indeed with \(A=T^{(m-1)/2},\ D=E_s\), the nonzero eigenvalues of \(A D A\) are those of \(A^2 D\), with multiplicity, by exchanging the two factors \(A D,A\). The latter integral kernel is continuous and strictly positive, so the positive-kernel Perron theorem applies. This avoids requiring pointwise positivity of a fractional power. Alternatively use the positive integral product \(T^{m-1}E_s\) directly for the top.

For \(s>0\) use an eigenbasis at the point and put
\[
 r_i=\langle i|(Q_s'+\kappa Q_s)|i\rangle/\Lambda_s,\quad
 \tau=\sum_{i>1}x_i^j,\quad D_j=z-Y_j .
\]
Then \(r_i\ge0,\ r_1\le\kappa\) and
\[
            D_j'=\frac{\sum_{i>1}x_i^{j-1}r_i-\tau r_1}{1+\tau}
                       \ge-\kappa(1-e^{-jD_j}).
\]
This follows by differentiating the powered trace and the simple top, so excited multiplicities cause no difficulty. The maps are smooth also through zero by the rank-one starting point and analytic transfer. The negative variation of \(\min(D_j,d_j)\) is at most \(k\log(1/J(t)) B^j/(1+B^j)\). Its positive variation is at most that plus \(d_j\) since it starts at zero. On \(S\le B\) the clipping does not affect the derivative almost everywhere. This proves (27). The Haar integral gives \(\log(1/J(t))=O(\log(2+t))\) by restricting to a ball of radius \((1+t)^{-1/2}\).

### 9.2. Replacing the unknown guard

Let \([x]_{u,v}=\max(u,\min(v,x))\). On the whole interval,
\[
             0\le [z]_{u,v}-[Y_j]_{u,v}\le d_j .                  \tag{28}
\]
For \(B\le S\le1\), use
\(Y_j\ge\log(1+S)-j^{-1}\log(1+S^j)\), an increasing lower bound there. For \(S\ge1\), \(Y_j\ge(1-1/j)z\) follows from \(x_i^j\le x_i\), and at 1 the two lower bounds meet. This proves (28) together with (25).

Suppose a differentiable approximation y of \(Y_j\) has at most D monotone pieces and
\(\|y-Y_j\|_\infty+\int_0^t|y'-Y_j'|\le\delta\).
The positive variations of \([z]_{u,v}\) and \([y]_{u,v}\) differ by at most
\[
         D(d_j+2\delta)+\delta+d_j+
                         2kB^j\log(1/J(t)).                      \tag{29}
\]
Indeed on each increasing piece of y the positive variation of the clipped z is its endpoint gain plus its negative variation. Compare the endpoint gains by (28), with endpoint errors in \([-\delta,d_j+\delta]\). The negative variation there and the positive variation on decreasing pieces are together at most \(\int_{u\le z\le v}|z'-y'|\), paid by (27). The same proof applies to negative variation. This avoids any count of the true crossings, including grazing contacts.

The positive variation of the logarithm of S on its guard is covered as well. Use the increasing map \(f(x)=\log(e^x-1)\) on \([u,v]\) after clipping. The endpoint errors and the adverse variations in the proof cost at most \(2(1+b)/b\) times (29), by the derivative bound for f. Thus (29) controls the actual integral
\[
              \int_{\{b\le S\le B\}}\big((\log S)'\big)_+\,ds .
\]
It uses the guard throughout, so no clipping convention for a logarithm at zero is needed. A value below \(\log(B/b)\) suffices. A finite interval enclosing the value need not decide an equality case.

## 10. A finite contraction for the whole remaining guard

This section is independent of the box estimates. Additional **Source-claims** are the positive polynomial cubature and deterministic section selection of SEED71qvzx (X), the spatial pivots of SEED71qvze §1 and the rational root-count procedure of SEED71qvzxb (XB) §§4–5. Compare PQ §§1–3. A parallel reader supplied the improved seam norm comparison.

Take fixed rational \(0<b<B<1\), rational \(t\ge1\), precision index \(p\ge1\), and integers \(2\le h<d\le m-1\) with d odd. Set \(F=\log\operatorname{Tr}(T/\|T\|)^h,\ U=2+m+t+p\). There is a deterministic rational interval of width at most \(2^{-p}\) for the last integral of §9.2 including both directions separately if requested. Up to polynomial factors in U and the input bit lengths, the bit cost is bounded by
\[
 \exp\!\left\{C\left[d m^2\log U+ F+
             \frac{h}{d-h}(F+V+p+\log U)\right]\right\}.          \tag{30}
\]
Constants may depend on the fixed guards. This counts the transfer entries needed to evaluate the entire guard. It does not imply a useful value or a practical runtime.

### 10.1. A bound on the cost of inserting the seam

Let \(\lambda=\|T\|\), with nonnegative unit top state \(\phi\). Uniformly on \(0\le s\le t\),
\[
       \|E_s\|/\langle\phi,E_s\phi\rangle
                             \le C^V (1+t)^{9/2}.                   \tag{31}
\]
Here and below constants in this elementary bound can be taken effective. Put \(u=(1+t)^{-1/2}\); a Haar angle ball of radius u has mass at least \(u^3/16\) by radial integration. The same integral using \(1-\cos x\ge 2x^2/\pi^2\) gives \(J(v)\le16(1+v)^{-3/2}\). Test the ordinary transfer **before** site averaging on the normalized indicator of the product u-ball on all \(3V\) spatial links. Every face price in that kernel is at most \(8u^2\) there. The positive kernel before projection has a unique positive top state invariant by simultaneous site rotations, by simplicity and commutation. Hence the same norm holds after projection, and
\[
                   \lambda\ge c^V(1+t)^{-9V/2}.
\]
By retaining just the \(V-1\) bonds of a spanning tree in the gauge integral, \(\sup D_s\le J(s)^{V-1}\). By the triangular \(2V-2\) spatial plaquette pivots of SEED71qvze §1,
\(\int M^2\le J(t)^{2V-2}\). Bounding the kernel by a multiple of \(M\otimes M\) therefore bounds the numerator.

For the denominator we have pointwise
\[
              D_t\le C^V
                \left(\frac{1+s}{1+t}\right)^{3(V-1)/2}D_s .
\]
For \(t\le2s\) use monotonicity and enlarge C. Otherwise hold the root gauge fixed. At any gauge array perturb every other site independently in an angle ball of radius \((1+s)^{-1/2}\) around its present value. The mean of each perturbing quaternion is real and at least \(1-1/(2(1+s))\). Hence the expected increase in the price sum is at most \(3V/(1+s)\), since each edge has distinct ends. Jensen and the ball masses bound the supremum of the s-integrand at the fixed root by \(C^V(1+s)^{3(V-1)/2}\) times its integral at that root. Multiply by the remaining weight at \(t-s\) and integrate, retaining a tree at \(t-s\). Finally average the root. Testing the resulting kernel comparison on \(\phi\) proves (31). For example the preceding elementary estimates allow \(C=2^{200}\) in (31).

The same argument with a larger absolute constant applies to the positive polynomial transfers of X §2. Use uniform multiplicative comparisons to the continuous kernels, their respective positive top vectors and the exact cubature isometry. No approximation of an individual eigenvector is required.

### 10.2. Polynomial values and derivatives

For a positive integer w replace the ordinary steps and the seam by the polynomial kernels of X §2 of degree
\[
             l=C(1+\lceil t\rceil+w+\lceil\log_2(mj)\rceil)
\]
on each local factor. Use its exact rational cubature at degree \(12l\). This is the same grid for all s. In addition to the relative value estimate, a seam factor has log derivative error at most \(C e^{-c l}\) uniformly including s zero. Indeed for \(a=1+\operatorname{Re}U\) the error in replacing \(e^{sa}\) by its degree l sum \(P_l(sa)\) is, in the log derivative, \(-a(sa)^l/(l! P_l(sa))\). Use \(0\le a\le2\) and the large choice of l. Multiplying the \(O(jmV)\) factors therefore changes log values and first derivatives by at most \(\operatorname{poly}(U,j)e^{-cl}\). For the derivative, take expectations of the summed seam score of size at most \(2jk\) and use the uniform density ratio before integration. This works for both j and 1.

Write G for the polynomial ordinary transfer with its scalar, \(E\) for the corresponding seam, \(\nu=\|G\|,\ P=G/\nu\). Write \(m-1=qd+2a\) with q the largest admissible positive odd integer, \(0\le a<d\). Use the X selection on \(K=G^d/\operatorname{Tr}G^d,\ \sigma=\|K\|\), obtaining \(0\preceq A\preceq K\) with trace residual at most \(\tau\). Then
\[
 C_1=P^{m-1},\quad \widehat C_1=P^a(A/\sigma)^q P^a,\qquad
             \|C_1-\widehat C_1\|_1\le q\tau/\sigma
\]
by telescoping contractions. Put \(Q=E^{1/2}C_1 E^{1/2}\), and use the same sandwich for its approximation. The norm of Q is at least \(\langle\phi_g,E\phi_g\rangle\) by using \(C_1^{1/2}E C_1^{1/2}\) and the top vector of G. Thus the trace-norm error divided by \(\|Q\|\) is at most
\[
                 \xi=(q\tau/\sigma)\,2^{210V}(1+t)^5
\]
by (31). Telescoping the j-th power gives a relative trace error at most \(j\xi e^{j\xi}\), also with j replaced by 1. All ordinary normalizing scalars can be omitted since they cancel from the approximation to \(Y_j\).

For a rational choice of tolerance take
\(\tau=2^{-w-220V}\operatorname{Tr}K^2/[m j (2+\lceil t\rceil)^5]\).
Use \(\sigma^2\le\operatorname{Tr}K^2\le\sigma\). The selection proof in PQ §2 or X §3 then bounds the log of the rank by
\[
           F+O\left(\frac{h}{d-h}(F+V+w+\log U+\log j)
                            +\log(U+j+w)\right).                  \tag{32}
\]
Here \(\log M_h^g\le F+O(1)\) by the relative transfer comparison and \(1/\sigma=M_d^g\le M_h^g\). The actual selection needs neither F nor \(\nu\).

After stripping scalar exponentials and common scales, each trace with and without compression is a polynomial of degree at most \(D_0=j k l\) in s. For the uncompressed polynomial P of either order, \(|P'/P|\le 2jk\) from the local shifted series. A relative value error \(\eta\) throughout \([0,t]\) therefore bounds the derivative of the polynomial difference at s by \(C(1+D_0)^3 jk\eta P(s)\). Indeed use an interval of length \(1/(2jk)\) containing s, on which P is at most \(eP(s)\). On rescaling to \([-1,1]\), the cosine coefficients of the difference polynomial in \(\cos\theta\) are bounded by twice its sup norm, while \(|(\cos(i\arccos x))'|\le i^2\) by the sine sum. This proves the derivative estimate including the endpoints. With \(\eta<1/2\) we also have the corresponding log derivative bound. The two compressed traces are positive on the full real interval.

Consequently the compressed combination y of the two log traces has
\[
            \|y-Y_j\|_\infty+\int_0^t |y'-Y_j'|
                   \le \operatorname{poly}(U,j,w)\,2^{-w}.
\]
There is no loss from the length of the shortest monotone piece. If the two compressed polynomials are \(P_1,P_j\), the sign of the derivative is that of \(jP'_1P_j-P_1P'_j\), giving at most \(2D_0+1\) pieces, or a constant function. Choose j and w each a sufficiently large fixed multiple of \(p+\lceil\log_2 U\rceil+1\), with the multiplier allowed to depend on the guards. This makes the explicit bound (29), including the final derivative factor for \(\log S\), at most \(2^{-p-3}\). Equivalently double the precision parameters until the elementary upper bounds just proved meet this tolerance, using the actual polynomial degrees. Only fixed polynomial factors multiply geometrically decreasing terms.

### 10.3. Rational evaluation

Use the section matrices of X. Between consecutive compressed copies the seam needs only the pinned matrix of \(G^{d+a} E G^{d+a}\) up to scalars, since a selected section is a column of \(G^d\). Internal repeated sections use their Gram matrices. The common \(m-1\) ordinary steps per repetition ensure that any stripped, s-independent scaling of the compressed copy cancels. The stripped seam scalar also cancels. Thus exact rational polynomial coefficients can be obtained by interpolation at \(D_0+1\) distinct rational points in \([0,t]\), using cylinders of length \(O(d)\) with a single changed step. The spatial sweep retains \(O(d m^2)\) labels. Primitive alphabets have polynomial sizes in l and the bit costs of signed matrix operations are polynomial in the rank and input sizes by X §§5–6.

Apply the root-count procedure of XB §5 to the derivative numerator. On increasing pieces sum endpoint gains of the clipped y, composed with f for the log-S integral. On decreasing pieces use the opposite gains for the negative variation. Isolate real roots to sufficiently small rational intervals and omit their interiors with an error bounded by their total length times the derivative bound. This bound can be taken polynomial using the preceding derivative comparison and \(|Y_j'|\le4k\). There are only polynomially many retained intervals at each bisection depth, including when roots are multiple. Endpoint logarithms can be bounded by directed arithmetic after binary scaling. Clipping is Lipschitz even at equality, so no threshold equality test or minimum root separation is needed. Refining the arithmetic and omitted lengths to a combined error \(2^{-p-3}\) leaves slack for rational outward rounding to the requested width. This proves (30) by (32). For example taking \(h\asymp t^{1/200}\) in the range of PL (6) and \(d\asymp t^3\) gives log cost \(o(V)\) for fixed precision on the stated returns, conditionally on that short-time bound and with polynomial input bit lengths.

The price of this evaluation can still be prohibitive. The estimates in §§1–8 certify a passing initial interval. Neither the ordinary-ring reduction nor the polynomial method proves that the remaining integral stays below its passing value for the physical sequence.

## 11. Testing only the needed curl directions

The PI proposed using the first-norm bound for the projected test directions instead of the full gradient norm in (21). This gives (1)–(2) for every fixed
\[
                      0<\gamma<2/3 .                              \tag{33}
\]
Use §8 with \(\alpha<1/12\), choosing \(\rho,\sigma\) as there. We give the boundary convention, projection estimate and changes in the conditional moment argument.

### 11.1. The orthogonal projection in the half box

Let \(\Pi\) denote projection onto curls of edge variations vanishing on the pinned sides and top. Edges on the interior tree impose no additional restriction on curls by the gradient argument of §5. We claim
\[
                     \|\Pi w\|_1\le C\log(2R)\|w\|_1 .             \tag{34}
\]
Use the rectangular lattice cochain complex with cochains zero on cells lying in the pinned boundary. This is the tensor product of four interval complexes. In a spatial coordinate the degree-zero space has zero values at both endpoints, and in time it has zero value only at R. The degree-one spaces have all edges along the interval. Differentiation along each coordinate is the forward difference, with the usual alternating signs.

Extend a spatial vertex coordinate oddly across the two endpoints to a cycle of length \(4R\). Extend a temporal vertex coordinate evenly across \(-1/2\) and oddly across R to a cycle of length \(4R+2\) (translation by \(2R+1\) negates it). In a coordinate occupied by a cochain direction, use edge midpoints and the opposite reflection parities. Thus the new edge centered at time \(-1/2\) is zero. These componentwise extensions intertwine the coboundaries by the difference formula. They multiply squared norms by \(2^3\cdot4\) in every degree, counting the zero fixed points as zero. The image is the common parity subspace of the corresponding reflected forms. Its orthogonal projection is a group average with the prescribed signs, commuting with differentiation between degrees. Thus the full torus curl projection on extended data gives the extension of the desired curl projection, also by projecting a torus preimage into the prescribed parity. First norms have the same multiplicity factor.

On the torus the projection has multiplier \(d d^*/\sum_i|e^{\mathrm i p_i}-1|^2\) on two-forms away from zero, and zero at zero. This follows by the exterior multiplication and contraction identity for the difference vector. In the ordinary base-vertex Fourier convention its entries have derivatives of order j bounded by \(C_j u^{-j}\) at distance comparable to u from zero. Split into smooth dyadic annuli down to \(u\asymp R^{-1}\). Each inverse Fourier kernel on the infinite lattice is bounded by \(C u^4(1+u|x|)^{-6}\) by integrating up to six times in a largest coordinate. Periodizing does not increase the first norm. The last ball has boundedly many discrete labels and bounded multiplier, so it too costs a bounded first norm. Summing the \(O(\log(2R))\) costs proves (34).

### 11.2. Directional integration by parts

For a face test w use the direction \(u=\Pi w\) in the linear subspace, without normalizing it. Its axial edge variation satisfies \(\|\dot A\|_1\le R\|u\|_1\) by the column sums in (15). On the cutoff (20), the pointwise face error is \(O_F(R^2L/\sqrt t)\). Its directional derivative in first norm is at most \(C_F R\sqrt L\|\dot A\|_1/\sqrt t\) by bounded incidence. Pair the former with u in first norm, and the latter with the scaled face field of maximum norm \(O_F(\sqrt L)\). The log Haar cost is at most \(C_F R\sqrt L\|\dot A\|_1/t\), and the seam costs at most \(Cs\|\dot A\|_1/\sqrt t\). In place of (21) this gives
\[
          |\partial_{\Pi w}\mathcal R|
               \le C_F R^2 L\log(2R)\|w\|_1/\sqrt t .              \tag{35}
\]
In (22) the first term on the right is now multiplied by \(\|\Pi w\|_2^2\), and \(Y=\langle w,Z\rangle\). For the loop circulations \(\|w\|_1\) is polynomial in n, so (35) is \(o(R^{-4})\) even with the fixed logarithmic losses. One can divide w by its polynomial first-norm bound before using moments and polarization. For the signed averages multiply their weights by \(r^2\) first. Their second norms stay bounded and (35) is \(o(1)\), which suffices for the high even moments. Cutoff derivatives still cost a polynomial times an arbitrarily small inverse power. These are all the directions required.

In the loop dot product use the linear circulation bound \(C_F(1+n)^2\sqrt L\) by filling on (20), instead of bounding individual edges. The vector Taylor error is \(O_F((1+n)^2R^2 L/\sqrt t)\), so the dot-product error is \(o(R^{-4})\). The reflected reading error is still \(o(R^{-2})\) and the collar cost \(O_F(R^3L/t)+O(R^3t^{-5})\) is still \(o(R^{-8})\). Thus (23) and the conditional covariance proof go through, proving (33). In particular the exponent of t multiplying \(V^{-1/4}\) in the passing interval may approach \(2/3\) from below.

### 11.3. The fifth-order terms of the seam

For (33) and the extension in §12 we must also improve the Taylor remainder in §3. The \(O(t^{-5/2})\) estimate alone would truncate the gain at \(\gamma=1/2\). Take one more order in (6). All sixth derivatives satisfy the same \(C^n\) bound by the same fixed complex neighborhoods. The mixed terms of degree five have bidegrees \((2,3)\) and \((3,2)\), since each argument has degree at least two. In each term the quadratic factor is a dot product by conjugation invariance on that side. The other factor is a homogeneous cubic, with sum of absolute coefficient bounds \(C^n\) including the choice of indices. For instance one can average its tensor over color rotations on that side so the cubic is itself invariant. The new remainder is bounded by \(C^n b^2d^2(b+d)^2\) by Taylor expansion of the integrated mixed fourth derivatives. Its expected absolute value for coupled or independent arguments is \(O(C^n t^{-3})\) by (4) and the filling estimate.

Apply the conditional factorization argument of §8.3 to a quadratic and a cubic, both now evaluated on **scaled** loop logarithms. The cubic has bounded absolute first moment up to a polynomial in n and L on the restricted domain by filling, and has a polynomial global bound from the principal logarithms. Subtract the deterministic constant only from the quadratic. By (23) the covariance of the conditional means costs
\[
                O\big((1+n+L)^C R^{-4\rho+2\sigma}\big).
\]
The conditional covariance itself costs \(o(R^{-8})\) times a polynomial in n and L, by (24) or its replacement in §12. Bad pins and discarded completions cost an arbitrarily small inverse power as before. The contribution per multi-index in (5) is therefore bounded by
\[
 C^n (1+L)^C t^{-5/2} R^{-4\rho+2\sigma}
                 =o(C^n t^{-2-\gamma})
\]
whenever \(\alpha(8\rho-4\sigma)>\gamma\) and \(\gamma<1\), since \(1/2+\gamma/2>\gamma\). This supplies the missing remainder estimate for (33), and will cover §12 as well.

## 12. The same-color cancellation

The PI identified a further cancellation in the two directional derivatives and the loop readout, and the subtraction in §12.3 below. Combining them with §11.3 gives (1)–(2) for every fixed
\[
                           0<\gamma<1 .                            \tag{36}
\]
Choose \(0<\alpha<1/8\) with \(8\alpha>\gamma\), then take \(\rho<1\) sufficiently close to one and \(\sigma>0\) sufficiently small that
\[
        \alpha(8\rho-4\sigma)>\gamma,\qquad
                   \alpha(6-2\rho+\sigma)<1/2 .
\]
Write \(O_L\) for a bound allowing fixed powers of \(1+L\), with \(n\le L\) and fixed confidence exponent. The powers are harmless under these strict inequalities. We retain the high-probability conditional domain and cutoff of §8.1. In particular \(R^2 L/\sqrt t=o(1)\), as required for (20).

### 12.1. Harmonic terms and linear circulations

As in §11.2, for each normalized reflected average use the signed weights multiplied by \(r^2\). The directional derivative in (35) is \(O_L(r^2R^2/\sqrt t)=o(1)\). The second norm of the direction is bounded, so (22) bounds every fixed even moment of its projection. On (20) the scaled plaquette vector is \(O_F(\sqrt L)\) by the face Taylor bound. Transport by the path of length \(O(r)\) changes it by at most \(C_F rR L/\sqrt t\). Including linearization, the reading error is \(O_F(R^2L/\sqrt t)=o(R^{-2})\). Thus §5.1 and §8.3 still give the bound \(C_F r^{-2}R^\sigma\) on the needed bottom harmonic components. The iid statement applies in the original field before using the good events.

Now take two localized circulation tests w and w' in a single box in the **same** single color. Write \(u=\Pi w,\ v=\Pi w'\). Both projections and the axial reconstruction act independently in each color. The vertical prefix from the pinned top gives
\[
       \|\dot A_u\|_\infty\le\|u\|_1,\qquad
       \|\dot A_u\|_1\le R\|u\|_1,\qquad
       \|(\dot A_u)_{\rm bottom}\|_1\le\|u\|_1
\]
and similarly for v. By (34) the norms \(\|u\|_1,\|v\|_1\) are \(O_L(1)\).

On the cutoff the tilt in §8.2 satisfies
\[
 |\partial_u\mathcal R|+|\partial_v\mathcal R|\le K_1=O_L(R^2/\sqrt t),
 \qquad |\partial_{uv}\mathcal R|\le K_2=O_L(R^3/t).              \tag{37}
\]
The first estimate is (35). For the second, the expanded Wilson energy of one face has quadratic term \(|dA|^2/2\). Its cubic term is \(t^{-1/2}\) times a sum of scalar triple products of the oriented link vectors. Indeed the quadratic imaginary part of their quaternion product is a sum of cross products and the linear part is \(dA\). The real part of the chord has zero linear term. Two variations in a single color annihilate each triple product, including when pinned values occur in the remaining slot. The Hessian in local link coordinates of the remaining Taylor error is \(O_L(R^2/t)\) by the uniform fourth derivative bound after rescaling. Sum against the maximum norm of one variation and the first norm of the other, using bounded incidence. The Haar Hessian costs \(O_L(R/t)\). For the seam, differentiating the logarithm of the positive site integral gives the mean second derivative of its exponent plus the covariance of the two first derivatives. These cost \(O_L((s+s^2)/t)\) by the bottom first norms and bounded derivatives of the quaternion exponential. This proves (37).

With \(Y_u=\langle u,Z\rangle\), apply the cutoff identity to \(Y_v\) in direction u and then to \(\partial_u\mathcal R\) in direction v. For any prescribed large F this yields
\[
 \begin{split}
 E Y_u &= O(K_1)+O(t^{-F}),\\
 E Y_uY_v &= \langle u,v\rangle+
 E[\chi((\partial_u\mathcal R)(\partial_v\mathcal R)
                      -\partial_{uv}\mathcal R)]+O(t^{-F}).
 \end{split}                                                       \tag{38}
\]
All cutoff derivative terms use polynomial bounds on their support, including (37). These expectations are in the actual conditional law. The second-moment error is \(O_L(R^4/t)=o(R^{-4})\). When restoring H in the two circulations the terms linear in the harmonic part cost \(O_L(r^{-2}R^\sigma R^2/\sqrt t)=o(R^{-4})\) by the second exponent inequality. The purely harmonic product costs \(O_L(r^{-4}R^{2\sigma})\).

### 12.2. The nonlinear reading

In the axial frame the scaled logarithm of each loop is, on the cutoff,
\[
      \sqrt t\, b_i=\ell_i+t^{-1/2} q_i(A)+O_L(R^3/t),
 \qquad
      q_i(A)=\sum_{a<b} A_a\times A_b ,
\]
where a,b enumerate the signed edge occurrences of the word and \(\ell_i\) is their linear sum. This follows by multiplying the quaternion exponentials through degree two and taking the logarithm near one. Taylor bounds hold uniformly since the word length is \(O(1+n)\) and its total scaled angle before multiplication is \(O_L(R/\sqrt t)\). The logarithms can all be conjugated together without changing the dot product. We have \(|\ell_i|=O_L(1)\) by filling and \(|q_i|=O_L(R^2)\).

The c component \(q_{i,c}\) involves no c component of any link vector. Hence \(\partial_u q_{i,c}=0\) when u is the projected circulation in color c of the other word. Applying the cutoff identity once,
\[
         E[\chi Y_u q_{i,c}]
              =-E[\chi q_{i,c}\,\partial_u\mathcal R]+O(t^{-F}).
\]
After division by \(\sqrt t\) the right side costs \(O_L(R^4/t)+O(t^{-F})\). The harmonic part paired with the quadratic costs \(O_L(r^{-2}R^\sigma R^2/\sqrt t)\). The square of the quadratic correction and the higher remainder terms cost \(O_L(R^4/t)\). Thus the expectation of the nonlinear dot product has the same bound as the linear one in §12.1. Only matching colors are paired in that dot product. This proves (23) with at most fixed logarithmic losses.

### 12.3. Keeping the individual seam tilts

On the restricted product domain of §8.3 at fixed pins choose one allowed completion \((X_0,Y_0)\). Include \(D_s(X,Y_0)\) and \(D_s(X_0,Y)\) in the respective single-box weights of a product reference. For this comparison only, the log density correction up to a constant is
\[
  \log D_s(X,Y)-\log D_s(X,Y_0)-\log D_s(X_0,Y)+\log D_s(X_0,Y_0).
\]
All terms depending on a single side cancel. As in (24), at most \(O(R^3)C^n\) supports with multiplicities need be considered at degree n. At \(n\le L\) each of the four pairs has holonomy logs \(O_F(n^2\sqrt{L/t})\) by the pinned collar and (20). The first line of (6) now bounds the displayed correction by
\[
                 O_F(R^3 L^2/t^2)+O(R^3 t^{-5})=o(R^{-8}).        \tag{39}
\]
Normalization at most doubles the log error. As in §8.3 this controls conditional covariance, with the polynomial reading bounds already given. The means in §§12.1–2 were taken in the original conditional law, so no bound on the variation of either single-side weight is needed.

The covariance of the two conditional means is \(O_L(R^{-8\rho+4\sigma})\), by subtraction of the two deterministic centered linear constants. This proves (7). Using §11.3 for the fifth-order terms and summing finishes (36).

There is a shorter independent check of the Taylor step for (2) alone, suggested by the PI. Each degree-four support is an elementary square with one chord in each argument. Rotation invariance in that single vector makes the function even in it, so the degree-five **holonomy** terms vanish there. For seam degrees \(5\le n\le L\) use only the first line of (6) to pay \(O(Vs^5/t^2)\). The rest costs \(O(Vs^5t^{-5})\) by shrinking the fixed upper limit on s. These errors vanish throughout (2) since \(t^\gamma s\) tends to zero there. For the uniform estimate (1) at fixed small s, §11.3 supplies the required additional gain.

## 13. A larger box and estimates along columns

We can improve (36) to every fixed
\[
                            0<\gamma<4/3.                          \tag{40}
\]
This gives any fixed power below \(5/6\) on t in (2). The additional estimate concerns a column of the field along the time axis. The axial edge variables in a smaller box are partial sums along these columns. Estimating their products with a face field before taking absolute values saves a power of \(R^{1/2}\) in the first derivative. The argument uses a preliminary reflection at distance \(\sqrt R\) in a larger box. The PI also checked the two-box method with just the improvement on individual axial edges and suggested the sixth-order bookkeeping.

Choose \(0<\alpha<1/6\) with \(8\alpha>\gamma\), and keep \(R=\lfloor t^\alpha\rfloor\). Choose \(\epsilon>0,\ \rho<1,\ \sigma>0\), with \(\epsilon,\sigma\) sufficiently small and \(\rho\) sufficiently close to one, so that
\[
 \alpha(8\rho-4\sigma)>\gamma,\qquad
 \alpha(6+4\epsilon)<1,\qquad
 \alpha(5+2\epsilon-2\rho+\sigma)<1/2 .                            \tag{41}
\]
Use \(r=\lfloor R^\rho\rfloor\) in the final smaller box. In the estimates below \(O_L\) again includes fixed logarithmic losses. Each use of high confidence means that for every prescribed F the failure probability is \(O_F(t^{-F})\), with constants depending on F. We only take unions of polynomial size around one prescribed support. The argument uses the actual law \(\mu_s\) throughout.

### 13.1. Preliminary estimates in the larger frame

At the same bottom centers take the two half boxes of radius and height \(32R\) with the axial trees of §8.1. Call the resulting fields \(A^+,F_0^+=dA^+,H^+\), using the superscript for the larger geometry on **both** sides. In particular (20) holds there with \(R\) replaced by \(32R\). The projected first derivative in (35) is bounded by
\[
           O_L(R^2/\sqrt t)\|w\|_1 .
\]
Consequently every face test with \(\|w\|_2=O(1)\) and \(\|w\|_1=O(R)\) has bounded fixed moments of its centered linear reading at typical pins. Indeed \(O_L(R^3/\sqrt t)=o(1)\), so (22) applies. This assertion only concerns fixed tests or tests fixed by the pins. For a prescribed polynomial collection, the unconditional bounds for their centered readings are \(O(R^\epsilon)\) with high confidence, by choosing the even moment large enough.

We first obtain, uniformly over all faces inside the original smaller boxes,
\[
                        |H^+_{ij}(x,u)|\le C_F R^{-1+\epsilon}       \tag{42}
\]
with high confidence. Here one index may be time, and u denotes the depth from the seam. Use (10) in the larger geometry and the two reflected readings of §5.1, centered now at \((x,u)\) with offsets of size \(r_0=\lfloor\sqrt R\rfloor\). Always choose i spatial. For an \(i0\) plaquette the spatial reflection has exactly the same orientation reversal and one-step displacement as for \(ij\). The positive time offsets go farther into the large box and all paths avoid the changed seam. The harmonic components with a time index satisfy the same interior bounds using the odd extension in §5. All these sites and their shifted stencils stay within the central quarter. The weights multiplied by \(r_0^2\) have bounded second norm and first norm \(O(R)\). Apply the preceding moment estimate. The transport and linearization errors are \(O_L(R^2/\sqrt t)=o(R^{-1})\). The harmonic interpolation error and neighboring-plane correction are \(O(R^{-2})\) by a fixed sufficiently high order. Applying the unconditional signed-class argument, with its square-root probability loss paid in advance, gives (42).

For a column of l successive faces of any fixed orientation at fixed spatial base in a smaller box, the face indicator divided by \(\sqrt l\) meets the same two test bounds. For a coordinate rectangle of area \(a\le C R^2\) the indicator divided by \(\sqrt a\) does too. Using (42) for their harmonic parts yields the simultaneous estimates
\[
 \begin{split}
   \left|\sum_{\text{column}} F_0^+\right|&\le C_F\sqrt l\, R^\epsilon,\\
   \left|\sum_{\text{rectangle}} F_0^+\right|&\le C_F\sqrt a\, R^\epsilon .
 \end{split}                                                       \tag{43}
\]
Use one color at a time. The time intervals include every subinterval of every column, and the rectangles used here lie in the smaller boxes. There are polynomially many choices. The estimate for columns includes stacks of spatial faces at successive times.

### 13.2. Transferring the bounds to the smaller axial tree

Use \(A,F_0=dA\) for the smaller frames. On the common event (20) in both geometries, their scaled linear face curls differ from their respective scaled imaginary plaquettes by \(O_L(R^2/\sqrt t)\). Their exact imaginary plaquettes are related by a rotation at the face base. Both gauges set every vertical link to identity, so this rotation is **constant along each time column**. Thus the first bound of (43) holds for \(F_0\) with changed constants, since even the total error \(O_L(R^3/\sqrt t)\) is \(o(1)\). In particular
\[
          |A_e(u)-A_e(v)|\le C_F\sqrt{|u-v|}\, R^\epsilon           \tag{44}
\]
on copies of a spatial edge, by summing temporal curls with vertical variations zero.

Consider a straight spatial segment in the smaller frame, closed to the root by the smaller tree at both ends. The product in this frame equals the ordered product on the segment, up to conjugation. To fill the loop take the rectangle up to the top, the top rectangle going to the minimal first coordinate if the segment runs in direction two or three, and in direction three also the rectangle to the minimal second coordinate on that plane. The side paths are tree paths. Empty rectangles can be omitted. This gives at most three rectangles of area \(O(R^2)\) each, or \(O(R)\) each for a single edge.

For precision, one can move the segment across each rectangle by one row at a time, moving across a row by successive elementary swaps at one corner. Insert a step and its inverse as needed and cancel backtracking. Partial boundary paths consist of the remaining original part, the displaced part and the connecting steps, with length \(O(R)\) including the two tree paths and the preceding side paths. In the larger frame each swap contributes one signed conjugated plaquette with conjugator of length \(O(R)\). This gives a product of at most \(C a_*\) plaquettes, with \(a_*\) the sum of the areas, and the signed linear sum is exactly the oriented rectangle sum. The conjugating rotations differ from identity by \(O_L(R^2/\sqrt t)\) by the larger (20). Every scaled face is \(O_L(1)\). Thus the scaled chord of the segment product is bounded by
\[
    C_F\sqrt{a_*}\,R^\epsilon
           +O_L\big((a_*R^2+a_*^2)/\sqrt t\big) .                   \tag{45}
\]
Here the first term uses (43), the linear replacement and conjugations cost the \(a_* R^2\) term, and the product remainder is bounded by expanding in the plaquette chords, whose first-norm sum is \(O_L(a_*/\sqrt t)=o(1)\). The real part of each individual chord is quadratic in its length. This proves (45) without assuming the large-frame rotations constant in space.

The error in (45) is \(o(1)\) for a single edge and \(o(R)\) for a general segment. The principal angle is at most a fixed multiple of the chord. We have therefore proved in the smaller frames, with high confidence,
\[
 \begin{split}
       \max |A|&\le C_F R^{1/2+\epsilon},\\
       \sqrt t\,|1-U_{\rm segment}|&\le C_F R^{1+\epsilon},\\
       \left|\sum_{\text{column}}F_0\right|
                           &\le C_F\sqrt l\,R^\epsilon .
 \end{split}                                                       \tag{46}
\]
Vertical segments have product one. The final reflected paths can be chosen as a bounded number of coordinate segments, so the second bound will control their transport.

The statements of (46) involve only the smaller axial coordinates. We now discard the larger construction. Conditional Markov at the original smaller pins gives (46) with high conditional confidence except on a set of pins of arbitrarily small inverse-power probability. This order of conditioning is essential. We do not fix the larger exterior in the smaller-box argument. Take the cutoff of §8.1 with additional smooth factors for (46), using the three squared quantities divided by their squared bounds. There are polynomially many factors, and every needed cutoff derivative is polynomially bounded, by the column formula, the bounded differential of the group exponential and the product rule. Keep the curl cutoff in (20). The same probability argument controls every transition region.

### 13.3. The first derivative along a projected direction

Let \(u=\Pi w\) in the smaller box. On the new cutoff we claim
\[
  |\partial_u\mathcal R|
       \le O_L(R^{1+2\epsilon}/\sqrt t)\|w\|_1.                    \tag{47}
\]
For a column \(f_j\) of any one component of \(F_0\) and any nearby spatial edge component \(a_j\) at fixed spatial offset and fixed time shift, (44) and (46) give, on every interval I where they are defined,
\[
                 \left|\sum_{j\in I} f_j a_j\right|
                           \le O_L(R^{1+2\epsilon}).               \tag{48}
\]
Indeed subtract the value of a at the left endpoint. Split I into two nearly equal halves, and recenter on the right half. The cost of recentering is at most \(C|I| R^{2\epsilon}\) by (44) and the column sum on the right. At each generation the interval lengths sum to at most \(R+1\), and singletons have zero centered cost. Add back the original constant using the first and last bounds of (46). This proof includes the time shifts at a temporal face.

The cubic term of the energy in §12.1 is a sum of terms \(t^{-1/2}\langle F_0,q_f(A)\rangle\) with the local cross products of that face. Differentiating \(F_0\) gives a cost \(O(R^{1+2\epsilon}\|u\|_1/\sqrt t)\). In every other term the varied spatial edge is a signed vertical prefix from the fixed top. For fixed incidence and spatial position interchange that prefix sum with the face sum in the column. Each temporal coefficient of u is then multiplied by a sum (48) over an interval, possibly shortened by the incident face at the top or bottom. A face orientation and a choice of its two edge slots specify exactly the fixed shifts used there. There are boundedly many such incidences for each u coordinate. Vertical edges are identically fixed. This proves the claimed cubic bound.

The first derivative of the energy starting at degree four costs
\(O(R^{5/2+3\epsilon}\|u\|_1/t)\)
by the pointwise cubic bound on its gradient and the axial first norm. This is smaller by (41), as are the Haar and seam costs. Use (34) to get (47). The same-color Hessian argument of (37) now gives
\[
           |\partial_{uv}\mathcal R|
                    \le O_L(R^{2+2\epsilon}/t)\|w\|_1\|w'\|_1,    \tag{49}
\]
using \(\max|A|^2\) from (46) for the two remaining powers and the same axial norms. Thus both the square of the local first-derivative bound and the local second-derivative bound are \(o(R^{-4})\).

### 13.4. Readings in the smaller box

Use the final reflected weights multiplied by \(r^2\). By (47) their first derivative costs \(O_L(r^2 R^{1+2\epsilon}/\sqrt t)=o(1)\). The scaled plaquette error and the transport error are \(O_L(R^{1+2\epsilon}/\sqrt t)=o(R^{-2})\), using (46) and the scaled face bound. Repeating the reflection argument now gives the required \(O_F(r^{-2}R^\sigma)\) estimate of H. This is a new estimate in the smaller box, separate from (42).

For the local tests in (38), the term involving one harmonic component is \(O_L(r^{-2} R^\sigma R^{1+2\epsilon}/\sqrt t)=o(R^{-4})\) by (41). In §12.2 the quadratic correction is now \(O_L(R^{1+2\epsilon})\) before division by \(\sqrt t\), and the residual after that correction is \(O_L(R^{3/2+3\epsilon}/t)\). The same-color derivative of the matching quadratic component still vanishes. Thus all errors involving the quadratic correction are paid by the same harmonic bound and \(O_L(R^{2+4\epsilon}/t)=o(R^{-4})\). This proves the quadratic conditional mean bound (23) with logarithmic losses. For conditional factorization one can still use the original product restriction to (20) in the smaller box, since only (39) and the moment bounds are needed there. We have \(R^{11} L^2/t^2=o(1)\) by \(\alpha<1/6\).

We also need an estimate on a scaled cubic reading C in a single endpoint. At typical pins take an invariant homogeneous cubic in the scaled logarithms of the specified rooted bottom loops, with unit coefficient bound and coefficients fixed or determined by the pins. Its actual conditional mean is
\[
                     E C=O_L(r^{-2} R^\sigma).                    \tag{50}
\]
Indeed for three localized tests the identity (22) with the product of the other two readings as test function gives
\[
 E Y_uY_vY_w
   =\langle u,v\rangle E Y_w+\langle u,w\rangle E Y_v
                 -E[\chi Y_v Y_w\,\partial_u\mathcal R]+O(t^{-F}).
\]
Here u,v,w are already projected. There is no same-color requirement. The means are bounded by (47) and the second moments by (22), up to logarithms. Each harmonic term has at least one factor \(O_L(r^{-2}R^\sigma)\). Passing from linear to nonlinear readings costs \(O_L(R^{1+2\epsilon}/\sqrt t)\) by (46), using the linear circulation bound by filling. This proves (50). For scaled quartics a polynomial in L suffices by the same filling bound.

### 13.5. Summation

Retain the mixed terms through total holonomy degree six in §3. The seventh derivatives have the same \(C^n\) bounds, and the remaining mixed terms cost \(O(C^n t^{-7/2})\) in expectation for either pairing. Independent color averaging on the two sides writes each term as a sum of products of invariant homogeneous readings. This follows by averaging each monomial separately over the two rotation groups, with the fixed tensor sizes and polynomial index counts absorbed into \(C^n\).

Put \(h_0=r^{-2}R^\sigma\). The centered quadratic conditional means cost \(O_L(h_0^2)\), the cubic means \(O_L(h_0)\), and the quartic means \(O_L(1)\). In the following list the two orders of the arguments have the same bounds. Up to \(C^n\) and fixed powers of \(1+L\), (39) and these estimates give
\[
\begin{array}{c|c}
 \text{bidegree}&\text{bound for the difference of paired and independent expectations}\\ \hline
 (2,2)&t^{-2} h_0^4\\
 (2,3)&t^{-5/2} h_0^3\\
 (3,3),\ (2,4)&t^{-3} h_0^2 .
\end{array}
\]
The \(o(R^{-8})\) covariance cost at fixed pins is absorbed in each row. Since \(h_0^4=O(t^{-\alpha(8\rho-4\sigma)})\), the additional exponents beyond two exceed \(\gamma,\ 1/2+3\gamma/4,\ 1+\gamma/2\), respectively. The fifth and sixth orders thus have slack even above \(\gamma=1\), and \(7/2>2+\gamma\). The same summation and winding tail as in §3 finish (40).

## 14. An estimate at full coupling against the entire distant cut

Take \(s=t\). We do not need the small-coupling expansion. The PI proposed applying the reflected-means argument on a fully pinned box to a radial reading. We distribute temporal holonomies evenly along columns and compare the **density** of the true plaquette logarithm after averaging its angular variable.

Use the ordinary m-ring and its full spatial arrays X and Y at times zero and \(m/2\). Write
\[
      \mathfrak h^2(P,Q)=1-\int\sqrt{dP\,dQ}.
\]
Its square root \(\mathfrak h\) is a distance by the \(L^2\) triangle inequality. Fix \(0<\gamma<1\). Choose \(\alpha,\rho,\sigma\) as in §12, so \(R=\lfloor t^\alpha\rfloor\). Let W record plaquette holonomies on J prescribed spatial faces of X, each central to a four-dimensional cube of radius R, with these cubes disjoint and at least two lattice steps apart. One may also record only conjugacy classes or any measurable function of W. For any such J we obtain
\[
 \boxed{\displaystyle
       \mathfrak h^2(P_{W,Y},P_W\otimes P_Y)
                \le C_\gamma J t^{-\gamma}.}                       \tag{51}
\]
Y can include all links exterior to the cubes and the tangential links on their boundaries. The estimate is averaged over the true exterior. It controls a first group of \(J=o(t^\gamma)\) probe readings in an affinity decomposition. The separation condition and the factor J leave the full-slice problem open.

### 14.1. A gauge for a box pinned on every side

Use one such cube with temporal indices \(0,\ldots,N\), \(N=2R\), relabeling time within the cube. Pin the exterior and links lying in the boundary, including both temporal end arrays. As in PC the conditional measure weights all free edges by the contained plaquettes. We give coordinates on the event that every face has chord at most \(\eta=C_F\sqrt{L/t}\). By (4) this event has high confidence, and by conditional Markov the same holds conditionally except on pins of arbitrarily small inverse-power probability.

Use the axial tree of §8.1 at the top and make vertical links on the spatial sides identity. Horizontal links on the top and sides have chord \(O(R\eta)\) by unit strips. These are fixed boundary frames. Make a separate spatial axial gauge on the bottom, temporarily ignoring the frames at its spatial boundary. Every horizontal edge in this auxiliary bottom frame has chord \(O(R\eta)\). On the spatial boundary the rotations from this frame into the already prescribed one differ by \(O(R\eta)\) on neighbors by comparing the images of each edge. The boundary graph distance is at most a constant times grid distance. On adjacent sides use paths through their intersection, and on opposite sides use the boundary diameter. A common rotation of the auxiliary frame sets the discrepancy at one site to identity. All discrepancies are now \(O(R^2\eta)=o(1)\) from identity. Extend each component of their logarithms to the whole bottom with Lipschitz constant \(C R\eta\), taking the minimum of given values plus that constant times grid distance. Exponentiating the resulting Lie vector gives the desired rotations. Thus the two endpoint frames and all spatial side frames are determined by pins, agree at their intersections and have horizontal chords \(O(R\eta)\).

First put each column product \(q_x\) on its lowest edge, setting the other vertical edges to identity by interior gauges. Above the bottom, horizontal chords are \(O(R\eta)\) by vertical strips. Comparing the endpoints of each lowest temporal face gives \(|q_x-q_y|\le C R\eta\) for neighbors. The boundary columns have product one, so \(|1-q_x|\le C R^2\eta\). Set
\[
              \Phi(x)=\sqrt t\log q_x,\qquad
              A_0(x,j)=\Phi(x)/N
\]
as the scaled vertical coordinates. Indeed the rotations \(q_x^{1-j/N}\) at heights \(1\le j\le N\), with rotation one at zero, spread the product in the convention \(U_{xy}\mapsto g_x U_{xy}g_y^{-1}\). These powers are uniformly Lipschitz near identity, so horizontal chords remain \(O(R\eta)\). In all directions \(U_e=\exp(A_e/\sqrt t)\). Thus
\[
           \|\Phi\|_\infty=O_L(R^2),\quad
           \|A\|_\infty=O_L(R),\quad \|dA\|_\infty=O_L(1).         \tag{52}
\]
For the last assertion use the Taylor error \(O_L(R^2/\sqrt t)\). The logarithmic factor in each of the three bounds is just \(\sqrt L\).

Before weighting, the column products have independent Haar law by the ordered product change of variables. Given all vertical variables, changes on the free horizontal links preserve product Haar. Thus the unused interior gauge coordinates integrate out for invariant readings. Apart from constant scalings there is one Haar Jacobian per free horizontal link and **one** per interior \(\Phi(x)\), with none for individual distributed vertical links. Principal coordinates can be used off the chart up to null sets.

### 14.2. Linear variation and reflected mean

The allowed variations have zero boundary edges and constant temporal edge along each column. They give the full relative curl space, since any variation with zero boundary edges can be transformed to this form by adding a gradient with potential zero on the boundary. Use partial sums of the difference between the column average and the original temporal component. The curl map on the resulting variations is injective. In fact, for a curl u, summing its temporal faces in each column gives
\[
       d_i\dot\Phi=-\sum_{j=0}^{N-1}u_{0i}(\cdot,j)
\]
by the vanishing horizontal variations at the ends. Summing from a spatial side in the first direction gives \(\|\dot\Phi\|_\infty\le\|u\|_1\) and \(\|\dot\Phi\|_1\le N\|u\|_1\). For a spatial edge its variation at any height is the partial sum of temporal curls minus that same fraction of their full sum. Together these give
\[
          \|\dot A\|_\infty\le 2\|u\|_1,\qquad
          \|\dot A\|_1\le C R\|u\|_1 .                             \tag{53}
\]
The affine change to \(dA=H+Z\) has constant volume factor. The projection bound (34) uses odd vertex extension at both ends of all four axes, with even edge extension in the occupied coordinate. The same Fourier proof applies.

Use the cutoff of §8.1 for (52), including a separate bound for \(\Phi\). Typical pins admit a simultaneous completion of energy \(O(R^4)\) and satisfying (52) by (4) as in §8.2. Thus the linear minimizer H has estimates (10) by PC §2, without temporal boundary reflection. Equations (35) and (37) hold by (53), with the seam term absent. The extra log Jacobian for \(\Phi\) costs \(O_L(R^3/t)\|u\|_1\) in the first derivative and \(O_L(R/t)\|u\|_1\|v\|_1\) in the second. Apply the signed reflected averages of §12.1, using spatial reflection in the whole unconditioned ring and then comparing both readings in this full cube. At a central spatial face f we get
\[
                         |H_f|\le C_F r^{-2}R^\sigma              \tag{54}
\]
on typical pins. The pins selecting the boundary frames are never imposed in the conditional iid step of the reflection argument.

### 14.3. Separating three coordinates of the true law

Let \(E_f\) evaluate the curl at f. On the linear curl space its adjoint is the projection of the unit face test in each color. Thus \(E_f E_f^*=\tau^2 I_3\), where \(1/6\le\tau^2\le1\). For the lower bound take the variation of a single incident interior edge, whose curl has squared norm six and coefficient one at f. It is an allowed curl by §14.2. Put \(B=E_f^*/\tau^2\). In particular each column of B has first norm \(O_L(1)\) by (34), and uses only its own color. Write
\[
      y=(dA)_f,\qquad Z=Z_\perp+B(y-H_f),\qquad E_f Z_\perp=0 .
\]
The two summands in Z are orthogonal. At fixed pins, for a given \(Z_\perp\) the density in y in the chart is proportional to
\[
       \exp\big(-|y-H_f|^2/(2\tau^2)-\mathcal R(y)\big),          \tag{55}
\]
where the tilt includes all the Jacobian terms of §14.1. Its dependence on \(Z_\perp\) is implicit. The affine coordinate change has constant determinant, so this disintegration requires no lower bound on the marginal density of \(Z_\perp\).

Fix a large \(D_F\), and set \(a=D_F\sqrt L\). Keep those \(Z_\perp\) for which some completion satisfies (52) with the original high-confidence constants and \(|y|\le a/2\). This is a condition on \(Z_\perp\) alone. For sufficiently large \(D_F\) the discarded probability is \(O_F(t^{-F})\) under the actual conditional measure at typical pins. On a retained fiber **all** \(|y|\le 2a\) lie in the principal chart with bounds (52) allowing fixed additional logarithmic powers. Indeed changing y by \(3a\) costs \(O_L(1)\) on each of \(\Phi,A,dA\) by (34), (53) and the bound on each component of \(\dot\Phi\). In particular (37) holds on that whole ball with fixed logarithmic losses. We need no assertion about the relative mass in this ball on each individual fiber.

Let \(w=\sqrt t\log U_f\) in the distributed frame. On this ball, uniformly with a first derivative in y,
\[
 w=y+t^{-1/2}q(y)+O_L(R^3/t),\qquad
 |q|=O_L(R^2),\quad \|Dq\|=O_L(R),\quad
                           \partial_{y_c}q_c=0 .                  \tag{56}
\]
The quadratic term in the four incident link variables is exactly the sum of cross products in §12.2, evaluated at their affine expressions in y. This proves the last identity even with the other coordinates fixed. The map has derivative within \(o(1)\) of identity. It is injective on \(|y|\le 2a\) and its image contains \(|w|\le a\), by solving \(y=w-(w(y)-y)\) as a contraction there. On the latter ball the inverse and its volume element satisfy
\[
 y=w-t^{-1/2}q(w)+O_L(R^3/t),\qquad
              \log|\det(D_w y)|=O_L(R^3/t).
\]
The determinant bound uses \(\operatorname{Tr}Dq=0\) before bounding its square. The notation \(q(w)\) evaluates the polynomial from (56) at \(y=w\).

Restrict to the retained fibers and to this inverse image of \(|w|\le a\) in \(|y|\le 2a\). The discarded probability is still \(O_F(t^{-F})\) in total, since the original high-confidence event with \(|y|\le a/2\) is retained. In particular any other preimages outside this chart restriction can be discarded without a pointwise comparison of densities.

### 14.4. The radial comparison and the sum over boxes

On the retained part of a fiber, relative to a constant times the centered Gaussian in w with covariance \(\tau^2 I_3\), the log density is
\[
    \frac{w\cdot H_f}{\tau^2}
        -\big(\mathcal R(w)-\mathcal R(0)\big)
        +\frac{w\cdot q(w)}{\tau^2\sqrt t}
        +O_L\big(R^4/t+|H_f|R^2/\sqrt t\big).                     \tag{57}
\]
The tilt at w uses \(y=w\) in (55). Its change from the inverse correction is bounded by the first derivative in (37) times \(O_L(R^2/\sqrt t)\). All other errors follow from the Gaussian exponent and the determinant in §14.3.

Average the **density** over the eight independent coordinate signs of w. The first displayed term of (57) averages to zero, as does the third since \(q_c\) is independent of \(w_c\). The sign average of \(\mathcal R(w)-\mathcal R(0)\) costs \(O_L(R^3/t)\). To see this, set each coordinate to zero in turn after averaging its two signs, bounding the error by its squared length times the supremum of its pure second derivative in (37). Mixed color derivatives are not needed. The entire log correction in (57) is \(O_L(|H_f|+R^2/\sqrt t)=o(1)\). Thus the error from expanding the exponential to first order is \(O_L(|H_f|^2+R^4/t)\). The sign-averaged density on the ball is consequently within relative error
\[
          O_L(r^{-4}R^{2\sigma}+R^4/t)=o(t^{-\gamma/2})             \tag{58}
\]
of a constant times the centered Gaussian density, by §12's strict inequalities. Normalize separately on each retained fiber. The constant cancels and the same order of relative error holds. Pushing to radius preserves it, and the common reference radial law is independent of the fiber and the pins. Mixing over fibers therefore preserves the bound with no cost for their weights.

A relative error \(\delta<1/2\) costs \(O(\delta^2)\) in squared Hellinger distance by squaring the difference of square roots. Removing the radius truncation from the Gaussian costs \(O_F(t^{-F})\) by enlarging \(D_F\). Restoring the discarded part of the true measure costs at most its probability in squared distance. Use the triangle inequality for the distance before squaring. For raw plaquette holonomy, conjugation by the gauge at its interior base leaves the pins fixed. Therefore given its angle the actual law has the invariant angular distribution on that conjugacy class. Use the centered Gaussian pushed by \(w\mapsto\exp(w/\sqrt t)\) as reference. It has the same angular rule, so comparison of the radii suffices, including by data processing outside the retained ball. We conclude for this reference \(\nu_f\) that
\[
      E_{\rm pins}\,\mathfrak h^2(P_{U_f\mid{\rm pins}},\nu_f)
                           \le C_\gamma t^{-\gamma}.               \tag{59}
\]
Here the bounded distance pays the exceptional pins. The argument compares the actual local distribution against a reference determined by the finite cube, without changing the distribution of any pins.

Given the shared exterior of all the separated cubes, the interiors are independent. Each local conditional measure uses only its own boundary, so (59) holds after averaging those pins with their true marginals. By multiplication of conditional affinities and \(1-\prod(1-d_j)\le\sum d_j\) for \(0\le d_j\le1\), the joint squared distance to the product of the references times the true exterior law is at most \(C_\gamma J t^{-\gamma}\). Project to \(W,Y\), then to W alone. The triangle inequality through the common reference proves (51) with at most a factor four. No simultaneous good-pin event on exponentially many boxes is needed.

## 15. A relative entropy bound at full coupling

The column argument also works with the distributed gauge, with the changes given here. It extends (51) to every fixed \(0<\gamma<4/3\), choosing the radius by (41). The PI proposed charging the exceptional probabilities in relative entropy by the single-link density bound. In fact, for the original list W of J plaquette holonomies and exterior \(\mathcal E\) in (51),
\[
 \boxed{\displaystyle
 D\left(P_{W,\mathcal E}\,\middle\|\,
            \left(\bigotimes_f\nu_f\right)\otimes P_{\mathcal E}\right)
                            \le C_\gamma J t^{-\gamma}.}            \tag{60}
\]
The same holds after any joint measurable processing of W, with the corresponding image reference. In particular \(I(W;Y\mid Z)\le C_\gamma J t^{-\gamma}\) whenever Y and Z are both readings of the exterior. Conditioning here is in the averaged information sense.

### 15.1. Transports in the full box

Apply §13.1 with the gauge of §14.1 to a larger fully pinned cube of radius \(32R\), concentric with the prescribed smaller cube. For this step (52) and (53) in the larger box suffice. In (35) the extra first derivative \(O_L(R^3/t)\|u\|_1\) for the column Jacobian is smaller. No small-seam term is required. With \(\alpha<1/6\), the \(\sqrt R\) reflected stencil still costs \(O_L(R^3/\sqrt t)=o(1)\) in the normalized moment estimate. All orientations again admit a spatial normal. We obtain (42) and (43) on the entire smaller cube, at polynomially high confidence. Other prescribed cubes need not be pinned in this argument. For each marginal test use its own unconditional comparison and only then condition on its smaller pins.

Here are geometric details for passing to the smaller frame. Write \(B_1=R^{1/2+\epsilon}\), \(B_2=R^{1+\epsilon}\), retaining fixed logarithmic factors in \(O_L\). In the smaller cube the following closed paths have scaled chord \(O_L(B_2)\) in any frame.
* Take a closed word of boundedly many axis runs of length \(O(R)\) each. Sort whole runs against one another and cancel backtracking. The number of rectangles is bounded and each lies within the cube. Thus (43) and the proof of (45) give \(O_L(R^{1+\epsilon}+R^4/\sqrt t)=O_L(B_2)\).
* When the filling has boundedly many rectangles each of area \(O(R)\), the same estimate gives \(O_L(B_1)\), since \(R^3/\sqrt t=o(1)\).

Use exactly the boundary construction in §14.1, with the scalar extensions of the three logarithm components **clamped to their boundary ranges**. This prescription uses only the pins. At the top, on the sides, and in the auxiliary bottom axial frame all horizontal links have scaled chord \(O_L(B_1)\) by the thin rectangles. Consequently neighboring bottom boundary rotations have discrepancy \(O_L(B_1/\sqrt t)\). In addition each rotation, after normalizing at the common root corner, has distance \(O_L(B_2/\sqrt t)\) from identity. Indeed it compares two paths from the same corner to the boundary site. One is the auxiliary bottom tree path. The other goes up a side column, along the top tree and down a side column. Together they form a closed word with boundedly many runs. Thus the clamped extensions have scaled size \(O_L(B_2)\) and scaled spatial Lipschitz constant \(O_L(B_1)\). These estimates use the actual maximum boundary Lipschitz ratio for the extension, or a fixed multiple of it. This choice still satisfies the earlier crude estimates.

Before spreading the product, each horizontal segment above the bottom can be closed via two vertical paths to the top and the top tree. It has scaled chord \(O_L(B_2)\), or \(O_L(B_1)\) for a single edge by the thin fillings. On the bottom use its auxiliary tree, then the endpoint corrections just estimated. The column product \(q_x\), before the bottom correction, closes via the auxiliary bottom tree, the side column of the root corner and the top tree. Hence \(\|\Phi\|_\infty=O_L(B_2)\) after that correction too. The lowest temporal faces give \(O_L(B_1/\sqrt t)\) differences of neighboring \(q_x\). Spreading via their powers preserves both the bound on single horizontal edges and that on general segments. Vertical segments have scaled chord \(O_L(B_2)\) by the bound on \(\Phi\). In particular
\[
         \|A\|_\infty=O_L(B_1),\qquad
         \sqrt t\, |1-U_{\rm segment}|=O_L(B_2) .                  \tag{61}
\]

The relative rotation of the smaller and larger frames along a time column now varies. However its difference from its initial value is \(O_L(R^2/\sqrt t)\) by the products of the two sets of vertical links in the crude (52). Comparing scaled imaginary plaquettes as in §13.2 and then using (52) for linearization costs \(O_L(R^3/\sqrt t)=o(1)\) over the column. This proves the last line of (46) with logarithmic factors. For a spatial edge the increment between two heights is the intervening sum of temporal curls plus the corresponding fraction of its endpoint difference minus the full temporal sum times that fraction. Since \((l/N)B_1=O(\sqrt l R^\epsilon)\), (44) follows with logarithmic losses. A vertical edge component is constant along its column. These conclusions, (61), the bound on \(\Phi\), and the column sum estimates all concern the smaller coordinates alone. They can be imposed by the same cutoff and conditioning procedure as (46).

### 15.2. The three-coordinate density on the improved range

For a horizontal variation the additional term in the partial-sum formula of §14.2 is a linear weight \(j/N\) times the full sum of temporal curls. In (48) inserting this weight or its translate costs at most a constant by summation by parts, since all partial sums are controlled. For a vertical variation, which is constant down the column, use (48) and
\(\sum_x|\dot\Phi(x)|/N\le\|u\|_1\).
These estimates cover every differentiated edge of the cubic term. The remaining estimates in §13.3 use only (53) and the maximum field bound in (61), with the already smaller Jacobian terms for \(\Phi\). Thus (47) and (49) hold in the full box.

The final reflected stencil and transport in §13.4 give (54) with the choices (41). In §14.3 the ball of y values used for inversion must satisfy the improved derivative budgets. Varying y by \(O(\sqrt L)\) changes \(\Phi,A\) by \(O_L(1)\) in maximum norm and \(dA\) by \(O_L(1)\) in **first** norm, by (34) and (53). This preserves the needed bounds on maximum fields, every partial face sum and the edge increments, with logarithmic losses. Neither the transport conditions nor a change of the good-pin set is needed for inversion. In (56), \(q=O_L(B_1^2)\), \(Dq=O_L(B_1)\) and the remainders for the map and its inverse are \(O_L(B_1^3/t)\) including the log determinant by the same trace cancellation. Hence (57)–(58) now give relative error
\[
              O_L\big(r^{-4}R^{2\sigma}+R^{2+4\epsilon}/t\big)
                               =o(t^{-\gamma/2}).                 \tag{62}
\]
Indeed the same-color Hessian costs \(O_L(R^{2+2\epsilon}/t)\), and both the tilt derivative and the nonlinear displacement are \(O_L(R^{1+2\epsilon}/\sqrt t)\). The strict inequalities (41) pay all the logarithmic factors.

### 15.3. Exceptional probability and information

The relative entropy of the retained radial law against the truncated Gaussian radial reference is \(O(t^{-\gamma})\). In fact \(u\log u-(u-1)\le (u-1)^2\) for \(u>0\), so (62) suffices. Extending the reference to the full Gaussian adds just the negative log retained Gaussian mass. We can then push to the angle of \(\exp(w/\sqrt t)\), with no increase in entropy.

At any pins the true plaquette density against probability Haar is bounded by \(e^{12t}\). Condition on all links except one incident free link. Its six plaquettes give log-weight oscillation at most \(12t\), and the holonomy map of that link preserves Haar. The reference \(\nu_f\) has density at least \(e^{-Ct}\) by the principal branch, using \(1/6\le\tau^2\le1\) and the exponential-map volume factor at most one in Lie coordinates. These two bounds pass to angles. A discarded part of conditional mass \(\delta>0\), normalized separately, therefore has angle density relative to the reference at most \(e^{Ct}/\delta\). By convexity its charge is at most \(\delta(Ct+\log(1/\delta))\). This is negligible at typical pins by taking the confidence exponent large enough. At exceptional pins use the whole \(Ct\) estimate times their small probability. By invariance at the free base the true angular lifting to the raw matrix agrees with the reference, so these are also bounds for the raw one-face relative entropy. The retained and discarded measures need only be compared on angles before this lifting of the full law.

Conditional independence gives (60) by the chain rule. Dropping exterior data cannot increase relative entropy. Splitting off the marginal term \(D(P_W\|\bigotimes_f\nu_f)\) leaves the mutual information with the exterior, which dominates \(I(W;Y\mid Z)\) by the information chain rule. This also recovers (51) on the improved range.

## 16. Keeping a whole connected spatial patch

For a single radial test §14.4 used all eight signs. With several loops based at one vertex, simultaneously reversing all three colors need not be a symmetry. There is a correction of order \(1/\sqrt t\) in the joint log density that is worth retaining. It depends only on the chosen patch and the geometry of the surrounding box. Keeping it extends the information bound to all the spatial links of a patch, including their relative color information.

More precisely, for each \(0<\gamma<4/3\) there is \(\kappa>0\) such that in (60) we can use one connected spatial graph with at most \(t^\kappa\) edges per box, containing the central site at the central time. W records **all original link matrices** of these graphs. The reference for each graph is specified below. Its distance to other references is immaterial to the information bound. The same separation of the containing boxes is required. In particular this includes solid spatial cubes of side \(c t^{\kappa/3}\) with all internal edges. This statement concerns individual patches and separated families. It has no assertion for a dense covering with a shared exterior.

### 16.1. Linear coordinates and the inverse map

Work in the smaller full cube of §15. Let \(p\ge1\) bound the number of edges of the chosen graph. Take a spanning tree rooted at the central site. Each non-tree edge gives the loop from the root to its tail on the tree, through that edge, and back along the tree. A tree alone has exactly product Haar law by free site rotations, so assume there is at least one loop. Each word has length at most \(2p+1\), has a filling by at most \(C p^2\) plaquettes and stays in the central region, as do the filling faces. Take p small enough compared with R as specified below.

Let E on the linear curl subspace record all these oriented circulation sums via the fillings. The resulting matrix \(G=EE^*\) acts identically and separately in each color. In the quadratic form sense,
\[
                   c I\preceq G\preceq C p^5 I .
\]
For the lower bound prescribe any circulation vector by varying only the private non-tree edges with those coefficients. The curl costs at most a constant times the Euclidean norm by bounded incidence, and belongs to the allowed curl space by §14.2. Pairing this right inverse against \(E^*\) proves the bound. The upper bound uses the first norms \(C p^2\) of the individual filling tests. The lift \(B=E^*G^{-1}\) satisfies
\[
        \|Bv\|_1\le O_L(p^3)|v|,\qquad
        \|\mathcal B v\|_\infty\le O_L(p^3)|v|,\qquad
        \|\mathcal B v\|_1\le O_L(R p^3)|v|,                       \tag{63}
\]
where \(\mathcal B v\) is the distributed link variation with curl \(Bv\). Use (34), Cauchy over the tests and (53). The column variable \(\dot\Phi\) has the same maximum and first-norm bounds. These maps are independent of all exterior values.

Use \(y=E(dA),\ h=E H\), with the identical filling convention on the affine field. We have \(|h|\le O_L(p^3)h_0\) by the final reflected estimate and a polynomial union, \(h_0=r^{-2}R^\sigma\). Decompose \(Z=Z_\perp+B(y-h)\) as in §14.3. The Gaussian exponent is now \(-\tfrac12(y-h)^*G^{-1}(y-h)\). Take \(a=C_F p^3 L\). The Gaussian outside \(|w|\le a\) costs an arbitrarily small inverse power by a union over at most \(3p\) coordinates of variance at most \(C p^4\). The original typical completions have \(|y|\le a/2\) by filling. Use the retained fibers and restriction of §14.3 with these values. During inversion (63) permits \(O_L(p^6)\) changes in each field value and in the first norm of the curl. Impose \(p^6\le R^\epsilon\), so the derivative estimates of §15.2 still hold with logarithmic losses. In particular a partial column sum changes by at most \(O_L(R^\epsilon)\). Here and below the first and second derivative bounds with respect to y include respectively \(O_L(p^3)\) and \(O_L(p^6)\) from (63).

Write \(w\) for the vector of true scaled logarithms of the rooted loops in the distributed frame. As in (56), on \(|y|\le2a\),
\[
 w=y+t^{-1/2}q(y)+e(y),\qquad
 q_{i,c}\text{ is independent of all }y_{j,c}.
\]
The quadratic polynomial q comes from the ordered cross products, now with link fields \(A(0)+\mathcal B y\). With \(B_1=R^{1/2+\epsilon}\), conservative bounds are
\[
 \begin{split}
 |q|&\le O_L(p^3 B_1^2),\quad
 \|Dq\|\le O_L(p^6 B_1),\quad \|D^2 q\|\le O_L(p^9),\\
 |e|+\|De\|&\le O_L(p^8 B_1^3/t).
 \end{split}                                                       \tag{64}
\]
Indeed a degree-j product is bounded by the j-th power of \(C p B_1\) with logarithmic factors, times \(t^{(1-j)/2}\) in the scaled logarithm. This follows by summing the exponential series for the word and expanding the logarithm near one. For a derivative replace one link field by (63), sum the choices and allow \(\sqrt p\) for the output list. Higher degrees sum geometrically for the small growth of p below. Thus on \(|w|\le a\) the inverse exists on the selected ball and satisfies
\[
 \left|y-w+t^{-1/2}q(w)\right|\le O_L(p^{10}B_1^3/t),\qquad
 \left|\log|\det D_w y|\right|\le O_L(p^{14}B_1^3/t).
\]
For the inverse substitute back once and use (64). For the determinant use \(\operatorname{Tr}Dq=0\) and bound the remaining trace by the dimension times the operator-norm error plus the squared first-order perturbation times the dimension.

### 16.2. A deterministic cubic term

Let \(\mathcal D\) be the four diagonal sign changes of three colors with determinant one, applied simultaneously to all words. These rotations are induced by quaternion conjugation. Write \([f](w)=|\mathcal D|^{-1}\sum_{D\in\mathcal D} f(Dw)\). The centered Gaussian with covariance G and the ball are invariant. Write \(\mathcal T_3(A)\) for the cubic energy coefficient before division by \(\sqrt t\) in §12.1. Let \(q^{[2]}(w)\) be the homogeneous quadratic part of q, obtained by using just \(\mathcal B w\) in the cross products. Set
\[
   P_3(w)=\big[\,w^*G^{-1}q^{[2]}(w)-\mathcal T_3(\mathcal B w)\,\big](w),   \tag{65}
\]
where the brackets mean averaging the polynomial as a function of its argument. In particular neither the pins nor \(Z_\perp\) enter \(P_3\).

To check the comparison write \(D_0=h_0^2+B_1^4/t\). The log density relative to a fiber-dependent constant times the centered Gaussian is
\[
 w^*G^{-1}h -(\mathcal R(w)-\mathcal R(0))
             +t^{-1/2}w^*G^{-1}q(w)+O_L(p^{20}D_0).              \tag{66}
\]
Indeed the inverse remainder in the Gaussian costs \(O_L(p^{13}B_1^3/t)\), the quadratic displacement term costs \(O_L(p^6 B_1^4/t)\), and the mixed term with h is paid by \(2h_0 B_1^2/\sqrt t\le D_0\). Use (47), (63) and the displacement bound for the change in the tilt. The Jacobian fits by (64). The displayed nonconstant terms are \(O_L(p^6)(h_0+B_1^2/\sqrt t)\) in absolute value, by the first derivative estimate for the tilt.

The linear term averages to zero. For the last displayed term, the part of q of degree zero gives a linear term, and the part of degree one pairs two different colors since \(G^{-1}\) is color diagonal and \(q_{i,c}\) excludes every variable of color c. Both vanish on averaging. For the tilt expand at zero through the quadratic terms in w, retaining the homogeneous cubic from the energy exactly. Linear and mixed-color quadratic terms vanish on averaging. Each same-color quadratic term is bounded by (49) and (63), giving \(O_L(p^{12}R^{2+2\epsilon}/t)\) in total by grouping the three entire color vectors. To justify the Taylor error after retaining the cubic, the third derivative of the energy with its quadratic and cubic removed is bounded in each face by \(O_L(B_1/t)\) in link coordinates. Three variations \(\mathcal B w\) then cost \(O_L(p^{18} R B_1/t)\) after summing one first norm and two maximum norms. The third derivatives of the log Haar terms cost at most \(O_L(p^{18}R/t^{3/2})\) by (63), also for the column coordinates. Both fit \(O_L(p^{20}D_0)\). These estimates separate the deterministic part of degree three even when the unknown part of the field has no sign symmetry.

Choose \(\kappa>0\) so small that
\[
 100\kappa<\min\{\alpha\epsilon,
             \alpha(4\rho-2\sigma)-\gamma/2,
                  1-\alpha(2+4\epsilon)-\gamma/2\}.                \tag{67}
\]
The minimum is positive by (41). For \(p\le t^\kappa\) all the smallness conditions above hold. Exponentiating (66) and averaging the density therefore gives
\[
           1+t^{-1/2}P_3(w)+O_L(p^{20}D_0)
\]
up to its constant, with error \(o(t^{-\gamma/2})\). Indeed the square of the displayed terms of (66) fits the error. Also \(t^{-1/2}|P_3(w)|=o(1)\) uniformly on the ball, either by this expansion or by (63) in (65). The same comparison holds with \(\exp(P_3(w)/\sqrt t)\) as reference since the squared averaged correction fits the error.

### 16.3. Returning to all link variables

Take as reference the centered G Gaussian restricted to \(|w|\le a\), weighted by \(\exp(P_3(w)/\sqrt t)\) and normalized. Push it to the rooted loop matrices by exponentiation with scale \(1/\sqrt t\). Set tree links to identity and the remaining links to the loop matrices in the chosen orientations. Apply independent Haar site rotations to every vertex of the patch. Finally mix this law with independent product Haar of weight \(e^{-t}\). These choices are independent of the pins. The last mixture only costs \(-\log(1-e^{-t})\) in a forward relative entropy estimate on the retained part.

Indeed every patch assignment is related to its tree-fixed representative by site rotations. Averaging over independent Haar site rotations first or last gives the same law, including after the four simultaneous color rotations. At fixed pins the original patch marginal is invariant under all of these site transformations because the vertices lie in the interior. Consequently one may take the restricted and discarded measures in the distributed coordinates, apply these averages separately, and recover the original law when they are recombined. For the retained part (66) and normalization give the uniform relative comparison on each fiber with the common corrected Gaussian. The relative entropy bound survives mixing over fibers and applying the common map back to link matrices.

At arbitrary pins the original graph marginal has density at most \(e^{12pt}\) against product Haar, by conditioning on the complement of its edges and counting incident faces. The mixed reference has density at least \(e^{-t}\). Thus the discarded part and bad pins have negligible cost by the same argument as in §15.3, increasing the confidence exponent if needed. This proves (60) for the connected graphs. In particular, the estimate need not discard the relative orientation of two loop matrices at a common vertex.

## 17. A constraint on thermally visible states

One can use connected **spacetime** graphs in §16, under the same size and location restrictions. Every face has a spatial direction for the reflection of §5.1, and (42) and the final reflected estimate apply throughout the central part, including to a time index. A connected graph within \(t^\kappa\) steps of the center uses fillings in this region. The distributed coordinates include vertical as well as spatial edges, and the test variation on each private edge still gives an allowed curl by §14.2. The map \(\mathcal B\) preserves individual colors also on vertical links. All transformations lifting the graph to raw matrices are interior site rotations. Thus no other change is needed.

Let \(\varphi_i\) be orthonormal transfer eigenvectors for the nonzero spectrum on raw Haar space, with probabilities \(p_i=\lambda_i(T)^m/Z_m\). Fix \(0<\gamma<4/3\). On a spatial slice take J separated patches as in §16. Include all the incident spatial plaquettes and the temporal plaquettes leading out of the slice in each graph budget, and take the same distant, time-translated patches at the opposite cut. For a bounded complex function f of the original patches, \(|f|\le1\), and fixed right translations \(g_e=\exp\theta_e\) supported on these patches, set
\[
       (B\psi)(x)= f(x)\psi(xg),\qquad
       t\sum_e|\theta_e|^2\le C_*,\qquad
       b=\operatorname{Tr}(T^m B)/Z_m .
\]
Then, with \(\kappa>0\) sufficiently small depending on \(\gamma\),
\[
 \boxed{\displaystyle
       \sum_{i,j}\sqrt{p_i p_j}\,
        \left|\langle\varphi_i,B\varphi_j\rangle-b\,\delta_{ij}\right|^2
                            \le C_{\gamma,C_*} J t^{-\gamma}.}     \tag{68}
\]
This includes pure multipliers, joint functions of multiple patches, and translations at the fluctuation scale. The translations need not preserve the physical subspace. The sum tests their matrix elements between physical states.

### 17.1. A single insertion

In the full ordinary m-ring, denote by \(S(a)\) the part of the action consisting of the outgoing magnetic half on the selected slice and the outgoing temporal plaquettes, with the selected spatial links replaced there by \(x\exp(a\theta)\). Keep the temporal variables themselves unchanged. Replacing one transfer T by \(BT\) multiplies the path density by
\[
                   F_B=f(x)\exp(S(0)-S(1)).
\]
In particular \(E F_B=b\). This is an identity under the original ordinary probability, before integrating out temporal rungs. Only faces incident to a changed edge enter the difference.

The moments of this insertion are bounded independently of the number of translations. Each second derivative of a face along the interpolation is bounded by a constant times t times the sum of the squared speeds of its spatial links, by the quaternion product rule. Bounded incidence gives \(\sup_a|S''(a)|\le C C_*\). For each real \(l\ge1\) Taylor expansion therefore gives
\[
 l(S(0)-S(1))\le S(0)-S(l)+C C_* l^2 .
\]
The expectation of \(\exp(S(0)-S(l))\) is \(\operatorname{Tr}(T^m U_l)/Z_m\) with \(U_l\psi(x)=\psi(x\exp(l\theta))\). This is nonnegative by the integral and at most one by unitarity and positivity of \(T^m\). Hence
\[
                         E |F_B|^l\le \exp(C C_*l^2).              \tag{69}
\]
The adjoint has multiplier \(\overline{f(xg^{-1})}\) and the inverse translation, so the same estimate holds.

### 17.2. Opposite insertions

Use (60) with \(\gamma<\gamma'<4/3\) to set the box size and graph budget. Let \(\mathcal E\) contain the exterior and boundaries of both groups of cubes. The two interiors are conditionally independent. Each group individually satisfies (60) at exponent \(\gamma'\) with this shared exterior, since one can drop observations outside that group's own cubes. For a complex reading F on one group bounded by D, the conditional mean has variance at most
\[
                      C D^2 J t^{-\gamma'} .
\]
Indeed center it at the mean under the common graph reference. Its absolute difference from that mean is at most twice D times conditional total variation. Square and use \(2\,{\rm TV}^2\le D_{\rm KL}\), which follows by reducing to the event where the first density exceeds the second and using the binary entropy inequality. Then integrate (60).

Take \(D=t^{(\gamma'-\gamma)/2}\). Truncating the modulus of \(F_B\) at D changes it in \(L^2\) by an arbitrarily small inverse power, using a sufficiently high fixed moment in (69). Conditional expectation is an \(L^2\) contraction. The same variance estimate with right side \(C J t^{-\gamma}\) therefore holds for the full insertion and for the opposite adjoint insertion. By conditional independence and Cauchy their centered product in expectation is bounded in magnitude by this same quantity. On the other hand it equals
\[
      Z_m^{-1}\operatorname{Tr}
                  \big((B-bI)T^{m/2}(B-bI)^*T^{m/2}\big),
\]
which is exactly the nonnegative sum in (68).

For example, let \(P_d\) project onto the states of probability at least \(d>0\). Then
\[
                 \|P_d(B-bI)P_d\|_{\rm HS}
                       \le C_{\gamma,C_*}\sqrt{J t^{-\gamma}/d}.
\]
The constants are uniform in B in the stated class. This also controls coherent superpositions within that spectral subspace. It allows many small-probability states, and even a second state of fixed probability may agree with the first on all the tested local observations. Thus the estimate supplies a constraint on possible failures of the thermal threshold. It does not bound their total thermal mass.

### 17.3. Two variants of the insertion

First, the translations in (68) may be rotations depending on other, unchanged coordinates in the same patches. Require the rowwise speed bound \(t\sum|\theta_e|^2\le C_*\) and that the changes at every real a preserve Haar, with inverse obtained by negating a. In particular one can conjugate each right translation by a product of unchanged tree links. The same proof holds, since the second derivative is taken in a at a fixed record, and the trace argument only needs unitarity. The new links used to choose the rotations count in the graph budget.

We will also use one fixed patch and \(C_*=\xi\log t\) with sufficiently small fixed \(\xi>0\). For example use (60) with exponent one and truncate the path reading at \(t^{1/8}\). The bounded part has conditional mean variance \(O(t^{-3/4})\). By (69) the mean squared truncation error is at most
\[
                t^{-1} \exp(100 C \xi\log t)\le t^{-3/4}
\]
using the tenth moment, for small enough \(\xi\). Thus the left side of (68) is \(O(t^{-3/4})\) in this case. All these estimates are uniform in the multiplier.

Second, the PI suggested extracting fixed derivatives including the link Casimir. With fixed translations, \(f=1\) and fixed \(C_*\), every fixed positive-order derivative of the insertion at zero satisfies the conditional variance bound of §17.2 on the original range. Indeed \(S'(0)\) has fixed exponential moments in both signs by comparing it with \(S(\pm1)-S(0)\) and using the second derivative bound and (69). For each \(l\ge2\), \(|S^{(l)}(0)|\le C_l t\sum_e|\theta_e|^l\) by bounded incidence, which is bounded for fixed \(C_*\). Differentiating the exponential at zero gives polynomials in these quantities with all fixed moments bounded. The corresponding operator is the l-th derivative of \(U_a\) at zero, with the opposite insertion using the derivative of \(U_{-a}\). At fixed finite box the kernels of positive integer powers of T are smooth by the compact Wilson integral. One can thus differentiate the two insertions on separate outgoing kernels and use the same trace identity. For the nonnegative spectral sum, sandwich the differentiated operator between \(T^{m/4}\) on both sides and take the squared Hilbert–Schmidt norm. This is legitimate because a full step adjacent to each derivative is smoothing and \(m/4\ge1\). The nonzero eigenvectors are smooth, and the sandwich vanishes on the nullspace. Taking the three right-invariant unit directions on one link at speed \(1/\sqrt t\), the negative sum of their second derivatives gives the positive link Casimir divided by t. Equation (68) follows for this operator by the triangle inequality in the weighted Hilbert–Schmidt norm. Its centering is its thermal expectation.

## 18. All bounded measurements on a fixed spatial patch

Let \(\rho=T^m/Z_m\), and let P be any fixed finite spatial patch contained in a cube of bounded side, independently of t. Permit translation of the cube. For fixed \(d>0\) there exists \(\eta>0\), depending on the cube, such that
\[
 \boxed{\displaystyle
 \sup_{\substack{\psi\in{\rm ran}\,P_d\\\|\psi\|=1}}
   \left\|\operatorname{Tr}_{P^c}
                  (|\psi\rangle\langle\psi|-\rho)\right\|_1
                         \le C_{P,d}\,t^{-\eta}.}                  \tag{70}
\]
The statement is vacuous if the subspace is zero. The partial trace is on raw link Hilbert spaces. In particular (70) includes local operators that are neither multipliers nor translations. We give the argument because a bound on translation matrix elements without further localization need not give a trace-norm bound in a growing effective dimension.

### 18.1. Interior gauges and prediction by the exterior

Enlarge P to all edges incident to the interior vertices of a fixed three-dimensional grid cube, with the original patch strictly interior. The extra links can be traced out at the end. Let z denote all remaining spatial links, including the tangential links of the boundary shell. Pick a forest with one edge for each interior vertex, connecting it towards the shell, each component rooted at one shell vertex. For example, decrement the first coordinate. Use site gauges only at the interior vertices to set the forest links to identity. They leave z fixed. The change of variables from the patch to forest links and remaining transformed links \(x=(x_1,\ldots,x_k)\) preserves product Haar by conditioning on the forest. The wave functions in question are independent of the forest variables in these coordinates, since positive-eigenvalue states are gauge invariant. Thus their patch reductions have a common unit rank-one factor in these variables. Work on x, with Haar measure, and take \(k\ge1\).

For each remaining link in the fixed frame, follow its tree connections to the two shell anchors. Close the path using only shell edges. The product along that shell return gives, after inversion, a template \(v_i(z)\) with
\[
       \Pr_\rho\left\{\max_i |x_i-v_i(z)|>L_0/\sqrt t\right\}
                            \le C_P e^{-c_P L_0^2}.                \tag{71}
\]
Here \(\Pr_\rho\) denotes the thermal diagonal law on the slice. Indeed the closed path has fixed length and contracts by boundedly many plaquettes in the cube. The chord of its holonomy is bounded by their chord sum, and (4) gives (71). The same bound divided by d holds for the diagonal of any \(\psi\) in (70), since \(d|\psi\rangle\langle\psi|\preceq\rho\).

Let K be the difference of the two x-reductions. Multiply the wave functions in a purification of each law by the indicator of the complementary good set in (71), without renormalizing. A thermal purification can use an extra eigenvector index with coefficient \(\sqrt{p_i}\). After tracing out z and that index, denote the resulting difference by \(K_0\). For vectors a,b of norm at most one the trace distance between their unnormalized rank-one operators is at most \(2\|a-b\|_2\), by expanding the difference. Consequently
\[
       \|K-K_0\|_1\le C_{P,d} e^{-c'_P L_0^2},\qquad
 K_0(x,y)=0\quad\text{if}\quad
               \max_i|x_i-y_i|>2L_0/\sqrt t .                     \tag{72}
\]
The kernel support follows since both factors must be close to the same template at the same z. This step needs no operator bound for multiplying a general kernel by a support indicator.

### 18.2. A local projection and a near-diagonal test

For a fixed spatial link e, with the three unit right derivatives and their squared norm summed,
\[
                    \sum_i p_i\|\nabla_e\varphi_i\|_2^2\le Ct .     \tag{73}
\]
One proof is to write the left side as the squared Hilbert–Schmidt norm of the endpoint derivative of \(T^{m/2}\), divided by \(Z_m\). Inside the integral for that half cylinder the derivative is a sum of boundedly many log-face derivatives. The square of each is at most \(C t^2 c_f\) because the imaginary part of a unit quaternion has squared length at most twice its price. Cauchy at fixed endpoints, followed by sewing to the other half, bounds the result by \(C t^2\sum_{f\sim e}E c_f=O(t)\) under (4). The same bound divided by d applies to the wave function \(\psi\), by Cauchy on its eigenvector coefficients. Variation of a remaining x coordinate at fixed tree links changes only the corresponding raw edge by isometric translations. Thus (73) applies to each residual variable in both purifications.

Let \(\Delta\in(0,1)\) and project by L onto constants on product cells of mesh \(a=\Delta/\sqrt t\) in the k variables. Use the eight radial cube-face charts of the three-sphere obtained by dividing by the signed coordinate of largest magnitude. Subdivide their parameter cubes into equal boxes of side comparable to a. Up to null boundaries this gives disjoint cells, with metric and Haar density uniformly comparable to Euclidean ones, and volumes comparable to \(a^{3k}\) on products. The cell Poincaré inequality has constant \(C_P a^2\) by the one-dimensional bound on intervals, the product variance inequality and comparison of densities. Applying it before the partial trace, as for (72), gives
\[
                           \|K-LKL\|_1\le C_{P,d}\Delta .          \tag{74}
\]

Take \(L_0=c_0'\sqrt{\log t}\) for a fixed sufficiently small \(c_0'>0\). Uniformly in \(g=(g_i)\) with \(\max|1-g_i|\le C_P L_0/\sqrt t\), we claim
\[
                \int |K(xg,x)|\,dx\le C_{P,d}t^{-3/8}.            \tag{75}
\]
Indeed right shifts of residual x at fixed tree coordinates are raw right shifts conjugated by endpoint tree rotations, which depend only on unchanged forest variables. The speed sum satisfies \(t\sum|\theta_e|^2\le C_P L_0^2\) by the angle-chord inequality. Choose \(c_0'\) small enough for §17.3. Multiplication by any function of x of modulus at most one is also a patch multiplier. Compressing the bound in §17.3 to \(P_d\) and taking its expectation in \(\psi\) bounds the absolute integral against any such multiplier by \(C_{P,d}t^{-3/8}\). This is (75) by duality. At fixed box the original kernels here have continuous representatives, or one can take this conclusion for Haar-almost every g by disintegration.

### 18.3. Summing cells

Call two cells neighbors if some pair of points satisfies the support condition of (72). The number per row or column is bounded by
\(D=C_P(1+L_0/\Delta)^{3k}\)
by the cell diameters, lower volume and ball volumes. The matrix of \(L K_0 L\) on normalized cell indicators vanishes outside the neighboring pairs. Its trace norm is at most the sum of absolute entries there.

For the contribution of \(L K L\), that sum is bounded by
\[
 \begin{split}
 C_P a^{-3k}
   \int_{\max_i|1-g_i|\le C_P L_0/\sqrt t}\int |K(xg,x)|\,dx\,dg
                    \ \le\ C_{P,d} D\, t^{-3/8}.
 \end{split}
\]
This uses the volume factors from the normalized indicators, product Haar invariance and (75). For the contribution of \(L(K_0-K)L\) use duality. A matrix of phases supported on the neighboring pairs has operator norm at most D by its absolute row and column sums. Hence the entry sum is at most \(D\|K-K_0\|_1\). From (72)–(74),
\[
             \|K\|_1\le C_{P,d}
        \left(\Delta+D(t^{-3/8}+e^{-c'_P L_0^2})\right).           \tag{76}
\]
Choose \(\Delta=t^{-\eta}\) with
\((3k+1)\eta<\min(3/8,c'_P(c_0')^2)\).
This absorbs the fixed logarithmic factors, proving (70). Unitary changes inside the patch and the rank-one forest factor do not change the norm.

In particular every self-adjoint contraction O of the fixed patch satisfies
\[
       \|P_d(O-\operatorname{Tr}(\rho O) I)P_d\|
                        \le C_{P,d}t^{-\eta}.
\]
This is a statement about superpositions of individually visible labels at full coupling. A large multiplicity below d escapes it, and it supplies no uniform separation of the vacuum from a state that only differs on growing sets.

## 19. An increasing side length for arbitrary local operators

Here is one quantitative growing-patch version of (70). There are absolute \(c,c'>0\) such that for an integer \(\ell\ge2\) satisfying
\[
                  \ell^6\log(2\ell)\le c\log t,                   \tag{77}
\]
the right side of (70) can be taken to be
\[
         C_d\exp\!\left(-\frac{c'\log t}{\ell^3\log(2\ell)}\right) \tag{78}
\]
for every patch contained in a spatial cube of side \(\ell\). Use fixed d. Constants here permit the fixed parameters of the return and of (60) at exponent one. The proof uses a tree at several scales and bounds a circulation variance by the length of its boundary. In particular it does not estimate the volume of a high-dimensional ball by a constant independent of its dimension.

### 19.1. A tree and a list of loops

Enlarge the cube by a constant factor so that it has \(n^3\) interior vertices, n a power of two with \(n\asymp\ell\), and contains the given patch strictly in the interior. Include a shell of boundary sites. As in §18 use all edges incident to the interior for the subsystem. Build one spanning tree of the interior, joining it by one edge from its lowest corner to one shell vertex immediately below it along the first axis. Inside each dyadic cube of vertices use a tree rooted at its coordinatewise lowest corner. Join the eight child trees by connecting each nonlowest child's root one step down in one of the coordinates in which that child occupies the upper half. The new endpoint belongs to the neighboring child with one fewer upper-half coordinate. The result is a tree by induction, and its paths to the root are coordinatewise nonincreasing. Complete it for the purpose of defining the templates by adding a tree of shell edges. On the shell decrement any allowed coordinate while staying on the shell, with a deterministic priority, until reaching the lowest corner. Such a decrement exists away from that corner. If a sole upper coordinate would be lost, first move another coordinate to its lower boundary. All paths to the corner are monotone.

Each remaining subsystem edge determines a loop by the completed tree. The correction to the corresponding x coordinate of §18 is just the shell path between the anchors. In particular for an internal edge the template is identity. The chord \(|x_i-v_i(z)|\) equals the distance of this loop from identity, independent of the basepoint and of frame. In the rooted word one can discard the common stem by conjugation when calculating that distance or the linear circulation.

Let \(b_i\) count the edges of the resulting reduced cycle. For internal edges with endpoints first in the same dyadic cube at side s, \(b_i\le C s\), since their tree paths meet by the time they reach its root. There are at most \(C n^3/s\) such grid edges by counting the child interfaces. At most \(C n^2\) edges meet the shell and they cost at most \(C n\) each. With \(B_\ell=\ell^3\log(2\ell)\) we obtain
\[
      k\le C\ell^3,\qquad \sum_{i=1}^k b_i\le C B_\ell .           \tag{79}
\]
In addition each cycle meets any grid ball of radius u in at most \(C(1+u)\) edges. Indeed it is composed of a bounded number of monotone paths plus a bounded number of single edges. On a monotone path the sum of the signed coordinates increases by one per step and has range at most \(C(1+u)\) within the ball.

### 19.2. The Gaussian variance sees the boundary

Apply §16 at exponent one to the graph consisting of the subsystem and the added shell tree. Its edge count is \(O(\ell^3)\), allowed by (67) and (77) for all sufficiently large t. It fits in the center of the full four-dimensional comparison box. The chosen completed tree gives its fundamental loops. In the centered Gaussian of §16 the covariance of one color of the i-th loop has diagonal entry at most \(C b_i\).

To prove this, let w be the face filling test of that loop. Its adjoint boundary \(d^*w\) is precisely the signed loop on the edges, with the common stem canceled. The filling is supported well inside the larger cube. By (34)'s torus construction and the multiplier identity there, the variance is
\[
           \langle w,\Pi w\rangle
             = C_{\rm copies}^{-1}
                     \langle \widetilde{d^*w},\Delta^{-1}
                                      \widetilde{d^*w}\rangle .     \tag{80}
\]
The tildes denote parity extension, \(C_{\rm copies}\) the fixed multiplicity of the extension, and the inverse scalar nearest-neighbor Laplacian is zero at frequency zero. The identity follows by taking the adjoint after extension, which intertwines differences with a common norm factor at each degree.

The scalar Green kernel on this torus is bounded by \(C(1+\mathrm{dist}(x,0))^{-2}\). Indeed the smooth annuli of §11.1 now give \(C u^2(1+u|x|)^{-6}\) before periodization, using \(O(u^{-2-j})\) for j-th multiplier derivatives. Periodization costs a fixed factor for \(u\gtrsim1/R\) in this bound with torus distance, and the final ball costs \(C/R^2\). Summing yields the assertion. The extended boundary consists of boundedly many reflected copies of the monotone pieces. At each edge the sum of Green kernel absolute values over this boundary is bounded by a constant, using the \(C(1+u)\) count on dyadic balls and summing the decaying geometric series. This proves (80)'s bound. It requires no regularity of the chosen filling and makes no estimate on the variance from the area alone.

### 19.3. Template exceptional mass

Set \(L_i^2=\lambda_0 b_i \log t/B_\ell\) for a sufficiently small fixed \(\lambda_0>0\). These are at least one at large t under (77), and \(\sum_i L_i^2\le C\lambda_0\log t\). By (80), the centered Gaussian probability that the norm of one three-color coordinate exceeds \(L_i\) is at most \(C e^{-c_1\lambda_0\log t/B_\ell}\). Conditioning on the ball used in §16 and weighting by the cubic costs a bounded factor, by (67) and the lower bound on the Gaussian mass in that ball. The Haar admixture costs \(e^{-t}\) in total. Since \(\sqrt t\,|1-\exp(w_i/\sqrt t)|\le|w_i|\), (60) and the total variation bound give, under the true diagonal law,
\[
 \Pr_\rho\{\exists i:\ |x_i-v_i(z)|>L_i/\sqrt t\}
             \le C k e^{-c_1\lambda_0\log t/B_\ell}+C t^{-1/2}.     \tag{81}
\]
The larger conditional cube in this comparison is used only for the diagonal law. The exterior z used for the template is still the spatial complement in §18, which includes the shell tree. In particular the rare event in (81) is a function of the graph whose law was compared in §16.

Use the same deletion in the two purifications as in (72), now with these individual widths. Writing \(Q=\log t/B_\ell\), we have
\[
             \|K-K_0\|_1\le C_d\sqrt{k+1}\,e^{-c_2 Q}
\]
with \(c_2>0\) depending on \(\lambda_0\). The kernel vanishes when some coordinate displacement exceeds \(2 L_i/\sqrt t\). The section estimate (75) holds uniformly for \(|1-g_i|\le C_2L_i/\sqrt t\) in each coordinate with any fixed geometric constant \(C_2\), on choosing \(\lambda_0\) sufficiently small first. Indeed the sum of squared speeds meets the logarithmic budget of §17.3 by (79). The patch including outgoing plaquettes has \(O(\ell^3)\) links and is allowed by (67). The constants of this version of (75) depend on d and the chosen geometric constant, independently of \(\ell\).

### 19.4. Two meshes

Use a coarse product partition of mesh \(L_i/\sqrt t\) in each coordinate, with the sphere charts of §18.2. Two coarse cells are neighbors if some pair of points in them meets the support condition of \(K_0\). There are at most \(C^k\) neighbors in each row and column by the volume comparison in each three-dimensional factor. Points from neighboring cells have coordinate distances at most \(C_2 L_i/\sqrt t\) with one absolute \(C_2\). Take the fine partition by subdividing each factor of each coarse cell to mesh comparable to \(\Delta/\sqrt t\), using \(\Delta=e^{-\eta_0 Q}\), for a sufficiently small constant \(\eta_0>0\). Denote by L the projection onto the fine cell indicators, as in §18. By the tensor product variance inequality applied to the individual normalized cell measures, the Poincaré constant on each product cell is at most \(C\Delta^2/t\) with a dimension-independent C. Thus (74) now costs \(C_d\sqrt{k}\Delta\) by (73).

Keep only the neighboring **coarse blocks** of a matrix in the fine projection. This linear operation has trace-norm bound \(C^k\), irrespective of the number of fine cells. In fact, in the orthogonal direct sum over coarse cells, the operator norm of a block matrix is bounded by the norm of the scalar matrix of its block norms. Each block has norm at most the original operator norm, and the absolute row and column counts give \(C^k\). Duality gives the same trace-norm bound. The operation fixes \(LK_0L\).

Apply this operation to LKL and sum absolute fine entries in the surviving blocks. The first bound in §18.3 now gives
\[
         C_d\, t^{-3/8} C^k \prod_i(L_i/\Delta)^3,
\]
since each fine cell has volume at least \((c\Delta/\sqrt t)^{3k}\) and the translation region has volume at most \(\prod_i(C L_i/\sqrt t)^3\). For the difference \(L(K-K_0)L\) use only the **coarse** trace-norm bound. Consequently
\[
 \|K\|_1\le C_d\left\{
 \sqrt{k}\,e^{-\eta_0 Q}
 +C^k\sqrt{k+1}\,e^{-c_2 Q}
 +t^{-3/8} C^k \prod_i (L_i/\Delta)^3\right\}.                     \tag{82}
\]
In the last term \(3k\log(1/\Delta)\le C\eta_0\log t\) by (79) and \(k\log\log t=o(\log t)\) by (77). Choose \(\eta_0\) small enough that the term is \(O(t^{-1/4})\). In the middle term \(k/Q\le C\ell^6\log(2\ell)/\log t\), so choose the constant of (77) sufficiently small after fixing the widths. The square-root factors are absorbed by decreasing the exponential rate. This proves (78). In particular the physical result now covers arbitrary bounded measurements on a spatial region growing slowly in lattice units. Its side divided by m still tends to zero.

## 20. A total square bound without the logarithmic loss

The PI suggested a simpler spatial forest and a bound on the **sum** of squared template errors. Combining it with the two meshes of §19.4 replaces (77)–(78) by
\[
 \boxed{\displaystyle
   \ell^6\le c\log t
   \quad\Longrightarrow\quad
   \sup_{\substack{\psi\in{\rm ran}\,P_d\\\|\psi\|=1}}
  \left\|\operatorname{Tr}_{P^c}
                  (|\psi\rangle\langle\psi|-\rho)\right\|_1
       \le C_d\exp\!\left(-c'\frac{\log t}{\ell^3}\right).}        \tag{83}
\]
Here \(c,c'>0\) are fixed, \(d>0\) is fixed, and P is an arbitrary patch contained in a spatial cube of side \(\ell\ge2\). No Gaussian estimate on templates or choice of common return path for the shell is needed for this version. The use of (60) in §17 for estimating the translations is unchanged.

### 20.1. The spatial filling

Use a spatial cube with sites \(\{0,\ldots,b\}^3\), \(b\asymp\ell\), containing P strictly in its interior. As before use all edges with an interior endpoint as the enlarged subsystem. Each interior vertex takes its predecessor in direction one as parent, with roots at first coordinate zero. There are \(k\asymp\ell^3\) residual links. Use x and z as in §18.1.

For a residual edge in direction two or three take the width-one rectangle down to first coordinate zero. Its long sides consist entirely of tree links or entirely of shell links, and its base is on the shell. This also works when one endpoint is on a side. In the fixed frame the rectangle thus gives a template depending only on z, with the chord error equal to the chord of the rectangle. For the residual edges in direction one, which run to first coordinate b, use the rectangle going to second coordinate zero, at the given third coordinate and extending from first coordinate zero to b. The side containing the tested edge consists otherwise of tree links. The other three sides lie on the shell, again giving a template.

The first family has area at most b, with at most b uses of a plaquette for each orientation. The second has area at most \(b^2\), with at most b uses at fixed third coordinate by varying the second coordinate. In particular each plaquette occurs \(O(b)\) times in all. By contracting each rectangle one face at a time and using Cauchy,
\[
              t\sum_i |x_i-v_i(z)|^2
                \le C b^3\sum_{f\ {\rm in\ cube}} t c_f .         \tag{84}
\]
The right side uses only \(O(b^3)\) spatial faces at a single time. For \(L_*^2=\lambda_*\log t\) with fixed small \(\lambda_*>0\), (4) gives
\[
    \Pr_\rho\!\left\{ t\sum_i|x_i-v_i(z)|^2>L_*^2\right\}
               \le\exp(C b^3-c_1 L_*^2/b^3).                     \tag{85}
\]
Thus the purification argument gives \(\|K-K_0\|_1\le C_d\exp(C b^3-c_2 L_*^2/b^3)\) and \(K_0(x,y)=0\) when the Euclidean product distance exceeds \(2L_*/\sqrt t\).

### 20.2. Keeping only nearby blocks

Take the coarse mesh per factor comparable to \(L_*/\sqrt{kt}\). Every coarse cell has product diameter at most \(C L_*/\sqrt t\). As before call coarse cells neighbors when some point pair meets the support condition. There are at most \(C^k\) neighbors per cell. Indeed they lie in a product-distance ball of radius \(C L_*/\sqrt t\). For small radii h the Haar volume of such a ball is at most \((C h/\sqrt{k})^{3k}\). One proof integrates
\(\exp(3k)\exp(-3k\sum_i |1-g_i|^2/h^2)\)
over product Haar and uses the one-factor radial integral. Divide by the coarse cell volume lower bound. The neighboring-block projection therefore has trace-norm bound \(C^k\), by §19.4.

Every pair in these neighboring cells corresponds to a translation with \(t\sum|\theta_i|^2\le C L_*^2\). Fix \(\lambda_*\) small enough for the \(t^{-3/8}\) estimate of §17.3. The conjugations by unchanged tree products preserve this speed exactly. Now \(Q_*=\log t/\ell^3\), and take a fine subdivision of mesh comparable to \(\Delta/\sqrt t\), with \(\Delta=e^{-\eta_0 Q_*}\). This is smaller than the coarse mesh for large t in the stated range. Using the estimate on the integral of the absolute kernel in (75) and even the crude product of k one-link ball volume bounds gives
\[
 \|K\|_1\le C_d\left(
       \sqrt{k}\,\Delta+\exp(C b^3-c_2 L_*^2/b^3)
                   +t^{-3/8}(C L_*/\Delta)^{3k}\right).           \tag{86}
\]
The middle term includes the loss \(C^k\) from keeping the nearby coarse blocks. The last term can be bounded by \(t^{-1/4}\) by choosing \(\eta_0\) small, since \(k Q_*\le C\log t\) and \(k\log\log t=o(\log t)\). In the middle term choose the small constant of (83) after fixing \(\lambda_*\), so \(C b^3\le c_2 L_*^2/(2b^3)\). Finally \(\log(k+1)=o(Q_*)\). This gives (83).

Only a lower bound d on the included thermal probabilities is needed. The norm in (83) does not count the states omitted by that cutoff. Even the largest side allowed here is \(O((\log t)^{1/6})\) lattice steps while the spatial period is \(2m\) with \(\log m\asymp t\).

### 20.3. Small weights and a reference system

The PI observed that the growing bound has explicit dependence on d. In fact for any unit vector \(\psi=\sum_i a_i\varphi_i\) in the nonzero spectral subspace put
\[
                          D_\psi=\left(\sum_i |a_i|^2/p_i\right)^{1/2}.
\]
When finite, this gives \(|\psi\rangle\langle\psi|\preceq D_\psi^2\rho\) by Cauchy. Thus the template deletion and the projection error cost at most \(D_\psi\) times the corresponding bounds for a thermal purification. For the translation step apply Cauchy directly to (68). The multiplier in the absolute matrix element bound is
\[
        \left(\sum_{i,j}\frac{|a_i|^2 |a_j|^2}{\sqrt{p_i p_j}}\right)^{1/2}
               =\sum_i |a_i|^2/\sqrt{p_i}\le D_\psi .
\]
This first holds for finite sums, then by normalized truncation for finite \(D_\psi\). Thus the right side of (83) for that vector can be taken to be \(C D_\psi e^{-c' Q_*}\), and \(C_d=C/\sqrt d\) suffices on \({\rm ran}\,P_d\). For example the trace-norm error still tends to zero for \(d=\exp(-c' Q_*)\).

There is also a version with an arbitrary reference system. On the subspace \({\rm ran}\,P_d\) the difference between the partial trace to P and the map sending an input A to \(\operatorname{Tr}(A)\rho_P\) has trace norm at most \(\delta=C d^{-1/2}e^{-c'Q_*}\) on every pure input, where \(\rho_P\) is the thermal reduction. By complex polarization the same difference applied to any \(|u\rangle\langle v|\) of unit vectors in this subspace has trace norm at most \(2\delta\). For a pure joint state with an arbitrary auxiliary system write its Schmidt weights as \(s_i\), summing to one. Applying the difference on the physical factor costs at most
\[
             2\delta\left(\sum_i\sqrt{s_i}\right)^2
                  \le 2\delta\,{\rm rank}(P_d)\le 2\delta/d .
\]
By convexity this compares the joint output to the product of the actual auxiliary marginal with \(\rho_P\) for every joint state supported on the indicated subspace. This gives small error for \(d=\exp(-c'Q_*/2)\), for instance. No lower bound on the total mass or dimension of that subspace is asserted.
