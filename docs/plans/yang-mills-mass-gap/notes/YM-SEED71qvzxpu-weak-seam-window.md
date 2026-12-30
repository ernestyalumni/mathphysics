# YM-SEED71qvzxpu. A larger passing interval for one weakened Wilson seam

## Result

Use probability Haar, unit quaternions, the ordinary SU(2) transfer \(T=M D_t M\) at \(t\ge1\) and magnetic half weight M of PS. Take even \(m\ge6\), spatial cube of side \(2m\), \(V=(2m)^3\), with \(c_0 t\le\log m\le C_0t\). Vary all \(k=3V\) electric couplings on **one** temporal seam from 0 to t, leaving every other coupling at t. Write
\[
   E_s=M D_s M,\quad Q_s=T^{(m-1)/2} E_s T^{(m-1)/2},\quad
   Z_j(s)=\operatorname{Tr}Q_s^j,\quad
   z(s)=\log(1+S(s))=\log(Z_1(s)/\|Q_s\|).
\]
Thus \(Z_j(s)\) is the ordinary periodic integral on j repeated length-m segments, each with one changed seam. At s zero the transfer has rank one. At \(s=t\) it is \(T^m\), the physical target.

For fixed \(0<\gamma<1/5\) and all sufficiently large t we obtain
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
