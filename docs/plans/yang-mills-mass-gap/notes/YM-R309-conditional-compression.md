# YM-R309 | Conditional compression of a one-slice ensemble

## Result

Use the equilibrium fundamental \(SU(2)\) Wilson ring with time period \(m\) even, spatial sides \(2m\), \(V=(2m)^3\), coupling \(t\), and unit round link metrics. Let \(X_j\) be the spatial field at time \(j\). For a finite label \(A\) with positive priors \(\pi_a\), let \(f_a\) be the smooth positive site-gauge-invariant densities of the full field \(U\) conditional on \(A=a\), relative to the Wilson probability \(\mu\). Require \(\sum_a\pi_a f_a=1\) pointwise. Use
\[
 \bar E=\sum_a\pi_a\int |d\sqrt{f_a}|^2d\mu,\qquad
 \Gamma(\theta)=\sup\{I(A:X_0)-\theta\bar E\}
\]
as in YM-R300 (4). All information is in nats. Write
\[
 R=\lfloor t^{1/12}\rfloor,\qquad h=\lfloor t^{1/48}\rfloor,\qquad
 N=R^3(h+1).
\]
For sufficiently large \(t\) and \(m\ge4R\), the proposed finite estimate is
\[
 \boxed{\displaystyle
 I(A:X_0)\le I(X_0:X_{-h},X_h)
       + C V\,t^{-1/16}\log t + C\,t^{-13/16}\bar E .}               \tag{1}
\]
Here \(1\le h\le R,\ 2h<m\), and the constants are independent of the label alphabet and its positive priors. The first term means the information between the central spatial field and the pair of cap fields. It is computed under the unmodified Wilson law. No optimizer, cap choices or other components of the label enter it. In particular, for \(\theta\ge C_0 t^{-13/16}\), with a sufficiently large absolute \(C_0\),
\[
 \boxed{\displaystyle
 \Gamma(\theta)\le I(X_0:X_{-h},X_h)+C V\,t^{-1/16}\log t
               \le 2\log S_h+C V\,t^{-1/16}\log t,}                  \tag{2}
\]
where \(T\) is the positive projected Wilson transfer, \(Z_j=\operatorname{Tr}T^j\) and \(S_j=Z_j/\|T\|^j\), all on the original spatial geometry at the same coupling.

Equations (1)–(2) are the core result. They use **no** small-cap or small-pressure premise. Section 7 separates two possible paper inputs. In particular, conditional on the spatial cost estimate YM-R165 (2), the right side of (2) is \(O(Vt^{-1/16}\log t)=o(V)\). There is a second route using the separator of YM-R186 with a weaker rate. Neither rate gives an absolute estimate for the profile in YM-R301.

## Labels

**conjectured**. Paper derivation for independent review. The geometry of conditioning on walls and caps is related to YM-R177, YM-R183 and YM-R186. The new use here is to charge the information of an arbitrary ensemble with the full Wilson energy. The transfer bookkeeping in Section 6 is included to specify exactly what is used from the perspective of YM-R296. The separate rate inputs in Section 7 remain subject to their own hypotheses and review. No simulation or formal replay.

## Evidence

### 1. Entropy tools and a link observed at full precision

Write \({\rm Ent}_\nu f=\int f\log(f/\int f\,d\nu)\,d\nu\). For any conditioning variable \(D\) determined by the field, the information left in the full field is
\[
 I(A:U\mid D)=
        \sum_a\pi_a\,\mathbb E_D{\rm Ent}_{\mu(\cdot\mid D)} f_a .    \tag{3}
\]
This follows by dividing each \(f_a\) by its conditional mean inside the logarithm. Thus a conditional log-Sobolev inequality for unnormalized functions can be integrated with the original priors. If only a list of coordinates \(B\) remains of interest, replace \(f_a\) by its conditional mean given \(D,B\) and the law by that of \(B\) given \(D\).

We recall the elementary estimates used on rectangles.

* Uniform probability on a product of real intervals of lengths at most \(l\) satisfies \({\rm Ent}\,g^2\le9l^2\int|\nabla g|^2\). In one dimension take \(g\ge0,\ \mathbb E g^2=1\), and \(a=l\sqrt{\mathbb E |g'|^2}\). The oscillation is at most \(a\) by Cauchy, and the range contains 1. At \(a\ge1\) use \(2\log(1+a)\le2a^2\). At \(a<1\) use \({\rm Ent}\,g^2\le\mathbb E(g^2-1)^2\le9a^2\). Entropy tensorizes over independent variables by the entropy chain rule and convexity of the entropy functional when averaging out other coordinates. This also tensorizes different factors with the largest constant. If a probability density relative to the given law has log oscillation at most \(B\), the constant increases by at most \(e^B\). Use the infimum over \(s>0\) of the integral of \(f\log(f/s)-f+s\) for the entropy, then compare the two energies in the reverse direction.
* On a rectangle with density proportional to \(e^{-F}\) and Euclidean Hessian \(F''\succeq\kappa I>0\), we use \({\rm Ent}\,g^2\le(2/\kappa)\int|\nabla g|^2\). For clarity, the Neumann heat proof on a smooth convex domain differentiates the entropy of \(p_s\) solving \(\partial_s p=\Delta p-\nabla F\cdot\nabla p\). Its negative derivative is \(J(s)=\int p_s|\nabla\log p_s|^2\). Writing \(w=\log p_s\), the derivative of \(J\) is the integral of \(-2p_s(\|\nabla^2 w\|_{\rm HS}^2+F''[\nabla w,\nabla w])\) plus the boundary integral of \(p_s\partial_n|\nabla w|^2\) in weighted surface measure. This follows from differentiating the equation for \(w\) and integrating by parts. The latter normal derivative is minus twice the outward second fundamental form on the tangential gradient, hence nonpositive. Thus \(J(s)\le e^{-2\kappa s}J(0)\). Integrate to equilibrium with \(p_0=g^2\). For positive smooth data one can start at positive time and then pass to zero by form continuity of the Neumann heat and the positive lower bound. To get the rectangle, exhaust it by smooth convex bodies \(\sum_i((x_i-c_i)/a_i)^{2n}\le1\), using its center \(c\) and half widths \(a_i\), and pass to the limit in the integrals.

Partition \(S^3\) by the sign and index of the largest absolute quaternion component, resolving ties by a fixed rule. Each chart is the signed permutation of
\[
             z\longmapsto (1,z)/\sqrt{1+|z|^2},\qquad z\in[-1,1]^3.
\]
The volume density is a constant times \((1+|z|^2)^{-2}\). The charts and inverse derivatives are uniformly bounded on their closed cubes and the interfaces have Haar measure zero. A mesh of coordinate width at most \(t^{-2}\) made by equal subdivisions uses \(O(\log t)\) nats per link. Further subdivisions at a fixed number of prescribed coordinate thresholds preserve this estimate.

Fix an original link \(e\), write \(U_{\ne e}\) for its complement and \(u_e\) for its value. Conditional on the complement its density against probability Haar is proportional to \(\exp(v\cdot u_e)\), \(|v|\le6t\), since the incident plaquettes use it linearly in quaternion coordinates. The density is at most \(C(1+t)^{3/2}\). Indeed a chord ball of radius \((1+|v|)^{-1/2}\) about a maximizer has mass at least \(c(1+|v|)^{-3/2}\), and the exponent drops there by at most \(1/2\). Hence, by comparison to Haar,
\[
                  I(u_e:U_{\ne e})\le C\log t .                    \tag{4}
\]
On a single chart mesh cell the conditional log density in Euclidean coordinates oscillates by \(O((1+t)t^{-2})\). The rectangle estimate gives log-Sobolev constant \(Ct^{-4}\) in the original link metric. First charging the cell label, then using (3) conditional on the complement and cell, gives
\[
 I(A:u_e\mid U_{\ne e})
 \le C\log t+Ct^{-4}\sum_a\pi_a\int|d_e\sqrt{f_a}|^2d\mu .             \tag{5}
\]
This controls the label even when it can distinguish arbitrarily fine variations **within** a wall mesh cell.

In particular, for any list \(W_0\) of links,
\[
                I(A:W_0)\le C |W_0|\log t+Ct^{-4}\bar E .            \tag{6}
\]
Reveal them in order. For each \(e\), \(I(A:u_e\mid\text{previous})\le I(A,U_{\ne e}:u_e)\), so (4)–(5) apply. Each derivative is paid at most once. For disjoint lists of field coordinates \(Y,W',D\) one has the different estimate
\[
                I(Y:W'\mid D)\le C |W'|\log t .                      \tag{7}
\]
Indeed every term \(I(Y:u_e\mid D,\text{previous})\) is bounded by \(I(U_{\ne e}:u_e)\). This last step uses the absence of a general label in that term.

### 2. The exact collar split

Use the closed time interval \([-h,h]\). Partition each spatial circle into intervals of lengths between \(R\) and \(2R\) by distributing the remainder among \(\lfloor2m/R\rfloor\) intervals. A spatial vertex on any grid plane is a wall vertex. Take as wall links the spatial links with both endpoints on walls and the time links at wall vertices. A column is a closed spatial cell times this time interval. Use disjoint lists as follows.

* \(\mathcal C=(X_{-h},X_h)\) consists of both full spatial caps.
* \(W_0\) contains the time-zero spatial wall links. \(W'\) contains all remaining wall links of the collar except those already in \(\mathcal C,W_0\).
* \(Y\) is the remaining part of \(X_0\). Put \(D=(\mathcal C,W_0,W')\). Write \(B_i\) for all links of column \(i\) outside \(D\), and \(B\) for their union.

There are at most \(C_1 V/R^3\) columns, with \(|W_0|\le C_1 V/R,\ |W'|\le C_1 Vh/R\). Each \(B_i\) and the list of faces of its closed column have size at most \(C_1 N\). Indeed grid planes occupy at most a constant times the inverse side fraction, and an interior vertex belongs to one cell. Each face using a free interior link belongs to just one column. With exact \(D\) fixed, the \(B_i\)'s are therefore independent and independent of the rest outside the collar. Each conditional density is proportional to the exponential of minus \(t\) times the full price of its closed column. Boundary-only terms are constants under this conditioning, even if counted in two such descriptions.

Enlarging the label by the missing boundary variables inside a conditional mutual information gives
\[
 \begin{split}
 I(A:X_0)&=I(A:W_0)+I(A:Y\mid W_0)\\
 &\le I(A:W_0)+I(Y:\mathcal C\mid W_0)
           +I(Y:W'\mid W_0,\mathcal C)+I(A:Y\mid D)\\
 &\le I(X_0:\mathcal C)+C V(h/R)\log t+Ct^{-4}\bar E+I(A:B\mid D).
 \end{split}                                                         \tag{8}
\]
In the last line \(I(Y:\mathcal C\mid W_0)=I(X_0:\mathcal C)-I(W_0:\mathcal C)\), and (6)–(7) apply. In particular \(W'\) is charged only through a physical field-to-field information. The argument never bounds \(I(A:W')\) by a wall code length. The last term conditions on the exact continuous values of the walls and caps.

### 3. The stationary price of exceptional columns

Write \(S=\sum_p(1-\operatorname{Re}U_p)\) for the whole action before multiplication by \(t\), and \(\mathcal Z(t)=\int e^{-tS}\) with probability Haar. We give a direct bound at the actual coupling,
\[
             t\,\mathbb E_\mu(1-\operatorname{Re}U_p)\le C           \tag{9}
\]
for every face in the stated range. Use temporal axial gauge along all but one time crossing. Concretely, set the frame at time zero to identity and use successive time-link products to trivialize the first \(m-1\) crossings. For fixed values of those links the transformations of spatial links and the last crossing preserve Haar, and the first links then integrate out. There are \((3m+1)V\) remaining links. Requiring all to lie within \(t^{-1/2}\) of identity costs at most \(C mV+\tfrac32(3m+1)V\log t\) in negative log volume, by the three-dimensional ball bound. A face price is half the squared chord, and the product chord is bounded by the sum of the four edge chords. Thus \(tS\le48mV\) there and
\[
              \log\mathcal Z(t)\ge-CmV-\tfrac32(3m+1)V\log t .
\]
For \(\mathcal Z(t/2)\) retain only the temporal faces on the trivialized \(m-1\) crossings. Each of \(3V\) open spatial-link paths integrates to the \((m-1)\)-st power of \(\int e^{-(t/2)(1-\operatorname{Re}u)}\,du\le C t^{-3/2}\) by the round radial volume element. Hence
\[
              \log\mathcal Z(t/2)\le CmV-\tfrac32(3m-3)V\log t .
\]
Jensen gives \((t/2)\mathbb E_\mu S\le\log(\mathcal Z(t/2)/\mathcal Z(t))\le CmV+6V\log t\). Each fixed orientation has \(mV\) translates with equal mean, and all prices are nonnegative. Since \(\log t=O(m)\) here, this proves (9).

Let \(P_i\) denote the price of a closed column, including its boundary faces. Put
\[
                 \sigma=N t^{-11/12}.
\]
By (9), \(\mathbb E P_i\le C N/t\), so
\[
                  \Pr(P_i>\sigma)\le C t^{-1/12}.                   \tag{10}
\]
This is an unconditional equilibrium estimate for each column. No independence of expensive columns or uniform small probability at a fixed boundary is required.

### 4. Tree coordinates and the quadratic form in a column

Translate the column to a rectangular grid of spatial lengths \(l_j\in[R,2R]\) and time levels \(0,\ldots,H\) with \(H=2h\). In this section zero denotes the bottom of the column. Its boundary consists of the lateral wall and the two caps. First choose a tree on boundary vertices using only boundary links.

1. At the bottom time choose the origin as root and a tree on the spatial surface. From each nonroot surface point choose a positive coordinate to decrease by one while remaining on the surface, always using the smallest eligible index. This is possible since a coordinate already equal to zero can be kept zero. If there is no zero coordinate, keep one maximal boundary coordinate fixed while decreasing another. Once a decrease is possible in a given coordinate it may be continued to zero. In particular the path has only a bounded number of straight pieces.
2. Attach all wall vertices by vertical lines from the bottom surface. On each cap attach the strictly interior vertices by spatial first-coordinate rows starting at the wall \(x_1=0\), leaving out the last edge to the opposite wall.
3. Complete the tree by vertical lines over strictly interior spatial vertices, starting at the bottom cap and ending one step before the top cap. The final temporal links at those sites remain free.

The surface rule in step 1 has at most three straight pieces. If the initial point has no zero, the smallest eligible coordinate either is the first or is the second while the first is the sole maximal boundary coordinate. In the latter case that restriction lasts until the chosen coordinate reaches zero. With a zero present the path just decreases the smallest positive coordinate. Each root path has at most five straight pieces. A swap rectangle uses at most \(4R^2\) faces since \(H\le2R\).

Set the root frame to identity and gauge each tree link to identity along the tree. The boundary frames are deterministic functions of the given boundary. For fixed boundary, the change of variables in the free links retains the original free tree links and rotates every remaining link by the frames at its endpoints. With the tree held fixed this is a product of Haar-preserving isometries on the remaining links. All transformed boundary links are fixed. The action in the transformed variables is independent of the retained tree values, so they are independent probability Haar. Invariant label likelihoods too are independent of these tree values in this description. Indeed two inverse changes with different tree values differ by an interior site gauge which is identity on every boundary vertex. Boundary frames in adjacent columns need not agree, since they describe coordinates separately in conditional integrals.

Every transformed link, boundary links included, obeys
\[
                     |U'_e-1|\le C R\sqrt{P_i}.                     \tag{11}
\]
To verify this for a nontree link, use its loop consisting of the two tree paths and the link. There are at most a constant number of straight pieces. Sort them by coordinate direction using adjacent swaps of pieces in different axes. Each swap stays in the rectangle and compares transports along the two paths around a coordinate rectangle. The difference in product chords is at most the sum of the enclosed face chords, by successive unit-square swaps and bi-invariance. At most \(C R^2\) distinct faces occur in one rectangle, since \(H\le2R\). Cauchy gives \(CR\sqrt{P_i}\) per swap. Only a bounded number of swaps of whole pieces are used, regardless of repeated faces between rectangles. The sorted closed path cancels along each axis. This proves (11).

Near identity take the quaternion chart of Section 1 with positive real component and coordinates \(z\). At identity the differential is the imaginary vector \(z\). First compute the Hessian of \(P_i\) at the configuration where even the boundary values are identity, varying just the free nontree links. Its quadratic form \(Q\) is the sum of squared linear oriented face sums, by the squared chord identity. We claim
\[
               Q\ge\frac{c}{R^2 h}\sum_e |z_e|^2 .                  \tag{12}
\]
In the linear calculation write \(a_k\) for the spatial tangent at time \(k\), extended by zero on wall links, with \(a_0=a_H=0\). The remaining time tangent \(b\) is on the last crossing and zero at wall vertices. All earlier time tangents vanish on tree or boundary links. The temporal faces through the first \(H-1\) crossings control \(\sum_{k=0}^{H-2}\|a_{k+1}-a_k\|^2\le Q\). Thus \(\|a_{H-1}\|^2\le H Q\) and \(\sum_k\|a_k\|^2\le H^2 Q\). The last crossing controls \(\|a_{H-1}\pm\nabla_{\rm sp} b\|^2\le Q\) in the appropriate orientation, whence \(\|\nabla_{\rm sp} b\|^2\le2(H+1)Q\). Summation from the zero boundary on each first-coordinate row gives \(\|b\|^2\le (2R)^2\|\nabla_{\rm sp} b\|^2\). Combining and using \(h\le R\) proves (12). All norms in this calculation sum the ordinary squares without volume factors.

### 5. Conditional information inside the boxes

Fix \(\delta=c_0/(R^2 h)\) with a sufficiently small absolute \(c_0>0\). Allow the good label for a column only if every transformed boundary link is within chord \(\delta\) of identity. In that case give the good label precisely when every transformed free nontree link is in the central chart with each coordinate in \([-\delta,\delta]\). The test is a product rectangle once the boundary is fixed. For all other points give a bad label specifying the individual chart and fine mesh rectangle of Section 1 for **each** free nontree link. Insert the thresholds \(\pm\delta\) in the central chart mesh. Thus at a fixed boundary each bad label of positive probability also has a rectangular domain. The label interfaces may be assigned arbitrarily along the null sets.

By (11) the good label contains every configuration with \(P_i\le\sigma\) for large \(t\). Indeed \(N\asymp t^{13/48}\), \(\sigma\asymp t^{-31/48}\), \(R\sqrt\sigma=O(t^{-23/96})\), and \(\delta\asymp t^{-18/96}\). For small chord length \(d\) from identity, the central coordinate has norm at most \(2d\), and the bad alphabet including the chart indices has log size at most \(C N\log t\). In particular every cheap chord lies in the central chart with its coordinate bound, including the boundary test. Denote all column labels by \(L\), with components \(L_i\). Their entropy cost satisfies
\[
 \begin{split}
 H(L\mid D)&\le\sum_i\big(\log 2+C\,\Pr(L_i\text{ bad})N\log t\big)\\
       &\le C V\big(R^{-3}+(h+1)t^{-1/12}\log t\big)
           \le C V t^{-1/16}\log t.                                 \tag{13}
 \end{split}
\]
The conditional entropy of the bad code uses only its alphabet bound, and averaging its conditional probability recovers the stationary probability bounded by (10). No sampling or independence assertion is needed for (13).

For a good label at fixed boundary the Hessian in (12) changes by at most \(C\delta I\) in either direction throughout the cube. In fact the derivatives through order three of each face function are uniformly bounded in the selected chart, each face uses at most four links, and each link occurs in at most six faces. Apply the mean-value bound to each face Hessian and sum the local tangent squares. This controls variations in the fixed boundary values as well. The negative log Haar Jacobian per free chart is \(2\log(1+|z|^2)\) up to a constant and is convex near zero. Choosing \(c_0\) small therefore gives curvature at least \(ct/(R^2h)\) for the full conditional negative log density. The rectangle estimate gives log-Sobolev constant \(C R^2h/t\) for a good column.

For a bad label, the conditional negative log density in the chosen chart coordinates has oscillation at most \(C(t+1)N t^{-2}=O(N/t)\) on the fine rectangle. This follows termwise from the bounded first derivatives of each face and the chart Jacobians. It applies for arbitrary boundary data. By the product interval and perturbation estimates its log-Sobolev constant is at most \(C t^{-4}\). Both chart estimates convert to round metrics with a fixed multiplicative constant. No differentiability of the rule assigning labels across their interfaces is invoked.

Given \(D,L\), the conditional laws in the separate columns are still a product, since their labels are individual functions of the local data and the fixed boundary. We need only the nontree variables of that product. To see this explicitly set
\[
                 \widehat f_a(B,D)=\mathbb E_\mu[f_a\mid B,D].
\]
The exterior integrated out is independent of \(B\) at fixed \(D\). Its integration thus commutes with free derivatives at fixed boundary, and by Cauchy
\[
            \int |d_B\sqrt{\widehat f_a}|^2d\mu
                    \le\int |d_B\sqrt{f_a}|^2d\mu .
\]
The conditional likelihood \(\widehat f_a\) is invariant under interior site gauges, so in the coordinates of Section 4 it uses only the nontree variables. Their derivative lengths with the original tree held fixed agree with the corresponding original round derivative lengths. Dropping the other derivatives only decreases the paid energy. Gauge invariance of the smooth positive likelihoods in YM-R300 (4) is essential in this step. No such fast entropy dissipation for the retained Haar tree values has been used. The observation \(Y\) itself need not be invariant, since (8) already enlarged it to \(B\).

Use (3) with the conditional law given \(D,L\) and these \(\widehat f_a\), then tensorize the rectangle estimates and integrate the cells. Since \(L\) is determined by \(B,D\),
\[
 \begin{split}
  I(A:B\mid D)
      &\le H(L\mid D)+I(A:B\mid D,L)\\
      &\le H(L\mid D)+C(R^2h/t+t^{-4})\bar E\\
      &\le H(L\mid D)+C'(R^2h/t)\bar E .
 \end{split}                                                         \tag{14}
\]
In particular this did not assume a bound on the informativeness of an atypical boundary under a selected label. The entropy of the subdivision uses the fixed field marginal, and the derivatives use the ensemble average. From \(h/R=O(t^{-1/16})\) and \(R^2h/t=O(t^{-13/16})\), (8), (13) and (14) prove (1).

### 6. The physical price of the two caps

The cap term can be kept as a physical input or bounded by a finite spatial transfer cost. Let \(\lambda=\|T\|_{\rm op}\), \(D_k(x)=T^k(x,x)\), \(\rho_k(dx)=D_k(x)\,dx/Z_k\). All \(T^k\) use the same spatial Haar convention. Set
\[
 L_k^{\rm tr}=\mathbb E_\mu\log T^k(X_0,X_k),\qquad
 C_k=L_k^{\rm tr}-L_m^{\rm tr}+(m-k)\log\lambda .
\]
The transfer is compact and self-adjoint with strictly positive continuous kernel. It is positive semidefinite already at one step. The electric exponential tensor has positive coefficients in the dot product power series and commutes with the site projection. The two magnetic half weights act by the same multiplication on the two sides. This also justifies the Gram comparison at odd \(h\). Conditional on both caps, \(X_0=x\) has density
\(T^h(X_{-h},x)T^h(x,X_h)/T^{2h}(X_{-h},X_h)\).
Taking the mean log ratio against \(\rho_m\) gives
\[
           I(X_0:X_{-h},X_h)=\log S_m+2C_h-C_{2h}.                   \tag{15}
\]
Here \(C_k\ge0\) for \(1\le k<m\). For completeness take a positive top eigenfunction \(\phi\) of \(T\), available by compactness, the Rayleigh principle, taking the modulus and strict positivity of the kernel. The true transition over \(m-k\) steps from \(x\) is
\(T^{m-k}(x,y)T^k(y,x)/D_m(x)\).
Divide by the probability transition \(T^{m-k}(x,y)\phi(y)/(\lambda^{m-k}\phi(x))\). The two log eigenfunction means cancel by stationarity, giving \(C_k\) as a mean divergence.

Also \(T^h(x,y)\le\sqrt{D_h(x)D_h(y)}\) by positive semidefiniteness. Consequently
\[
 C_h\le\log(S_h/S_m)-D(\rho_m\Vert\rho_h)\le\log(S_h/S_m).
\]
These comparisons and \(S_m\ge1\) give \(I(X_0:X_{-h},X_h)\le2\log S_h\). This proves (2). Since \(S_{2h}\le S_h\),
\[
               \log S_h\le K(h;m,t)=\log(Z_h^2/Z_{2h}).
\]
The time lengths used here are \(h,2h\) on spatial sides **\(2m\)**.

### 7. Checklist for a rate and for the profile

One can use either input separately.

* **Pressure route.** For the same fundamental \(SU(2)\) Wilson law and bare \(t\), require \(K(h;m,t)/V\le C\log t/t^{1/16}\) at \(h=\lfloor t^{1/48}\rfloor,\ m\ge4R\). This is exactly within the range of the paper estimate YM-R165 (2). That estimate invokes the uniform cold comparison of YM-R162 in addition to the spatial comparison. The formal status of the finite spatial comparison alone does not cover this analytic premise. If the premise holds, (2) gives
\[
       \Gamma(\theta)/V\le C t^{-1/16}\log t
                      \quad(\theta\ge C_0 t^{-13/16}).               \tag{16}
\]
* **Separator route.** It is enough to have a discrete random record \(S\) with \(X_0\) conditionally independent of the pair \(X_{-h},X_h\) given the record, and with a prefix-free expected bit length \(o(V)\). This gives \(I(X_0:X_{-h},X_h)\le H(S)=o(V)\), since the entropy in nats is bounded by the expected length times \(\log 2\). On the physical meshes of YM-R186, \(t/\log M\to a>0,\ m=LM\) even at fixed positive integer \(L\), its paper separator around the crossing \(0\to1\) has outer times \(-h',h'+1\) with \(h'=O(t^{1/160}(\log t)^{3/4})\). Eventually \(h>h'+1\) and \(2h<m\), so both present caps are in that exterior and \(X_0\) is part of the central crossing. Using its full countable record and expected length gives \(\Gamma(\theta)/V\le C t^{-3/160}(\log t)^{7/4}\) in the same heat range. No Markov property of the marginal sequence of spatial slices is assumed. A record screening only a more distant exterior would need its own check of the cap locations.

In the running regime of YM-R301 the smallest profile time \(m^2/(160^2 t J^2)\), \(J=\lceil4\log_{3/2}m\rceil\), eventually exceeds \(C_0 t^{-13/16}\). Thus the conditional rates hold simultaneously on that interval. They bound the capacity per spatial site. In particular (16) still permits total capacity growing like \(V t^{-1/16}\log t\), and its substitution alone does not give a small integral of \(\log(1+\Gamma)\). No upper bound on the larger compressed heat log return is obtained by bounding \(\Gamma\).

## Not done / not checked

GAP: The finite conditional compression requires independent review. The two external rate inputs are stated conditionally. Absolute control of the unpinned capacity at a physical scale remains open, along with the required seed, continuum existence, uniqueness and a physical mass gap.

## Resume here

The charges in (8) and (14) retain all raw cap information and pay for every wall at fixed local precision. Further scale reduction would have to replace those extensive terms, or show how the original gradient charge controls their label dependence without repeatedly paying the same information.
