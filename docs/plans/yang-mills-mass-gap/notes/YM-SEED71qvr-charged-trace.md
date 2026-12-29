# YM-SEED71qvr. A trace obstruction on inward gauge-covariant functions

## Result

Keep the ordinary SU(2) Wilson law of SEED71qvc with one active spatial direction j, \(s/4\le r\le s/2\), \(\beta\to\infty\), \(\beta=o(s)\). Write \(X_{r-1}=(B,U)\) and \(X_r=(A,V)\), with B the pins and unsigned chart, A containing B and all of \(X_r\) except the j rails V on all s active steps. From V omit any deterministic subset of the SEED71qvo grid. Write \(V_*\) for the other rails. Allow all the straight products Y over the whole active arc, including those using omitted links. Put \(W=(A,V_*,Y)\).

Use real Hilbert spaces. At fixed B let
\[
       T_B h(W)=E[h(U)\mid W],\qquad
       Q_B=\mathrm{Id}-P_B ,
\]
where \(P_B\) projects in the conditional visible law onto a space of W functions of rank at most d **per** \((A,Y)\). Precisely, it acts by orthogonal projection in the conditional \(V_*\) fibers with measurable bases. Assume \(\log(2+d)=o(s^3)\). This includes the SEED71qvk banks in §1. Restrict the input to the subspace \(\mathcal C_B\) transforming as the connector sign under the site rotations fixing the pins described there. For an absolute \(c>0\) and sufficiently large regulators,
\[
 \boxed{\qquad
 E_B\big\| Q_B T_B|_{\mathcal C_B}\big\|_{\rm HS}^2
                    \ge \exp(c s^3).
 \qquad}                                                           \tag{1}
\]
Here HS denotes the Hilbert–Schmidt norm in the true conditional marginal spaces. We actually get an exponential lower bound on a set of B of probability bounded away from zero.

With \(g_B(U)=m_{r-1}(B,U)\), the second residual for this projection as in SEED71qvp is exactly
\[
 R_2=E_B\|Q_B T_B g_B\|^2,\qquad 0\le R_2\le E_B\|g_B\|^2\le1 .      \tag{2}
\]
Equation (1) rules out paying (2) by an unweighted trace. It gives no lower bound on (2). Section 6 states the signed estimate left by this comparison.

## Labels

**Conjectured** pending independent review. **Source-claims** for the radial Markov property, ordinary score comparison, transverse frames, contour estimate and erasure bound. A proof reader proposed the conditional rank subtraction and a separation argument for the raw coordinates. The gauge restriction here uses the two-sided curl tests and the fitted comparison in §§2–4. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71j-product-reference SEED71qvc-radial-response SEED71qvf-charged-obstruction SEED71qvh-band-saturation SEED71qvk-inward-contraction SEED71qvo-twelve-cube-erasure SEED71qvp-outward-square SEED71qvq-common-surface
do
    git show a1a01eefa:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Conditioning and independent gauge actions

Take the compact group of site rotations arbitrary off the pinned graph of SEED71 §1 and constant central on each of its two components. Denote these two signs by \(s_-,s_+\) and their product by \(\chi\). This fixes B. Each short path joins contacts of the same component, the framed plaquettes undergo only central conjugation, and the connector has sign \(\chi\) under the action. The joint law at B is invariant under simultaneous rotation and g transforms with \(\chi\). Use the image of the group projection weighted by \(\chi\) on \(L^2(U\mid B)\) for \(\mathcal C_B\). In particular the selected steps can be flipped individually on U by the site gauges with remote return, with character \(-1\) on each step. Invariance and covariance statements about conditional versions suffice for almost every rotation by Fubini. This subgroup also accounts for almost every pinned stabilizer. Each connected pin slab contains two loops whose based holonomies have noncollinear imaginary parts almost surely, by positive density relative to Haar and two elementary squares sharing only the base. Their common centralizer is the center and equality along paths propagates that center sign.

Crucially we require covariance on the input alone, with W held fixed, in the test of the operator kernel. The joint law at B is not assumed invariant under this separate operation.

For example, with no exceptions and at most \(n_t\) selected links of degree \(d_t\) per step, the unrestricted-coefficient projection of SEED71qvk has
\[
                 d\le\prod_t\binom{4n_t+d_t}{d_t}.
\]
Indeed at fixed \((A,Y)\) use the monomials, orthogonalizing conditionally and discarding zero residuals. Bounded coefficient functions and closure yield the fiber span by truncating coefficients of the resulting measurable basis. The same applies to a prescribed measurable choice depending on \((A,Y)\) from retained links, with the stated pointwise cap. Fixed degree on all \(O(s^2)\) rails per step already satisfies the logarithmic rank requirement. We use the full fiber space for this example. A smaller comparison subspace can only increase the residual norm. Finally (2) follows by \(E[g_B\mid X_r]=m_r\) and tower for W.

We construct two tests. A neutral event E detects a dependence between U and \(V_*\) that remains after A. A sign K has the required covariance under the separate U action. Their product has a large ordinary mean and is rare under two product tests, allowing the rank subtraction.

### 2. Two adjacent tangential curls with a hole in the observed plane

Use normal coordinate \(n=t_{\rm time}+r\), so the V plane is \(n=0\), U plane \(n=1\). Let y and z be the two other spatial directions. Use fixed-size patches about centers with j,z coordinates in the middle half and y coordinate in \([s/10,s/6]\). This misses all grid omissions. Pin the observed A and \(V_*\) except for the j link at each chosen center. Locally in a patch the fixed links are all tangential links at \(n=0\) except that one link, and the normal links from 0 to 1. All other links in the patch are free. U itself has yet to be tested.

Let \(T_0,T_1\) be the unit face cochains of the jz face based at the center and its translate at \(n=1\), with j first. On the infinite lattice use the orthogonal projection \(\Pi_f\) onto the closed span of curls \(da\) of compact potentials supported on free edges, \(d=d_1\). For each \(T_i\) and fixed \(\eta>0\) use a compact decomposition
\[
 T_i=da_i+b_i+e_i,\qquad a_i\text{ free},\qquad
      (d^*b_i)_{\rm free}=0,\qquad
      \|e_i\|_2,\ \|da_i-\Pi_f T_i\|_2\le\eta.                      \tag{3}
\]
Here is the density check for this two-sided geometry. The requirement that \(a\) vanish on the pinned normal links can be enforced without changing the curl by adding an exact gradient with scalar zero on the boundary and prescribed values on \(n=1\). A field orthogonal to all the compact \(b_i\)-type tests is closed by the compact \(d_2^*\) tests. Its tangential trace at \(n=0\) must equal a scalar times the tangential curl of the single free link there. Indeed all finite boundary tests annihilating this one column are allowed.

Subtract that link curl to get a closed field h with zero tangential trace. Fourier transform tangentially, put \(q_i=e^{ik_i}-1\), \(\lambda=|q|^2\), and use the potential \({\bf1}_{\lambda\ge u}d_{\rm tan}^*h/\lambda\). Its tangential boundary values vanish and its curl is \({\bf1}_{\lambda\ge u}h\), by the tangential anticommutator and anticommutation with the normal differential. This square-summable potential can be truncated and its pinned normal entries removed by the gradient above. Let \(u\downarrow0\). This proves density and hence (3).

The projected covariance \(C_{ij}=\langle \Pi_f T_i,T_j\rangle\) satisfies
\[
 C_{00}=\left(\int L[1+2(1-\alpha)/\lambda]\,dk\right)^{-1},
 \qquad C_{01}= \tfrac12 C_{00}\int|q_z|^2\alpha\,dk>0,                       \tag{4}
\]
where \(L=\lambda-|q_j|^2\), \(\alpha+\alpha^{-1}=2+\lambda\), \(0<\alpha<1\) off zero, and dk is normalized three-torus measure. For unit boundary value on that free link the tangential Fourier potential there is the constant \(e_j\). Minimizing each normal component leaves the consecutive tangential difference projected perpendicular to q. In each half the perpendicular potential at depth h is \(\alpha^h (I-qq^*/\lambda)e_j\) by the scalar second difference equation. Each half costs \((1-\alpha)L/\lambda\), in addition to boundary cost L. Its depth-one jz curl at the chosen anchor integrates the jz Fourier curl of \(\alpha e_j\). Since the potential is a point link at depth zero, that coefficient is
\(\int (1-\cos k_z)\alpha\,dk\). The minimizing fields belong to the stated closure. For instance take the tangential representative \(\alpha^{|n|}e_j\) and the minimizing normal components. The squared norm sum uses at most \(C/(1-\alpha)\) per frequency since \((1-\alpha)^2/\lambda\le1\). This is integrable in three dimensions. Truncate the potentials and remove the pinned normal entries as above. The functional \(T_0\) reads precisely the one free boundary value, so its representing curl is the unit minimizer divided by the minimum energy. This proves (4).

### 3. A neutral test with exponentially small product probability

Use \(N\asymp s^3\) centers in §2 spaced by a sufficiently large fixed constant after choosing all local supports. Denote the initial pins described there by J. We will construct an event depending only on \(U,A,V_*\), invariant under the separate U rotations, with
\[
 \begin{split}
 {\mathbb P}(E)&\ge 9/10,\\
 {\mathbb Q}_0(E)+{\mathbb Q}_1(E)&\le 2e^{-cN},\\
 d{\mathbb Q}_0&=d{\mathbb P}_{A,V_*}\,d{\mathbb P}_{U\mid B},\qquad
 d{\mathbb Q}_1=d{\mathbb P}_{A,V_*}\,d{\mathbb P}_{U\mid A}.
 \end{split}                                                       \tag{5}
\]
Here \(\mathbb P\) is the actual joint law. The key independence under both products is between U and the holes given J. It remains between their unread parts upon sequentially disclosing one reading of each side per patch, based only on that side and J.

For each face use the scaled imaginary plaquette component in a common unit color, with local root at the boundary center. For the inner face carry it to the root by the true normal link for now. Denote these two values by \(X_i\). Let \(B_i\) be the pins-only approximation to the framed scaled field of \(b_i\). Indeed \(d^*b_i\) is a finite divergence-free flow on the pinned graph. The normal leads are leaves in that graph and carry no flow. Resolve the flow into cycles and transport them to the root by pinned paths on the boundary, routing around the one missing edge. Take the same linear combination of scaled imaginary loop components. At fixed supports the difference from the framed field tends to zero in ordinary \(L^2\) by the link expansion in SEED71j §§3–4. All these paths fit before placement of the centers.

For frequencies \(t=(1,0),(0,1),(1,1)\), put \(Y_t=t\cdot(X-B)\). Given J and any previously disclosed pairs on the other patches, writing \(\mathcal J\) for that history, we have
\[
  E_{\mathbb P}\left| E_{\mathbb P}[e^{iY_t}\mid\mathcal J]
                            - e^{-t^{\mathsf T}Ct/2}\right|
                         \le C'\eta+o(1).                           \tag{6}
\]
For clarity use the fixed-support Wilson identities SEED71j (7)–(9) for the parallel variation of \(a=\sum t_i a_i\) in the common color. With \(F(e)\) the scaled common-frame field, its score Z and scaled derivative \(\partial\) give
\[
 \|Y_t-Z\|_2\le\|F(\textstyle\sum t_i e_i)\|_2+o(1)
                        \le 2\eta+o(1),\qquad
 \|\partial Y_t-t^{\mathsf T}Ct\|_1\le 4\eta+o(1).
\]
These use the ordinary fixed-support moment limit there and (3). The path to the inner face base is the normal step. Each variation coefficient uses the coordinate paths of that proof and integration by parts is on free links only. The pins, including the entire chart, and every earlier reading are unchanged, since the variation is supported strictly inside the current patch and uses no pinned edge. Replacing Z against the exponential at frequency \(u t\) by integration by parts gives the conditional characteristic derivative \(-u(t^{\mathsf T}Ct)\) times the characteristic function plus an error bounded in mean by the two displayed errors. Integration over \(0\le u\le1\) proves (6). Only a bound in ordinary mean is needed, uniformly over the centers.

Now replace the true normal transport in \(X_1\) by the projective estimate of SEED71qvf §§1–2 using just the y,z sheets in U and the boundary pins. For any fixed tolerance \(\gamma>0\) it has projective chord error below \(\gamma\) except with probability at most \(\gamma\) at sufficiently large fixed support and then sufficiently large regulators. This follows from the same Gaussian coincidence and smooth test there with the smaller open tolerance. The ordinary scaled face moment is bounded, so Cauchy bounds the induced \(L^1\) error by \(O(\sqrt\gamma)\). The estimated adjoint transforms on its inner side by the inverse U rotation, exactly canceling the transformation of the inner plaquette. Degenerate frames can have a fixed zero output on that invariant exceptional set. The new inner value is invariant under separate U rotations with the boundary held fixed. Use this new value for every disclosure. The history in (6) permits these earlier disclosures. The change in the left side costs \(O(\sqrt\gamma)\).

Reveal successively the two centered scalar coordinates in each patch. The first uses J and the hole, the second J and U. Under either product in (5) the conditional law of each pair is a product. In the true conditional law use as dependence test the absolute difference of the characteristic function at \((1,1)\) and the product of its two individual values. For the Gaussian target this is
\[
            d_0=e^{-(C_{00}+C_{11})/2}(1-e^{-C_{01}})>0 .
\]
By (6), choosing \(\eta,\gamma\) small enough and then the regulators large, the expected fraction of prefixes with defect less than \(d_0/2\) is at most \(1/100\). On every remaining prefix the conditional pair is at total variation distance at least \(d_0/12\) from every product since the defect changes by at most six times total variation. Its affinity to each product is at most a fixed \(\rho<1\).

On the disclosed data use the sequential density ratio of either product to the actual law. The initial J law is the same, and the finite laws are equivalent by positivity against the product-Haar reference given the chart. The square root of the running ratio divided by \(\rho\) to the number of good prefixes is a nonnegative supermartingale by the conditional affinity bound. With probability at least \(1-2/100\) there are at least \(N/2\) good prefixes by Markov. On this event the probability that a given final density ratio exceeds \(\rho^{N/2}\) is at most \(\rho^{N/4}\) by the same supermartingale. Take E to require both ratios at most \(\rho^{N/2}\). This proves (5) for large regulators, with the desired invariance since all disclosed inputs are invariant under the separate U action.

### 4. A comparison with the sign character

We now give a test \(K(U,A,V_*)\in\{-1,1\}\) with
\[
       K(\sigma U,A,V_*)=\chi(\sigma) K(U,A,V_*),\qquad
                {\mathbb P}(K=-1)\le C e^{-cs}.                     \tag{7}
\]
Here \(\sigma\) denotes a site rotation from §1. The proof uses **both** layers as inputs. K does not supply an estimator from either alone.

At \(y=0\) and each of a grid of z values between \(s/4\) and \(3s/4\), use the two paths in coordinates \((x_j,t_{\rm time})\)
\[
        (-d,0)\to(-d,-d)\to(s-1+d,-d)\to(s-1+d,0),
                       \qquad d=r,\ r-1 .
\]
All edges of the outer path are available at W, including any pin duplicates. In particular y is outside the omission region. All inner path edges are in \((B,U)\). Compare the paths by width-one rungs from outer to inner at corresponding vertices. On the vertical legs the rungs are horizontal. On the long middle run the rungs are vertical. At either turn the inner corner occurs twice while the outer path takes its last incoming and first outgoing edges around that corner. Between these two rungs the comparison is the boundary of one elementary corner plaquette. Thus each single comparison interval along the paths consumes one plaquette, including each turn. The first and last rungs at time zero are pinned links on the negative and positive components, respectively.

Subdivide the ordered comparison intervals and the z direction with fixed large spacing L, absorbing any remainders in intervals of sizes L to \(2L\). This gives a rectangular grid of both dimensions \(\asymp s/L\). At every nonterminal rung estimate its projective transport from its two transverse y,z sheets by SEED71qvf (2). On the vertical legs the separation direction is j and on the middle run it is time, with either orientation allowed. All local sheet inputs are available since the anchor distance is determined by the fixed extreme j or time coordinate on the respective layer, and the other transverse coordinates have ample margin in that enlarged layer. Any P duplicates are known. Use the true pinned rungs on the two terminal sides.

For a prescribed small \(p_0\), choose the fixed support and then L so that the selected rung boxes are disjoint with no common incident face. This is possible because even across one turn the maximum coordinate distance is at least half the number of elementary comparison intervals minus a constant. The two opposite vertical legs are separated by order s. The simultaneous bound \(p_0^l\) for l prescribed projective failures follows by SEED71qvf (2) on each orientation sublist, taking the worst sublist of size at least \(l/4\) and starting with \(p_0^4\). No independence between orientations is used.

For neighboring rungs x and y on this grid let \(A_{xy},D_{xy}\) be the outer and inner path transports, using transverse z runs on z edges. With quaternion lifts \(L_x,L_y\), compare
\[
            J_{xy}=\operatorname{sgn}
               \langle L_x,A_{xy}L_yD_{xy}^{-1}\rangle .
\]
At zero use the first nonzero component obtained by left multiplying \(L_x\) by a fixed imaginary basis vector in the outer coordinates, in a fixed order. This is covariant for the separate inner action. It flips under a change of either lift sign.

Write \(\tau_x\) for the closest sign of each lift to the true transport, with \(+1\) at the pinned ends. When the endpoint fits are good, \(J_{xy}\ne\tau_x\tau_y\) requires the comparison loop chord to exceed \(1/4\). Each such loop bounds a strip of at most \(2L\) plaquettes by the path construction, and different grid edges use disjoint plaquettes. The path strips use the j,time orientation at different z or disjoint portions of the perimeter. The z strips contain z and lie on distinct elementary rungs or disjoint z intervals. By telescoping and Cauchy the sum of face prices on a failed strip exceeds \(1/(64L)\). SEED41e (3) pays at most \((2^{3L}e^{-\beta/(128L)})^l\) for l prescribed strip failures. By the degree-four counting of SEED71qvf (5), the probability of errors on any l prescribed grid edges is at most \(p^l\) for arbitrarily small fixed p, choosing \(p_0\) first and then \(\beta\) sufficiently large.

Minimize the number of disagreements with \(J_{xy}\) over vertex signs fixed to \(+1\) on the first terminal side and constant on the last. Use lexicographic order of the disagreement vector for ties. Take the fitted last sign as K. Under a separate U action, each lift changes by the inverse rotation on its inner end and a local sign. At the pinned sides these extra signs are \(s_-\) and \(s_+\) since the prescribed lifts remain fixed there. Thus multiplying all fitted signs by their local factors and by \(s_-\) transports the same disagreement vector and changes K by \(\chi\). This proves covariance. The true signs are admissible with last sign \(+1\). If the fitted last sign is negative the ratio to the true configuration yields a dual cut path between the free sides with at least \(c s/L\) edges. As in SEED71qvh §4 flipping across this path alone is admissible, so at least half its edges must be erroneous. The nonbacktracking count gives \(C(s/L)\sum_{l\ge c s/L}(6\sqrt p)^l\), proving (7).

### 5. The conditional rank cost

Put \(F=K{\bf1}_E\). Then \(E_{\mathbb P}F\ge 9/10-o(1)\). Use the following product tests on the full data \((B,U,W)\):
\[
   \nu_0=d{\mathbb P}_W\,d{\mathbb P}_{U\mid B},\qquad
   \nu_1=d{\mathbb P}_W\,d{\mathbb P}_{U\mid A,Y}.
\]
Here the notation denotes probability measures. For \(\nu_0\) the probability of E is at most \(2e^{-cN}\) by (5). For \(\nu_1\) we have
\[
         \nu_1(E)\le e^{24\beta M}\mathbb Q_1(E)\le e^{-c'N},
               \qquad M=(s+2r)^3-(s+2r-2)^3 .                      \tag{8}
\]
Indeed the conditional density of Y given \(U,A\), or given A alone, lies between \(e^{-12\beta M}\) and \(e^{12\beta M}\) relative to product Haar. At each rail take one fresh raw longitudinal link, with all other factors of the product and previous products fixed by its complement. Its conditional field has length at most \(6\beta\), and mixing gives the stated bounds by the chain rule. Do this **before** conditioning on \(V_*\). Bayes gives the factor in (8) for \(U\mid A,Y\) relative to \(U\mid A\). The event uses no products Y, so integrate them out after that bound. Here \(\beta M=o(N)\).

Apply \(P_B\) in W to F at each fixed U. For each \((A,Y)\) let \(e_j\) be a conditional orthonormal basis of its visible projection fiber. At each U
\[
  |(P_B F)(U,W)|\le
       \left(\sum_j |e_j(V_*)|^2\right)^{1/2}
       \left(\int |F(U,A,v)|^2 d{\mathbb P}_{V_*\mid A,Y}(v)\right)^{1/2}.
\]

Cauchy under the actual joint law now gives
\[
                E_{\mathbb P}|P_B F|\le \sqrt{d\,\nu_1(E)}=o(1).
\]
The first squared factor integrates to at most d under the W marginal and the second uses the U marginal **given** \(A,Y\). On the other hand \(E_{\nu_0}|F|^2\le 2e^{-cN}\), and the visible projection is a contraction in that product at B.

At fixed B the joint law has a bounded density \(k_B(U,W)\) relative to its product marginals at finite cutoff. One can start with the disjoint raw layers given B under product Haar, then tilt by the strictly bounded positive Wilson density and project the outer data to W. The density is the kernel of \(T_B\). Let \(C_B\) denote projection onto \(\mathcal C_B\). Since \(C_B F=F\) in the input coordinate,
\[
 E_{\mathbb P}[F-P_B F]
    =E_B\langle Q_B C_B k_B,F\rangle_{\,{\mathbb P}_{U\mid B}
                                      \otimes{\mathbb P}_{W\mid B}} .
\]
The two projections here act on different variables. Their joint kernel norm is the Hilbert–Schmidt norm in (1). The left side exceeds \(3/4\) for sufficiently large regulators. Cauchy with the small \(\nu_0\) norm proves (1). Moreover for a set of B of probability bounded below the conditional mean of \(F-P_B F\) exceeds \(1/2\) by (5), (7) and the vanishing mean absolute projection bound. Exclude also the B for which the conditional \(\nu_0\) squared norm of F exceeds \(e^{-cN/2}\), a set of exponentially small probability. This gives the conditional assertion.

### 6. Removing the actual inward direction

At each B let \(G_B\) project onto the span of \(g_B\), taking zero when \(g_B=0\). Then the actual signed contribution to the large test satisfies
\[
 \left|E_B\langle Q_B G_B k_B,F\rangle\right|
   \le \sqrt{\nu_0(E)}
   \le \sqrt{2}e^{-cN/2}.                                          \tag{9}
\]
Indeed the transfer is conditional expectation, of operator norm at most one. The rank-one restriction has Hilbert–Schmidt norm at most one, including after visible projection. More explicitly its kernel at \(g_B\ne0\) is
\(g_B(U)(Q_BT_Bg_B)(W)/\|g_B\|^2\).
Thus the same exponential lower in (1) survives after projecting off the actual inward direction. Even any measurable family of input projections inside \(\mathcal C_B\) of rank \(\exp(o(s^3))\) contributes at most the square root of its rank bound times the right side of (9).

For the specific direction, the unpaid estimate is
\[
 E_B\int\left|\int g_B(u)(Q_B C_B k_B)(u,w)
                      d{\mathbb P}_{U\mid B}(u)\right|^2
                         d{\mathbb P}_{W\mid B}(w)=o(\alpha_r).
\]
For the SEED71qvk space and the sparse losses of SEED71qvo this would pay the remaining term at the specified deficit scale. Equivalently, by SEED71qvq it requires an estimate of the normalized same-W relative parity after subtracting the projected square. All conditional integrations here retain their own Wilson normalizers.

## Not done / not checked

**GAP:** This obstructs an unweighted trace comparison, including one restricted by the indicated site symmetry. It gives no obstruction to a small operator norm on a further restricted family and no proof of the required signed estimate. In particular K in (7) uses both readings. No full-selector or mass-gap conclusion follows.

## Resume here

Test the signed kernel integrated in U before its squared norm. The near-unit pair comparison uses many local relative signs with no one-sided access to them. A successful estimate must account for the actual weighting of those signs by the preceding prediction.
