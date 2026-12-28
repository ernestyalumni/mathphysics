# YM-SEED11. The force remaining after each Wilson annulus in a growing microscopic window

## Result

In the empty mask, follow the **same** projected force of SEED9 from width 2 to width H. Let \(m=s+2i\) be the inner cube side, \(\mathcal S=8m^3\) its leading surface count. Define
\[
 \omega(k)=2\operatorname{arsinh}\!\left(\sqrt{\sum_{j=1}^3(2-2\cos k_j)}/2\right),
 \qquad
 G(d)=6\int_{[-\pi,\pi]^3}-\log(1-e^{-2d\omega(k)})
                       \frac{d^3k}{(2\pi)^3}.                      \tag{1}
\]
For a sufficiently large integer H use the deliberately conservative window
\[
 R=H^{10},\qquad M=H^2,\qquad
                 s\ge(10R)^4,\qquad \beta\ge(10R)^{80}.            \tag{2}
\]
M here is a prism depth. Under the Wilson inputs specified below, uniformly for **every** integer \(2\le d\le H\), the actual unselected SU(2) law satisfies
\[
 \boxed{\displaystyle
   \frac{2 I(X;H_d)}{\mathcal S}=G(d)+O(H^{-5}),\qquad
   \frac{W(d)}{\mathcal S}=G(d)+O(H^{-5}).}                         \tag{3}
\]
The same estimate gives a scale-to-scale law for any \(2\le d<l\le H\),
\[
 \frac{W(l)}{W(d)}
     = \frac{G(l)}{G(d)}(1+O(H^{-2})),\qquad
 \frac{W(d)-W(l)}{\mathcal S}
     =G(d)-G(l)+O(H^{-5}).                                         \tag{4}
\]
In particular as d grows in this window,
\[
 \begin{split}
 \frac{W(d)}{\mathcal S}&=\frac{\pi^2}{120d^3}+O(d^{-5}),\\
 \frac{W(d)-W(d+1)}{\mathcal S}
         &=\frac{\pi^2}{40d^4}+O(d^{-5}) &&(d+1\le H),\\
 \frac{W(2d)}{W(d)}&=\frac18+O(d^{-2}) &&(2d\le H).
 \end{split}                                                       \tag{5}
\]
The scale separation in (2) is severe. This gives the massless free-field leading behavior on short scales. It resolves a one-layer difference there. It gives no such asymptotic at fixed physical separation.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the earlier inputs. Three same-family author-side readers contributed the slab calculation, the probe comparison and checks on gauge alignment and the boundary. No measurement, code validation or proof assistant run.

## Evidence and dependencies

We use SEED10 at 5e3eb2b50 §§1–4, in particular the pointwise bulk-action estimate R161b (1) there and the single-face moment SEED4 (6). No uniform conditional small-curvature estimate is assumed. The prism computation below uses the same finite-dimensional Laplace comparison in boxes of different aspect ratios. We keep the determinant errors below the size of the information lost in a single step.

Two precisions to SEED10 at its original pin apply throughout. The initial connected tree at line 108 is on the facet skeleton after deleting patch vertex sets. Normal leaves of deleted anchors are postponed to the final extension. At line 305 the sup bound used for the probe derivative is \(\|d_1v\|_\infty\le\|d_1v\|_2=\sqrt a\). The proof here uses the entropy comparison independently of the probe lower bound.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 5e3eb2b50:"$N/YM-SEED10-decrement.md" | grep -nE '^###|pendant|support volume'
git show 5e3eb2b50:"$N/YM-SEED10-decrement.md" | sed -n '135,175p'
git show 5e3eb2b50:"$N/YM-SEED9-two-ended.md" | sed -n '85,96p'
~~~

### 1. Law, statistic and benchmark

Use the ordinary density proportional to \(\exp[-\beta\sum_f(1-\operatorname{ReTr} U_f/2)]\) against product probability Haar on the positive links of the \(4s,8s,8s,8s\) torus. The skin \(\partial_i\) consists of all positive links anchored on the one-anchor boundary of \([-i,s-1+i]^4\). Use \(X=\partial_i,\ H_d=\partial_{i+d}\), with \(0\le i\le \lfloor s/4\rfloor\) and the issued outer skin \(Y=\partial_j,\ \lceil 3s/4\rceil\le j\le s\). In (2) we have \(H<j-i\).

For \(Z_u\) obtained from X by independent round \(\Delta/2\) heat, A the three left derivatives of the log Boltzmann weight per X link and \(u_0,U,\eta\) exactly as in SEED10 (4), put
\[
 F_d=E[A\mid Z_u,H_d]-E[A\mid Z_u],\qquad
 W(d)=\int_{u_0}^{U}E\|F_d\|^2\,du .
\]
SEED10 (5) bounds \(2I(X;H_d)-W(d)\) between 0 and \(2\eta\), \(\eta=10^{-6}\). For \(d<l\) the skin Markov property gives
\[
 E[F_d\mid Z_u,H_l]=F_l,\quad
 W(d)-W(l)=\int_{u_0}^{U}E\|F_d-F_l\|^2\,du
                    =2 I(X;H_d\mid H_l)+O(2\eta).                 \tag{6}
\]
There is one X, one heat interval and one original centered force throughout.

The free benchmark is the Gaussian model of linear curls in a slab. For each nonzero spatial frequency there are two transverse modes per color. In infinite normal extent a mode of stiffness \(\kappa=\sum_j(2-2\cos k_j)\) has potential covariance \(e^{-\omega|t-t'|}/(2\sinh\omega)\), by solving the three-term difference equation with diagonal \(2+\kappa=2\cosh\omega\). The tangential curl multiplies its variance by \(\kappa\), preserving correlation. Twice the Gaussian information of two readings is \(-\log(1-e^{-2d\omega})\) per real mode. Formula (1) is its density for three colors, with the full Fourier domain counting the real degrees of freedom. The calculation below obtains this comparison for the Wilson information with a controlled error. It does not assume that unframed Wilson link observations select a common color frame.

### 2. Reduction to one patch and a translated copy

Use the SEED10 §2 patches P of \(R^3\) tangential vertices, with the six-site gaps and margins on each facet. Write N for their number and \(p=3R^2(R-1)-R^3+1\) for the patch cycle rank. Put \(b_X=r_X-Np\), with \(r_X\) the cycle rank of X. The elementary counts in that section give
\[
 \left|N R^3-\mathcal S\right|+ b_X\le C(s^3/R+Rs^2).              \tag{7}
\]
Let V denote the p fresh patch squares in the P-tree frame, namely the two families of vertical squares and the perpendicular bottom squares in SEED10. Here vertical is a direction **within** the facet. Use t for the outward normal to the facet. V is on \(t=0\), and \(V'\) denotes the corresponding array translated to \(t=d\), with its own translated tree. This whole reading belongs to \(H_d\) on either sign of facet, even when the normal coordinate is a spatial direction. All choices of oriented tangential faces can use the same local order at the two planes.

Write \(\mathfrak h\) for differential entropy against probability Haar, \(L_\beta=(3/2)\log\beta+\log(2\pi^2)\), and
\[
                      E_p=-pL_\beta+(3p/2)\log(2\pi e).
\]
We use the following two upper bounds on surface entropy.
\[
 \begin{split}
 \mathfrak h(X)&\le\sum_P\mathfrak h(V)+b_X(-L_\beta+C),\\
 \mathfrak h(X\mid H_d)&\le
            \sum_P\big[\mathfrak h(V,V')-\mathfrak h(V')\big]
                                      +b_X(-L_\beta+C).            \tag{8}
 \end{split}
\]
Indeed the \(r_X\) fresh products are independent under reference Haar by SEED10 (8). At each pin use data processing relative to that reference, then subadditivity, and drop all conditioning except the indicated translated reading in each term. The omitted chord bound uses only unconditional single-face moments after averaging. Products in different patches need no Wilson independence.

For the lower bounds, use the two prisms with tangential intervals \([-1,R]^3\) and respective normal intervals
\[
                 [-M,M],\qquad [-M,d].                            \tag{9}
\]
Use the first for \(\mathfrak h(X)\) and the second for \(\mathfrak h(X\mid H_d)\). In each prism fix all links except those incident to at least one strictly interior vertex. Call this fixed list E. As in SEED10 (9), the prior skeleton and earlier patches are in E except for the current pendant \(\alpha\) joining a boundary vertex to the patch root. In the second prism the pins of \(H_d\) lie in E with one possible exception. On a negative facet, positive links from the outer plane into \(t=d-1\) can be free. Let J be precisely these free pins, empty on the positive facets and in the first prism. They join distinct boundary vertices to distinct interior vertices. For \(d\ge2\) none uses a P vertex or either pendant endpoint. Include them in the boundary-rooted forest. This keeps the endpoint exactly d. A shift to \(d-1\) would change a one-layer asymptotic.

The two corresponding lower bounds, with \(\mathcal H\) empty or \(H_d\), are
\[
      \mathfrak h(X\mid\mathcal H)\ge
                  \sum_P\mathfrak h(P\mid E,\alpha,J)
                            + b_X(-L_\beta-C).                    \tag{10}
\]
Here P in the entropy denotes its raw internal links. The initial skeleton plus one pendant per patch is jointly Haar given \(\mathcal H\) by disjoint vertex sets and vertex gauge invariance. After all patches, the remaining tree extension and chord estimates are as in SEED10. All the prism lower bounds use ordinary averaging over their pins.

### 3. Covariances and the Wilson errors in the patch entropies

For a finite box and a set of allowed edges, consider the orthogonal projection onto curls of potentials on those edges, extended by zero on the other edges. Take all internal faces for the norm. Compress this projection to the listed fresh faces of one or two planes, repeating for three colors. Denote the resulting positive matrix by C, and write \(\mathcal D(C)=\log\det C\). In a pinned prism the allowed edges before forest removal are the links incident to strictly interior vertices. In a fully open box **all** internal links are allowed.

For (9) use \(C_0^D,C_d^D\), respectively, measured at plane 0. For a fully open tangential grid \([0,R-1]^3\) with normal interval \([-M,M]\) measured at 0 use \(C_0^F\). For the same open grid on \([-M,d+M]\) measured at both 0 and d use \(C_{0,d}^F\). The superscripts distinguish the actual pinned prisms and fully open boxes. The needed bounds are
\[
 \begin{split}
  \mathfrak h(P\mid E,\alpha,J)&\ge E_p+\tfrac12\mathcal D(C_*^D)-C,\\
  \mathfrak h(V')&\ge E_p+\tfrac12\mathcal D(C_0^D)-C,\\
  \mathfrak h(V)&\le E_p+\tfrac12\mathcal D(C_0^F)+C R^{5/2},\\
  \mathfrak h(V,V')&\le 2 E_p+\tfrac12\mathcal D(C_{0,d}^F)+C R^{5/2}.
                                                                    \tag{11}
 \end{split}
\]
In the first line use the prism for the corresponding entropy in (10).

**Pinned lower estimates.** The first line uses SEED10 §3. Here are the checks for the changed geometry. Boundary paths have length \(O(R)\), the boundary has \(O(R^3)\) edges and the volume is \(O(R^4)\). Include the pendant, the P tree and J in the forest and complete by shortest paths to this set or the boundary. Each interior vertex has one parent, with paths of length \(O(R)\) to the boundary. At fixed E the forest variables are product Haar by interior vertex transformations. Fixing the pendant and J fixes forest values only. Any values on the full forest are removed by a unique interior gauge with fixed boundary, and any values on its linearization are removed by subtracting a gradient. Thus neither the nonforest density in the transformed boundary coordinates nor the linear curl range depends on the pinned forest labels.

In particular the shifted Gaussian comparison uses all the incident interior columns before forest removal. With boundary logs scaled by \(\sqrt\beta\) in a boundary tree gauge, the event that a norm exceeds \(R^3\) costs \(O(R^{-10})\) by SEED4 (6) and \(O(R^2)\) swaps on each loop. Off this event the comparison in SEED10 (11)–(12) uses only the preceding size and path bounds. In scaled log variables up to \(R^8\) the error in log density before normalization is \(O(R^{28}/\sqrt\beta+R^{20}/\beta)\). The tail has an \(\exp(-cR^{12})\) factor against a Gaussian envelope with integral \(\exp(O(R^4\log R))\), versus normalization at least \(\exp(-C R^{10})\). Consequently the shifted marginal entropy bound there applies with error \(O(1)\) per patch. The exceptional pins still pay the same \(-pL_\beta\) by the one-link cap. The second line of (11) follows by using the first, centered prism translated to \(V'\) and conditioning on the entire forest. At fixed forest values the map from P chords to framed fresh squares is triangular and Haar preserving, including conjugations. Equivalently discard the conditional tree entropy, which is nonpositive, after changing from raw P to its tree and fresh products.

**A spectral floor on the chosen coordinates.** For any of the above matrices
\[
                           cR^{-3} I\preceq C\preceq I .            \tag{12}
\]
The curl incidence matrix D has squared norm at most 16 by extension and restriction of the infinite curl, so its range projection dominates \(DD^*/16\). Keep only the columns of tangential edges at each measured plane, all of which are allowed. The resulting map to the p squares has a right inverse of norm at most \(C R^{3/2}\). Set all vertical edge values to zero. On the bottom plane integrate the prescribed face data in one direction to set the transverse edge values, at norm cost at most R by partial sums. Copy to all heights, at factor \(\sqrt R\), and add partial sums in the vertical coordinate of the prescribed vertical faces with the appropriate signs, at cost at most R. This produces the required curls. For two planes the two input lists are disjoint. This proves (12).

**Open upper estimates.** To compare the two arrays first align them using the transporter from the first root straight to the second. This conjugates all second-plane products together. For a single array omit the alignment. Let A denote the second moment of the scaled shortest logs in this common frame, using the exact transporter for now. Enclose the measured planes and the open comparison box in a larger box of all sides comparable to \(R\), at distance at least R from its walls, for instance side \(6R\) centered on the first patch. Use its pinned projection \(C_B\) on the same face list. In this box join the two trees by the indicated path and use one further path from the first root to the boundary going in the opposite normal direction. This is a tree, completed as above to a boundary-rooted forest. A single common conjugation relates the observed frame to the one in which the forest is set to one. The second line of SEED10 (10) and the action estimate give the following bounds on this whole list.
\[
 A\succeq C_B-C R^{-6} I,\qquad
                       \operatorname{tr}(A-C_B)\le C R^{-1/2}.     \tag{13}
\]
For the first inequality, the \(O(R^3)\) selected logs have per-face linearization error \(O(R^{16}/\sqrt\beta)\) on the central chart. The covariance comparison uses the same shifted Gaussian, then discards the nonnegative contribution of exceptional pins. The common conjugation at fixed forest preserves the three-color covariance.

For the trace, every selected face has projection diagonal at least \(1/2-C R^{-7/2}\) per color by the truncated-walk argument of SEED10 (13). The same central comparison for representatives of each orientation gives \(E\beta\theta_f^2\ge3/2-C R^{-7/2}\) in all six orientations. Here \(\theta_f\) is the Wilson plaquette angle. In the last step of that argument retain the sharper size of the R161b (1) remainder. Its denominator \(\min(4s,\lfloor\beta^{1/12}\rfloor)\) is at least \(cR^4\) under (2). Thus summing the six moments gives at most \(9+C R^{-4}\), using the fourth moment to replace squared angles by twice the plaquette prices. Subtracting the five lower bounds gives \(3/2+C R^{-7/2}\) per orientation. This proves the second inequality in (13) without any extra spacetime symmetry.

As quadratic forms \(C_B\preceq C^F\) for the corresponding smaller open comparison. Indeed the projection form at a face test f is the supremum of \(2(f,d_1v)-\|d_1v\|^2\). Restrict any big-box potential to the smaller box. The pairing stays fixed and the curl norm can only decrease. This comparison needs free edges on the smaller boundary.

It remains to pay for observing two separate frames. Quantize the exact transporter to a net of mesh \(R^{-10}\) in the unit quaternions, using a measurable nearest point Q. A net of size \(O(R^{40})\) suffices by a grid in the ambient cube. Write \(\widetilde V'=Q V' Q^{-1}\) with componentwise conjugation, and let \(\widetilde A\) use these quantized logs. Then
\[
 \mathfrak h(V,V')\le\mathfrak h(V,\widetilde V')+H(Q),\qquad
 H(Q)\le C\log R,\qquad
                 \|\widetilde A-A\|_1\le C R^{-7},                 \tag{14}
\]
where the last norm is trace norm. Retaining Q gives a bijection with Haar-preserving continuous part at each discrete label. The entropy inequality follows by the chain rule even though Q can depend on the field. For logs the conjugation is exactly a rotation off a null cut locus. The change is bounded by \(C R^{-10}\) times their norm. Apply the outer-product trace norm bound and \(E\|\sqrt\beta\log(V,V')\|^2\le C R^3\). This avoids any entropy charge for conditioning on an exact continuous transporter.

For either upper bound take \(S_+=A-C_B+C R^{-6}I\succeq0\) from (13) and add the absolute matrix value of the perturbation in (14) if needed. The sum has trace \(O(R^{-1/2})\). The actual comparison moment is bounded above by \(C^F\) plus this sum. By (12) and \(\log(1+x)\le x\), the log determinant excess is at most \(C R^3 R^{-1/2}\). Gaussian maximum entropy in scaled log coordinates, using the uncentered second moment and the Haar log Jacobian bounded above by \(-L_\beta\) per edge, proves the upper lines of (11).

### 4. The linear slabs with the actual lateral edges paid

To evaluate \(C_0^D,C_d^D\), replace each by a slab on the R-vertex tangential grid with open lateral sides and the same normal interval. Impose zero tangential potential at its two normal endpoints. Leave the normal links free. Call these model projections \(C_0^L,C_d^L\) after compression. We have
\[
       0\le \mathcal D(C_*^L)-\mathcal D(C_*^D)
                                         \le C R^2 M\log R .       \tag{15}
\]
For the upper form comparison restrict a true prism potential to the smaller tangential grid. Its endpoint tangent values vanish and fewer faces enter the energy. For the opposite bound constrain the lateral slab potential to zero on tangential edges touching the lateral rim and on normal links based on that rim. This loses at most \(C R^2M\) columns. Extend by zero to the larger prism. Every newly added face has zero curl, and all used links are allowed there. The smaller range projection so obtained lies below the true prism form and loses rank at most \(C R^2M\) from the larger model projection. This remains true on the compressed list. Thus the positive difference between \(C_*^L\) and \(C_*^D\) has at most that rank. Equation (12) bounds the relative log determinant cost by \(O(\log R)\) per lost direction. No claim of uniform closeness in operator norm is needed.

For the lateral models and the fully open models the energy is a sum of
\[
     \sum_t\|D_s a_t\|^2+
                    \sum_t\|a_{t+1}-a_t-G_s b_t\|^2 ,              \tag{16}
\]
where the first sum covers the planes and the second covers the intervening steps. Here \(G_s,D_s\) are the tangential gradient and curl on the open R-grid, with \(a_t\) tangent edges and \(b_t\) normal edge values. The subscript s in these two operators denotes spatial directions of the slab only. The observations are \(D_s a_t\) restricted to p fresh rows. Longitudinal modes give zero readings and can be set to zero when optimizing the projection. Thus the compressed form is the covariance of the indicated linear readings in the Gaussian on transverse modes with quadratic action one half of (16). This also follows from the projection supremum in §3 and needs no normalization on a gauge kernel.

For details use indices \(n\in\{0,\ldots,R-1\}^3\), \(k_j=\pi n_j/R\). In each coordinate use normalized vertex cosines \(\cos(k_j(x+1/2))\) and edge sines \(\sin(k_j(x+1))\), the latter only for \(n_j>0\). The forward difference multiplies a vertex mode by \(-2\sin(k_j/2)\) in the edge basis. On products, the derivative is exterior multiplication by this vector in the active axes. With
\[
        b_n=(\#\{j:n_j>0\}-1)_+,\qquad
        \kappa_n=\sum_j4\sin^2(k_j/2),\qquad\omega_n=\omega(k),
\]
there are \(b_n\) transverse real modes per color with squared curl multiplier \(\kappa_n\). The zero index has none. The normalized images under curl form an orthonormal basis of the p-dimensional tangent curl range. Indeed on the active axes the kernel on edges is the gradient line, and the only zero-index vertex mode is constant. Restricting that range to the fresh coordinates gives a fixed invertible p by p matrix B by the row construction in (12). It is the same at every plane in the local coordinate convention.

Define the common log determinant per plane including colors
\[
 \mathcal B_R=6\log|\det B|+
       3\sum_{b_n>0} b_n\log\!\left(\frac{\kappa_n}{2\sinh\omega_n}\right),
 \qquad
 T_R(x)=\sum_{b_n>0} b_n[-\log(1-e^{-2x\omega_n})].                 \tag{17}
\]
The matrix B is used only to cancel identical coordinate changes. There is no need to estimate its determinant. The finite-slab log determinants are
\[
 \begin{split}
 \mathcal D(C_0^F)&=\mathcal B_R+O(T_R(M)),\\
 \mathcal D(C_0^L)&=\mathcal B_R+O(T_R(M)),\\
 \mathcal D(C_d^L)&=\mathcal B_R-3T_R(d)+O(T_R(M)),\\
 \mathcal D(C_{0,d}^F)&=2\mathcal B_R-3T_R(d)+O(T_R(M)).
 \end{split}                                                       \tag{18}
\]

To verify the endpoint factors, in one transverse mode write \(\omega=\omega_n\). For a plane at distances u,v from the two endpoints, its potential variance for two Dirichlet endpoints is
\[
 \frac{\sinh(u\omega)\sinh(v\omega)}
          {\sinh\omega\,\sinh((u+v)\omega)} .
\]
For two free endpoints it is
\[
 \frac{\cosh((u+1/2)\omega)\cosh((v+1/2)\omega)}
          {\sinh\omega\,\sinh((u+v+1)\omega)} .
\]
For free left and Dirichlet right it is
\[
 \frac{\cosh((u+1/2)\omega)\sinh(v\omega)}
          {\sinh\omega\,\cosh((u+v+1/2)\omega)} .
\]
These are obtained by taking the indicated left and right solutions of the recurrence, multiplying their values at the source and dividing by the constant discrete Wronskian. The free ghost value equals the adjacent endpoint, yielding the half-step shift. For instance the left solution \(f\) and right solution g give denominator \(f(t+1)g(t)-f(t)g(t+1)\) by the unit source equation.

Relative to \(1/(2\sinh\omega)\) the first expression at \((M,d)\) gives \((1-e^{-2M\omega})(1-e^{-2d\omega})/(1-e^{-2(M+d)\omega})\). The first two expressions at \((M,M)\) have only distant corrections. For the pair in \([-M,d+M]\), take the variance at d with free endpoints, then the conditional variance at zero given d. The latter has free left and Dirichlet right at distances \((M,d)\). Their product gives one factor \(1-e^{-2d\omega}\) relative to two infinite-line variances. Every other log correction is bounded in magnitude by a constant times \(-\log(1-e^{-2M\omega})\), including the plus signs from the cosh factors. Multiplying each plane by its corresponding curl and B factors proves (18).

### 5. Squeezing both Wilson entropies

Combining (11), (15) and (18), put
\[
        D_R=E_p+\tfrac12\mathcal B_R,\qquad
        \mathcal E_R=R^{5/2}+R^2 M\log R+T_R(M).
\]
For the unconditioned entropy the patch term is between \(D_R\pm C\mathcal E_R\). For the conditioned case the lower patch term in (10) is at least \(D_R-(3/2)T_R(d)-C\mathcal E_R\). In (8) the **joint** upper and the **singleton** lower give
\[
  \mathfrak h(V,V')-\mathfrak h(V')
                      \le D_R-\tfrac32T_R(d)+C\mathcal E_R .
\]
Thus
\[
 \begin{split}
 \mathfrak h(X)&=N D_R-b_X L_\beta+O(N\mathcal E_R+b_X),\\
 \mathfrak h(X\mid H_d)&=N(D_R-\tfrac32 T_R(d))-b_X L_\beta
                                             +O(N\mathcal E_R+b_X),\\
           2I(X;H_d)&=3N T_R(d)+O(N\mathcal E_R+b_X).              \tag{19}
 \end{split}
\]
In particular \(\log\beta\) cancels even on the omitted chords, with no upper constraint on \(\beta\). The common-frame entropy charge is paid once per patch. Every Wilson-specific approximation is inside the displayed error. The projection, mode calculation and the conjugation-preserving change at a given discrete index are exact.

For \(1\le x\le M\),
\[
 \left|\frac{3T_R(x)}{R^3}-G(x)\right|\le \frac{C}{R x^2},
 \qquad T_R(x)\le C(R/x)^3.                                       \tag{20}
\]
Indeed on the positive octant the integrand without the multiplier six is decreasing in each coordinate. With step \(\pi/R\), the sum over all three indices strictly positive, times the cubed step, is bounded between the integrals on \([\pi/R,\pi]^3\) and \([0,\pi]^3\). The strips omitted from the first integral are bounded by \(C/(Rx^2)\) using their two-dimensional sections at zero and \(\omega(k)\ge c|k|\) in the zone. The positive-index multiplicity is two. One zero coordinate has multiplicity one and costs \(O(R^2/x^2)\) before dividing by \(R^3\), by the same section comparison. The octant and mesh factors therefore give exactly (1). The bound on the integral is \(C/x^3\), by scaling the radial majorant. This proves (20), including the treatment of the lowest nonzero modes.

Dividing (19) by \(\mathcal S\), the error relative to the additive scale of (1) is bounded in absolute value by
\[
 C\left(R^{-1/2}+\frac{M\log R}{R}+\frac1{M^3}
                 +\frac1R+\frac R s+\frac1{R d^2}\right).          \tag{21}
\]
Here (7) pays for replacing \(N R^3\) by \(\mathcal S\). The heat endpoints add at most \(2\eta/\mathcal S\). This proves (3) with the choices (2).

### 6. Size of the gain and domain of validity

In (1) the symbol obeys \(|\omega(k)-|k||\le C|k|^3\). The difference of the two integrands upon replacing \(\omega(k)\) by \(|k|\) is bounded up to a constant by \(d|k|^3/(e^{c d|k|}-1)\). The integrated error is \(O(d^{-5})\), and extension of the radial integral to all space costs exponentially little. By expanding the log in a positive series,
\[
  \int_{\mathbb R^3}-\log(1-e^{-2|x|})\,\frac{d^3x}{(2\pi)^3}
       =\frac{1}{8\pi^2}\sum_{n\ge1}n^{-4}=\frac{\pi^2}{720}.
\]
Consequently \(G(d)=\pi^2/(120d^3)+O(d^{-5})\), and \(G(d)\ge c d^{-3}\) for all \(d\ge2\). In (3) the relative error is \(O(H^{-2})\) uniformly, so division gives (4). Taking differences with the additive error retained yields (5). In particular the one-layer loss fraction is \(3/d+O(d^{-2})\) for large d. The **one-step** estimate is sensitive to the normal terminal convention in §2.

Choose any increasing schedule of these widths for the first part of SEED9 (5)–(7). Its actual surviving fraction is \(W(l)/W(d)\) by (6). The estimates give
\[
 \sum_{k}-\log\!\left(1-
   \frac{W(d_k)-W(d_{k+1})}{W(d_k)}\right)
       =\log\frac{G(d)}{G(l)}+O(H^{-2})
       =3\log(l/d)+O(d^{-2}+H^{-2}),                               \tag{22}
\]
where \(d_0=d,\ d_{\rm last}=l\). The first error is an endpoint error even for many steps because the product telescopes. In particular the gain from 2 to H is \(3\log H+O(1)\). The same ratios hold to this precision for a predetermined average over the allowed inner skins, using the common H and replacing \(\mathcal S\) by its mean. Each term retains its own original X and heat observation. In a direct sum the squared norms add with the specified weights.

## Not done / not checked

**GAP:** The area-normalized leading term in (3) also occurs in the gapless transverse Gaussian benchmark. Equation (22) quantifies short-distance loss of modes. At the end of this window the integrated force still has size comparable to \((s/H)^3\), while the goal in SEED9 requires an absolute small terminal pairing. Even an extension of the leading power to widths comparable to s would require examining the constants and the changed geometry. No control of the opposite signed response or of the other seven masks is implicit in (22).

For an issued family one may, once sufficiently large, take the largest H permitted by (2) jointly at each actual cutoff and outer index. If both \(s,\beta\) diverge, so does this H, without a relative rate assumption. Keep \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed physical L and the exact integer fit for SEED2 where used. Any later estimate must be on the same issued indices in the stated order, for example eventual cutoff success at frequently returned outer indices jointly for all costs. The matching, reconstruction, parity and divergence assumptions of the physical application remain. Nothing here proves a physical seed or a continuum mass gap.

## Resume here

The leading benchmark suggests subtracting the known free ratio \(G(l)/G(d)\) when testing the **actual** surviving force on the next annulus. A useful additional input would be a summable bound on the positive errors of such comparisons beyond (2), plus a genuinely infrared gain or an effective bound on the signed terminal response. The source of the strong restriction in (2) is the use of very wide tangential patches and the uniform scaled-log comparison on a larger box. The exposed cost in (21) separates this issue from the exact normal transfer calculation.
