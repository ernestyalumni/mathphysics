# YM-R238 | Seven-link conditional blocks and a second integration on the Wilson field

## Result

One can eliminate a positive proportion of the remaining links after the matching of YM-R232, on the original periodic four-dimensional Wilson field. The conditional Poincaré coefficient of a seven-link block is at most
\[
        C_{\max}(t)=\frac{1+(1+t^2/2)e^{3t}}3 .                       \tag{1}
\]
The constant is independent of the volume and every exterior link. It uses a comparison of six integrated spin factors to **one linear tilt** with an oscillation bound on the remaining log weight. In particular the conditional entropy of these blocks can be paid from the energy allowance of the actual optimizing families in YM-R227 at \(t\sim a\log M\), \(0<a<2/3\), without any additive entropy error, even for the shortest stride of that test. This is a statement about the conditional cost. The induced energy on the remaining coordinates contains derivatives of the block laws.

The second integration yields a sufficient absolute strip test on a marginal with at most \((3-3/103)\) links per site by an elementary independent-set argument. Better packings can be used unchanged. The required estimate on this new marginal has not been proved. The calculation does not iterate automatically.

## Labels

**conjectured**. Paper derivation on even periodic boxes without a gauge choice. We use the matching and the tilted covariance estimate of YM-R190 Section 3, the first-eigenvalue estimate of YM-R201 (1) with its prior source recorded in YM-R211, and the probability and information setup of YM-R227 and YM-R232. The chord comparison, seven-link derivative and full block energy are given below. No measurements or formal replay.

## Evidence

### 1. A product conditional law

Use sides \(m,2m,2m,2m\), \(m\ge8\) even, coupling \(t>0\), and the Wilson probability \(\mu\) against product probability Haar with price \(t(1-\operatorname{ReTr} U_p/2)\) on each plaquette. The metric is the product of unit round quaternion metrics. Let the number of sites be \(V_4\). The matching of YM-R190 selects \(V_4\) links out of \(4V_4\). There is one selected link per face. For each selected link \(e\) the six incident faces give 18 distinct residual links, since there are no short identifications on these periods. Write \(\mathcal R_e\) for this list.

Choose a collection of residual links called centers, with at most one center in each \(\mathcal R_e\). A residual link is in six such lists. The graph on residual links joining two that occur in a common list has maximum degree at most \(6\cdot17=102\). Repeatedly keeping one vertex and removing it and its remaining neighbors gives at least \(3V_4/103\) centers. Every center is assigned the six selected links whose lists contain it. These seven links form a block. Other selected links form singleton blocks. Call the remaining residual links the exterior \(z\). They have marginal \(\rho\).

Assign a face to the block of its selected link. Every face then depends only on the exterior and its own block. In particular each seven-link block has 36 distinct faces. Of these, six contain the center. For a fixed \(z\) the block variables are conditionally independent. In a seven-link block denote the center by \(x\), the selected spins by \(y_i,\ 1\le i\le6\). Its conditional density against Haar, up to normalization, is
\[
         \exp\left(t\sum_{i=1}^6 y_i\cdot(v_i+O_i x)\right).
                                                                    \tag{2}
\]
For each \(i\) the five routes avoiding the center give a sum \(v_i\) of five unit vectors. The one remaining route is \(O_i x\) with \(O_i\) an orthogonal real matrix. Left and right multiplication by fixed unit quaternions and inversion are real orthogonal, so this covers every orientation. The coefficients depend only on \(z\). Overall site transformations act on the transport sums by endpoint rotations and preserve these conditional laws in the equivariant sense.

### 2. A uniform comparison for the center

Write \(j(s)=\int_{S^3}\exp(s y_1)d\sigma(y)\) with \(\sigma\) probability Haar. The marginal in \(x\) has log density up to a constant
\[
      F(x)=\sum_i\log j(t|x+O_i^*v_i|).
\]
Let \(a_i=|v_i|\), choose a unit \(n_i\) so \(O_i^*v_i=a_i n_i\) (any unit vector if \(a_i=0\)), and write \(u=n_i\cdot x\). With \(a=a_i\), put
\[
 A=\max(1,a),\quad B=\min(1,a),\quad
 R(u)=\sqrt{1+a^2+2au},\qquad
             b(a)=\frac{B^2}{2A}.
\]
The line joining the endpoint values of \(R\) on \([-1,1]\) is \(A+Bu\). Its excess satisfies the exact identity
\[
          R(u)-(A+Bu)=\frac{B^2-(R(u)-A)^2}{2A}
                         \in[0,b(a)].                             \tag{3}
\]
This includes \(a=0,1\). For a function of \(u\) write \(\mathcal C\) for linear interpolation of its two endpoint values. Put \(f(u)=\log j(tR(u))\). Then
\[
                  0\le f-\mathcal C f\le t\,b(a).
\]
The first inequality follows from concavity of \(q\mapsto\log j(t\sqrt q)\) in YM-R190 Section 3 and the affine formula for \(R^2\). For the second, \(s-\log j(s)\) is increasing and concave on \([0,\infty)\), since \((\log j)'(s)\le1\) and \((\log j)''\) is a variance. Composing with \(tR(u)\) preserves concavity. Subtract the chord for this composition and use (3). This avoids a logarithmic loss near a vanishing transport sum.

The sum of the six chords is affine in \(x\). Hence the center law is a single spherical tilt reweighted by a log density of oscillation at most \(t B_b\), where
\[
              B_b=\sum_{i=1}^6 b(a_i)\le3.
\]
For two probability laws with relative density \(w>0\), comparison of the variance by its infimum over constants, and of the gradient integrals in the other direction, costs at most \(\sup w/\inf w\) in their Poincaré coefficients. By YM-R201 (1) the center coefficient is at most \(e^{t B_b}/3\), even if the affine part has zero slope.

### 3. The joint block coefficient

Write \(\mathbb E_x\) for expectation over \(y\) conditional on \(x,z\). For a real smooth test \(f\), differentiate \(g(x)=\mathbb E_x f\) along a unit tangent \(v\). Then
\[
 dg[v]=\mathbb E_x d_x f[v]
         +t\sum_i {\rm Cov}_x(f,y_i\cdot O_i v).
\]
The \(y_i\) are independent tilted spins, each with covariance at most \(I/4\) and Poincaré coefficient at most \(1/3\). Hence the variance of their summed scalar observations is at most \(6/4\), and product variance gives
\[
  |dg| \le (\mathbb E_x|d_x f|^2)^{1/2}
          +\frac{t}{\sqrt2}(\mathbb E_x|d_y f|^2)^{1/2}.
\]
The squared right side is bounded by \((1+t^2/2)\mathbb E_x|df|^2\). Decompose variance into conditional variance and the variance of \(g\), using the center estimate just obtained. The conditional coefficient of the full block is bounded by
\[
                 C_b(z)=\frac{1+(1+t^2/2)e^{t B_b}}3
                       \le C_{\max}(t).                            \tag{4}
\]
For a singleton \(C_b=1/3\) works. Below any smaller proven positive measurable bound \(C_b\) on a block coefficient may replace these choices. Use invariant bounds under the indicated gauge action.

### 4. The cost of differentiating the exterior marginal

Let \(\ell_b\) denote the log of the unnormalized face weight of block \(b\), and \(Y\) all block variables. For an exterior tangent \(v\), let \(s_{b,v}=d_z\ell_b[v]\) and define the symmetric positive semidefinite form
\[
         V_b[v,v]={\rm Var}_b(s_{b,v})
\]
using the conditional block law given \(z\). Define a positive exterior metric coefficient and a diagonal lower bound by
\[
 \begin{split}
      W^{-1}&=I+4\sum_b C_b V_b,\\
      B_e^{-1}&=1+4t^2\sum_b n_{be} C_b\min(108,36C_b).
 \end{split}                                                       \tag{5}
\]
Here \(n_{be}\) counts the faces of block \(b\) containing exterior link \(e\), so \(\sum_b n_{be}=6\). The product metric identifies tangent and cotangent. The notation \(B_e\) for the link coefficient is separate from the chord sum \(B_b\) for a block. We have \(W\succeq\operatorname{diag}(B_e)\). In fact let \(L_b(v)=\sum_e n_{be}|v_e|^2\). There are at most 36 faces and at most three exterior links per face. Each first derivative of a face in a link direction has magnitude at most \(t\) times that direction's norm, and the mixed derivative with respect to two different links has the corresponding product bound. This follows by differentiating the quaternion product, also for conjugated factors. Hence
\[
  |s_{b,v}|^2\le108t^2 L_b(v),\qquad
  |d_b s_{b,v}|^2\le36t^2 L_b(v) .
\]
For the second bound, at any internal link the squared derivative costs at most \(6\cdot3\) times the sum of the incident squared exterior speeds times \(t^2\), by Cauchy–Schwarz. A face has at most two internal links. Apply the variance bound once directly and once by Poincaré to obtain the minimum in (5), then invert the form order. In particular \(B_e\ge (1+2592 t^2 C_{\max}(t))^{-1}\).

Let \(h\) be a smooth positive invariant likelihood on the field, with \(\log h\) of oscillation at most \(\log2\) on each whole block when all other links are fixed. Put \(g(z)=\mathbb E[h\mid z]\). Write \(\mathbb E_b\) for the conditional average of one block with everything else fixed. The block law depends only on \(z\), and
\[
 {\rm Var}_b h\le C_b\mathbb E_b |d_b h|^2
           \le8 C_b(\mathbb E_b h)\mathbb E_b|d_b\sqrt h|^2 .
\]
By \(\log u\le u-1\), \({\rm Ent}_b h\le{\rm Var}_b h/\mathbb E_b h\) for homogeneous entropy. Tensorize over the conditionally independent blocks, and use the entropy chain rule. Thus
\[
 {\rm Ent}_\mu h\le {\rm Ent}_\rho g+
                   8\int\sum_b C_b |d_b\sqrt h|^2d\mu.             \tag{6}
\]
For the derivative write \(\mathbb E_z\) for conditional expectation over \(Y\). Then
\[
 d\sqrt g[v]=\frac{\mathbb E_z (\sqrt h\,d_z\sqrt h[v])}{\sqrt g}
                +\frac{\sum_b{\rm Cov}_z(h,s_{b,v})}{2\sqrt g}.
\]
Each covariance equals the average of the single-block covariance by conditional independence. By Cauchy–Schwarz in that block and then over all other blocks its absolute value is at most
\(\sqrt{8C_b V_b[v,v]\,g\,\mathbb E_z|d_b\sqrt h|^2}\).
Consequently
\[
 |d\sqrt g[v]|^2\le
 \langle v,W^{-1}v\rangle\left(\mathbb E_z|d_z\sqrt h|^2+
                               \tfrac12\mathbb E_z|d_Y\sqrt h|^2\right).
\]
Indeed the factor four in (5) reserves one half of the block energy here. Taking the supremum of the quotient and integrating yields
\[
 E_W(\sqrt g):=\int\langle d\sqrt g,Wd\sqrt g\rangle d\rho
                \le\int (|d_z\sqrt h|^2+\tfrac12|d_Y\sqrt h|^2)d\mu. \tag{7}
\]
All covariances refer to the original block law. Both the marginal and its differentiated conditional integral are invariant in the appropriate variables, by the isometric action of endpoint gauges. Measurability of a metric suffices for (7).

### 5. Applying the entropy budget

Use \(\Gamma_{\rho,W}(\theta)\) as in YM-R232 (2), namely the supremum of the mean \({\rm Ent}_\rho g_i-\theta E_W(\sqrt{g_i})\) over positive smooth invariant densities of mean one and finite positive priors of sum one with pointwise weighted mean density one. The diagonal choice \(B\) in (5) gives a larger upper bound. No regularity of a metric beyond that in (7) or heat kernel for it is needed. If a full-field ensemble \(h_i\) has this pointwise mean property, its conditional averages \(g_i\) also have it. For \(\theta\ge16 C_{\max}(t)\), inequalities (6) and (7) therefore give
\[
             \bar D_\mu\le \theta\bar E_\mu+\Gamma_{\rho,W}(\theta)  \tag{8}
\]
whenever each member has the stated block oscillation. Here \(\bar E_\mu\) is the mean square-root gradient energy with the original product metric.

Use the original information \(I_u\) between the slice at zero and the two spatial slices at times \(\pm u\), taking just one slice at \(m/2\). For \(1\le u<v\le m/2,\ d=v-u,\ 0<q<1\), set \(\alpha=qd\) and \(\theta=\alpha^2/(32t)\). Suppose
\[
                \alpha\ge2800t,\qquad \theta\ge16C_{\max}(t).
                                                                    \tag{9}
\]
With the weight \(1/2\) on \([-1,1]\), YM-R232 Section 5 gives \(|\nabla_e\log h_i|\le72t/\alpha\) at the full-field maximizer of YM-R227. Changing at most seven spins costs at most \(7\cdot72\pi t/\alpha<\log 2\). Apply (8) at this maximizer. Its energy is at most \(t Q_w\bar D_\mu/\alpha^2\) with \(Q_w<16\), so \(\bar D_\mu\le2\Gamma_{\rho,W}(\theta)\). Projection and the actual-label restart in YM-R227 now give
\[
                     I_v\le q I_u+2(1-q)\Gamma_{\rho,W}(\theta).    \tag{10}
\]
The finite-step hypotheses (9) concern the distance in this one step. No assertion of bounded oscillation is needed for the true conditional probabilities of the time-zero labels.

Use the distances in YM-R227 (9), \(q=1/64\), \(J=\lceil\log_2\log_2 m\rceil,\ N=2^J,\ m\ge16N\). At fixed \(L\), \(m=LM\), \(t\sim a\log M\) with \(0<a<2/3\), the shortest \(d_J\) is bounded below by a positive constant times \(m/\log m\). Thus \(\theta_J\) is at least a positive constant times \(M^2/(\log M)^3\), whereas \(C_{\max}(t)\le M^{3a+o(1)}\). Both requirements in (9) hold eventually for every distance on the list. The entire weighted bound of YM-R227 (9) follows with the substitution \(\Gamma_{\rho,W}(q^2d_j^2/(32t))\) for its heat costs. The same sufficient condition as YM-R232 (8), now for this new marginal and form, would imply the desired six-percent hits. In particular it needs simultaneous estimates on arbitrarily fine meshes at each of arbitrarily large fixed multipliers, with common bounded decaying profile.

## Not done / not checked

GAP: the absolute cost on the exterior field remains unbounded by this argument in the required uniform sense. The small branch of (5) matters because test gradients can be concentrated on rare exteriors. Also the new marginal is an interacting measure with products of block partition functions. Its conditionals are different from (2). The upper bound in (1) gives no obstruction at larger slopes. This paper calculation proves no running-coupling seed, continuum theory or physical mass gap.

## Resume here

Estimate the block metric when the exterior permits small total face price in a block, and bound the probability and effect of unfavorable sets. A useful comparison must account for the entropy of the remaining field and the energy of the same likelihoods.
