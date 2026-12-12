# YM-R261 | Joint inverse moments for open Wilson chains of up to three centers

## Result

Fix the open packing in YM-R256 Section 8 with \(J=3\). Use even periods \((m,2m,2m,2m)\), \(m\ge8\), and the periodic fundamental \(SU(2)\) Wilson weight with face prices \(t c_p=t(1-\operatorname{ReTr}(U_p)/2)\). Fix \(D_0\) with \((\log t)/m\le D_0\), and take \(t\ge100\). Each face belongs to the block of its unique selected link. For block \(b\) write \(E_b\) for the minimum sum of its face prices with the factor \(t\) omitted, minimizing all its internal links at fixed exterior. There are conditional Poincaré coefficients in the unit round metrics satisfying
\[
 \begin{aligned}
  C_b&\le A/t && (E_b\le2),\\
  C_b&\le P(t)e^{5tE_b/16} && (E_b>2),\\
  C_b&\le Q(t)e^{(4+\beta)t} && \text{always},
        \qquad \beta=\frac{18}{7}(1-2/\pi).
 \end{aligned}                                                       \tag{1}
\]
Here \(A\) is a finite absolute constant and \(P,Q\) are fixed polynomials with positive coefficients. They and \(A\) are independent of the exterior, \(m,t,D_0\) and the choice of cuts in the stated geometry. The proof of the first bound uses compactness. These estimates include singleton blocks.

Take the variance version of the exterior energy form in YM-R256. For \(f_b\) assigned faces and \(n_{be}\) of them containing exterior link \(e\), use
\[
 B_e^{-1}=1+4t^2\sum_b n_{be} C_b\min(3 f_b,36 C_b).
                                                                    \tag{2}
\]
Under the original exterior marginal \(\rho\), for every \(1\le p<16/5\),
\[
 \sup_e\|B_e^{-1}\|_{L^p(\rho)}\le K_p,\qquad
 \sup_e\|(B_e^{-1}-A_0)_+\|_{L^p(\rho)}\le K_p e^{-c_p t},
       \qquad A_0=1+864 A^2 .                                       \tag{3}
\]
The constants may depend on \(D_0,p\), with \(c_p>0\). Products on disjoint incident block sets are controlled in Section 7. This applies to the fixed packing that improves the retained link count of YM-R245 with a bounded forest. The variance argument retains the original entropy time eventually at the program's leading logarithmic slope. No absolute exterior entropy bound is asserted.

## Labels

**conjectured**. Paper calculation using the single-center estimates in YM-R239 and YM-R241, the uniform comparison in YM-R244, the packing, score and variance arguments in YM-R252 and YM-R256, and the unconditioned face moment in YM-R174. The singleton bound uses YM-R201, and the entropy-time application uses YM-R238 (3). No measurements or formal replay.

## Evidence

### 1. A compact localization lemma

We give details of the uniformity argument used twice below. On a fixed product of unit three-spheres suppose \(\Phi\) ranges over a compact family in \(C^2\) with the following properties.

* For every allowed parameter the maximum is unique and its intrinsic Hessian is negative definite.
* At each other critical point, \(\Delta_S\Phi>0\) for some subset \(S\) of the sphere factors. Here \(\Delta={\rm div}\nabla\).

Then the Poincaré coefficient for \(e^{t\Phi}\) times product probability Haar, after normalization, is at most a common constant divided by \(t\) for \(t\ge1\).

Indeed the maximum depends continuously on the parameter, by compactness and uniqueness. In normal coordinates at that maximum, on a common small Euclidean ball \(B\) of dimension \(n\), the coordinate Hessian of \(\Phi\) is uniformly negative definite. The metric is uniformly comparable to Euclidean and the chart volume density \(J\) and its reciprocal are bounded, with bounded log derivatives through order two. Fix the common radius \(r_0\) first. Uniform negative definiteness and the zero gradient at the center imply a uniform positive gradient lower bound on the annulus between radii \(r_0/2\) and \(r_0\) by integration on each radius. For all large \(t\), write \(\psi=t\Phi+\log J\) and \(Z_B=\int_B e^\psi\). Then
\[
 D^2\psi\preceq-c t I,\qquad
          Z_B\ge c' t^{-n/2}\sup_B e^\psi,
\]
by integrating on the ball of radius \(t^{-1/2}\) about the maximum of \(\psi\) and using the Hessian bound in absolute value. Indeed a maximizer in the closed ball at distance \(d\) from its center must satisfy \(0\le -ctd^2/2+C d\) by concavity of \(\Phi\) and the gradient bound on \(\log J\). It is within \(O(1/t)\) of the center for large \(t\), so the integration ball fits.

For the local coefficient use the two-copy variance formula. With \(z=(1-s)x+sy,\ w=y-x,\ z'=sx+(1-s)y\), Cauchy on the straight line gives
\[
 |f(x)-f(y)|^2\le \pi\int_0^1\sqrt{s(1-s)}\,|w|^2|df(z)|^2 ds .
\]
Strong concavity gives \(\psi(x)+\psi(y)\le\psi(z)+\psi(z')-ct s(1-s)|w|^2\). The map to \((z,w)\) has unit absolute Jacobian. For \(s\) outside \([1/4,3/4]\), bound the squared distance times the Gaussian by \(C/[t s(1-s)]\) and integrate \(e^{\psi(z')}\) in \(w\) at cost at most \(2^n Z_B\), since \(z'=z+(1-2s)w\). In the middle range use \(\sup e^\psi\) and integrate the squared distance times the Gaussian at cost \(O(t^{-n/2-1})\). Integrating the weight in \(s\) and dividing by the normalizations gives a local coefficient \(O(1/t)\).

The portion outside the concentric ball of half that radius is covered uniformly by finitely many patches where either the full gradient is bounded away from zero or a specified partial Laplacian is strictly positive with a fixed margin. This follows by compactness on the product of parameter and spin spaces. Use smaller patches still covering and smooth spin cutoffs equal to one on the smaller patches, with uniform derivative bounds. One can take each larger patch a product of a parameter neighborhood and a spin neighborhood and use its cutoff only on that parameter neighborhood. For any function \(u\) supported in such a patch,
\[
 \int |\nabla_S u|^2 e^{t\Phi}
 \ge\int\left(\tfrac{t^2}4|\nabla_S\Phi|^2
                      +\tfrac t2\Delta_S\Phi\right)u^2 e^{t\Phi}
\]
by expanding the square with \(\nabla_S u+(t/2)u\nabla_S\Phi\) and integrating by parts. Take the full set \(S\) on the gradient patches. The right side is at least \(c''t\int u^2 e^{t\Phi}\) for all large \(t\). Apply this to each cutoff times \(f-\bar f_B\), with \(\bar f_B\) the weighted local mean. The integral of \((f-\bar f_B)^2\) outside \(B\) is bounded by \(C/t\) times the full energy plus \(C/t\) times the full integral of \((f-\bar f_B)^2\). Add the local estimate and absorb the last term. Bounded remaining times follow by density comparison with product Haar. This proves the lemma.

### 2. The joint minimum and the low-price estimate

For an open path with \(N=1,2,3\) centers \(x_i\), the density of its \(5N+1\) selected spins \(y_j\) and the centers is proportional to \(e^{t\Phi}\), where
\[
 \Phi=\sum_j y_j\cdot\left(v_j+\sum_{i\sim j} O_{ji}x_i\right),
 \qquad k_j=\#\{i:i\sim j\}\in\{1,2\},\qquad |v_j|\le6-k_j .
                                                                    \tag{4}
\]
The \(O_{ji}\) are orthogonal, fixed by the exterior. Every center has six neighbors, and consecutive centers share exactly one selected spin through two different faces. All estimates allow arbitrary such vectors and rotations. Put \(E=6(5N+1)-\max\Phi\). It is continuous in the exterior and invariant by the face characterization.

Suppose \(E\le2\). At any maximizer \((a_i,b_j)\) set
\[
 u_{ji}=1-b_j\cdot O_{ji}a_i,\quad h_j=6-k_j-b_j\cdot v_j,\quad
 s_i=\sum_{j\sim i}u_{ji},\qquad s'_j=\sum_{i\sim j}u_{ji}.
\]
The nonnegative \(u,h\) sum to \(E\). The ambient gradient in each variable is that spin times a multiplier, respectively \(D_i=6-s_i,\ D'_j=6-s'_j-h_j\). All are at least four. The intrinsic Hessian has diagonal entries the negatives of these multipliers times the identity and mixed blocks of norm at most one on the bipartite edges. The off-diagonal part has operator norm at most \(\sqrt{12}\), by the two degree bounds and Cauchy. The Hessian at this point is strictly negative.

At another critical point suppose all analogous multipliers \(\lambda_i,\lambda'_j\) are nonnegative. Then \(\lambda'_j=|v_j+\sum O_{ji} x_i|\ge |v_j|-k_j\ge6-2k_j-h_j\). Put \(p_i=|x_i-a_i|,\ q_j=|y_j-b_j|\). Dot the difference of ambient gradients with the displacement and sum to obtain
\[
 \sum_i(D_i+\lambda_i)p_i^2+\sum_j(D'_j+\lambda'_j)q_j^2
   =4\sum_{j,i\sim j}(y_j-b_j)\cdot O_{ji}(x_i-a_i)
   \le4\sum_{j,i\sim j}p_i q_j .
\]
Use \(D'_j+\lambda'_j\ge L_j=12-2k_j-s'_j-2h_j\ge4\). Completing the squares in \(q_j\) and using \((\sum_{i\sim j}p_i)^2\le k_j\sum_{i\sim j}p_i^2\), it suffices for uniqueness that
\[
                   s_i+\sum_{j\sim i}4k_j/L_j<6
                       \quad\text{for every }i.                     \tag{5}
\]
The left side is convex on the simplex of all nonnegative \(u,h\) with sum at most two. At zero it is at most \(4(4/10)+2(8/8)=18/5\). Putting two on one \(u\) raises it by at most \(2+1/3\), since the increase in a shared term is \(8/6-8/8\) and the unshared increase is smaller. Putting two on one \(h\) raises it by at most \(8/4-8/8=1\). This gives at most \(89/15<6\) at every vertex. By the strict inequalities in (5) all \(p_i=0\). Then \(\sum_j L_j q_j^2\le0\) gives \(q=0\). Every maximizer has nonnegative multipliers by separate linearity. At any other critical point a negative multiplier gives a positive partial Laplacian, equal to minus three times that multiplier. Section 1 applies on the compact family with \(E\le2\), proving the first bound in (1).

### 3. Interpolating factors at larger prices

In Sections 3 through 6, a coefficient has rate at most \(g\) if it is bounded by a fixed polynomial in \(1+t\) times \(e^{tg}\), uniformly in all the stated data. We use nonnegative rates. Independent products take the maximum rate by variance decomposition. A log density perturbation of oscillation at most \(t u+O(\log(1+t))\) adds at most \(u\), by comparing the variance infimum over constants and the energy using the two density ratios. A conditional rate and a marginal rate can be added when the conditional scores have polynomially bounded variances. Indeed, if \(C_X\) is a marginal coefficient and \(C_Y\) bounds the conditional coefficients given \(X\), then YM-R239 (3) gives
\[
                          C_Y+C_X(1+C_Y V_0)
\]
where \(V_0\) bounds the conditional variance of the directional log derivative for each unit \(X\)-direction. For the conditionals below this follows directly by differentiating (4), since the unnormalized score is \(O(t)\) in bounded dimension. This step only uses the true joint density and its true conditional laws. We use comparisons on the marginal after removing variables, without differentiating the chosen maximizers.

Integrating a selected spin gives \(j(tR)=\int_{S^3}e^{tR y_1}d\sigma(y)\) at the length \(R\) of its field, with probability Haar \(\sigma\). Uniformly for \(0\le R\le6\),
\[
 \log j(tR)=tR+O(\log(1+t)).
\]
Indeed a ball of radius \(1/\sqrt{1+tR}\) at the pole gives a lower bound \(c e^{tR}(1+tR)^{-3/2}\), and the matching upper bound follows by integrating \(\sin^2 u\, e^{tR\cos u}\) using \(1-\cos u\ge 2u^2/\pi^2\) on \([0,\pi]\). In particular when \(R\) stays bounded away from zero the correction is \(-\tfrac32\log(1+t)+O(1)\). Returning any such conditionally independent selected spins costs zero rate, by the tilted-sphere coefficient \(1/3\) of YM-R201 and the score estimate above.

For any path of at least two centers let \(l\) be the number of unshared neighbors at a given center, five at an end and four in the middle. For that center set \(b_j=O_{ji}^*v_j\) on its unshared group and define
\[
         G(x)=\sum_{j=1}^l |b_j+x|,\qquad d=6l-\max G .
\]
Use \(d_i\) to distinguish the centers. For a shared spin write \(e_j=4-|v_j|\). By separately maximizing all summands of (4) after maximizing in \(y\),
\[
                     S=E-\sum_{\rm shared}e_j\ge\sum_i d_i .
                                                                    \tag{6}
\]
These definitions also apply with updated fields and price when a shorter path occurs below.

The one-center log density \(\sum_{j=1}^l\log j(t|b_j+x|)+t z\cdot x\) with \(|z|\le6-l\) admits a coefficient of rate
\[
 H_l(d)\le
 \begin{cases}
     (l-2)/(2(5-d/l))&0\le d\le10,\\
     (l-2)/2 & d>10 .
 \end{cases}                                                        \tag{7}
\]
To see this, retain the two largest \(\min(4,5-|b_j|)\) exactly and interpolate the others as in YM-R241 Sections 1 and 2. Ties are immaterial, and zero vectors give constant factors. That proof already allows any linear tilt in the concave height on a disk. Here the total Lipschitz bound is still \(6t\). With \(r\) the third largest of these truncated defects, their sum is at most \(d\), and the interpolated factors cost at most
\[
             \frac{l-2}{10}
              +\frac{\min((l-2)r,d-2r)}{10(5-r)}.
\]
For \(d\le10\) this is maximized at \(r=d/l\), by the signs of the two derivatives. Each separate interpolation always costs at most \(1/2\). Thus whenever \(D\) bounds every \(d_i\), the largest rate in (7) is bounded by
\[
 h(D)=
 \begin{cases}
    15/[2(25-D)]&0\le D\le10,\\
    3/2&D>10 .
 \end{cases}                                                        \tag{8}
\]
On the first range the five-factor bound dominates the four-factor one and \(h'\le1/30\).

For a shared factor put \(r=|v|=4-e\), \(n=v/r\) if \(r>0\), and let \(z=Ox+O'x'\), so \(|z|\le2\). Replace \(\log j(t|v+z|)\) by the linear tilt \(t\min(1,r/2)n\cdot z\), with zero tilt when \(r=0\). The rate cost is
\[
 B(e)=
 \begin{cases}
       2/r & 2\le r\le4,\\
       2-r^2/4 & 0\le r\le2.
 \end{cases}
 \qquad
 B(e)\le \eta e+b_0,\quad
     \eta=\frac5{16},\quad b_0=2-4\eta+\eta^2=\frac{217}{256}.
                                                                    \tag{9}
\]
Indeed for \(r\ge2\) the excess \(|v+z|-r-n\cdot z\) is nonnegative and equals \((|z|^2-(|v+z|-r)^2)/(2r)\). For \(0<r\le2\) the difference \(|v+z|-(r/2)n\cdot z\) is at least \(r^2/2\), by \((r/2)n\cdot(v+z)\le |v+z|\). Writing \(u=|v+z|\), it is \(u-u^2/4+(r^2+|z|^2)/4\le 2+r^2/4\). At \(r=0\) use \(0\le |z|\le2\). Subtracting \(\eta e\), convexity in \(e\) on the first range reduces to endpoints, and the second range uses \(\eta r-r^2/4\le\eta^2\).

Replacing all shared factors makes the center laws independent with allowed extra linear tilts in (7). Consequently a direct rate for the entire block is
\[
                            h(D)+\sum_{\rm shared}B(e_j).             \tag{10}
\]
Here one can always use \(D=S\), and improve it if (6) leaves less for any individual \(d_i\).

### 4. Removing a center with small unshared price

Consider a center with \(d<4\) and a maximizer \(a\) of \(G\). Write \(\delta_j=6-|b_j+a|\ge0\), so \(\sum\delta_j=d\), \(|b_j|\ge5-\delta_j\). The concave extension of \(G\) to the ball using radicands \(1+|b_j|^2+2b_j\cdot x\) has ambient gradient at \(a\) parallel to \(a\). Its radial component is at least
\[
   \kappa_l(d)=l-d-(l-1)/6-1/(6-d).
\]
Indeed \((a+b_j)\cdot a/|a+b_j|\ge1-\delta_j\) since the other term \((a+b_j)\cdot b_j/|a+b_j|\) is at most five, and \(\sum_j1/(6-\delta_j)\le(l-1)/6+1/(6-d)\) by convexity. Subtracting these reciprocal terms gives the claimed gradient bound. When \(\kappa_l(d)>0\), the supporting plane gives
\[
                 G(x)\le G(a)-\kappa_l(d)|x-a|^2/2 .
\]
Whenever \(\kappa_l(d)>0\), this makes the maximizer \(a\) unique and a measurable function of the exterior by compactness.
Now condition on the incident shared spins. Their linear contribution to the center is \(z\cdot x\) with \(|z|\le6-l\), before multiplication by \(t\). Therefore
\[
 0\le\max_x(G(x)+z\cdot x)-G(a)-z\cdot a\le
                  L_l(d)=\frac{(6-l)^2}{2\kappa_l(d)} .             \tag{11}
\]
After integrating the center and its unshared spins, compare the marginal on the remaining variables to the one with that center fixed at \(a\). Indeed the log of the integral is \(t\max_x(G(x)+z\cdot x)+O(\log(1+t))\) uniformly, by the estimate for \(j\) and integration on a cap of radius \(1/t\) at a maximizer of this \(6\)-Lipschitz function. Hence the oscillation costs rate \(L_l(d)\) on the marginal. This is a one-sided interval in (11), so one copy of \(L_l(d)\) suffices.

In the comparison law each formerly incident shared field has \(v_j\) replaced by \(v_j+O_{ji}a\) of norm at most five. The affected selected spins remain in the smaller blocks. At an end the result is a shorter path, and removing the middle of a trio gives two independent single-center blocks. Let \(E'\) be the sum of the minimum prices of the remaining blocks in this comparison law. Maximizing (11) together with all remaining terms gives
\[
                         E-d\le E'\le E-d+L_l(d).                    \tag{12}
\]
The unshared groups that disappear account for \(6l\) faces. Derivatives in the variance descent act on the true law before this comparison, as in Section 3.

### 5. The conditional coefficient at an end

If \(l=5,\ d\le12/5\), the rate of the removed conditional law in Section 4 is zero, uniformly for every \(|z|\le1\). We prove this without assuming alignment of \(z\) or of the neighboring center.

All radii \(|x+b_j|\ge4-\delta_j\ge8/5\). The central density after integrating the five selected spins is therefore comparable within a fixed factor, after normalization, to \(e^{t\Psi}\) for \(\Psi=G+z\cdot x\), by Section 3. Each radius lies in \([8/5,6]\), so the common factor \((1+t)^{-15/2}\) for the five integrations cancels after normalization. For its concave extension, let
\[
 v=\nabla_{\rm amb}\Psi=\sum_j b_j/|x+b_j|+z,\qquad
 A_x=-D^2_{\rm amb}\Psi=\sum_j b_j b_j^*/|x+b_j|^3
\]
at sphere points. Then with \(a\) as in Section 4,
\[
 a\cdot v\ge \frac{25}{6}-\frac{21}{20}d-1\ge\frac{97}{150},
 \qquad
 {\rm tr}_{T_x} A_x\le\sum_j1/|x+b_j|
              \le 1+1/(4-d)\le13/8 .                               \tag{13}
\]
For the trace bound project \(b_j+x\) onto the tangent space and use convexity for the sum of reciprocals. To verify the first bound write \(R=6-\delta_j\), \(r=|b_j|\), \(c=a\cdot b_j=(R^2-1-r^2)/2\). For \(c\ge0\), \(c/|x+b_j|\ge c/6\ge5/6-\delta_j\). For \(c<0\) use the lower bound \((R^2-1-r^2)/(2(r-1))\), decreasing up to \(r=5\) since \(r>1,\ R^2>2\). At five it is \(5/4-3\delta_j/2+\delta_j^2/8\), at least \(5/6-21\delta_j/20\) since the difference is a quadratic with positive leading coefficient and negative discriminant. This proves (13).

At a critical point \(v=\lambda x\), (13) rules out \(\lambda=0\). Positive \(\lambda\) implies a unique global maximum by the supporting plane, with negative definite spherical Hessian \(-A_x|_{T_x}-\lambda I\). For negative \(\lambda\), \(|\lambda|\ge\lambda (a\cdot x)=a\cdot v\ge97/150\). The spherical Laplacian equals the tangential trace of the ambient Hessian minus \(3x\cdot v\). This gives \(\Delta\Psi\ge3(97/150)-13/8>0\). A maximum exists, so Section 1 applies. The family is compact in \(C^2\) because the radii have a uniform positive lower bound and the parameter constraints are closed. Restoring the five conditional spins by Section 3 costs zero rate. This establishes the end estimate, including \(d=0\) and \(d=12/5\).

For later use the following are rational bounds, with decimals denoting exact values.
\[
 \begin{array}{ll}
 L_5(d)\le0.12+0.08d,\quad L_5(d)\le0.31
                              & (0\le d\le12/5),\\
 L_4(d)\le0.60+0.42d          & (0\le d\le7/4).
 \end{array}                                                        \tag{14}
\]
Each reciprocal in (11) is increasing and convex on its indicated range, with positive denominator. The endpoint values for \(L_5\) are \(3/25\) and \(45/149\), and for \(L_4\) they are \(3/5\) and \(136/103\). Thus (14) follows by secants.

### 6. Total rate at \(E>2\)

For a single-center block of price \(u\), YM-R239 (1) and YM-R241 (3) through (5) give rate zero for \(u\le81/20\), and at most \(u/8\) always. These facts cover all vector lengths in (4) for a star, including zero. The following cases prove a rate at most \(\eta E\) with \(\eta=5/16\), where \(E\) always refers to the initial block.

Remove any available end with current \(d\le12/5\) while at least two centers remain. Recompute the unshared prices after each removal. Section 5 and the marginal comparison add at most \(L_5(d)\) at each step. Stop if only one center remains or neither end qualifies. There are at most two removals. If both ends qualify one can choose either. An eligible end does not need to remain eligible after its neighbor is removed.

**One center remains.** The accumulated price for comparisons is at most \(0.62\), while (12) and (14) give a remaining minimum \(u\le E+0.24\). If \(u\le81/20\) the total rate is at most \(0.62<2\eta\). Otherwise \(E>3.81\) and
\[
                          0.62+(E+0.24)/8\le\eta E .
\]
This includes starting with a single center.

**Two centers remain.** There was at most one removal. Denote its unshared price and comparison cost by \(d,L\), both zero if none occurred. For the current path let the shared defect be \(e\) and the current price be \(S+e\) as in (6). Then \(S\ge24/5\) and \(E\ge S+e+d-L\) by (12). The total rate from (10) is at most \(L+h(S)+\eta e+b_0\). It suffices that
\[
                 h(S)+b_0+(1+\eta)L-\eta d\le\eta S .
\]
The last two terms on the left sum to at most \(0.12(1+\eta)\) by (14). At \(S=24/5\), \(h(S)=75/202\), and \(75/202+217/256+0.12(1+\eta)<3/2\). The derivative bound in (8) covers the rest through ten. Above ten use \(3/2+217/256+0.12(1+\eta)<10\eta\).

**Three centers remain and the middle has \(d\ge7/4\).** Both ends have unshared price above \(12/5\). Thus \(S\ge131/20\), and subtracting the other two prices in (6) bounds every individual price by \(S-4\). Use (10) with \(D=S-4\). It suffices that
\[
                             h(S-4)+2b_0\le\eta S.
\]
At \(S=131/20\) the left side is \(150/449+434/256<131/64\). Up through \(S=14\) use the derivative bound. Above 14 use \(3/2+434/256<14\eta\).

**Three centers remain and the middle has \(d\le7/4\).** Remove the middle by Section 4. Its conditional rate from (7) is at most \(1/(5-7/16)=16/73<0.22\), including arbitrary tilts from both shared spins. Put \(L=L_4(d)\). Each surviving star still contains all five former unshared groups at its end. Its own price is therefore at least \(12/5\). The larger of the two prices is at most \(E-d+L-12/5\) by (12). The comparison law is a product, so the total rate is at most
\[
             0.22+L+(E-d+L-12/5)/8\le \eta E .
\]
Indeed \(E\ge24/5+d\). Subtract \(\eta E\) from the middle expression, replace \(E\) by this lower bound and \(L\) by \(0.60+0.42d\). The result is increasing in \(d\), and at \(d=7/4\) is \(0.22+1.335+(2.4+1.335)/8-131/64<0\). The boundary \(d=7/4\) works in either case.

The four endpoint checks above have positive margins
\[
 \frac1{200},\quad
 \frac32-\frac{75}{202}-\frac{217}{256}-\frac{63}{400},\quad
 \frac{131}{64}-\frac{150}{449}-\frac{434}{256},\quad
 \frac1{40}.
\]
The third is slightly below \(0.0175\). These finite comparisons prove the second bound in (1). For a uniform cap one may fix one center contribution in each shared spin's field by replacing that contribution by zero. Relative to deleting just those terms, (4) changes by a function of oscillation at most \(2(N-1)\). The remaining terms split into independent stars with at most six selected neighbors each. YM-R244 (1) gives rate \(\beta\) for each, including the smaller stars. Equivalently one may use the open-path estimate of YM-R252. Comparing the full density costs rate at most four more. A singleton has field \(v\) of length at most six, \(E=6-|v|\), coefficient \(1/3\) always and \(3/(2t|v|)\) when the length is positive, by YM-R201 and YM-R239. This completes (1). Use the minimum of the applicable bounds in (1) as the chosen coefficient, enlarging the fixed constants to cover all block types. Only \(E_b,t\) are needed in this choice, ensuring measurable, gauge-invariant exterior coefficients regardless of ties in auxiliary maximizations.

### 7. The exterior moments and the entropy time

The paths have \(f_b=30N+6\le96\) faces, and each singleton has six. Every exterior link has \(\sum_b n_{be}=6\). With \(s_{b,\cdot}\) the exterior score of the original block log weight, the variance argument and YM-R256 (8) give
\[
 W^{-1}=I+4\sum_b C_b {\rm Var}_b(s_{b,\cdot})
       \preceq\operatorname{diag}(B_e^{-1}) .
\]
For (2) apply the square estimate \(C_b\min(3f_b,36C_b)\le36 C_b^2\) on low-price blocks and the linear estimate \(\le288 C_b\) elsewhere. Thus
\[
  B_e^{-1}\le A_0+\sum_b n_{be} R_b,\qquad
  R_b=1152t^2P(t)e^{\eta t E_b}\mathbf1_{\{E_b>2\}} .
\]
For \(1\le p<16/5\) take \(\eta p<\gamma<1\). For any deterministic set \(I\) of \(k\) distinct blocks,
\[
 \mathbb E_\rho\prod_{b\in I}R_b^p
 \le\left[(1152t^2P(t))^p
          e^{96C_{\gamma,D_0}-2(\gamma-\eta p)t}\right]^k
             =a_p(t)^{pk}.                                          \tag{15}
\]
Indeed each \(E_b\) is bounded pointwise by the sum of the actual \(c_p\) over its assigned faces. Their sets are disjoint, and \(E_b>2\) on the contributing event. Apply the unconditioned moment in YM-R174 (4) with nonnegative \(C_{\gamma,D_0}\) to this single union. This needs no independence of the exterior neighborhoods. The function \(a_p(t)\) is bounded by a fixed constant times \(e^{-c_p t}\) for some \(c_p>0\).

For links \(e_1,\ldots,e_k\) with pairwise disjoint sets of incident blocks, expand products and apply the \(L^p\) triangle inequality and (15). Then
\[
 \left\|\prod_{i=1}^k (B_{e_i}^{-1}-A_0)_+\right\|_p\le(6a_p(t))^k,
 \qquad
 \left\|\prod_{i=1}^k B_{e_i}^{-1}\right\|_p\le(A_0+6a_p(t))^k.
\]
Taking \(k=1\) proves (3). For maximum block multiplicity \(s\) one may use \(a_{ps}\) when \(ps<16/5\), by grouping repeated copies in each expansion term into \(s\) disjoint-occurrence lists and applying Hölder as in YM-R241. In particular (3) gives the deterministic mixed gradient test of YM-R241 (9) for \(q=2p/(p+1)<32/21\), including some \(q>3/2\). The sum of squared gradients over labels stays inside the field norm.

For the application to the entropy time fix the multiplier \(L\) with \(m=LM\), and \(t\sim a\log M\) with \(0<a<2/(4+\beta)\), including \(a=11/(3\pi^2)\). The shortest time \(\theta\) in YM-R238 is bounded below by a positive constant times \(M^2/(\log M)^3\). Thus \(\theta\ge16\max_b C_b\) eventually by the last bound in (1), uniformly in the exterior. The oscillation condition of the variance argument in YM-R252 holds as in YM-R256 Section 8, since \(400(6J+1)t=O(\log M)=o(M/\log M)\) with \(J=3\). This justifies use of the variance coefficient at the original entropy times. The linear branch in (2) also gives \(\theta\inf_e B_e\to\infty\) on this trajectory.

In the forest of YM-R256 with \(k=2\), the number of retained group coordinates divided by \(V=8m^4\) is
\[
             \frac{29}{16}+\frac{13\lceil m/4\rceil}{64m}
                         <\frac{15}{8}.
\]
The form after reduction dominates the retained diagonal by the direct columns of the gauge map. All \(B_e\) are invariant, so their moments for retained coordinates persist on the forest section. The bounded forest and the variance thresholds concern the specified construction only.

## Not done / not checked

GAP: the exterior entropy supremum, summed at the required distances, has no absolute bound here. The mixed gradient estimate and the divergence of the scaled diagonal alone do not give that bound. The constants from compactness need not be small. No moment at \(p=16/5\), uniform estimate for growing paths, physical seed, continuum construction or mass gap is proved.

## Resume here

Can a similar inverse-moment estimate apply to longer paths? Iterating the one-end cost in (11) at every step would charge even a perfectly aligned group. A comparison that keeps the exact angular response on a stretch of aligned centers may avoid this accumulation.
