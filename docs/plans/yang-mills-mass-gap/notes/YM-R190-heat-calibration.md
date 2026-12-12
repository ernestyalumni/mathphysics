# YM-R190 | Calibrating the Wilson cut spectrum by entropy dissipation

## Result

For the actual four-dimensional periodic fundamental \(SU(2)\) Wilson measure, the heat trace test of YM-R187 holds on every selected cut for all sufficiently large even widths \(m\) at every fixed
\[
                         0<t<\sqrt{10/107}.
\]
Here the weight per face is \(e^{-t(1-\operatorname{Re}U_p)}\) with \(\operatorname{Re}U_p=\operatorname{ReTr} U_p/2\) in the fundamental matrix convention. In particular, conditional on the reduction in YM-R187, we obtain \(K_m<\log(53/50)\) for \(0<t\le3/10\) and even \(m\ge2^{21}\). This is a conservative finite bound. At zero coupling the transfer is rank one.

The main estimate is a logarithmic Sobolev inequality on the whole four-dimensional field. A parity matching selects exactly one link of every plaquette. Integrating those links gives a uniform curvature estimate on the others. We retain the variation of the conditional measures when passing back to the whole field. There is also a shorter proof at \(t<1/12\) by setting two layers of temporal links to identity before estimating the curvature.

At physical running \(t\sim a\log M\) neither fixed-coupling estimate suffices. Section 7 gives a separate sufficient condition on the compact four-slice marginal at a fixed physical length, using ordinary variance and the energy cost of functions supported on small sets. That condition remains open.

## Labels

**conjectured**. Paper calculation from a parallel Codex investigation. We use YM-R187 as a conditional reduction and give the estimates below. The binary matching and tilted covariance have precedents in Deep Bhattacharjee, Ushashi Bhattacharya and James Montgomery Lockwood, *Mass Gap of Four-Dimensional Lattice Yang–Mills Theory for Every Compact Simple Group*, Hexagon preprint 2610.00341v4, Appendix A, Table III, p. 58 and Appendix I, Lemma 123, p. 63. See YM-R211 for version and axis conventions. We integrate the selected links on periodic lines. The numerical constants are algebraic bounds. No measurement or formal replay.

For context, YM-R133 gives a different periodic transport estimate for \(0<t<2/7\) under the chordal estimate there. Our argument uses neither that estimate nor a presumed Wilson mass. The direct curvature range agrees in normalization with the small parameter condition of Hao Shen, Rongchan Zhu and Xiangchan Zhu, *A Stochastic Analysis Approach to Lattice Yang–Mills at Strong Coupling*, arXiv:2204.12737, equations (1.2)–(1.3), including the positive plaquette convention in Section 1.1. See also YM-R07. For \(N=2\), their \(N\beta\operatorname{ReTr}U_p\) gives \(t=4\beta\). We do not use their conclusions as input or claim a comparison with every known strong-coupling result.

## Evidence

### 1. Operators, constants and the heat estimate

Use time period \(m=2l\ge512\), spatial periods \(2m\), and the unconditioned marginal \(\eta_n\) of the four spatial fields at \(\pm n,\pm(n+1)\) in the lift of YM-R187 (2), \(1\le n\le l-2\). The two crossing layers have their temporal links set to identity. On each arm the spatial site rotations act simultaneously on the old and new field. The arms have separate rotations. Write \(w_n\) for the density against product Haar on \(N=12(2m)^3\) unit three-spheres. All gradients use the unit round metrics. Let \(L_n=-w_n^{-1}\operatorname{div}(w_n\nabla)\) and \(P_s=e^{-s L_n}\).

In a trace restricted to the invariant subspace, the subscript \(0\) removes the constant. The required input of YM-R187 is a mean at most \(1/50\) of
\({\rm Tr}_{{\rm inv},0}P_\tau\), where \(\tau=m/(4t)\), over at least \(m/4\) indices. The estimates in Sections 2–6 hold for every index. Our logarithmic Sobolev convention for a law \(\eta\) and an indicated class of functions is
\[
 {\rm Ent}_\eta(f^2)
   :=\int f^2\log\!\left(\frac{f^2}{\int f^2\,d\eta}\right)d\eta
     \le 2 C\int|\nabla f|^2\,d\eta .                              \tag{1}
\]
For \(\eta_n\) we need only invariant \(f\).

Put
\[
 v=(1+t)^{-1},\qquad B=N\big(10+12t+\tfrac32\log(1+t)\big).
\]
We first prove
\[
 \log\|P_{v/2}\|_{2\to\infty}^2\le B,\qquad
 {\rm Tr}_{{\rm inv},0}P_\tau
       \le\exp\!\left[\frac{2B}{1+\exp((\tau-v)/C)}\right]-1
                         \quad(\tau\ge v) .                         \tag{2}
\]
The first bound needs no logarithmic Sobolev input. Varying all \(N\) observed links in the positive integral for \(w_n\) changes at most \(6N\) plaquette prices by at most two each. Thus \(\min w_n\ge e^{-12tN}\) by normalization. By YM-R187 (9), \(\Delta\log w_n\ge-18tN\). This also follows by taking the conditional expectation of the log-integrand Laplacian and adding the nonnegative conditional gradient variance. Each occurrence of a link is linear in its quaternion coordinates and the spherical Laplacian of such a function is minus three times the function.

Multiplication by \(\sqrt{w_n}\) conjugates \(L_n\) to the nonnegative Haar Laplacian plus potential \(|\nabla\log w_n|^2/4+\Delta\log w_n/2\ge-9tN\). Hence its conjugated heat kernel is bounded above by \(e^{9tNv}\) times the Haar kernel at time \(v\), by scalar heat comparison. The latter has constant diagonal at most \((\sqrt{2\pi}\,v^{-3/2})^N\) by the one-sphere sum in YM-R187 (10). Indeed \(\sum_{k\ge1} k^2 e^{-(k^2-1)v}\le e^v(\sqrt\pi/(4v^{3/2})+1/(ev))\) by the integral plus the maximum of the unimodal summand before the factor \(e^v\). This is at most \(\sqrt{2\pi}\,v^{-3/2}\) for \(0<v\le1\). Returning to the kernel against \(\eta_n\) costs \(1/w_n\) on the diagonal. Its diagonal is the squared row \(L^2\) norm at time \(v/2\), proving the first bound.

To see the second bound, use the Gross calculation on invariant functions. The rotations preserve the form and commute with the semigroup. For positive invariant \(u=P_s f\) and \(q(s)=1+e^{2s/C}\),
\[
 \frac{d}{ds}\log\|u\|_{q(s)}
 =\frac{q'{\rm Ent}_{\eta_n}(u^q)
              -4(q-1)\int|\nabla u^{q/2}|^2\,d\eta_n}
           {q^2\int u^q\,d\eta_n}\le0
\]
by (1). Positivity and approximation give \(\|P_s\|_{2\to q(s)}\le1\) on invariants. For \(q\ge2\), Jensen for the Markov kernel applied to \(|f|^{q/2}\) gives \(\|P_{v/2}\|_{q\to\infty}\le\|P_{v/2}\|_{2\to\infty}^{2/q}\). Take \(s=(\tau-v)/2\) and compose. The squared Hilbert–Schmidt norm on invariant functions is at most the squared \(L^2\)-to-\(L^\infty\) norm, since the squared norms of the evaluation rows are bounded by that number and the base measure is a probability. Equivalently, apply this argument to finite orthonormal systems and increase their size. Subtract the constant eigenfunction to get (2). In particular
\[
                        \tau\ge v+C\log(102B)                      \tag{3}
\]
suffices, since \(\log(51/50)\ge1/51\).

### 2. Direct estimate with two crossing layers removed

Set just the temporal links of the two crossing layers to identity. Keep all other links as product Haar coordinates tilted by the Wilson weight. These link sets are disjoint and form a forest, since both arms have distinct inner and outer slices. Integrating the other coordinates gives exactly (2) of YM-R187. We use the YM-R187 transfer factorization with equal half-weights for the spatial plaquettes, \(D_{\rm tem}\Pi=\Pi D_{\rm tem}=T\) for the Haar site projection \(\Pi\), and normalizing partition function \(\operatorname{Tr}T^m\) in that lift. In each arm the crossing has become \(D_{\rm tem}\) and the remaining layers supply the projected powers. In particular the pullback of a four-slice function to this larger product is an isometry for both \(L^2\) and the integrated squared gradient.

For a geodesic with link velocities \(v_e\) the absolute second derivative of one real plaquette is at most
\[
            \left(\sum_{e\in\partial p}|v_e|\right)^2
                          \le4\sum_{e\in\partial p}|v_e|^2 .
\]
This follows by the product rule, since a moving unit quaternion or its inverse has first derivative of norm \(|v_e|\) and second derivative of norm \(|v_e|^2\). Fixed coordinates contribute zero. Each free link occurs six times. Thus the Hessian of the log density is bounded above by \(24t\) times the metric. Product Ricci curvature is two. The Bakry–Émery estimate stated in Section 8 gives (1) with
\[
                         C_{\rm direct}=(2-24t)^{-1}
                      \quad\text{when }t<1/12 .
\]
Use the isometry to pass to the four slices. This proves (3) eventually for each such fixed coupling. As a uniform example, \(0<t\le 8/97\) works for every even \(m\ge512\). Indeed \((2-24t)(\tau-v)\ge m/16-2/97\), using the separate lower bounds on the two positive factors. Also \(102B<2^{17}m^3\) in this range. At \(m=512\) its logarithm is below \(44\log2<30.8\), and \(m/16\) grows faster than \(3\log m\) thereafter.

### 3. Integrating a parity class of links

Return to the full Wilson law, **before** setting crossing links to identity. This distinction is needed for the matching. All four periods are even. Reduce the coordinates modulo two. In the four-dimensional binary cube take the following perfect matching, grouping edges by their changing coordinate.
\[
\begin{array}{c|cc}
 1&0000\!-\!1000 &0111\!-\!1111\\
 2&0010\!-\!0110 &1001\!-\!1101\\
 3&0001\!-\!0011 &1100\!-\!1110\\
 4&0100\!-\!0101 &1010\!-\!1011
\end{array}
\]
Parallel edges of the matching differ on all three remaining coordinates. Thus no two are in one square, since two disjoint edges of a square would be parallel. The eight edges each meet three squares and there are 24 squares. Exactly one edge of every square is matched.

Select a positive lattice edge if its projection is matched, regardless of the orientation of that projection. Each plaquette has exactly one selected edge, and at a vertex both incident edges of one axis are selected. Write \(y_e\) for the selected variables and \(x\) for the remaining variables. Conditional on \(x\), the \(y_e\)'s are independent, with densities proportional to
\[
                \exp(t\,y_e\cdot w_e(x)),\qquad
                    w_e=\sum_{i=1}^6 p_{e,i}.
\]
The \(p_{e,i}\) are the unit quaternion transports along the six three-edge routes between the endpoints of \(e\) around its six incident plaquettes, oriented like \(e\). All their links are in \(x\). Every residual link occurs in exactly six such routes counting all selected edges. Removing \(y\) gives log density, up to a constant,
\[
             \sum_e \log j(t|w_e|),\qquad
             j(r)=\int_{S^3} e^{r y_1}\,dy .                        \tag{4}
\]

Here is the tilted covariance estimate used below. Write \(b(r)=(\log j)'(r)\). Under this tilt \(u=y_1\) has density proportional to \(e^{ru}\sqrt{1-u^2}\) on \((-1,1)\). Integrating the derivative of \(e^{ru}(1-u^2)^{3/2}\) gives \(3b(r)=r\,\mathbb E_r(1-u^2)\). For \(r\ge0\), the absolute value \(|u|\) is reweighted by \(\cosh(r|u|)\). As \(r\) increases the ratio of the new weight to the old one increases in \(|u|\), since \(r\tanh(r|u|)\) increases in \(r\). The expectation of \(1-u^2\) therefore decreases. At zero it is \(3/4\). Thus \(0\le b(r)/r\le1/4\) with the continuous convention at zero, and this ratio is nonincreasing. The covariance of the tilted spin has tangential eigenvalues \(b(r)/r\) and radial eigenvalue \(b'(r)\le b(r)/r\) by differentiating the radial log partition. In particular the function
\[
                 H(q)=\log j(t\sqrt q),\qquad q\ge0
\]
is nondecreasing and concave, with \(0\le H'(q)\le t^2/8\). Smoothness at zero follows from the even power series. On a geodesic of \(x\), write
\[
              J_e=|w'_e|^2+w_e\cdot w''_e .
\]
The second derivative of the \(e\)-term of (4) is at most \(2H'(|w_e|^2) J_e\). We will use **nonnegative** upper bounds on \(J_e\) before replacing \(2H'\) by \(t^2/4\).

### 4. The curvature estimate with and without the corner terms

Fix \(e\), suppress that index and write \(w=\sum_i p_i\), \(r=|w|\), \(c_i=p_i\cdot w\), \(\kappa_i=6-c_i\) and \(z_i^2=r^2-c_i^2\). Since \(|w-p_i|\le5\),
\[
              0\le\kappa_i\le10,\qquad
              z_i^2\le\kappa_i(10-\kappa_i).
\]
Identify imaginary quaternions with \(\mathbb R^3\) and use the unit round metric. Along a three-edge route move its three tangent velocities to one common initial frame by the preceding transports. Denote the resulting vectors by \(a,b,c\), separately for each route. More explicitly the path product along the geodesic is
\(e^{s a}e^{s b}e^{s c}p_i(0)\), by moving the three initial link values to the right and conjugating the velocities. This also covers inversely traversed edges. Hence at \(s=0\)
\[
 \begin{split}
 p'_i&=u_i p_i,\qquad p''_i=(-|u_i|^2+v_i)p_i,\qquad u_i=a+b+c,\\
 v_i&=2(a\times b+a\times c+b\times c),\\
 U_i&=a-c,\qquad D_i=a-2b+c,\qquad E_i=|a|^2+|b|^2+|c|^2,\\
 v_i&=\tfrac43 u_i\times(c-a)+\tfrac13 D_i\times U_i,\qquad
 E_i=\tfrac13|u_i|^2+\tfrac12|U_i|^2+\tfrac16|D_i|^2 .
 \end{split}                                                        \tag{5}
\]
These identities follow by expanding, using the imaginary part of the product of two imaginary quaternions.

For \(r<6\) set \(d_i=(36-r^2)/(6-c_i)\). Then \(\sum_i d_i^{-1}=1\), because \(\sum_i c_i=r^2\). Weighted Cauchy gives \(|w'|^2\le\sum_i d_i|u_i|^2\). The coefficient \(d_i-c_i\) equals \(6-z_i^2/\kappa_i\). In the remaining tangent term \(|w\cdot(v_i p_i)|\le z_i |v_i|\). Thus
\[
 J_e \le\sum_i\left[
         (6-z_i^2/\kappa_i)|u_i|^2
          +\tfrac43 z_i |u_i||U_i|
          +\tfrac13 z_i |D_i||U_i|\right].
\]
Young's inequality on the middle term costs \(z_i^2|u_i|^2/\kappa_i+(4\kappa_i/9)|U_i|^2\). By (5),
\[
 J_e\le\sum_i\left[
  18E_i-(9-4\kappa_i/9)|U_i|^2-3|D_i|^2
                +(z_i/3)|D_i||U_i|\right].                          \tag{6}
\]
If \(r=6\) then all six transports coincide. In that case \(J_e\le0\) by the maximum of \(|w|^2\), and the right side of (6) equals \(\sum_i6|u_i|^2\). No division by zero is needed.

The quadratic loss in (6) is at least \((14/5)(|U_i|^2+|D_i|^2)\). After subtracting this much, the diagonal coefficients are \(31/5-4\kappa_i/9\) and \(1/5\), both positive. Multiplying the determinant by 36 gives the lower bound
\[
       36(31/5-4\kappa_i/9)/5-z_i^2
        \ \ge\ \kappa_i^2-(66/5)\kappa_i+1116/25
        \ \ge\ 27/25 .
\]
Since \(|U_i|^2+|D_i|^2=2(|a-b|^2+|b-c|^2)\), this yields
\[
            J_e\le\sum_i
            \left[18 E_i-\tfrac{28}{5}(|a-b|^2+|b-c|^2)\right].       \tag{7}
\]
The bracket is nonnegative because the sum of the two squared differences is at most \(3E_i\), directly from (5). Already discarding the corner loss gives, after summing over the six occurrences per residual link, the upper Hessian bound \(27t^2\) for (4).

To keep the loss, at each lattice vertex write \(V_e\) for the left velocity of an incident residual edge oriented **away** from that vertex. Reversal has velocity \(V_{\bar e}=-\operatorname{Ad}_{U_e^{-1}}V_e\). At a junction let \(e,f\) now follow the route, so \(\bar e,f\) both point away from the junction. The squared difference of the two transported velocities is
\[
           |V_e-\operatorname{Ad}_{U_e}V_f|^2
                        =|V_{\bar e}+V_f|^2 .
\]
Any common preceding conjugation preserves the norm. Every unordered pair of incident residual directions on distinct axes is such a junction exactly once. Indeed it fixes a plaquette whose unique selected edge cannot be either of these two. Removing that edge leaves a three-edge route with this interior junction.

The six incident residual directions are in three opposite pairs. Set \(A_*=\sum_e |V_e|^2\) at the vertex. The sum of \(|V_e+V_f|^2\) over the unordered pairs on distinct axes is
\[
          4A_*+\left|\sum_e V_e\right|^2
                    -\sum_{\rm axes}|V_++V_-|^2\ \ge\ 2 A_* .
\]
Each residual edge contributes at both endpoints, so the total corner sum in (7) is at least four times the squared speed of \(x\). Hence the Hessian of (4) is bounded above by the metric times
\[
             \frac{t^2}{4}\left(6\cdot18-\frac{28}{5}\cdot4\right)
                     =\frac{107}{5}\,t^2 .                          \tag{8}
\]
This uses an upper estimate of the log density. The lower estimate needed for the weighted Ricci tensor subtracts (8) from two.

### 5. Entropy of the full field

Let \(\rho_X=2-(107/5)t^2\), \(\rho_Y=2-6t\). Under \(0<t<\sqrt{10/107}\) both are positive. The marginal in \(x\) has logarithmic Sobolev coefficient \(1/\rho_X\) by (8). At fixed \(x\), the independent selected spins have a product tilt linear in each spin, with \(|w_e|\le6\). The log-density Hessian is bounded above by \(6t\), giving coefficient \(1/\rho_Y\) for this conditional law. Both applications use Section 8.

For positive smooth \(F(x,y)\) put \(g(x)=(\mathbb E_y F^2)^{1/2}\), where \(\mathbb E_y\) denotes the conditional average. For a residual tangent vector \(v_x\), write \(h_{v_x}=t\sum_e y_e\cdot dw_e[v_x]\). Differentiating the normalized average gives
\[
        dg[v_x]=\frac{\mathbb E_y(F\,d_xF[v_x])}{g}
                       +\frac{{\rm Cov}_y(F^2,h_{v_x})}{2g}.
\]
For each route \(|p'_i|^2\le3 E_i\). Thus \(|w'_e|^2\le18\sum_i E_i\), and summing over the selected links gives
\[
            \sup_y|\nabla_y h_{v_x}|^2\le108t^2 |v_x|^2.
\]
Put \(L^2=108t^2|v_x|^2\). Conditional (1) applied to \(e^{z h_{v_x}/2}\) gives
\[
  \log\mathbb E_y e^{z(h_{v_x}-\mathbb E_y h_{v_x})}
                           \le z^2 L^2/(2\rho_Y).
\]
Indeed, for the centered log moment \(b(z)\), the inequality reads \(z b'(z)-b(z)\le z^2 L^2/(2\rho_Y)\). Integrate the bound on \((b(z)/z)'\) for \(z>0\) and also use the negative of the observable.

For the probability density \(q=F^2/g^2\) relative to the conditional law, Jensen under that density gives
\(z\mathbb E_y[q(h_{v_x}-\mathbb E_y h_{v_x})]\le\mathbb E_y[q\log q]+b(z)\).
Using both signs, optimizing in \(z\), and then applying (1) to \(F\) gives
\[
   \frac{|{\rm Cov}_y(F^2,h_{v_x})|}{2g}
     \le \frac{g}{2}\sqrt{\frac{2L^2}{\rho_Y}
                                  \frac{{\rm Ent}_y(F^2)}{g^2}}
     \le \frac{L}{\rho_Y}\sqrt{\mathbb E_y|\nabla_y F|^2}.
\]
Together with Cauchy on the first term of \(dg\), taking unit \(v_x\) yields
\[
          |\nabla g|^2
          \le(1+108t^2/\rho_Y^2)\,\mathbb E_y|\nabla F|^2 .
\]
Use the exact entropy chain rule
\({\rm Ent}(F^2)={\rm Ent}_x(g^2)+\mathbb E_x{\rm Ent}_y(F^2)\).
This proves the four-dimensional inequality (1) for **all** field functions with
\[
                C_{\rm full}=
                 \frac1{\rho_Y}+
                   \frac{1+108t^2/\rho_Y^2}{\rho_X}.                  \tag{9}
\]
Approximation by \(\sqrt{F^2+\varepsilon}\) and taking the limit covers real smooth \(F\). This descent does not ignore the derivative of the conditional law.

### 6. Recovering the lifted marginal from the full law

For each of the two crossings let \(h_x\) be the temporal link oriented from the old site to its new neighbor. Keep the old field \(X\), and form \(Y'\) from the new field by
\[
                       Y'_{x,j}=h_x Y_{x,j} h_{x+j}^{-1}.
\]
Use the inverse temporal variable on a reversed crossing. At fixed values of the chosen temporal links a change of variables by the corresponding site rotations on the new slices sets those links to identity and preserves Haar on all remaining links. The new and old layers of the two arms are disjoint. All other links incident to the rotated sites are changed in this substitution as well. Integration over the chosen temporal links now contributes one. Thus the pushforward of the full Wilson law under \((X,Y')\) is (2) of YM-R187.

For an invariant test \(f(X,Y')\), the squared-gradient cost of this pullback in the original spatial variables is precisely the sum of its two spatial energies, by orthogonality at fixed \(h\). The temporal derivative at a chosen site is an infinitesimal rotation of the six incident new links. Its squared norm is at most six times the sum of their squared partial gradient norms, by Cauchy and the unit operator norm of each action on a quaternion. Summing counts every new spatial edge twice. This gives an upper bound \(12|\nabla_{Y'} f|^2\) on the total extra energy. Simultaneous invariance in the corresponding arm makes the same derivative the negative of the old site rotation derivative, so it is also bounded in total by \(12|\nabla_X f|^2\). The smaller of these bounds is at most six times the sum. Thus (9) gives (1) on the lifted marginal for invariant functions with
\[
                              C=7C_{\rm full}.                        \tag{10}
\]
This is a Dirichlet form comparison. The exact isometry of Section 2 applied instead to the reduced field with fixed crossing links.

For every fixed \(0<t<\sqrt{10/107}\), (3) with (10) holds eventually because its left side grows linearly in \(m\) and its right side is \(O_t(\log m)\). For \(0<t\le3/10\) we have \(\rho_X\ge .074\), \(\rho_Y\ge .2\), \(1+108t^2/\rho_Y^2\le244\), and \(7 C_{\rm full}<24000\). Also \(102 B<2^{18}m^3\). It suffices that
\[
                     5m/6-1\ge24000(18\log2+3\log m).
\]
This holds at \(m=2^{21}\) by \(\log2<.7\), and the derivative of the left side is larger thereafter. This proves the finite claim by (2) and YM-R187. The fixed-coupling result holds for these periodic even widths irrespective of how far the regime is from a proposed continuum tuning.

### 7. What would be enough at physical running

For \(m=LM\), fixed integer \(L>0\), \(t\sim a\log M\) with \(a>0\), (3) would follow for all sufficiently large applicable meshes if the invariant coefficient on at least \(m/4\) indices satisfied
\[
                         C\le\frac{m}{16 t\log m}.
\]
Indeed \(\log(102B)/\log m\to3\), and \(v/\tau\to0\). We give an alternative allowing a Poincaré coefficient of order \(M/t\) with no extra \(\log M\) factor. It requires a separate estimate for functions concentrated on small sets.

Fix \(D_0>0\), \(\alpha>0\), and \(b\ge0\), all independent of \(M,L\). On each of the selected indices write \(\mathcal E(f)=\int|\nabla f|^2\,d\eta_n\). Let \(H_0\ge\log4\) be common to the indices. Suppose the following hold on the invariant subspace:
\[
 \begin{split}
  & {\rm Var}_{\eta_n} f\le D_0(M/t)\mathcal E(f),\\
  & \mathcal E(f)\ge \frac{t}{D_0 M}
             \big(\log(1/r)-H_0\big)_+^{1+\alpha}\int f^2\,d\eta_n
   \quad\text{if}\quad \eta_n(f\ne0)\le r,\quad 0<r\le1 .
 \end{split}                                                         \tag{11}
\]
These are hypotheses for invariant form-domain functions. The second is a lower bound on Dirichlet eigenvalues with small support, sometimes called a Faber–Krahn profile. The form-domain convention includes positive-part truncations. The estimate is needed only above the cutoff in the positive part.

For the proof let \(f_s\) be the density against \(\eta_n\) obtained by evolving an initial point averaged over its simultaneous gauge orbit for time \(s>0\). The rotation group commutes with \(P_s\), so these are invariant, smooth, positive and normalized. Set \(y(s)=\log\|f_s\|_2^2\), \(g=f_s/\|f_s\|_2\). Then
\[
            y'=-2\mathcal E(g),\qquad
            \int g\,d\eta_n=e^{-y/2},\qquad \|g\|_2=1 .
\]
For \(y>H_0+\log4\) put \(u=(g-e^{y/2}/4)_+\). Markov's inequality gives \(\eta_n(u\ne0)\le4e^{-y}\). Moreover \(\|g-u\|_2^2\le(e^{y/2}/4)\int g\,d\eta_n=1/4\). Hence \(\|u\|_2\ge1/2\) and \(\mathcal E(g)\ge\mathcal E(u)\). By (11),
\[
        y'\le-\frac{t}{2D_0 M}
                           (y-H_0-\log4)_+^{1+\alpha}.
\]
Integrating from any positive starting time and then sending it to zero shows \(y(s_*)\le H_0+\log4+1\) at \(s_*=2D_0 M/(\alpha t)\). This is uniform in the initial orbit and uses no bound on its initial density. These are the evaluation rows of \(P_{s_*}\) restricted to invariants. Integrating their squared norms gives
\({\rm Tr}_{\rm inv} P_{2s_*}\le e^{H_0+\log4+1}\). Equivalently one can average the kernel in either argument by symmetry and invariance to obtain precisely the invariant projection in the trace identity.

For \(\tau\ge2s_*\) the first part of (11) now gives
\[
 {\rm Tr}_{{\rm inv},0}P_\tau
     \le\exp\!\left[H_0+\log4+1+4/\alpha-L/(4D_0)\right].
\]
In particular it suffices that
\[
                         \frac{L}{4D_0}\ge
                   H_0+\log4+1+4/\alpha+\log50 .                     \tag{12}
\]
The term \(4/\alpha\) on the right already ensures \(\tau\ge2s_*\). For example, if \(H_0=\log4+b\log(1+L)\) and (11) holds for arbitrarily large fixed \(L\) at arbitrarily fine applicable meshes for each such \(L\), one fixed \(L\) suffices for (12) and the strip test on its meshes. A specific \(L\) satisfying (11)–(12) also suffices. Nothing requires taking \(L\) to infinity along the mesh sequence.

A lower bound by \((t/(D_0M))({\rm Ent}_{\eta_n}(g^2)-H_0)_+^{1+\alpha}\) on \(\mathcal E(g)\) for nonnegative invariant \(\|g\|_2=1\) would imply the second part of (11) by Jensen on a support of measure \(r\). Only the small-support version is needed. This is a strong demand. Even a full logarithmic Sobolev inequality at the same scale gives only a linear log bound by this Jensen argument. On a Gaussian coordinate of variance one, tests supported beyond distance \(R\) can have Rayleigh quotient of order \(R^2\). Take a fixed smooth bump in the rescaled variable \(R(x-R)\) supported in \((0,1)\). The density varies by a bounded factor there, and the log reciprocal of the support probability is also of order \(R^2\). Hence the superlinear profile in (11) requires a separate justification. This example does not establish the tails of the Wilson marginal. The extra input is relevant precisely when a single ordinary variance bound leaves many independent modes, as in YM-R184.

### 8. Analytic inputs for source checking

We use the following standard results in their compact, boundaryless form. The constants refer to the gradient energy, with heat semigroup \(e^{-sL}\).

* For a connected compact Riemannian manifold with smooth positive density proportional to \(e^{-V}\), the Bakry–Émery criterion \({\rm Ric}+{\rm Hess}\,V\ge\rho>0\) implies (1) with \(C=1/\rho\). To recall the coefficient, for a smooth positive probability density \(h_s=P_s h\) the entropy derivative is minus \(I_s=\int h_s|\nabla\log h_s|^2\). The weighted Bochner identity and integration by parts give \(I_s'=-2\int h_s\big(|{\rm Hess}\log h_s|^2+({\rm Ric}+{\rm Hess}\,V)(\nabla\log h_s,\nabla\log h_s)\big)\). Integrate \(I_s\le e^{-2\rho s}I_0\) to equilibrium and use \(h=f^2/\int f^2\). The unit \(S^3\) has Ricci tensor twice its metric. Products retain this same lower bound.
* The scalar weighted Laplacian on each fixed compact product with smooth strictly positive density generates a positivity-preserving Markov semigroup, with smooth kernel for positive time, self-adjoint on its weighted probability space and converging to constants. For the conjugated scalar Schrödinger operator a potential bounded below by \(-a\) gives heat kernel at most \(e^{as}\) times the free kernel by the parabolic maximum principle. These facts apply at fixed volume even when the quantitative estimates depend on that volume. The round sphere heat trace is the one used in YM-R187 Section 5.
* Section 1 derives the needed Gross hypercontractivity implication directly, and Section 5 derives the conditional exponential moment estimate from (1). Neither step uses any external Wilson spectral or continuum assumption.

## Not done / not checked

GAP: (8) loses positivity of the curvature bound once \(t\) reaches \(\sqrt{10/107}\). The argument gives no control of the physical logarithmic trajectory by a uniform curvature bound. It proves neither (11) there nor a physical seed or mass gap. The finite bound is a calibration of the spectral route in a bounded range of bare couplings.

## Resume here

Test whether the invariant small-support eigenvalue in (11) can be bounded by localization on the four-slice marginal, with the two unprojected crossings kept in place. The fixed-coupling calibration suggests separating a local conditional estimate from the remaining field degrees of freedom. Any repeated elimination would have to account for the new multiloop interactions in (4).
