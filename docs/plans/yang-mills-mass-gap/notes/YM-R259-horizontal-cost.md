# YM-R259 | A large inverse cost in an invariant exterior direction

## Result

The high inverse moments of the diagonal comparison in YM-R253 are also large for the **matrix** used in YM-R238. The test is the differential of a smooth gauge-invariant function depending on the exterior of one seven-link block. It survives the bounded forest reduction of YM-R245. The proof applies even if a pointwise comparison is required only on invariant tests and one uses the full derivative in the original field.

Use the even Wilson boxes of YM-R250 with periods at least eight, at fixed geometry or along the running boxes of YM-R174 with bounded \((\log t)/m\), as \(t\to\infty\). Let \(z\) be the exterior and \(Y\) all integrated links. Write \(\rho_t\) for the marginal of \(z\) and \(\mathbb E_z\) for averaging \(Y\) at \(z\). For a measurable positive definite symmetric exterior coefficient \(A_t(z)\), consider the pointwise estimate
\[
       \langle dg,A_t dg\rangle
          \le D_t\,\mathbb E_z (|d_z h|^2+|d_Y h|^2),
          \qquad g(z)=\mathbb E_z h,\qquad \log^+D_t=o(t).           \tag{1}
\]
Suppose it holds for each smooth invariant real test on the original field, almost everywhere. All metrics are the product of unit round metrics. There are smooth invariant \(g_t\) and exterior events \(\mathcal U_t\) such that for all sufficiently large \(t\) one has \(p_t=dg_t\ne0\) there, and the following estimates hold with the second line for \(\rho_t\)-almost every \(z\in\mathcal U_t\),
\[
 \begin{split}
   \rho_t(\mathcal U_t)&\ge\exp(-S t-o(t)),\qquad S=126-12\sqrt2,\\
   \frac{|p_t|^2}{\langle p_t,A_t p_t\rangle}
                 &\ge \exp(d_*t-o(t)),\qquad
        d_*=6(\sqrt2-\sqrt{1+\sqrt{2/3}}).
 \end{split}                                                        \tag{2}
\]
In particular for every \(p>0\)
\[
    \liminf_{t\to\infty}\frac1t\log\int\|A_t^{-1}\|_{\rm op}^p\,d\rho_t
                                         \ \ge\ p d_*-S .          \tag{3}
\]
The lower rate is strictly positive for \(p>S/d_*\) and does not decide divergence at equality. The same obstruction holds for the square-root estimate specified in Section 5. It concerns **pointwise** control of a conditional derivative. The actual physical entropy test permits integrated inequalities on a particular family. The construction does not show that those fail.

## Labels

**conjectured**. Paper argument using the seven-link conditional law of YM-R238, the determinant test and route labels of YM-R250, and a version of the local trial in YM-R253 with shrinking neighborhoods. The probability input on growing boxes is the one-plaquette bound in YM-R174. No sampling or formal replay.

## Evidence

### 1. A trial with a free tangent

Use the \(A,B,C\) route families of YM-R250 Section 1. Their four \(A,B\) rows have 20 opposite links on the noncenter routes. Exactly eight of these links also occur on \(C\) routes, one apiece, and none is in a center route. Each of the four rows has three **unshared** opposite links. The six vectors are \(b_i=O_i^*v_i\), with \(v_i\) the sum of the five noncenter transports and \(O_i x\) the center transport in that row for a center quaternion \(x\). Their dependence is entirely on the exterior. Varying any one unshared mark varies exactly one \(b_i\) through an orthogonal image of the varying link. This uses the orientation convention of YM-R250 and the fact that the side links of the affected route and all six \(O_i\) stay fixed.

Prescribe the targets \(\pm e_1,\pm e_2,\pm e_3\) in a positively oriented quaternion frame. Give \(C+,C-\) the targets \(e_1,e_2\) and one \(A\) row, denoted \(i_0\), the target \(-e_1\). Choose \(e_1+e_2=-\sqrt2\,1\), where \(1\) is the real identity quaternion. Thus the real axis belongs to the three-plane \(P=\operatorname{span}(e_1,e_2,e_3)\), and \(e_4\) is imaginary. At identity unmarked links all center route maps and mark-to-transport maps are the identity or quaternion inversion. Both preserve \(P\), its normal line, and the real part.

Start at the identity with the 20 marks free. In each \(C\) row realize the target transport sum minus its fixed far transport using the four shared marks, with all four transports in \(P\). The difference has length at most two. Two pairs of unit vectors with prescribed common longitudinal component and opposite transverse components in \(P\) give that sum. The spent transports in each \(A,B\) row also belong to \(P\). Their sum subtracted from the required vector leaves a vector of length at most three in \(P\). Use the three-vector construction of YM-R253 Section 1 inside \(P\), which needs only two dimensions. Thus at this trial every unshared mark belongs to \(P\). At one such mark \(a\) in row \(i_0\) a unit velocity can be chosen with
\[
              \partial_a b_{i_0}=e_4,\qquad \partial_a b_i=0
                                                     \quad(i\ne i_0). \tag{4}
\]
Indeed the pullback of \(e_4\) by the orthogonal map is perpendicular to the current link. Extend the velocity to nearby fields by normalized tangent projection of this same ambient velocity.

At identity internal links each face touching these marks has one of them, by the count in YM-R253. Their total price is \(6(20-\sqrt2)\), since the sum of real parts of the 20 marks is the sum of the four \(A,B\) target real parts. The 36 faces assigned to the block have total price 30 at this stage. Their center routes contribute six to the trace sum and the six vectors sum to zero. Vary only the seven internal links to minimize this price, attaining \(36-6\sqrt2\) at either pole with aligned selected spins. This changes no other faces. Thus the price of the union of the faces touched by the 27 variables is \(S\). The previously untouched faces of this union had price zero. Equation (4) is unchanged by the choice of internal links.

### 2. A shrinking neighborhood with the same lower rate

Let \(h_t=t^{-1/3}\). Write \(\mathcal U_t\) for the event that the exterior links of the coordinate box \([-3,3]^4\) about the center base are within chord distance \(h_t\) of their trial values in some local site gauge. Take all links with both endpoints in the box which are edges of that coordinate box. This contains the required exterior routes. The compact gauge group makes the minimum of the maximum distance measurable, and a local site transformation extends to the entire torus. All gauge-invariant estimates on the event may be checked in such coordinates.

Freeze all links other than the 27 variables. The event that the frozen links of this box can be brought within \(h_t\) of identity depends only on those frozen links. On the growing volumes it has probability \(1-o(1)\). Indeed it includes the event that all plaquettes in the box are within \(h_t/18\) of identity. Use paths from the lowest corner in coordinate order. Moving one final step into its ordered position deforms the path across at most 18 plaquettes, with conjugations preserving distance. This bounds the deviation of every link in the resulting gauge. The number of faces is fixed, and for each, failure has probability at most
\[
   \exp\{C_{\gamma,A}-\gamma t h_t^2/(2\cdot18^2)\}
\]
by YM-R174 (4) at any fixed \(0<\gamma<1\) with \(A\) bounding \((\log t)/m\).

At every frozen configuration in its event, fix any aligning gauge. In that gauge choose the 27 free links in radius \(h_t\) balls about the trial values. This gives the required exterior event. The touched price is at most \(S+C h_t\) by bounded derivatives of finitely many quaternion products. The conditional denominator using those face prices is at most one. Thus the conditional probability is at least \(c h_t^{81}\exp[-t(S+C h_t)]\). This pointwise bound needs no measurable choice of an aligning gauge. On a single fixed torus one can instead put all links within \(h_t\) of the full trial, paying a fixed power of \(h_t\) in Haar measure and an \(O(h_t)\) change in total price. These arguments give the first line of (2).

### 3. A conditional mean with a large derivative

Choose a fixed smooth odd \(\psi\), bounded by one, equal to the sign when the absolute argument is at least one. In the determinant of YM-R250 use the indices of the three **positive** target vectors, denoted \(i_1,i_2,i_3\). Define the original field test and its conditional average by
\[
 \varphi_t(z,x)=\psi\!\left(t\,\det[b_{i_1},b_{i_2},b_{i_3},x]\right),
                       \qquad g_t(z)=\mathbb E_z\varphi_t .
\]
The determinant is invariant by simultaneous orientation-preserving rotations. Smoothness of the positive finite-dimensional integration gives a smooth invariant \(g_t\). The test is independent of the selected spins, and the conditional average uses only the target block. Importantly \(d_a\varphi_t=0\) for the unshared mark in (4), since \(i_0\) is absent from this determinant.

In an aligning gauge on \(\mathcal U_t\), all \(b_i\) are within \(O(h_t)\) of their targets and the velocity in (4) still gives \(\partial_a b_{i_0}=e_4+O(h_t)\). The central conditional density is proportional to \(e^{F_t(x)}\), with
\[
 F_t(x)=\sum_i\log j(t|x+b_i|),\qquad j(s)=\int_{S^3}e^{s y_1}d\sigma(y).
\]
Uniformly on this event and on the sphere,
\[
       t^{-1}F_t(x)=G_0(x)+O(h_t+\log(1+t)/t),\qquad
       G_0(x)=\sum_i |x+b_i^0| ,
\]
by the cap estimate for \(j\) in YM-R250. The only maxima of \(G_0\) are at \(\pm e_4\) of value \(H=6\sqrt2\). The equatorial maximum is \(H-d_*\). At every point where any link derivative of \(\varphi_t\) can be nonzero, \(|x\cdot e_4|\le1/t+C h_t\). Thus \(G_0\le H-d_*+O(h_t)\) there by Lipschitz continuity. A ball of radius \(h_t\) at either pole gives a lower bound on the normalizing integral by \(c h_t^3\exp(Ht-O(t^{2/3}))\). The first derivatives of the determinant are uniformly bounded, with a fixed number of nonzero link slots. Thus \(|d\varphi_t|\le Ct\) times the indicator of the derivative band. The factor \(t^2\) in its squared norm is absorbed by \(\exp(O(t^{2/3}))\). Consequently
\[
                \mathbb E_z|d\varphi_t|^2
                     \le \exp(-d_* t+O(t^{2/3})) .                 \tag{5}
\]
This includes **every exterior derivative** of this particular test. For any sufficiently small fixed disjoint caps \(A_\pm\) centered at the poles, each conditional mass is at least \(\exp(-O(t^{2/3}))\) by the same smaller balls and the upper bound \(F_t\le Ht+O(t^{2/3})\). The mass outside the fixed caps is at most \(e^{-c_0 t}\) for some \(c_0>0\), by compactness and strictness of the two maxima.

Write \(v\) for the specified unit velocity in slot \(a\). On the fixed caps, differentiation of the central log weight gives
\[
  l(x):=\partial_v F_t(x)=t\frac{j'(t|x+b_{i_0}|)}{j(t|x+b_{i_0}|)}
              \frac{(x+b_{i_0})\cdot\partial_v b_{i_0}}{|x+b_{i_0}|}.
\]
Everywhere \(|l(x)|\le t\) by \(|\partial_v b_{i_0}|=1\) and \(|j'|\le j\), interpreting the derivative at zero by the original smooth integral. On \(A_+\) it is at least \(c_1t\), and on \(A_-\) at most \(-c_1t\), for small enough caps and large \(t\). Indeed the last ratio is close to \(\pm1/\sqrt2\) at the poles and \(j'(s)/j(s)\to1\) as \(s\to\infty\). For the latter, the contribution of \(y_1\le1-\varepsilon\) under the normalized tilt is at most \(C(1+s)^{3/2}e^{-\varepsilon s}\) by the cap bound.

Differentiation of the normalized integral gives
\[
       p_t(v)=\operatorname{Cov}_z(\varphi_t,l).
\]
In the two-copy formula for the covariance the same-cap products vanish since \(\varphi_t\) is constant on each cap. Opposite caps give a positive contribution at least \(4c_1t\,\Pr_z(A_+)\Pr_z(A_-)\), and the absolute error from pairs with a point outside is at most \(4t e^{-c_0t}\). Hence
\[
                  |p_t|\ge |p_t(v)|\ge t \exp(-O(t^{2/3})).          \tag{6}
\]
The chosen velocity can depend on the point. It is transported by the isometry of an aligning gauge when returning to the original coordinates. The gauge is held fixed when differentiating. First use the isometry to carry (5) and (6) back to the original field, since the conditional law is carried to the conditional law there. Only then apply (1) at the original exterior. No value of \(A_t\) at an aligned representative is used for (2) or (3), so equivariance of \(A_t\) is needed only for the induced quotient statement below. Equations (1), (5) and (6) prove (2), and the reciprocal Rayleigh bound proves (3). The same calculation using \(p_t(v)^2/\langle p_t,A_t p_t\rangle\le\langle v,A_t^{-1}v\rangle\) gives the lower rate for the operator norm of the inverse matrix's three-dimensional \(aa\) block at this specific exterior mark.

### 4. The actual forms and the forest

For scalar real \(h\), conditional differentiation gives, in any exterior velocity \(v\),
\[
       dg[v]=\mathbb E_z d_z h[v]
                     +\sum_b{\rm Cov}_z(h,s_{b,v}).
\]
Here \(s_{b,v}\) is the derivative of the unnormalized block log weight. By conditional independence only the conditional variation in block \(b\) contributes to its summand. Define \(V_b[v,v]={\rm Var}_b s_{b,v}\) and use any valid positive Poincaré coefficients \(C_b\). The covariance is at most \(\sqrt{C_b V_b[v,v]\,\mathbb E_z|d_bh|^2}\) in magnitude, by conditioning on all other blocks first. Cauchy–Schwarz over the exterior and all block terms gives (1) with \(D_t=1\) and \(A_t=(I+\sum_b C_b V_b)^{-1}\). The smaller \(W=(I+4\sum_b C_b V_b)^{-1}\) of YM-R238 therefore also satisfies (1).

One can even replace \(C_b V_b[v,v]\) by
\[
           H_b[v,v]=
        \sup_{u:\,\mathbb E_b |du|^2>0}
          \frac{|{\rm Cov}_b(u,s_{b,v})|^2}{\mathbb E_b|du|^2}
\]
over smooth functions of the block. This is a quadratic form by the Riesz representation in the Hilbert space obtained by completing functions modulo constants in the gradient norm. Boundedness follows from the preceding variance bound. Equivalently it is the pairing of the centered score with its inverse nonnegative conditional generator on mean-zero functions. The same Cauchy–Schwarz proof yields (1) for the stronger coefficient \((I+\sum H_b)^{-1}\). Thus the obstruction also applies after making this replacement, independently of the sharpness of any chosen \(C_b\).

For an equivariant coefficient and the forest of YM-R245 put \(\bar A=J A_t J^*\) at the section, with \(J\) the differential of the quotient map. Write \(p_t=J^*\bar p_t\) there. Invariance gives this identity and annihilates the residual root gauge directions for \(\bar p_t\). Then
\[
 \langle\bar p_t,\bar A\bar p_t\rangle=\langle p_t,A_t p_t\rangle,
              \qquad |\bar p_t|\ge |p_t|/\|J\|_{\rm op}.
\]
The bounded forest has a uniform operator norm bound on \(J\) by the bounded path lengths and edge multiplicities in YM-R245 Section 3. Thus the quotient Rayleigh ratio still has rate \(d_*\), and (3) holds there as well. The invariant event has the same probability by the exact Haar factorization. For a comparison valid almost everywhere, invariance of the test, energy and quadratic pairing transfers it to the section in the quotient law by this factorization. For a coefficient instead specified directly on the quotient, assume its version of (1) for smooth root-invariant tests with the product metric at the section, including the internal links. The restriction of \(\varphi_t\) to the section is such a test. Chord derivatives hold tree links fixed, so their squared norm is bounded by the original exterior squared norm. The internal norm is unchanged. Thus (5) remains an upper bound there and \(|\bar p_t|\ge |p_t|/\|J\|_{\rm op}\) still gives the required lower bound. This case needs no choice of lift of a quotient coefficient. No claim is needed that slot \(a\) itself is retained.

### 5. Scope for likelihoods

Suppose instead the pointwise comparison bounds \(\langle d\sqrt{\mathbb E_z h},A_t d\sqrt{\mathbb E_z h}\rangle\) by \(D_t\mathbb E_z|d\sqrt h|^2\) for positive invariant likelihoods satisfying the small oscillation requirements of YM-R238. Put \(h_\pm=1\pm\epsilon(\varphi_t-\mathbb E\varphi_t)\) with equal priors. At every fixed box and \(t\) they satisfy \(\mathbb E h_\pm=1\) and \((h_++h_-)/2=1\) pointwise. Compactness permits arbitrarily small positive bounds on slopes and oscillation by decreasing \(\epsilon>0\). Divide the estimate by \(\epsilon^2/4\) and take a sequence \(\epsilon\downarrow0\) at that box, intersecting the countably many full-probability sets. This gives (1) on \(\varphi_t\), also if the estimate is averaged over these two labels. Hence (2)–(3) still follow. The conditional means need not be one in this argument.

## Not done / not checked

GAP: The result forces a bad pointwise comparison on a small set. Away from this set the same global test may pay substantial energy. Adding an exterior cutoff could cost substantial energy as well. The proof gives no divergence of the integrated entropy cost, no estimate on the actual optimizing likelihoods, and no obstruction to a physical mass gap. The upper and lower moment exponents remain far apart.

## Resume here

Compare the field mass of the regions with large conditional derivative cost to the variation of the actual optimizing observables there. A proposal to improve the pointwise metric should specify its test class, since invariant small-amplitude likelihoods already detect the loss above.
