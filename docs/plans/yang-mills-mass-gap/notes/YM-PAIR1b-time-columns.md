# YM-PAIR1b. Time columns with the Wilson exterior fixed

## Result

For \(119/50\le\beta\le12/5\), including \(11949/5000\), a column of **three** free spatial links at successive times has endpoint maximal correlation below \(53/100\) at every fixed Wilson exterior. This gives more than \(71/100\) loss of the exposed variance across two steps. It uses a sharper estimate for the nonlinear part of a spherical tilt integral.

For arbitrary \(\beta\ge0\) and arbitrary column length, a two-step kernel has sharp uniform log cross-ratio diameter \(2\log Z(2\beta)\). This gives exponential decay along the column even at interior times with arbitrary messages from both ends. The second result allows all links of a spatial color from just after the probe slice to just before the pinned return slice to remain free. Equation (10) gives the remaining exposure requirement for the conditional memory problem.

## Labels

**Conjectured** pending independent paper review. Analytic conditional estimates. No measurements. The column contraction and its implication for the original scores are separate from a physical estimate on those scores.

## Evidence

I used PAIR1 at a7a30b89f, especially its (3)–(5) and derivative-spread calculation (independent review 8b7c150ac), CL, CM and CN at 66889ec30, and GLUE6j at 8a32c425f. PAIR1a at 0b02bdc88 applies the pair bound to one step. The PI pointed out the interior-message issue in a proposed longer recursion. The parallel PAIR1 review team suggested the canceled-tilt check in §3.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show a7a30b89f:"$N/YM-PAIR1-uniform-two-link-odds.md" | sed -n '21,141p'
git show 8a32c425f:"$N/YM-GLUE6j-martingale-shells.md" | sed -n '61,70p'
sed -n '28,131p' "$N/YM-R552cl-angular-memory.md"
sed -n '26,88p;167,216p;304,352p' "$N/YM-R552cm-parallel-loss.md"
sed -n '189,235p;327,351p' "$N/YM-R552cn-exterior-loss.md"
~~~

### 1. A smaller chord defect

Use probability Haar on the unit \(S^3\), \(Z(r)=\int e^{rx_1}\,dx\), \(A=(\log Z)'\), and \(g(s)=A(\sqrt s)/\sqrt s\) with \(g(0)=1/4\). By PAIR1 (3), \(g\) is smooth at zero and decreasing, and the covariance of a linear tilt is at most \(I/4\). In fact \(g'<0\) for \(s>0\) by the strict series covariance there. It is also convex. The Riccati identity in PAIR1 gives
\[
 \begin{split}
 2s g'&=1-4g-sg^2,\\
 2s g''&=-(6+2sg)g'-g^2,\\
 2s g'''&=-(8+2sg)g''-2g'(2g+sg').
 \end{split}
\]
Here \(2g+sg'=(1-sg^2)/2>0\) since \(A\) is the mean of a nonconstant axial coordinate of magnitude at most one. Multiplication of the last equation divided by \(2s\) by \(s^4\exp(\int_0^s g(v)\,dv)\) gives a nonnegative derivative of that factor times \(g''\). The product vanishes at zero, proving convexity.

Let
\[
 h(t)=\log Z(\sqrt{D^2+\beta^2+2D\beta t}),\qquad -1\le t\le1 .
\]
The derivative \(D\beta g(D^2+\beta^2+2D\beta t)\) is decreasing and convex for \(D\ge0\). For the stated benchmark interval, PAIR1 §3 gives spread \(\Delta=h'(-1)-h'(1)\le106/75\), uniformly in D. For clarity, that estimate uses \(L=1+\sqrt{(D-\beta)^2+9}\), \(U=3/2+\sqrt{(D+\beta)^2+25/4}\), \(LU>9D\) and \(U-L\le1/2+2\beta\) in \(D\beta(1/L-1/U)\).

If \(\ell\) is the affine chord, then
\[
                 0\le h-\ell\le \tfrac8{27}\Delta<21/50.          \tag{1}
\]
Indeed in \(u=(t+1)/2\), the function \(k(u)=h'(2u-1)\) minus \(k(1)\) is a positive superposition of ramps \((1-u/a)_+\), \(0<a\le1\), of total mass \(\Delta\). Use the atom \(-k'(1)\) at one and the density \(a k''(a)\) by integration by parts. For a ramp its primitive minus the chord of the primitive peaks where the ramp equals its mean \(a/2\), giving \(a(1-a/2)^2/2\). This is at most \(4/27\), attained at \(a=2/3\). Restoring the factor two of the original interval proves (1), including the constant case.

### 2. Three free spins

Work first on an open path with joint density proportional to
\[
     \exp\left(\sum_{j=0}^n b_j\cdot x_j+
                       \beta\sum_{j=0}^{n-1}x_j\cdot x_{j+1}\right).
                                                                    \tag{2}
\]
All \(b_j\in\mathbb R^4\) are arbitrary. Orthogonal maps on individual edges can be removed successively along the path with the corresponding rotations of the fields.

For \(n=2\), the marginal of \(x_1\) is a linear tilt multiplied by
\(Z(|b_0+\beta x_1|)Z(|b_2+\beta x_1|)\) up to normalization. Absorb both affine chords into the tilt, allowing distinct axes. A zero field gives a constant factor. By (1) the residual multiplier has range ratio at most \(e^{42/50}\). PAIR1 (5) gives the round-gradient Poincaré constant \(1/3\) for the linear tilt. Thus the middle marginal has constant at most \(e^{42/50}/3\), by minimizing variance over constant centers and comparing energy back to the marginal.

For \(j=0,2\), write \(F_j(x_1)=E[f_j(x_j)\mid x_1]\). Its tangential gradient is \(\beta\) times the tangent projection of \(\operatorname{Cov}(x_j,f_j\mid x_1)\). This follows by differentiating the normalized conditional tilt, valid for square-integrable tests by boundedness and strict positivity on the compact sphere at fixed fields. The covariance bound gives
\[
 \operatorname{Var} F_j\le Q_2 E\operatorname{Var}(f_j\mid x_1),
              \qquad Q_2=\frac{\beta^2}{12}e^{42/50}.
\]
Hence each adjacent prediction has squared centered norm at most \(Q_2/(1+Q_2)\). The endpoints are independent given the middle. The centered endpoint operator factors through these two predictions, one adjointed, so its **unsquared** norm satisfies
\[
        r(x_0,x_2)\le Q_2/(1+Q_2)<53/100 .                       \tag{3}
\]
Indeed \(\log(61/40)>2(21/101)+2(21/101)^3/3>21/50\), so \(Q_2<(12/25)(61/40)^2<53/47\). The same argument for one edge, with just one chord, gives pair odds below \((12/25)(61/40)=183/250\). This last refinement depends on the same PAIR1 tilt proof.

### 3. What changes on a longer path

Integrating intervening sites before conditioning on a distant endpoint generally adds a nonlinear function at the cut. In particular, conditioning the left part only on a distant right endpoint cannot justify reusing (3) with a changed linear field. Conditioning on the *immediate* next site preserves the form (2) on the left, but changes the information in the variance comparison.

For a check at any fixed \(\beta>0\), use the one incoming message with \(D>0\) in §1 and add the field \(-h'(0)t\) at its recipient, with no other incident interaction. As \(D\downarrow0\),
\[
 h(t)-h(0)-h'(0)t = D^2\beta^2 g'(\beta^2)t^2+O(D^3)
\]
uniformly on \([-1,1]\), by the derivative formula there. After normalization the axial second moment is \(1/4+D^2\beta^2 g'(\beta^2)\operatorname{Var}_{\rm Haar}(t^2)+O(D^3)<1/4\) for small positive D. By transverse rotations each transverse coordinate has mean zero and variance \(v>1/4\). Its Rayleigh quotient for the round-gradient energy is \((1-v)/v<3\). Thus both sharp linear-tilt inputs can fail for an integrated message. This is a check on the path class and does not assert attainability of these particular fields at Wilson pins.

### 4. A sharp two-step diameter at all couplings

With end weights left arbitrary, integrating the intervening link gives
\[
     K(x,z)=Z(|b+\beta x+\beta z|).
\]
Set \(\Phi(v)=\log Z(|v|)\). This is convex in the vector by the log moment-generating function identity. It is increasing and concave as a function of squared radius because that derivative is \(g/2\). Write
\(m=b+\beta(x+x'+z+z')/2\), \(a=\beta(x-x')/2\), \(c=\beta(z-z')/2\). The two numerator arguments of a cross ratio are \(m\pm(a+c)\), and the two denominator arguments are \(m\pm(a-c)\). The latter average of \(\Phi\) is at least \(\Phi(m)\). The former average is at most \(\log Z(\sqrt{|m|^2+|a+c|^2})\). By decreasing increments and \(Z(0)=1\),
\[
 \log\frac{K(x,z)K(x',z')}{K(x,z')K(x',z)}
               \le 2\log Z(|a+c|)\le2\log Z(2\beta).             \tag{4}
\]
Equality holds for \(b=0,\ x=z=-x'=-z'\). This sharpness is for the diameter.

By GLUE6j (5), an edge of log diameter \(\Delta\) with arbitrary positive endpoint factors has maximal correlation at most \(\tanh(\Delta/4)\). The endpoint factors cancel in the diameter in either direction. Equivalently, the likelihood-ratio range gives that bound on both oscillation contractions, and the product bounds the centered two-way eigenvalue. At fixed path data the normalized kernel is continuous positive on compact spheres, so any nonzero norm is attained with bounded singular functions.

Between any two sites at distance n in a path, integrate away the two outer tails into endpoint factors. Eliminate the first, third and subsequent odd interior sites relative to the first endpoint. The retained chain has two-step edges (4) and possibly one ordinary edge with diameter \(4\beta\). Every adjacent joint marginal in this chain has only single-end factors besides its edge, since removing the edge separates the path. Centered conditional expectation composes along this Markov chain with its actual marginals. Consequently
\[
 \begin{split}
 c_\beta&=\frac{Z(2\beta)-1}{Z(2\beta)+1},\\
 r_n&\le R_n=c_\beta^{\lfloor n/2\rfloor}
                   (\tanh\beta)^{n\bmod 2}, \qquad n\ge1 .        \tag{5}
 \end{split}
\]
For positive \(\beta\), \(Z(2\beta)=E_{\rm Haar}\cosh(2\beta x_1)<\cosh(2\beta)\), so \(c_\beta<\tanh^2\beta\). This improves the uniform single-edge diameter method. Equation (3) is available for a free triple with linear endpoint fields. It is not multiplied along overlapping triples.

An even stride
\[
 n=2\left\lceil Z(2\beta)\log(1/\eta)/2\right\rceil,\quad 0<\eta<1,
                                                                    \tag{6}
\]
gives \(R_n\le\eta\) since \(-\log c_\beta\ge2/Z(2\beta)\), with zero coupling immediate. For \(\beta>0\),
\[
 Z(2\beta)\le\frac{e^{2\beta}}{2\sqrt\pi\,\beta^{3/2}} .
\]
Use \(1-t^2\le2(1-t)\) in the axial Haar integral and extend \(1-t\) to infinity. In particular a bound on \(a_* e^{2\beta}/\beta^{3/2}\) at large coupling would keep this stride bounded in physical length. Fitting that length and paying for the observed part of a score are separate requirements.

At \(\beta\le12/5\) one has \(Z(2\beta)<9\). In the series with terms \(\beta^{2j}/(j!(j+1)!)\), upper bounds through \(j=7\) are \(1,2.88,2.7648,1.327104,.383,.074,.011,.002\). The remaining ratios are at most \(5.76/72=.08\). Therefore \(c_\beta<4/5\).

### 5. Multi-step score loss on the original ring

Use the exact CL §2 and CM §1 conventions. The spatial slices are \(C=X_0,\ X=X_D,\ Y=X_{P-D}\) with \(2D<P\), and \(Z_0,\ldots,Z_m=Y\) are successive elementary slices starting one step after X. All sides have at least four sites. For a reveal \(U_j\) on X, with old readings \(R_j\) including C, at fixed \(R_j,u,0<\theta<1\) use the full-field law
\[
 {\cal M}=(1-\theta)\mathbb P(\cdot\mid R_j)
                 +\theta\mathbb P(\cdot\mid R_j,U_j=u).
\]
The score \(g_i\) of CL is the difference of the two slice densities (probe-conditioned minus old) divided by their mixture density. Brackets sum all coordinates, average over \(R_j\), integrate u under its old conditional law and integrate \((1-\theta)d\theta\). Thus \(E_i=\langle E_{\cal M} g_i^2\rangle\), \(E_m=I(X:Y\mid C)=J_D\). The common bridge to C in CL (2) implies, for \(i+n\le m\),
\[
 E_i-E_{i+n}=
       \left\langle E_{\cal M}\operatorname{Var}_{\cal M}
                       (g_i\mid Z_{i+n})\right\rangle.            \tag{7}
\]
Indeed the two densities propagate by the same n-step transition, giving the conditional expectation identity for the score. This uses the actual return arc.

Take a spatial color A with no two members in one spatial face (CM gives a cover by at most 13). Fix a consecutive time interval T containing the input and output and lying strictly between X and the next copy of C. Freeze all links except the spatial links in A at times in T. Call this exterior \(H_{A,T}\). In particular every temporal link and the data at C and X are fixed. Both components of the mixture have identical conditional specification given this exterior by first disintegrating the Wilson law and then conditioning the readings, for almost all data in the brackets.

A spatial plaquette contributes at most a linear field on one free quaternion, and a temporal plaquette can couple only two successive copies of the same spatial link. The boundary temporal faces give linear fields. Thus the free variables split into independent copies of (2) with arbitrary fields after linkwise orthogonal rotations depending on the exterior. No two columns share a free variable. T can extend through Y and up to the time just before C, with no periodic free edge across C.

Define
\[
 V_i(A,T)=\left\langle E_{\cal M}\operatorname{Var}_{\cal M}
                             (g_i\mid H_{A,T})\right\rangle .
\]
For a fixed color enlarging T increases this quantity weakly by conditioning on fewer variables. In particular it dominates CM's two-slice exposure when those slices are included. A uniform bound r on the conditional endpoint maximal correlations gives
\[
 E_i-E_{i+n}\ \ge\ (1-r^2)V_i(A,T).                             \tag{8}
\]
Condition (7) further on \(H_{A,T}\). The only input variables of the fixed score still free are the color inputs, and the only additional observations from the output slice are the color outputs. In the conditional product law split the input space by subsets of centered coordinates as in CM §3. The images for distinct subsets are orthogonal, and the squared norm factor on a nonempty subset S is at most \(r^{2|S|}\le r^2\). This proves (8) without a multiplier for the number of columns. One can take a maximum over colors, not a sum.

For \(n=2\) on exactly those three times in the benchmark interval, (3) gives loss at least \(7191/10000\) times the exposure. For full T, (5) gives loss at least \(1-(16/25)^{\lfloor n/2\rfloor}\) for \(\beta\le12/5\). At \(n=2\) these are different variance budgets. For \(n=6\) even the full interval earns a fraction above \(71/100\). At general coupling (6) earns \(1-\eta^2\) whenever it fits.

### 6. Paying for overlapping intervals

Use a single stride n at each cutoff and period, allowing it to vary between lattices. Let \(L_i\) be any of the lower bounds in (8), or the largest available at i. Then
\[
 \sum_{i=0}^{m-n}L_i\le n(E_0-E_m).                              \tag{9}
\]
Each elementary decrement enters at most n differences. The same count applies to increments of the inverse energy power. In particular suppose for each sufficiently large fixed D there are \(c_D,\lambda_D>0,\ d>3\) independent of period and cutoff, and a set of starts \({\cal I}\subset[0,m-n]\) with
\[
 a_*|{\cal I}|\ge\lambda_D P,\qquad
 L_i\ge c_D\,n a_* E_i (E_i/P^3)^{1/d}
                  \quad(i\in{\cal I}).                         \tag{10}
\]
The count uses elementary time units even when starts overlap. While energies remain positive,
\(E_{i+n}^{-1/d}-E_i^{-1/d}\ge(c_D/d)n a_* P^{-3/d}\)
there by convexity. Sum and bound above by \(n(E_m^{-1/d}-E_0^{-1/d})\) to get
\[
       J_D\le [d/(c_D\lambda_D)]^d P^{3-d}.
\]
Any zero energy gives the conclusion immediately. Require (10) for each sufficiently late issued period and then every sufficiently late cutoff there. Take the cutoff first and the same outer return afterward. Fit D beyond the support and delays before either limit and increase the translation only afterward, as in CM §5. No assertion about a fixed benchmark interval is carried to a running sequence without a uniform hypothesis.

## Not done / not checked

**GAP:** The exposed variance can be small if the fixed surrounding links already predict the score. Even perfect mixing of each free column would leave that question open. No lower bound of the size in (10) is proved here. The full shell, physical conditional memory, separate CI sign and continuum gap remain open. No numerical or hardware work.

## Resume here

Compare exposure with the score energy after conditioning on the complement of a full color across the open arc. The complement still includes every temporal link. A useful next comparison would free a subset of those links while retaining an exactly disintegrated conditional chain, and bound the added variance by a quantity visible before conditioning. Keep this distinct from further shortening the conditional correlation length.
