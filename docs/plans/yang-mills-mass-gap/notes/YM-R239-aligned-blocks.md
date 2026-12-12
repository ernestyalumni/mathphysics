# YM-R239 | Conditional variance on seven Wilson links with aligned transports

## Result

Take one residual link \(x\) of the parity matching of YM-R190 and the six selected links in the faces through \(x\). Fix the exterior. In suitable unit quaternion coordinates the conditional density of the seven links is proportional to
\[
                 \exp\!\left(t\sum_{i=1}^6 y_i\cdot(b_i+x)\right)
\]
against product probability Haar. Each \(b_i\) is a vector of norm at most five determined by the exterior. Define
\[
 E_*=36-\max_{a\in S^3}\sum_{i=1}^6 |b_i+a| .
\]
This is the minimum total price of the 36 incident faces over the seven links at the given exterior, with the factor \(t\) omitted. For the product of unit round metrics, the full conditional Poincaré coefficient admits the bounds
\[
\begin{array}{c|c|c}
 \text{hypothesis}&\text{coupling}&
  \text{upper bound on the coefficient}\\ \hline
 E_*\le5/2 &t>0&8/t\\
 E_*\le3 &t>0&24/t\\
 E_*\le7/2 &t>0&224/t\\
 E_*\le81/20 &t\ge100&436/t .
\end{array}                                                        \tag{1}
\]
In particular \(|b_i-5a|\le\delta\) for \(\delta\ge0\), every \(i\) and one unit \(a\) implies \(E_*\le6\delta\). The last line requires no positive lower bound on every \(|b_i+x|\).

In the original periodic Wilson law, for \(k\) specified disjoint blocks and any \(h\ge0\),
\[
       \Pr\{E_*>h\text{ for every block}\}
            \le \exp[(36C_{\gamma,D_0}-\gamma t h)k]                 \tag{2}
\]
in the range of YM-R174 (4) specified in Section 6. This controls simultaneous failure of the geometric condition. A bound on the inverse energy weights of a larger residual field needs a separate comparison.

## Labels

**conjectured**. Paper calculation. The matching and one-spin covariance argument are from YM-R190 Section 3, with precedents discussed in YM-R211. YM-R201 (5) gives a sharper one-spin gap. We include a shorter estimate sufficient for (1). The variance argument uses weighted integration by parts on the round sphere. Equation (2) imports the joint face moment of YM-R174. No measurements or formal replay.

## Evidence

### 1. Conditional law and variance descent

Use the untwisted periodic four-dimensional fundamental \(SU(2)\) Wilson probability with weight \(\exp[-t\sum_p c_p]\) against independent probability Haar, \(c_p=1-\operatorname{ReTr}(U_p)/2\). Take even periods at least four. The matching selects one link of every face. The six three-edge transports around each selected link use disjoint sets of residual links. In particular the six faces through \(x\) have six distinct selected links. Their six groups of six faces are disjoint because each face has only one selected link. They account for every face meeting any of the seven links.

Using the transport formula in YM-R232, the selected spin in group \(i\) sees the tilt vector \(t(v_i+O_i x)\). Here \(v_i\) is the sum of the five transports through other faces. Left and right unit multiplication and possible inversion of \(x\) give a real orthogonal map \(O_i\) fixed by the exterior. Applying \(O_i^*\) to the selected spin and writing \(b_i=O_i^*v_i\) gives the density in the Result, with unchanged Haar measure and metric. Maximizing first over the six spins and then over \(x\) proves the formula for \(E_*\). It is continuous in the exterior and gauge invariant by its minimum-price characterization.

Write \(C_X\) for a Poincaré coefficient of a marginal on \(X\), \(C_Y\) for a uniform conditional coefficient on \(Y\) given \(X\). A coefficient \(C\) means \({\rm Var}(f)\le C\int|df|^2\) in the indicated probability. Suppose the directional derivative of the conditional log density in each unit \(X\)-direction has conditional variance at most \(V_0\). Then a joint coefficient is
\[
                         C_Y+C_X(1+C_Y V_0).                         \tag{3}
\]
Indeed the derivative of the conditional mean of \(f\) is the conditional mean of its derivative plus its conditional covariance with that log derivative. Cauchy bounds the norm by
\((\mathbb E_Y|d_X f|^2)^{1/2}+\sqrt{C_Y V_0}(\mathbb E_Y|d_Y f|^2)^{1/2}\).
Squaring with Cauchy and decomposing variance gives (3). All probability densities here are strictly positive and smooth at each fixed exterior and \(t\).

### 2. A sphere estimate with a variable coefficient

For the round sphere \(S^3\) with probability proportional to \(e^\Phi d\sigma\), with \(\sigma\) probability Haar, use \(\Delta={\rm div}\nabla\) and the nonnegative weighted generator \(L=-\Delta-\nabla\Phi\cdot\nabla\). For any smooth scalar function \(\lambda\), the scalar gap is at least \(g>0\) if the following tensor is at least \(g I\).
\[
  2I-{\rm Hess}\,\Phi+
   \left[\lambda\Delta\Phi+\langle\nabla\lambda,\nabla\Phi\rangle+
                  \lambda(1-\lambda)|\nabla\Phi|^2\right]I.          \tag{4}
\]
To check this, the integrated weighted Bochner identity on the closed sphere gives
\[
 \int(Lf)^2=\int\left(|\nabla df|^2+
                  (2I-{\rm Hess}\,\Phi)(df,df)\right)
\]
with weighted integrals. The curvature two is the Ricci tensor coefficient on the unit three-sphere. Expand \(\int|\nabla df+\lambda\,d\Phi\otimes df|^2\ge0\) and integrate \(\lambda\langle\nabla\Phi,\nabla|df|^2\rangle\) by parts against the weight. This bounds the kinetic term below by the integral of the bracket in (4) times \(|df|^2\). Applying the result to the first positive eigenfunction proves the assertion. The compact smooth weighted operator has discrete spectrum and smooth eigenfunctions, with only constants at zero by connectedness.

For \(\Phi=r u\), \(u=n\cdot x\) with \(n\) unit and \(r>0\), take \(\lambda=1/3-2u/9\). Since \(\lambda(1-\lambda)\ge8/81\), \(\Delta u=-3u\), \({\rm Hess}\,u=-uI\) and \(|\nabla u|^2=1-u^2\), (4) is bounded below by the metric times
\[
       2r/3+2u^2+(8/81)(r-9/2)^2(1-u^2)\ge 2r/3 .                  \tag{5}
\]
This proves the one-spin coefficient \(3/(2r)\) used below.

Set \(j(r)=\int e^{r y_1}d\sigma(y)\) and \(b(r)=(\log j)'(r)\). For completeness, the density of \(y_1=z\) is proportional to \(e^{rz}\sqrt{1-z^2}\). Integration of the derivative of \(e^{rz}(1-z^2)^{3/2}\) gives \(3b=r(1-b^2-b')\). Also \(b'\) is the variance of \(z\). The ratio \(b(r)/r=\mathbb E_r(1-z^2)/3\) is nonincreasing because the weight on \(|z|\) is proportional to \(\cosh(r|z|)\) times its Haar weight and the likelihood ratio for increasing \(r\) is increasing in \(|z|\). Thus \(0\le b'\le b/r\). The tilted spin covariance has radial eigenvalue \(b'\) and transverse eigenvalues \(b/r\) by the radial log partition function. It is bounded above by \(I/r\). Finally \(r(1-b^2)\le4b\) gives \(b(r)\ge r/(r+4)\).

Conditional on \(x\), for independent spins with \(R_i=|b_i+x|>0\), (5) and the covariance bound give
\[
              C_Y\le\max_i\frac{3}{2tR_i},\qquad
              V_0\le t\sum_i\frac1{R_i}.                           \tag{6}
\]
Use uniform upper bounds on the right when applying (3). The first follows by iterating the product variance inequality. The second uses the variance of \(t\sum_i y_i\cdot v\) for a unit tangent \(v\) at \(x\). Both apply also to a subset of the spins.

### 3. The marginal and the alignment inequalities

For an index set \(I_0\) of integrated spins put
\[
 \Phi(x)=\sum_{i\in I_0}\log j(tR_i)+t z\cdot x,\qquad
 \alpha_i=\frac{t b(tR_i)}{R_i},\quad A=\sum_{i\in I_0}\alpha_i,
 \quad B=\sum_{i\in I_0}\alpha_i b_i+t z .
\]
The fixed vector \(z\) is zero for the ordinary marginal. It will be one held spin in Section 5. In these calculations all integrated spins satisfy \(r_i=|b_i|>1\). Use the affine formula
\(R_i^2=1+r_i^2+2b_i\cdot x\) in a neighborhood of the sphere, so \(B\) is the ambient gradient. With \(P_x=I-x\otimes x\),
\[
\begin{split}
 \beta_i&=-\frac{d\alpha_i}{d(b_i\cdot x)}
          =\frac{\alpha_i-t^2 b'(tR_i)}{R_i^2}
                   \in[0,\alpha_i/R_i^2],\\
 {\rm Hess}\,\Phi&=-(x\cdot B)I-\sum_{i\in I_0}
                    \beta_i(P_x b_i)\otimes(P_x b_i),\\
 \Delta\Phi&\ge-3x\cdot B-A,\qquad
 \|dB\|\le\sum_{i\in I_0}\alpha_i\frac{r_i}{r_i-1}.
\end{split}                                                         \tag{7}
\]
The Hessian and Laplacian are intrinsic. The derivative \(dB\) in (7) is taken along unit tangent vectors at \(x\), with values in the ambient space. The last two estimates use \(|P_x b_i|=|P_x(b_i+x)|\le R_i\) and \(R_i\ge r_i-1\). Write \(D=|B|>0\) and \(u=x\cdot B/D\) whenever the bounds below apply. Then
\[
       |\nabla\Phi|^2=D^2(1-u^2),\qquad
       |\nabla u|\le(1+\|dB\|/D)\sqrt{1-u^2}.                        \tag{8}
\]
For the second inequality differentiate \(x\cdot(B/D)\). The first derivative term projects \(B/D\) perpendicular to \(x\), the second projects \(x\) perpendicular to \(B\).

Fix a maximizing \(a\) in the definition of \(E_*\). Put \(d_i=6-|b_i+a|\ge0,\ c_i=a\cdot b_i\). Thus \(\sum d_i=E_*\), \(r_i\ge5-d_i\) and \(2c_i=(6-d_i)^2-1-r_i^2\). The index \(i\) on \(c_i\) refers to a scalar product, distinct from the face prices \(c_p\). Set \(\alpha_0=t b(6t)/6>0\). The bounds on \(b\) and \(b/r\) give
\[
        1\le\alpha_i/\alpha_0\le6/(r_i-1),\qquad
        6\alpha_0\ge\frac{6t^2}{6t+4}\ge t-2/3 .                    \tag{9}
\]

For the lower estimate on the ratio, use that \(b(r)/r\) is nonincreasing and \(R_i\le6\). For the upper estimate,
\(\alpha_i/\alpha_0=(6/R_i)b(tR_i)/b(6t)\le6/R_i\le6/(r_i-1)\)
by monotonicity of \(b\).

For the full set of six indices and \(z=0\), the following table gives lower bounds \(D\ge a\cdot B\ge p A\) and upper bounds \(\|dB\|\le qD\).
\[
\begin{array}{c|c|c|c}
 \text{condition}&p&\ell&q\\ \hline
 E_*\le5/2 &2&7&1\\
 E_*\le3 &3/2&7&4/3\\
 E_*\le7/2 &9/8&53/8&2\\
 E_*\le81/20,\ \min_i r_i\ge5/4 &3/5&13/2&25/3 .
\end{array}                                                         \tag{10}
\]
To verify the \(p\) column, for each row write \(H=5-p\). We have
\[
               (c_i-p)\alpha_i/\alpha_0\ge H-\ell d_i .           \tag{11}
\]
If \(c_i\ge p\), the left side is at least \(H-6d_i+d_i^2/2\) and \(\ell\ge6\). Otherwise \(r_i>1\) in each row, and (9) gives the lower bound
\(3((6-d_i)^2-1-2p-r_i^2)/(r_i-1)\).
Its derivative in \(r_i\) is
\(-3[(r_i-1)^2+(6-d_i)^2-2-2p]/(r_i-1)^2\), nonpositive in every row. Thus the worst value is at \(r_i=5\) and gives
\(3H/2-9d_i+3d_i^2/4\).
This dominates \(H-\ell d_i\) because \((9-\ell)^2\le3H/2\) in every row. Summing (11) works since \(6H\ge\ell E_*\) in the corresponding ranges.

For rows one, two and four the \(q\) column follows from (7), \(D\ge pA\) and the lower bounds \(r_i\ge5/2,2,5/4\), respectively. In row three strengthen \(p\) on the left of (11) to \(p_i=\max(9/8,r_i/(2(r_i-1)))\), keeping its original right side. Only \(3/2\le r_i<9/5\) needs a check. Here \(d_i\ge16/5\), \(c_i\ge((5/2)^2-1-(9/5)^2)/2\ge1\), \(p_i\le3/2\) and \(\alpha_i/\alpha_0\le12\). Thus the new left side is at least \(-6\), greater than \(31/8-(53/8)d_i\). Summing gives \(D\ge\sum_i p_i\alpha_i\), so (7) gives \(q=2\).

### 4. Returning to all seven variables when every \(r_i\) is bounded away from one

By (4), (7) and (8), for \(0\le\lambda\le1\) a lower bound on the marginal gap is the infimum of
\[
  2+(1-3\lambda)Du-\lambda A+
        \langle\nabla\lambda,\nabla\Phi\rangle+
                       \lambda(1-\lambda)D^2(1-u^2) .              \tag{12}
\]
In the first three rows of (10), take \(\lambda=1/3-u/6\), so \(\lambda\le1/2\), \(\lambda(1-\lambda)\ge5/36\) and \(|\nabla\lambda|\le(1+q)\sqrt{1-u^2}/6\le(1+q)/6\). Writing \(s=|\nabla\Phi|\), use \(s^2/18-(1+q)s/6\ge-(1+q)^2/8\). The resulting pointwise lower bound is
\[
 2-\frac{(1+q)^2}{8}-\frac A2+\frac D2 u^2+
                         \frac{D^2}{12}(1-u^2)
 \ \ge\ \frac54-\frac{(1+q)^2}{8}+\frac{p-1}{2}A .
\]
The last step uses \(D^2/12\ge D/2-3/4\). By (9), \(A\ge t-2/3\). Hence the three respective lower bounds are at least \(t/2,t/4,t/16\), with additive margins \(5/12,29/72,1/12\).

For the last row of (10) take \(t\ge100\), \(\lambda=1/2-3u/8\). At a fixed point regard \(D,A\) as numbers and consider the quadratic polynomial \(P(u)=(1-3\lambda)Du-\lambda A\). Its endpoint values are
\[
   P(1)=5D/8-A/8\ge A/4,\qquad
   P(-1)=13D/8-7A/8\ge A/10.
\]
The line interpolating the two values exceeds the quadratic by \((9/8)D(1-u^2)\). By (8) the derivative term in (12) is at least \(-(7/2)D(1-u^2)\). The last term contributes at least \((7/64)D^2(1-u^2)\), covering both losses because \(D\ge(3/5)(t-2/3)\ge296/7\). This proves a marginal gap at least \(2+A/10\ge t/10\).

For all four rows the block coefficients now follow from (3) and (6). At most one \(d_i\) exceeds half the permitted total \(h\). Thus for at least five indices \(R_i\ge4-h/2\), and for the remaining one \(R_i\ge4-h\) in the first three rows or \(R_i\ge1/4\) in the last. These give the respective upper bounds
\[
\begin{array}{c|c|c|c|c}
 h & t C_X &t C_Y& V_0/t & t(C_Y+C_X(1+C_Y V_0))\\ \hline
 5/2&2&1&5/2&8\\
 3&4&3/2&3&24\\
 7/2&16&3&17/4&224\\
 81/20&10&6&7&436 .
\end{array}
\]
For example the last score bound uses \(4+5/(4-81/40)<7\). The last row here still assumes \(r_i\ge5/4\) at every index.

### 5. Reversing the integration for one weak external vector

Assume \(E_*\le81/20,\ t\ge100\) and one \(r_i<5/4\). Denote its external vector by \(b_*\) and its spin by \(z\). This index has \(d_i>15/4\), so it is unique and the remaining five deficits sum to at most \(3/10\). Also
\[
        a\cdot b_*\ge\big((39/20)^2-1-(5/4)^2\big)/2=31/50 .
\]
There is no uniform positive lower bound on \(|x+b_*|\) from these length estimates. Instead hold \(z\) fixed and integrate the five other spins first. Use (7) with \(I_0\) consisting of these five indices and the term \(t z\cdot x\). Each \(r_i\ge47/10\) on this list, so \(R_i\ge37/10\). By (9),
\[
 \frac45 t\le A\le\frac{50}{37}t<\frac32t,\qquad
 a\cdot B\ge5A-6\sum_{i\in I_0}\alpha_i d_i-t
              \ge5A-\frac{18}{37}t-t\ge\frac52t .
\]
The upper bound uses \(b(r)\le1\). Also \(\|dB\|\le(47/37)A\le D\).

Use \(\lambda=2/5-7u/20\). For later use, whenever \(\|dB\|\le D\), (8) shows that the derivative term in (4) is at least \(-(7/10)D(1-u^2)\). The polynomial \((1-3\lambda)Du-\lambda A\) lies below its interpolating line by \((21/20)D(1-u^2)\). Since \(\lambda(1-\lambda)\ge19/400\), the positive gradient term covers both losses for \(D\ge700/19\). At the two endpoints the polynomial is
\[
       (17/20)D-A/20\ge2t,\qquad (5/4)D-3A/4\ge2t .
\]
Thus (12) gives a conditional gap at least \(2t\) for \(x\) given \(z\), uniformly in \(z\).

We next need a gap for the marginal law of \(z\). First \(\mathbb E[x\mid z]\cdot a\ge0\). Indeed the affine squared-length extension used in (7) still has \(a\cdot B\ge(5/2)t\) throughout the closed unit ball, since \(r_i-1\le R_i\le r_i+1\le6\) there and hence \(\alpha_i\ge\alpha_0\). This extension agrees with the potential on the sphere. On every chord parallel to \(a\) the log density is increasing. Pairing reflected sphere points across \(a^\perp\) proves the expectation bound.

Write \(\Phi_0(x)\) for the sum of the five log factors alone. The marginal of \(z\) has log density up to a constant
\[
     \Psi(z)=t b_*\cdot z+
                \log\int e^{\Phi_0(x)+t z\cdot x}d\sigma(x).
\]
Its ambient gradient and Hessian satisfy
\[
 B_z=t(b_*+\mathbb E[x\mid z]),\qquad
 D_z=|B_z|\ge(31/50)t,\qquad
 0\le dB_z=t^2{\rm Cov}(x\mid z)\le(t/2)I .
\]
The covariance bound applies the conditional gap to each ambient linear function of \(x\), whose spherical gradient has norm at most the norm of its coefficient. Thus \(\|dB_z\|\le D_z\). Set \(u_z=z\cdot B_z/D_z\). The intrinsic bounds are
\[
        {\rm Hess}\,\Psi\le(t/2-D_z u_z)I,\qquad
        \Delta\Psi\ge-3D_z u_z .
\]
These signs reflect the positive ambient covariance. Formula (8) holds with \(B_z,\Psi,z\) in place of \(B,\Phi,x\). Apply (4) with the same affine function of \(u_z\). The previous interpolation now uses \(A=0\) and includes an extra cost \(t/2\) from the Hessian. Since \(D_z\ge700/19\), the lower bound is at least
\[
             2+(17/20)D_z-t/2\ge 2+(27/1000)t\ge t/40 .
\]

To recover the joint law of \((z,x)\), take the marginal variable in (3) to be \(z\), the conditional variable \(x\). The score variance costs at most \(t/2\) by the covariance estimate just obtained for \(x\mid z\). Thus a joint coefficient is \(1/(2t)+(40/t)(1+1/4)\le51/t\). The five remaining spins given \((z,x)\) have coefficient at most \(1/(2t)\) and directional score variance at most \(3t/2\) by (6), as only the \(x\) component enters their tilts. Applying (3) again gives at most \(1/(2t)+(51/t)(1+3/4)<90/t\). This completes (1), including the possibility of a vanishing tilt of the exceptional spin for some \(x\).

### 6. The simultaneous failure event

Use the unfixed periodic law, \(t\ge1\), \(0<\gamma<1\), with \((\log t)/m\le D_0\) for a box side \(m\). YM-R174 (4) gives
\[
 \mathbb E\exp\!\left(\gamma t\sum_{p\in F}c_p\right)
                       \le e^{C_{\gamma,D_0}|F|}
\]
for every deterministic set \(F\) of distinct positive faces. In detail YM-R174 (1) raises a ratio of partition functions to the fraction of four-cells incident to \(F\), at most \(4|F|\) divided by the volume. Its (3) bounds the log ratio per site, yielding (4) there. The scalar weight called \(j(s)\) in that comparison is \(e^{-s}j(s)\) in the present notation. Take \(k\) specified blocks with disjoint seven-link sets. Their selected links are distinct, so the corresponding \(36k\) faces are also distinct. In fact a face containing the central residual link of another block would have to contain a selected link of that other block, which is impossible. The exteriors may overlap. Conditional on the common exterior, the block variables have a product distribution, since no face couples two blocks.

For each block the actual sum of the 36 prices is at least \(E_*\) at every choice of its interior. Apply the moment estimate to the union of faces and Markov's inequality at \(hk\). This proves (2) for the original law and hence also for the marginal of the exterior. It does not use independence of the exterior events.

There is also a bound for failure of the original direction test. At any unit \(a\), let \(d_i(a)=6-|b_i+a|\). Since \(|b_i|\le5\),
\[
              |b_i-5a|^2\le60d_i(a)-5d_i(a)^2\le60d_i(a).
\]
If no common direction achieves \(\max_i |b_i-5a|\le\delta\), evaluate at \(a=x\). One group has \(d_i(x)>\delta^2/60\), so its six faces alone have price above \(\delta^2/60\). Choose such a group in each failing block and sum over at most \(6^k\) choices. The joint failure probability is at most
\[
                \left[6\exp(6C_{\gamma,D_0}-\gamma t\delta^2/60)\right]^k .
\]
Conversely a common direction with error at most \(\delta\) gives \(|b_i+a|\ge6-\delta\) for each \(i\), proving the sufficient condition in the Result. All events concern prescribed blocks, with no field-dependent selection.

## Not done / not checked

GAP: a conditional Poincaré estimate on these exterior events gives no uniform estimate on the interacting law of the remaining links. An energy or entropy bound for that law must account for derivatives of its conditional integration and for concentration on the exceptional set. Equations (1)–(2) alone prove no physical seed, continuum construction or mass gap.

## Resume here

Combine the last line of (1) with a bound valid at every exterior, retaining the dependence of the exceptional cost on the local defect \(E_*\). For the resulting energy on the remaining field, test whether its small coefficients can be controlled under the required likelihoods.
