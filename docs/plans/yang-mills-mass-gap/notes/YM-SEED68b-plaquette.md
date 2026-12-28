# YM-SEED68b. The reflected probe and the ordinary plaquette action

## Result

Use the ordinary pure SU(2) Wilson law and the single reflected bit z of SEED68. The normalization of the Wilson action used here is
\[
     c_f=1-\tfrac12\operatorname{ReTr}U_f,\qquad
     S_{\rm W}=\sum_f c_f,\qquad dP\propto e^{-\beta S_{\rm W}}d{\rm Haar}.
\]
Take f to be the positive 12-plaquette at the origin. Set
\[
      C_s=(\beta T)^2\operatorname{Cov}
                              (c_f,c_{f+2s e_3}),\qquad
      \rho(s)=\tau^{-2}E[z\,\Theta_s z] .
\]
Here \(e_3\) is the third spatial unit vector and the second plaquette is a translated copy with the same orientation. For sufficiently large coupling I obtain
\[
 \boxed{\displaystyle
        0\le C_s\le C,\qquad
        \rho(s)=\kappa_R^2 C_s+O(R^{-1/4}+T/\beta),
                    \qquad 0<c\le\kappa_R\le C .}                  \tag{1}
\]
The factor \(\kappa_R\) in §3 uses the actual one-probe law. The lower bound assumes sufficiently large \(R_0\le R\) for the chosen fixed bump. For \(R\to\infty\) the single input \(\rho(s)\to0\) of SEED68 is equivalent to
\[
         \operatorname{Cov}(c_f,c_{f+2s e_3})
                                =o(1/(\beta T)^2).                 \tag{2}
\]
The remaining issue is the improvement from the proved big-O bound to (2). This comparison neither assumes a spectral gap nor deduces one from a restricted set of probes.

## Labels

**Conjectured** pending independent review. **Source-claims** for the cited probe, score and moment estimates. The PI emphasized using the two conditional means at the same exterior and the actual reflected bump. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED54c-cosine SEED55-centered SEED57d-normal SEED57e-signed-response SEED60-rotation SEED61-conditional-moments SEED61b-tilted-response SEED63-vector SEED64-spacing SEED66e-label-bins SEED68-reflection
do
    git show b9589f27f:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A local identity for the projected squared face

Use \(M=\lfloor\beta^{1/12}\rfloor,\ L=M^2,\ s\ge L\), sides \(4s,8s,8s,8s\), \(T=\min(s,\lfloor\beta^{1/4}\rfloor)\), \(R_0\le R\le M^{1/4}\), \(\delta=\beta^{-1/2},\ \tau=\delta^2 R^5/T,\ \sigma=\tau/R\). Write \(E_d\) for conditioning on the exterior of the open anchor box of radius \(d=\lfloor s/4\rfloor\) about the origin and \(\mathcal C_d=E_d-E\). All norms in the proof are ordinary second norms unless marked.

Use the three orthonormal imaginary quaternion directions i and the root variables of SEED61 (2),
\[
 \begin{split}
 F_i&=\sqrt\beta\, i\cdot\operatorname{Im}U_f,\qquad
 v=v_f^L=\chi_f^L d_1^* A_4^{-1}\delta_f,\qquad
 Z_i=\sqrt\beta\, D_i S_{\rm W},\\
 V_i&=F_i-Z_i,\qquad \partial_i=\delta D_i .
 \end{split}
\]
Here \(D_i=D_{v,i}\) acts on the positive link e based at x by the left generator \(v(e)g_x^{-1} i g_x\) with the original signed coordinate path transport \(g_x\). The cutoff is one through radius \(\lfloor 2^{-20}L\rfloor\) and zero outside twice that radius. All links of these variables, including paths, incident squares and endpoints, lie strictly inside the box with room for a one-site shift even when \(s=L\).

For any smooth A the conditional Haar identity is
\(E_d[Z_i A]=E_d[\partial_i A]\).
Each summand is divergence free. If a path to x uses the varied positive edge, its last step is that inverse, allowing the generator to be written as right multiplication independent of the link. Otherwise it is a left multiplication independent of the link. No exterior factor is differentiated. Squaring \(V_i\) and integrating the two score terms gives exactly
\[
   E_d V_i^2=E_d\big[F_i^2-2\partial_i F_i+D_i^2 S_{\rm W}\big].     \tag{3}
\]
The last sign is positive and has no remaining factor of \(\beta\).

Two ordinary estimates suffice,
\[
 \|\partial_i F_i-(d_1v)(f)\|_2\le C/\beta,\qquad
 \|D_i^2 S_{\rm W}-\|d_1 v\|_{\ell^2}^2\|_2\le C/\beta .            \tag{4}
\]
For the first, vary in the common frame. As in SEED54c §2 the internal site rotations cancel, and any overall rotation is about i, fixing its projection. At identity the derivative of the imaginary i component is the oriented sum of edge speeds. Inserting one imaginary link deviation and one generator i gives zero imaginary i component in either order. Real deviations from 1 are quadratic in chord distance. Thus the remaining cost is bounded by a constant times the squared frame-link deviations on this root face, since all four speeds are bounded. Their second norms after squaring cost \(C/\beta\).

For the second estimate use the parallel Hessian cancellation in SEED55 §3. At identity the real-action second derivative at each square g equals \((d_1 v)(g)^2\). A first imaginary correction has zero real part in the trace with two parallel insertions. Thus the error is bounded by
\[
 C\sum_g\left(\sum_{e\in g}|v(e)|\right)^2
                          \sum_{e\in g}|U_e^{\rm frame}-1|^2 .
\]
At \(r_g=1+|x_g|_\infty\) the second norm of each squared deviation is at most \(C r_g/\beta\) by the signed coordinate swaps and SEED60 (1), as used in SEED61 (5). On a dyadic shell \(r_g\asymp j\), there are \(O(j^4)\) squares and the edge speeds are \(O(j^{-3})\) by the point kernel. The error costs \(C/(\beta j)\) there. Dyadic summation proves (4). The weight linear in \(r_g\) suffices without a logarithm.

Put
\[
      Q_f=T\sum_i V_i^2,\qquad P_f=\beta T(c_f-Ec_f).
\]
By SEED61 (1), \(\|V_i\|_4\le C/\sqrt T\), so \(\|Q_f\|_2\le C\). The unit-quaternion identity
\(\sum F_i^2=\beta(2c_f-c_f^2)\) and the fixed fourth moment \(\|c_f\|_4\le C/\beta\) from SEED4 (6) give by (3)–(4)
\[
 \boxed{\displaystyle
       \|\mathcal C_d Q_f-2 E_d P_f\|_2\le C T/\beta,
                          \qquad \|E_d P_f\|_2\le C .}              \tag{5}
\]
The last bound is on the prediction. The unprojected \(P_f\) can have second norm of order T.

### 2. Keep the actual leading orientation

Let \(T_R=(\Pi B\mathsf S)^*(\Pi B\mathsf S)\) be the deterministic six-orientation matrix of SEED57e. For the orthonormal color triple let \(u_i\) be the six root residuals of color i with the same cutoff as in §1. The 12 component is \(V_i\). Define
\[
            \mathcal U_{\rm av}=\tfrac23\sum_i u_i^{\mathsf T}T_R u_i .
\]
In SEED64 the conditional centered leading predictor is \(Z_d^L=\delta^2\mathcal C_d\mathcal U_n^L\) for a fixed unit direction n. The root rotation fixes the exterior links and rotates the color triple, so by SEED63 §1 the predictor equals \(\delta^2\mathcal C_d\mathcal U_{\rm av}\). This identity holds for the conditional means in both the vector and scalar calculations. The underlying quadratic functions can differ.

Take \(A_R\) from SEED57d (1). With \(e_{12}\) the unit orientation in six dimensions,
\[
 \big\|T_R-A_R e_{12}e_{12}^{\mathsf T}\big\|_{\rm op}
       \le C R^{5-1/4},\qquad R^{-5}A_R\to c_\psi>0 .
\]
Indeed the signed map has leading norm \(O(R^{5/2})\) and error \(O(R^{9/4})\). The bound follows by expanding its squared norm. Applying the ordinary fourth norms of all six residuals gives
\[
 \left\|\frac{\delta^2\mathcal U_{\rm av}}{\tau}
                  -\frac{2A_R}{3 R^5} Q_f\right\|_2\le C R^{-1/4}.
\]
After centered conditional expectation and (5),
\[
            \left\| Z_d^L/\tau-\frac{4A_R}{3R^5}E_dP_f\right\|_2
                                     \le C(R^{-1/4}+T/\beta).       \tag{6}
\]
This leading-orientation approximation is adequate at the scale \(\tau\) with a vanishing relative error for growing R. It does not give an error of order \(\sigma\).

### 3. From the one-probe prediction to the two-point function

Write \(\mu\) for the ordinary marginal of the probe at the origin, \(k_0=1\) or 3 for its dimension, and \(c_R=(\Pi h,h)\) as in SEED63. Take
\[
  j(x)=\frac{|x|^2-k_0 c_R}{2c_R^2},\qquad
           \gamma_R=\int z(x) j(x)d\mu(x),\qquad
           \kappa_R=\frac{4 A_R}{3 R^5}\gamma_R .
\]
These quantities can depend on the regulator as well as R. In particular \(\gamma_R\) uses the actual threshold and marginal centering. It is bounded above and away from zero since \(c_R\) lies in a compact positive interval and
\[
         \gamma_R=\frac{k_0}{2c_R^2}
                          \operatorname{Cov}(z,|X|^2/k_0)
\]
has the uniform positive lower bound of SEED66e §1 for the standardized bit. By the positive limit in §2 the same bounds hold for \(\kappa_R\) at sufficiently large R.

The distance d is at least \(\lfloor M^{5/4}\rfloor\) for large M. The signed relative estimate of SEED64 with the original predictor, tested against the uniformly bounded centered bit, yields
\(\|E_d z-\gamma_R Z_d^L\|_2\le C\sigma\).
Thus
\[
       \left\| E_d z/\tau-\kappa_R E_d P_f\right\|_2
                              \le C(R^{-1/4}+T/\beta).             \tag{7}
\]
Apply the same estimate after reflecting the **entire experiment** in \(x_3=s\). The second hidden set is the exact reflection of the first set of links, with positive links inverted and reanchored when needed. The sets are disjoint, and no plaquette reads both. The second probe is the actual reflected probe even for a nonsymmetric bump. The constants in (7) are unchanged under this transformation. The 12-plaquette action there is exactly \(c_{f+2s e_3}\).

Let \(\mathcal E\) read the links outside the two hidden sets together. Each one-box mean in (5) and (7) is a version of its mean given \(\mathcal E\), since the incident factors for its own box read no links of the other one. The two interiors are conditionally independent given \(\mathcal E\). In particular abbreviating \(E[\cdot\mid\mathcal E]\) by \(E_*\), we get
\[
 \begin{split}
  C_s &= E[(E_* P_f)(E_*\Theta_s P_f)],\\
  \rho(s)&= E[(E_*z/\tau)(E_*\Theta_s z/\tau)].
 \end{split}
\]
Both factors in the first line have bounded second norm by (5). The same holds in the second by (7). Subtract the products using (7) at **both** ends and Cauchy, proving (1), including the uniform upper bound. Positivity of \(C_s\) follows from site reflection positivity on the centered plaquette as in SEED68 §2. This step does not multiply a one-sided error by an unconditioned bit or a bare scaled face.

### 4. Scope of the reduction

Equation (2) now suffices for every SEED68 spread experiment with common radius \(R\to\infty\), bounded H and \(S\to0\). Conversely if the matched longitudinal lines in SEED68 §4 fit with \(m\tau^2\) bounded above and away from zero and \(R\to\infty\), their vanishing label prediction implies (2). The condition on the right side of (2) is independent of the choice of bump and R. In particular \(T=\lfloor\beta^{1/4}\rfloor\) gives the required scale \(o(\beta^{-5/2})\) for the unscaled plaquette covariance when s is at least that large.

## Not done / not checked

**GAP:** We prove only \(O(\beta^{-5/2})\) in that last range. The vanishing of a bare plaquette covariance without the scale factor would not suffice. No conclusion about the full cell upper test, untaken interface variables, other masks, or the physical continuum mass gap follows from this comparison. Use the actual issued cutoff first, then the same outer returns.

## Resume here

Try to improve (5) in the same Wilson law, or bound the normalized correlation directly using the positive reflected scalar sequence. Any susceptibility comparison needs an upper estimate in the original measure on this torus with the specified orientation and normalization.
