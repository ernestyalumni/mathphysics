# YM-GLUE6f. Joint endpoint rotations and a Wilson information bound

## Result

Averaging both endpoints of a zero-field draw permits a joint Fisher estimate with squared count at most 59, down from 100 at one endpoint.
On the GLUE6e example with time period 56, even the exact information for the deterministic rotations below is too large for the resulting two speed bounds to certify contraction at \(\beta=11949/5000\).
A separate refinement of the unhit-reference test requires at least 14 neighboring lines hit if all six marks are hit, and at least 18 if five are hit.
The information obstruction concerns an upper-bound method. It does not lower bound the optimized orbit speed or a physical derivative.

## Labels

**Conjectured** pending independent paper review for these arguments. **Source-claims** for the GLUE6b trial and GLUE6e setup. This is a paper calculation, with no measurement.

## Evidence

I used GLUE6e §§2–4 at e6ee82e18, GLUE6b §5, and GLUE6d §§1, 6–7. Source output was to the terminal. The independent reader of GLUE6e suggested improving the counts by keeping the larger radial moment and the reference mean. Section 4 strengthens that suggestion further.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '45,137p' "$N/YM-GLUE6e-site-posterior.md"
sed -n '110,143p' "$N/YM-GLUE6b-trial-current.md"
sed -n '27,42p;127,179p' "$N/YM-GLUE6d-orbit-current.md"
git merge-base --is-ancestor e6ee82e18 HEAD
~~~

### 1. Joint orbit and deterministic directions

Take one eight-stage sweep and trial I of GLUE6b. Let \(X\) be a first-stage draw of zero field on a direction-zero link from vertex \(v\) to \(w\). Write its incoming parameter velocity as \(\beta d\) with \(d\) a unit quaternion. Use the normalized history density \(p(y)\) and average over the product of independent Haar site gauges on a set including both endpoints. Independent temporal center flips can also be included. Write \(g\) for the group variable, \(q_i\) for its site rotations, and \(\sigma\) for the sign on this layer, one if no flips are used. The joint probability of \((y,g)\) has density \(p(gy)\) relative to history and group Haar. With \(\nu_y\) the conditional group distribution, the pulled-back velocity in units of \(\beta/3\) is
\[
 z=\Pi_{X^\perp} D,\qquad D=\sigma q_v^{-1}d q_w .
\]
This is GLUE6b (3) applied at the rotated draw. The integrated speed of this component in the posterior current is \((\beta/3) E|E_{\nu_y}z|\).

Fix a real scalar profile \(a_i\) supported in the rotated sites with \(a_v-a_w=1\). For each unit imaginary basis element \(b\) define a derivative \(L_b\) by
\(q_i\mapsto\exp(t a_i b_i)q_i\), with \(b_v=b,\ b_w=d^{-1}b d\), and arbitrary fixed unit imaginary directions elsewhere. We may choose these data separately for each basis direction. The transformations preserve group Haar. Along this flow,
\[
                D(t)=\sigma q_v^{-1}e^{-tb}d q_w .
\]
For functions of \(D\), the three squared first derivatives sum to the squared sphere gradient, and the sum of the second derivatives gives the round Laplacian. Indeed these are unit geodesics with an orthonormal initial frame. No commutation of the three flows is required.

Use the deterministic-direction information
\[
 F=\sum_b E\big[(L_b\log p(gy))^2\big].                       \tag{1}
\]
This is also the information of the posterior since its normalizer depends only on \(y\). If the discrete signs are included, they are retained inside the joint integral. A bound on (1) is not automatically a lower bound after marginalizing nuisance variables first.

Let \(n(y)\) be the unit direction of \(E_{\nu_y}z\) in \(X^\perp\), with any measurable unit choice there at zero. With \(B=n\cdot D\), \(\sum_b L_b^2 B=-3B\) and \(\sum_b(L_b B)^2=1-B^2\). Integration by parts at fixed \(y\) followed by Cauchy gives \(3 E B\le\sqrt{F(1-(E B)^2)}\). Also \(R=|z|^2-B^2\) is squared projection on a two-plane, so \(\sum_b L_b^2 R=4-8R\), \(\sum_b(L_b R)^2=4R(1-R)\). Thus \(4-8 E R\le 2\sqrt{F E R(1-E R)}\). As in GLUE6e §3, \(|z|-B\ge R/2\) and \(E|z|=8/(3\pi)\) by the original Haar draw. Consequently
\[
 E|E_{\nu_y}z|
 \le \min\left\{
 \sqrt{\frac{F}{F+9}},\
 \frac{8}{3\pi}-\frac14\left(1-\sqrt{\frac F{F+16}}\right)
 \right\}.                                                 \tag{2}
\]
Each right side is increasing, so a separate upper bound for \(F\) may be used in each. This does not exploit cancellation between different velocity coordinates.

### 2. An upper estimate retaining the overlap

Take \(a_v=1/2,\ a_w=-1/2\), zero elsewhere. In (1) the law at fixed \(g\) is the normalized sequence of event densities with transformed outputs and initial pins held fixed. The derivative of each log factor is its centered linear derivative in the active quaternion, including the normalization. Let \(k_{i,e}\) count the mixed old/new plaquette incidences of vertex \(i\) at event \(e\), as in GLUE6e (3)–(4), setting the counts to zero at the selected zero-field event. Its factor stays constant even with both endpoints rotated. At any other event the coefficient norm is at most \(\beta(k_{v,e}+k_{w,e})/2\). Martingale orthogonality in event order and the covariance bound \(I/4\) for each spherical tilt give
\[
  F\le\frac{3\beta^2}{4}\sum_e\left(\frac{k_{v,e}+k_{w,e}}2\right)^2 .
\]
Each individual squared count is \(136-36=100\). The cross sum is at most 18, as follows.

* A direction-zero event contributing at both vertices, apart from the selected link, must be one of the six opposite parallel links on a square of the selected link. It is nonincident at both vertices, with multiplicity one each. A parallel continuation along the same straight line cannot reach the other vertex in one plaquette. This contributes six.
* A spatial event touching both vertices through its incident squares must lie in one of their two time layers. To reach the other layer it must be incident at the projection of the other vertex, hence incident at the nearer endpoint. There is just one square reaching the other endpoint. Its contribution there requires the spatial event to be rank three, since rank four has no mixed pair. In each spatial direction \(\mu\) precisely one incident link of the nearer endpoint has even anchor parity and rank three on this square. Its multiplicity at the nearer endpoint is \(2(3-\mu)\) from squares with later directions. Across both layers the sum is at most \(2(4+2+0)=12\).

This proves
\[
               F\le (3\beta^2/4)\,(200+36)/4
                    = (3\beta^2/4)\,59.                     \tag{3}
\]
At the target, \(\beta<12/5\) gives \(F<255\). In (2) the second saving against the original dimensionless Haar mean is greater than \(1/136\), since \(\sqrt{255/271}<33/34\). This improves the \(1/224\) single-endpoint saving without treating nearby gauges as independent under the posterior.

### 3. Exact information obstruction at period 56

Use the start of GLUE6e §4 with time period 56 and compatible spatial periods at least 56. In time layer zero the six marks have zero first-stage field and a real incoming direction \(d=1\). The old transverse pins and all other time layers are identities. Fix one mark. On its straight direction-zero line the other 55 terminal links \(Y_t\), \(1\le t\le55\), are independent in the ordinary history law \(p\). Only the first two stages update them, and those stages factor over time at fixed start. The transverse updates integrate to one. Use \(A(r)\) for the mean real coordinate at tilt \(r\) and \(Z(r)\) for the Haar normalizer. As in GLUE6d §7, with \(c=6\beta\) their scalar means are
\[
 m_1=A(c) \quad(27\ \text{even times}),\qquad
 m_2=E[A(\beta|S|)A(c|S|)] \quad(28\ \text{odd times}).
\]
Here \(S\) sums six independent stage-one draws with tilt \(c\) toward one. Indeed relative to independent Haar draws their tilt is proportional to \(\exp(c\operatorname{Re} S)\), so conditional on the radius the direction has tilt \(c|S|\) by spherical invariance.

**Bounds for the two means.** The inequality \(A(r)\ge1-3/(2r)\) from GLUE6b §5 gives \(m_1>0.895\). Markov's inequality applied to \(\exp[-(c/2)\operatorname{Re}S]\) and integration of that same mean bound give
\[
 \Pr(|S|<4)\le e^{2c}\left[Z(c/2)/Z(c)\right]^6
 \le 2^9 e^{-c}<1/1000 .
\]
Indeed \((\log Z)'=A\), \(c>14\) and \((8/3)^{14}>512000\). On \(|S|\ge4\) the product of means is at least \(1-3/(8\beta)-3/(8c)=1-7/(16\beta)\). Both means are nonnegative everywhere by pairing antipodes. Thus \(m_2\ge(999/1000)(1-7/(16\beta))>0.815\).

**Projection of the score.** At fixed \(g\), use the variable \(u=gy\) under \(p(u)\). The score \(L_b\log p(gy)\) now differentiates \(p\) along the site field with generators \(B_i=a_i b_i\) at the transformed variables. This follows from left multiplication in the definition of \(L_b\). In particular this score calculation is independent of the sampled gauge and any retained temporal signs. Write \(B_t\) for the generators along the line, with \(B_0-B_1=b\) since \(d=1\), and \(B_{56}=B_0\).

By Haar integration by parts, the vector pairing of the score with the imaginary components of the transformed line output \(Y_t\) is
\[
          -\operatorname{Im}E[B_tY_t-Y_t B_{t+1}]
             =-m_{i(t)}(B_t-B_{t+1}),
\]
where \(i(t)\) is its stage. These 55 triples are centered and mutually orthogonal in \(L^2\) by independence, with scalar component variances at most \((1-m_{i(t)}^2)/3\) by imaginary rotational symmetry and unit norm. Projection onto the normalized components bounds the information for each basis direction below by
\[
 \sum_{t=1}^{55}\frac{3m_{i(t)}^2}{1-m_{i(t)}^2}
                      |B_t-B_{t+1}|^2
  > \frac{1}{27/12+28/(59/10)} .
\]
The coefficients exceed 12 and \(59/10\) respectively by the squared mean bounds. Weighted Cauchy applies because the 55 differences sum to \(-b\). Summing over the three basis directions,
\[
                       F>3/7 .                             \tag{4}
\]
Here \(27/12+280/59<7\). The line projection uses observables of the score calculation, without asserting that those observables themselves descend to the quotient.

Even the **right side** of (2) with exact \(F\) exceeds \(1/\sqrt{22}\) by (4) and \(8/(3\pi)-1/4>1/\sqrt{22}\). Applying it to the six marks and summing costs at least \(2\beta/\sqrt{22}>1\) as a reported upper estimate, since \(4\beta^2>22\). Thus optimizing deterministic profiles in this particular pair of inequalities cannot certify a sum below one on this example. The estimate does not give a lower bound on the speed on the left of (2). In particular one cannot infer a physical obstruction from (4). The period matters. This line argument weakens as the number of times increases, and GLUE6 permits increasing the minimum period threshold. No claim about all large periods follows.

### 4. A sharper count with an unhit reference

Return to exactly the setting and local subtraction scope of GLUE6e (8). The original reader's suggestion checks directly. The fourth-moment comparison there gives \(E|S|>41/20\) for six **Haar** draws, since \(216/51>(41/20)^2\). Using \(A(6\beta)\ge1-1/(4\beta)\) in the reference factor, the neighbor contribution per incidence exceeds
\[
       (1-1/(4\beta))(41\beta/20-3/2)/24>1/8,
\]
and the marked-line contribution exceeds \((8\beta-2)7/198>3/5\) by \(\pi<22/7\). With all marks hit at most seven incidences can remain unhit, forcing at least 13 neighbor lines hit. With one unhit mark at most three incidences can remain, forcing at least 16.

Two changes improve this. First use \(\operatorname{sign}(\operatorname{Re} X_R)\) in the covector of GLUE6e (8), taking zero at equality. Only boundedness, equivariance of the pairing and independence are used. The reference lies on the same layer and is unhit. The multiplier expectation exceeds \(99/100\), since
\[
     \Pr(\operatorname{Re} X_R<0)\le 1/Z(c),\qquad
     Z(c)\ge 1+c^2/8+c^4/192>200
\]
by \(c>14\). Hence each unhit mark contributes more than \((99/100)8\beta/(9\pi)>2/3\).

Second, for six independent Haar unit vectors in four real dimensions,
\[
                       E|S|\ge 3\sqrt{3\pi}/4>23/10.        \tag{5}
\]
Here is a direct proof. For fixed \(v\) and uniform \(X\) on the unit three-sphere, \(s\mapsto E|v+\sqrt{s}X|\) is concave for \(s\ge0\). For a smooth function in place of the norm the derivative of its spherical mean with respect to squared radius is \(1/8\) times the ball average of its Laplacian, by the divergence theorem. The distributional Laplacian of \(|x|\) is \(3/|x|\), which is superharmonic in four dimensions since \(\Delta |x|^{-1}=-|x|^{-3}\). Both identities hold through the origin by excluding a ball of radius \(\epsilon\) and letting the vanishing flux terms tend to zero. Convolve with a smooth nonnegative compactly supported approximate identity. The smoothed Laplacian is superharmonic, so its spherical means decrease with radius by the same divergence identity, and so do its ball means. This proves concavity after smoothing and then in the limit, including zero by continuity.

Condition successively on the other five vectors and independently randomize each squared radius by a chi-squared variable with four degrees of freedom divided by four. Its mean is one. Concavity gives a lower mean length after each replacement. The resulting sum is a centered Gaussian with covariance \(6I/4\). Radial integration gives mean \(\sqrt{6/4}\sqrt2\,\Gamma(5/2)/\Gamma(2)=3\sqrt{3\pi}/4\), proving (5) using \(\pi>3.14\).

For the remaining tilt factor one has the slight improvement
\[
                  A(r)\ge 1-\frac{3}{2(r+1/4)} .
\]
In the gamma comparison of GLUE6b §5 the deficit density relative to a gamma law of shape \(3/2\) and rate \(r+1/4\) is proportional to \(e^{u/4}\sqrt{2-u}\) on \(0\le u\le2\), zero thereafter. This is decreasing by its logarithmic derivative, so the tilted deficit mean cannot exceed the gamma mean. With \(E|S|\le\sqrt6<5/2\), Jensen on the reciprocal and (5) now give
\[
 E[\beta |S| A(\beta |S|)]
 \ge \beta E|S|-\tfrac32+\tfrac38 E[(\beta |S|+1/4)^{-1}]
 > (23/10)\beta-\tfrac32+\tfrac{3}{50}.
\]
In the last step use \(\beta<12/5\). Multiplying this last lower bound by \((99/100)/24\) gives more than \(1/6\) at \(11949/5000\), using only rational arithmetic.

Therefore an upper test below one needs no more than one unhit mark. When all six marks are hit, at most five neighbor incidences can be unhit. The center and twelve diagonals cover just 30 of 36, so at least **14 neighbors** must be hit. When five marks are hit, at most one incidence can remain unhit, requiring at least **18 neighbors**. All counts assume an unhit biased reference as specified earlier. They are necessary only for the indicated field norm with local subtraction.

## Not done / not checked

**GAP:** the speed bounds do not determine the joint orbit norm. Equation (4) is for fixed deterministic directions at period 56 and does not preclude optimized nonlinear observables, conditioning out signs before estimating Fisher information, larger periods or more sweeps. Equation (5) is a radial comparison for the local coverage test. There is no contraction verdict for the optimal Wilson kernel. No experiment or independent review of this note was performed.

## Resume here

Check the endpoint overlap, the transformed-score sign, the period and mean bounds in (4), and concavity across the origin in (5). A more discriminating next quantity is the conditional first quaternion moment \(E_{\nu_y}D\) itself. The linear and quadratic deterministic-profile Fisher tests need no numerical rerun on the displayed geometry. Any future sample of the posterior moment would need a separate design, with a normalization check and a stated decision rule for the restricted field only.
