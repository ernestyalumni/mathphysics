# YM-R223r | Review of the stationary row experiments and return estimates

## Result

The Kimi and Opus readings support the two identities and the conditional trace contraction of YM-R223. Both identified a factor of two in the description of the branch divergence and a dependence on the ground function in the proposed observations. The revised statement and formulas make both points explicit. The trace bound at one physical width requires the reference bound and the indicated estimates on the same meshes. Neither reading found a physical proof of those estimates.

## Labels

**conjectured**. Paper review of the stationary projected transfer at fixed volume and of the stated implication along physical sequences. We checked the corrections, the exponent comparisons with YM-R215 and YM-R217 and the use of the spatial bound in YM-R165. No formal replay or measurements.

## Evidence

### 1. Normalizations and the two sampling laws

Write \(dx\) for slice Haar, \(T\) for the projected physical transfer and \(\psi_0>0\) for its top eigenfunction of unit second norm with eigenvalue \(\lambda_0\). Then \(\pi(dx)=\psi_0(x)^2dx\) and
\[
 f_x(y)=\frac{T^r(x,y)}{\lambda_0^r\psi_0(x)\psi_0(y)},\qquad
 P^h(y,dv)=\frac{T^h(y,v)\psi_0(v)}{\lambda_0^h\psi_0(y)}\,dv .
\]
In particular \(f_x\) has mean one in \(\pi\). Its second moment \(M_x=p_{2r}(x,x)\) integrates against \(\pi(dx)\) to \(S_{2r}\), by symmetry and composition. The law \(C_r\) with density \(f_x(y)^2/S_{2r}\) against \(B=\pi\otimes\pi\) has density \(T^r(x,y)^2/{\rm Tr}(T^{2r})\) against the two Haar factors. This last square is pointwise. The law is exactly the opposite pair on the ordinary ring. Its affinity with \(B\) is \(S_{2r}^{-1/2}\).

The three-variable starting law \(\pi(dx)\pi(dy)P^h(y,dv)\) is symmetric under interchanging \(y,v\). The densities for the two labels are \(f_x(y)^2/S_{2r}\) and \(f_x(v)^2/S_{2r}\). Both are normalized by stationarity. Taking the square root of their product gives affinity
\[
    \frac{\int\langle f_x,P^h f_x\rangle_\pi\,d\pi(x)}{S_{2r}}
                     =\frac{S_{2r+h}}{S_{2r}} .
\]
Thus \(z=\log S_{2r}\) equals the full order-\(1/2\) Rényi divergence in the first comparison. The decrement \(z-z'\) equals **half** that divergence in the second comparison since the convention is minus twice log affinity.

The ground factors cancel for \(C_r\). The independent law \(B\) and the branch still require them. The ordering of a row in its second variable is the ordering of \(T^r(x,y)/\psi_0(y)\). Even quantile sets can change when this factor is dropped. Taking a fixed antisymmetric statistic, as suggested in one reading, avoids evaluating the row likelihood ratio in the statistic. Its expectations in YM-R223 (3) still use the stationary branch. A free endpoint on a finite path gives no such transition identity in general. The revised Sections 1 and 2 specify these distinctions.

### 2. Data processing and the limit of a score bound

For two laws \(V,W\) with equal priors the mixture \(m\) and signed score \(w\) give affinity \(E_m\sqrt{1-w^2}\). A common observation replaces \(w\) by its conditional expectation, so concavity increases the affinity. This yields a lower bound on the branch decrement. For the reference experiment it yields a lower bound on \(z\), while upper bounds are needed for the proposed comparison. On adjoining a shared observation kernel to the two full laws, the full affinity stays unchanged. Disintegrate the two joint densities over the observation and factor out the observed affinity \(A_U\). The remaining factor is the mean conditional affinity under \(d\sigma=\sqrt{dV_U\,dW_U}/A_U\). A mean loss at most \(\tau<1\) in that measure gives
\[
       z\le-2\log A_U-2\log(1-\tau).
\]
The nominal mixture weights or unweighted counts of cells do not give this factorization.

For an antisymmetric statistic \(\phi\) under the branch swap, \(E_m(w\phi)=E_L\phi\) and \(E_m\phi^2=E_L\phi^2\). Cauchy–Schwarz and \(1-\sqrt{1-w^2}\ge w^2/2\) give (3). Opus correctly notes that its right side is at most \(1/2\). It cannot by itself certify \(z-z'\ge(1-d)(z-\varepsilon)\) when this requirement exceeds \(1/2\). The observed log affinity retains the full range, and the row test supplies a separate route. Equation (12) uses the row test.

### 3. Layer and exception calculations

Let \(a_x(u)=\pi\{f_x>u\}\). The positive semidefinite operator \(P^h\) supplies the seminorm triangle inequality, and its nonnegative kernel supplies monotonicity on nonnegative functions. The second property is needed for the upper step approximation. With all thresholds good, the first property applied to the integral of the indicators bounds the row seminorm by \(e^{\eta/2}\int a_x^{1/p}\). The two moments of \(a_x\) are \(1,M_x/2\) in degrees zero and one. For \(1<p<2\), weighted Hölder with \(1+\lambda u\) gives
\[
 \int_0^\infty a_x(u)^{1/p}du\le
 (1+\lambda M_x/2)^{1/p}
      \left(\frac{p-1}{(2-p)\lambda}\right)^{(p-1)/p}.
\]
Differentiating its logarithm gives the minimizer \(2(p-1)/((2-p)M_x)\) and hence \(C_p M_x^{(p-1)/p}\) in (6). The scalar inequality applied to the constant row gives \(C_p\ge1\), now explicit in the calculation.

For a clipped row, the excess over the indicator bound is added only at unverified thresholds below the cutoff. Above the cutoff the propagated positive part is charged in full. Its stationary second norm also suffices since \(P\) is a contraction. The resulting pointwise inequality and Minkowski on the anchors give
\[
   \sqrt{S_{2r+h}}\le e^{\eta/2} C_p S_{2r}^{\theta/2}
                                +\|e_x\|_{L^2(\pi)},\qquad
                 \theta=2(p-1)/p.
\]
Here \(\int M_x^\theta\,d\pi(x)\le S_{2r}^\theta\). This proves the relative error allowance, and \(S_{2r}\ge1\) gives the absolute variant. For an omitted anchor set \(E\) the elementary squared cost \(\int_E M_x\,d\pi(x)=S_{2r}C_r\{x\in E\}\) follows by integrating out \(y\). This cost can far exceed \(\pi(E)\).

On a geometric grid the function in Section 3 of YM-R223 rounds a value between levels up to the next level and restores the entire excess beyond \(R\). A value at a level is covered with the strict threshold convention. The constant and the first interval cost at most \(u_0+\Delta_0=(1+s)u_0\), with no test at \(j=0\). This resolves the redundant test noted by Opus. Every \(1\le j<J\) costs the tested bound or the tested bound plus its positive excess, and
\[
 \Delta_j a_x(u_j)^{1/p}\le(1+s)
                   \int_{u_{j-1}}^{u_j}a_x(u)^{1/p}\,du .
\]
These intervals are disjoint up to endpoints. This verifies \(D_*\) in (10), including \(J=1\) where only the constant, the first interval and the tail are charged.

### 4. Constants and scale order

At \(p=65/64\), \(\theta=2/65\), the required probability power is \(128/65\). A norm estimate from \(p\) to its conjugate applied to the same indicator at both endpoints gives (5) with \(\eta=0\). The comparison in YM-R215 (1) permits \(\ell/h\le p-1\). In YM-R217 (3) one needs \(b/(2h+b)\le p-1\), or \(h\ge b(2-p)/(2(p-1))\), under the common longer-block hypothesis there. The sets are invariant under site gauges in the projected transfer. These are sufficient comparisons of exponents only.

Both readings agree on the numerical bounds. Using \(\log(64/63)\le1/63\) and \(\log2\ge2/3\) gives \(\log C_p\le22/4095\le11/2016\). The first summand of \(D_*\) is at least one. The four error parameters at most \(1/1024\) give
\[
 \log D_*\le\frac{11}{2016}+\frac7{2048}+\frac1{1024^2}
          =\frac{586303}{66060288},\qquad
 \frac{2\log D_*}{1-\theta}
    \le\frac{38109695}{2080899072}<\frac1{50}.
\]
For the final strict inequality the numerator times fifty is \(1905484750\). The limiting contribution to \(K_m\) is bounded by twice the log trace contribution.

At the common spatial size \(2m\), \(2r_0=2\lceil u/2\rceil\) and \(u=b_0M\) an integer, monotonicity gives
\[
 \log S_{2r_0}\le\log S_u\le 2\log S_u-\log S_{2u}
      =\mathcal K(u,m,t)\le(2L/b_0-1)^3 B .
\]
Here \(\mathcal K(u,m,t)\) denotes the cost of width \(u\) at spatial sides \(2m\). The last inequality is YM-R165 (1) with the assumed cost bound at sides \(2u\) and the same \(t\), as used in YM-R215 (10). With \(m=LM\) even, \(u\le m\), and even positive stride \(h\le H_*M\), one has \(2r_0+kh\le m\) and
\[
             k\ge (L-b_0-1/M)/H_*-1
\]
for the floor in (12). Each added error in step \(j\) has weight \(\theta^{k-1-j}\) on the final log trace. Monotonicity at the last partial stride and \(K_m\le2\log S_m\) prove (12). For sufficiently large fixed \(L\) the geometric term is below \(1/100\), whence \(K_m<1/100+2/50=1/20<\log(53/50)\). This requires simultaneous hits for the reference and the whole list of tests on arbitrarily fine meshes at the fixed multiplier. The stated assumption at each of arbitrarily large fixed multipliers suffices. A small cost per spatial site would leave an uncontrolled volume factor.

### 5. Rare anchors

In the two-state example \(P^r=\lambda^r{\rm Id}+(1-\lambda^r)\Pi\), so the rare anchor contributes \(v+(1-v)\lambda^{2r}\) to \(S_{2r}=1+\lambda^{2r}\). With \(\lambda=e^{-1/M^2}\), \(r,h=O(M)\), and \(v\to0\), its ring marginal tends to \(1/2\). Each of \(z,z'\) tends to \(\log2\). At the common anchor the only proper nonempty row set has probability \(1-v\), and its return probability is at most \(1-v\le e^\eta(1-v)^{2/p}\) eventually for every fixed \(\eta>0\). At the rare anchor the rare singleton return has order \(v\), exceeding \(e^\eta v^{2/p}\) eventually. Thus dropping a set of small ordinary anchor probability invalidates the proposed inference. The example uses a positive slack at the common anchor and is a reversible chain example only.

### 6. Reading record

The table records SHA-256 identifiers for the two direct readings of YM-R223. The checks above include the subsequent wording, ground-factor and finite-list corrections.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R223 | Kimi K3.1 Pro | cab508ed5b60f49a84cea212fe8eeb157d0e071908b1c9e8aafb2a49095eff6c | a420892922e92fb5640211169a493d0795bc3b416bbcbeaa7418dd78c2759065 |
| R223 | Opus 5.5 | cab508ed5b60f49a84cea212fe8eeb157d0e071908b1c9e8aafb2a49095eff6c | 60c98f18104e90bd867911475147e9afccd93b4a8c06f71adcc55e8f2d382ed0 |

## Not done / not checked

GAP: The two-time returns, propagated tail and exceptional allowances in the stationary law and the absolute reference estimate at common bare coupling remain open. A positive score statistic or the normalization of the two label experiments supplies none of these uniform bounds. No continuum or physical mass-gap conclusion follows.

## Resume here

For any proposed physical test specify the law of each draw and all approximation errors. Keep the overlap weight on reference fibers and the actual row or ring weight on exceptional anchors.
