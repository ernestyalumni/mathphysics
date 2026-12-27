# YM-GLUE6o. Opposite shell inputs for a Wilson corner with 72 free neighbors

## Result

For \(s=2,\ \beta=11949/5000\), the actual normalized GLUE6j odds obey
\[
                             q_M(z)>1/29                           \tag{1}
\]
on an open set of common pins for a reachable row with **72 free neighbors** and for the singleton of GLUE6l. Eight prescribed neighboring cells suffice as pins. This is a pointwise lower bound on the local comparison cost, whose definition allows arbitrary separator priors.

It rules out replacing the moment budgets in GLUE6n by suprema for the displayed dense row with either unit or neighbor-count weights. It does not rule out the reflected moments, the true path bound, other orders, or a mass gap.

## Labels

**Conjectured** pending independent review. Analytic calculation on ordinary SU(2) Wilson links with no new measurement. The spherical tail estimates are included.

## Evidence

I used the exact integration at GLUE6l (614d69032), the normalized prior test of GLUE6j (8a32c425f) and the mask budgets of GLUE6n (7de58dc1f).

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 614d69032:"$N/YM-GLUE6l-corner-odds.md" | sed -n '24,120p'
sed -n '30,68p' "$N/YM-GLUE6j-martingale-shells.md"
sed -n '44,91p' "$N/YM-GLUE6n-weighted-masks.md"
~~~

### 1. Which pins are needed

Retain the coordinates \(t,x,u,v\) of GLUE6l and use them also for unit vectors. In cell coordinates let \(C=0\) be free and \(Y=t-x\) a free neighbor. Require pins in
\[
      t,\ -x,\ -u,\ -v,\ t-u,\ t-v,\ t-x-u,\ t-x-v.              \tag{2}
\]
All other neighbors can have either status. A dense example is obtained by revealing the four cells \(t-u,t-v,t-x-u,t-x-v\) first in band time 1 and then taking the increment of \(t\). Its first three free neighbor reveals are \(-x,-u,-v\), followed by \(C\). At that child the preceding pins are exactly (2). These choices are deterministic, and a distant slice in a large torus allows the indicated recursion. The singleton example is GLUE6l §1.

In site coordinates write \(h=(2,-1,0,0)\), \(b=h-t+x\), \(D=U_t(b)\) in the free source \(\mathcal C\), and \(X=U_x(h), T=U_t(h), R_k=U_k(h)\) hidden for \(k=u,v\). Use common pins equal to identity except
\[
                 U_x(h-v)=U_t(b-v)=U_u(h-v)=U_v(h-u)=-1.
\]
Use Haar reference on \(V=U_x(h+t), W_k=U_k(h+t), J_k=U_k(h-x)\) in the separator and identity on all other separator links. Normalize once with the full Wilson action touching the free source or hidden links. Thus the conditional channel remains \(p_y\) of GLUE6j (2), and the separator reference acquires the integral over all free source and hidden links as its weight.

Here are checks on enlarging the free set. The anchors \(h-t,h-t+k\) are in \(-x\), \(h+x=b+t\) is in \(t\), and \(b-k,b-k+t\) are in \(-k,t-k\). The anchors \(h-k,h-k+t,h-k+l\) for the other transverse direction \(l\) are in \(t-x-k\), and \(h-k+x\) is in \(t-k\). Thus the pins in every canceled or aligned staple of GLUE6l §3 are present. The negative \(x\) partners at \(h-x,h-x+t,h-x+k\) are in the separator of \(Y\). Every square through \(V,W_k\) except its backward time square has anchors at time at least three, and every square through \(J_k\) except its forward \(x\) square has anchors at \(x\le-2\). None of those additional squares can meet hidden or source links even in this larger free set.

Consequently the four \(W_k,J_k\) integrations, the simultaneous change \(R_k=X R'_k\) and all sign cancellations of GLUE6l give exactly
\[
 F(\mathcal C,I')\exp\{\beta[D\cdot X+3\operatorname{Re}T+
                                  V\cdot(T^{-1}X)]\}.             \tag{3}
\]
Here \(I'\) includes other hidden variables and the changed transverse links. Only the three positive spatial squares of \(D\) read \(D\) in \(F\). The positive spatial squares at \(h\) lose \(X\) by conjugation. Arbitrarily many extra factors in \(F\) independent of \(D\) are harmless.

Let \(A(r)\) be the mean axial coordinate of the unit quaternion tilt with density proportional to \(e^{r\operatorname{Re} U}\). Write
\[
 a=A(\beta),\quad d=A(3\beta),\quad c=a^2d,\quad
 m=E D,\quad B=1-|m|^2 .
\]
The law of \(D\) after integrating \(X,T,V\) is denoted by \(\pi\). From the three remaining staples and GLUE6l §5,
\[
      |m|\le d,\qquad a>.49,\qquad 1/\sqrt2<d<.82,\qquad
           B>.57^2,\quad c\sqrt B>1/\sqrt{80}>.111 .             \tag{4}
\]
No auxiliary source density enters.

### 2. The conditional density and two small tails

Under (3), conditional on \(D\), the density of \(V\) relative to Haar is \(f(D\cdot V)\). This is the central convolution of the three normalized tilts of lengths \(\beta,3\beta,\beta\), translated by \(D\). Indeed \(X\) is a tilt about \(D\), \(T\) an independent central tilt, and \(V\) a tilt about \(T^{-1}X\). Inversion preserves the central tilt. Its harmonic expansion is
\[
 f(s)=\sum_{j\ge0}(j+1)k_j U_j(s),\quad
 k_j=\rho_j(\beta)^2\rho_j(3\beta),\quad
 \rho_j(r)={I_{j+1}(r)\over I_1(r)} .                             \tag{5}
\]
Here \(U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta\), \(I_j(r)=\sum_{n\ge0}(r/2)^{2n+j}/[n!(n+j)!]\). For completeness the \(U_j\) are orthonormal for the Haar axial measure \((2/\pi)\sin^2\theta\,d\theta\) by sine orthogonality. The Fourier coefficient of \(e^{r\cos\theta}\) of order \(j\) is \(I_j(r)\) by multiplying the two exponential series in \(e^{\pm i\theta}\). Thus its \(U_j\) coefficient is \(I_j-I_{j+2}=2(j+1)I_{j+1}/r\) by the series. Dividing by the constant coefficient yields \((j+1)\rho_j\). Convolution multiplies the normalized coefficients. One direct verification conditions on angle \(\theta\) of one quaternion and fixes angle \(\phi\) of the other. The scalar product is \(\cos\theta\cos\phi+\sin\theta\sin\phi\,z\) with \(z\) uniform on \([-1,1]\). Integration of \(U_j\) over this interval gives \(U_j(\cos\theta)U_j(\cos\phi)/(j+1)\) by the cosine difference formula, with endpoints by continuity. This proves (5) since polynomials determine measures on the interval.

Let \(g(s)=(f(s)+f(-s))/2,\ l(s)=(f(s)-f(-s))/2,\ \kappa=k_2\). We need the following absolute bounds in the Haar axial norms.
\[
 \kappa<.020,\qquad \|g-1\|_2<.061,\qquad \|g-1\|_\infty<.20,
 \qquad \|l-4cs\|_2<.013.                                      \tag{6}
\]
Indeed \(\rho_1=A,\ \rho_2(r)=1-4A(r)/r\), so \(\rho_2(\beta)<.18,\ \rho_2(3\beta)<.61\) by (4). Also \(0\le\rho_j\le1\) by the normalized character average and \(|U_j|\le j+1\). The series gives \(I_{j+2}/I_{j+1}\le r/[2(j+2)]\). For \(j\ge3\) this gives \(k_j\le(.18)^2(.09)^{j-2}\) by taking successive ratios starting at 2 for the two short tilts. For the odd tail, the first coefficient is at most \(4(.18)^2(.09)\) and successive coefficient bounds even without skipping alternate indices decrease by a factor at most \(.09(5/4)\). Sum their squares. For the even tail use \(3\kappa<.060\) in square norm before adding the squared coefficients from \(j=4\) onward. For the supremum use \(9\kappa<.18\) and sum \((j+1)^2(.18)^2(.09)^{j-2}\) from \(j=4\) with ratio at most \(.09(6/5)^2\). These bounds also justify absolute uniform convergence.

### 3. Opposite separator values with the true conditional normalization

For a unit quaternion \(w\) take \(V=\sigma w\) for a sign \(\sigma=\pm1\) with equal **reference** weights in (3), retaining Haar reference on \(W_k,J_k\) before integration. This defines a legitimate joint law after normalizing, with the same conditional source channel as before. The actual sign weights need not be equal. With \(s=D\cdot w\) the joint law of \(D,\sigma\) is
\[
       {\pi(dD)\,f(\sigma s)\over 2M(w)},\qquad
                       M(w)=E_\pi g(s)>0 .                       \tag{7}
\]
The source marginal in this experiment is tilted only by the changed shell reference. Write \(\operatorname{Cov}_w,\operatorname{Var}_w\) for this normalized law. By the arbitrary-prior inequality GLUE6j (4),
\[
 |\operatorname{Cov}_w(s,\sigma)|\le
             R\sqrt{\operatorname{Var}_w(s)},\qquad
                       R=\sqrt{q_M(z)/(1+q_M(z))}.
\]
Here \(M\) as a mask subscript is separate from the normalizer \(M(w)\).

Integrate against probability Haar \(dw\). For \(\mathcal I=\int M(w)^2\operatorname{Cov}_w(s,\sigma)\,dw\), Cauchy gives
\[
 \mathcal I\le R\sqrt{\int M^3\,dw\ \int M\operatorname{Var}_w(s)\,dw}
                                  \le .521 R\sqrt B .            \tag{8}
\]
To see this, \(\int M=1\) and (6) give \(\int M^3\le1+(3+.20)(.061)^2<1.02\). In the variance use the trial center \(m\cdot w\). For fixed \(D\), the second moment of \(w\) with density \(g(D\cdot w)\) is \((1-\kappa)I_4/4+\kappa DD^\top\), by rotational symmetry and \(U_2(s)=4s^2-1\). Thus the second integral in (8) is at most \((1+3\kappa)B/4\).

### 4. Signed lower bound

Let \(D'\) be an independent copy under \(\pi\), \(s'=D'\cdot w,\ p=D\cdot D'\). Expanding the two terms of the covariance with the factor \(M^2\) gives exactly
\[
 \mathcal I=E_{\pi\otimes\pi}\int (s-s')\,l(s)g(s')\,dw .          \tag{9}
\]
For \(4cs\) in place of \(l(s)\) the integral is
\[
          c(1-p)[1-\kappa(4p+1)].
\]
Indeed with density \(g(s')\) the second moments of \(s,s'\) used here are \(E s^2=(1-\kappa)/4+\kappa p^2\) and \(E ss'=p(1+3\kappa)/4\). The residual \(l(s)-4cs\) integrates to zero against \(s-s'\) by degree-one orthogonality and rotational symmetry. Against \((s-s')[g(s')-1]\) its cost is at most \(2(.013)(.061)\) by Cauchy. Therefore
\[
 {\mathcal I\over\sqrt B}\ \ge\
 c\sqrt B(1-5\kappa)-{2(.013)(.061)\over\sqrt B}
 > .111(.90)-{2(.013)(.061)\over .57}>.097 .
\]
The decimals are rational bounds. Equations (8)–(9) give \(R^2>(.097/.521)^2>1/30\), proving (1). Continuity of the normalized kernel and compactness of the maximization in GLUE6j (3) extend the strict bound to a neighborhood of these pins.

### 5. Exact scope of the obstruction

For the dense order above there are no old pins outside \(B(C)\) at the indicated node. In GLUE6n (5) every possible child position outside \(B(C)\) is therefore available, so the sum of child sizes is exactly \(H(N)\). From the full value 5240 and the loss of at most 79 per deletion,
\[
                         H(N)\ge5240-8\cdot79=4608.
\]
Thus \(H(N)/|N|\ge64\). Taking a pointwise supremum as the cost in this row breaks both the unit-weight test and the \(w=|N|\) test. For the isolated \(Y=t-x\), the conservative \(H(N)/|N|=45\) test with a pointwise supremum also fails, while the unit-weight singleton test would allow a cost below one.

## Not done / not checked

**GAP:** no lower bound of this magnitude on any actual reflected root or on the conditional moment under the Wilson law. No estimate of the probability of the pin neighborhood, no failing path sum and no conclusion about continuum spectra. A bounded initial segment may also be exempted from a rate test. The dense example is near the initial band.

## Resume here

Audit the eight cell reads, sign reference weights in (7), and the signed residual in (9). A pressure lower bound would require a compatible simultaneous pin event with its normalized probability, including shared links and the moment power. The local witness alone does not give it.
